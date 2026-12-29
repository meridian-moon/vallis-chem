"""
Numpy views of matrix storage, and matrices built from distances computed elsewhere.

The ``Matrix`` and ``CrossMatrix`` members in ``vallis.chem._distance`` call
these helpers, which keeps the numpy code out of the generated module.
"""

import ctypes
import math
import operator

import numpy as np

from vallis.chem import _distance
from vallis.chem.distance import _facts


class _StorageView:
    """
    Expose a C++ buffer to numpy while holding a reference to its owner.

    A zero-copy view is safe only if the buffer outlives every array over it.
    A raw pointer carries no ownership, so an array built from one stays valid
    only while something else holds the owner: ``pdist(...).condensed`` drops
    the matrix at once, and the array would then read freed memory, returning
    plausible numbers rather than crashing. Handing numpy an
    ``__array_interface__`` on an object that holds the owner makes this view
    the array's ``base``, so the owner lives exactly as long as the array.

    :ivar _owner: The object whose buffer is exposed. Held only to keep it
        alive; never read.
    """

    def __init__(self, owner, ptr, shape):
        """
        Wrap a buffer for numpy without copying it.

        :param owner: Object owning the buffer.
        :param ptr: Address of the first ``double`` in the buffer.
        :param shape: Shape of the C-contiguous float64 array.
        """
        self._owner = owner
        self.__array_interface__ = {
            'data': (int(ptr), False),
            'shape': tuple(shape),
            'typestr': np.dtype(np.float64).str,
            'version': 3,
        }


def view(owner, ptr, shape):
    """
    Return a read-write float64 array over a buffer that keeps its owner alive.

    :param owner: Object owning the buffer.
    :param ptr: Address of the first ``double``.
    :param shape: Shape of the C-contiguous array.
    :returns: Numpy array whose ``base`` holds ``owner``.
    """
    # An empty buffer may have no address, and numpy refuses a null pointer
    # even for zero elements; an empty array has nothing to keep alive.
    if math.prod(shape) == 0:
        return np.zeros(shape, dtype=np.float64)
    return np.asarray(_StorageView(owner, ptr, shape))


def as_array(values, dtype=None, copy=None):
    """
    Answer numpy's ``__array__`` protocol for an array a matrix exposes.

    numpy 2 trusts ``copy`` and does not copy again, so ``np.array(matrix)``
    would write through to the matrix unless ``copy=True`` copies here.

    :param values: The matrix's view or cached array.
    :param dtype: Requested dtype, or None to keep float64.
    :param copy: True for a new array, False for no copy (only numpy 2
        passes it), None to copy only when ``dtype`` needs a conversion.
    :returns: ``values`` itself, or a converted or copied array.
    :raises ValueError: If ``copy`` is False and ``dtype`` needs a copy.
    """
    if copy:
        return np.array(values, dtype=dtype, copy=True)
    if copy is None:
        return np.asarray(values, dtype=dtype)
    return np.asarray(values, dtype=dtype, copy=False)


def condensed(matrix):
    """
    Return a matrix's condensed distances.

    :param matrix: A ``Matrix``.
    :returns: A view of dense or memory-mapped storage, or the densified
        values of sparse storage.
    """
    storage = matrix.storage
    if isinstance(storage, _distance.SparseStorage):
        return _sparse_dense(storage)
    # The view holds the storage, not the matrix: the matrix caches the view,
    # and the cyclic collector does not track numpy arrays, so a view holding
    # the matrix would keep it alive for the life of the process.
    return view(storage, storage._data_ptr(), (storage.num_pairs(),))


def _sparse_columns(storage):
    """
    Return a sparse storage's raw entries as three numpy arrays.

    They hold exactly what ``SparseStorage._entries()`` lists, in the same
    order and with superseded duplicates, without a Python object per entry.

    :param storage: A :class:`SparseStorage`.
    :returns: int64 rows, int64 columns and float64 values, writable.
    """
    rows, cols, values = storage._entry_columns()
    return (np.frombuffer(rows, dtype=np.int64),
            np.frombuffer(cols, dtype=np.int64),
            np.frombuffer(values, dtype=np.float64))


def _sparse_dense(storage):
    """
    Return a sparse storage densified to its condensed float64 array.

    Pairs it does not store are 0.0, and a later entry for a pair overwrites
    an earlier one. The output comes from ``np.zeros``, which the operating
    system zeroes lazily, so only the pages an entry lands on are touched;
    the scratch beyond it is the entry columns plus one chunk.

    :param storage: A :class:`SparseStorage`.
    :returns: Writable float64 array of ``num_pairs()`` values.
    :raises ValueError: If ``num_pairs()`` float64 values exceed numpy's
        maximum array size.
    :raises MemoryError: If the dense array, the entry columns or a chunk's
        scratch cannot be allocated.
    """
    n = storage.num_samples()
    dense = np.zeros(storage.num_pairs(), dtype=np.float64)
    rows, cols, values = _sparse_columns(storage)
    for offset, chunk_rows in _facts._chunks(rows):
        stop = offset + chunk_rows.size
        lo = np.minimum(chunk_rows, cols[offset:stop])
        hi = np.maximum(chunk_rows, cols[offset:stop])
        # int64 arithmetic wraps silently, but it cannot here: the dense
        # array was allocated, so 8 * n * (n - 1) / 2 fits in an int64, and
        # with lo < hi < n no intermediate below exceeds n * (n - 1).
        index = n * lo + hi - ((lo + 2) * (lo + 1)) // 2
        # numpy does not promise which of two writes to one element lands in
        # a single fancy-index assignment, so keep only the last entry for a
        # pair within the chunk; chunks are written in entry order.
        last, position = np.unique(index[::-1], return_index=True)
        dense[last] = values[offset:stop][::-1][position]
        # Released here, or they would stay alive while the next chunk's
        # arrays are built.
        del lo, hi, index, last, position
    return dense


def _fill_dense_storage(storage, values):
    """
    Copy a condensed distance array into a dense storage buffer in one pass.

    Writing through ``storage.set`` costs one call per pair; the buffer is
    contiguous float64, so a single copy replaces the loop.

    :param storage: DenseStorage whose ``num_pairs()`` matches ``values``.
    :param values: 1-D array of condensed distances.
    :raises ValueError: If the input is complex, or if the shape does not
        match the storage capacity.
    """
    num_pairs = storage.num_pairs()
    # Ahead of the conversion, which is what discards the imaginary part.
    if np.iscomplexobj(values):
        raise ValueError(
            f"expected real distances, got a complex input (dtype "
            f"{np.asarray(values).dtype}); a distance is a real number")
    array = np.ascontiguousarray(values, dtype=np.float64)
    if array.ndim != 1 or array.size != num_pairs:
        raise ValueError(
            f"condensed shape {array.shape} does not match the storage "
            f"capacity {num_pairs}")
    if num_pairs == 0:
        return
    buffer = np.ctypeslib.as_array(
        ctypes.cast(storage._data_ptr(), ctypes.POINTER(ctypes.c_double)),
        shape=(num_pairs,))
    np.copyto(buffer, array)


def _upper_triangle(square):
    """
    Copy a square matrix's strict upper triangle into a condensed array.

    Row by row, in the order ``np.triu_indices(n, k=1)`` gives, without that
    function's two index arrays of ``n(n-1)/2`` int64 values each.

    :param square: Square float64 array, any layout.
    :returns: Contiguous float64 array of ``n(n-1)/2`` values.
    """
    n = square.shape[0]
    result = np.empty(n * (n - 1) // 2, dtype=np.float64)
    start = 0
    for row in range(n - 1):
        stop = start + n - 1 - row
        result[start:stop] = square[row, row + 1:]
        start = stop
    return result


# Relative to the largest distance: float32 Gram-trick output misses a zero
# diagonal by roundoff up to about 6.6e-3, while a forgotten diagonal of 1.0
# against distances of order 7 sits at 1.4e-1.
_ZERO_DIAGONAL_RTOL = 3e-2


def _check_condensed_values(array, square, values):
    """
    Refuse distances ``from_condensed`` cannot accept, in bounded memory.

    Every full-length scan runs through :func:`_facts._chunks`, and the
    symmetry check compares tiles of at most ``_facts._FINITE_SCAN_CHUNK``
    elements; only the diagonal check reads all n diagonal elements at once.

    :param array: The caller's input, 1-D or square, as float64.
    :param square: ``array`` when it is square, else None.
    :param values: The condensed distances.
    :raises ValueError: On a non-finite value, an asymmetric or
        non-zero-diagonal square, or a negative distance, in that order.
    """
    # The whole input, so a NaN on a 2-D diagonal is reported as missing
    # rather than as a non-zero self-distance.
    if not _facts._all_finite(array):
        raise ValueError(
            "distance matrix contains non-finite values; remove or "
            "impute them before clustering")
    if square is not None:
        # rtol=1e-5, atol=1e-8 admits float32 output whose two halves differ
        # in association order alone, measured up to two ulp.
        side = max(1, math.isqrt(_facts._FINITE_SCAN_CHUNK))
        n = square.shape[0]
        # Both triangles: np.allclose scales rtol by its second argument, so
        # (i, j) against (j, i) and the reverse are different tests.
        symmetric = all(
            np.allclose(square[r:r + side, c:c + side],
                        square[c:c + side, r:r + side].T,
                        rtol=1e-5, atol=1e-8)
            for r in range(0, n, side) for c in range(0, n, side))
        if not symmetric:
            raise ValueError("a 2-D distance matrix must be symmetric")
        diagonal = float(np.abs(np.diagonal(square)).max()) if n else 0.0
        # abs on the scale too, so negative distances are reported as
        # negative below rather than as a diagonal that failed a negative
        # tolerance.
        scale = max((float(np.abs(chunk).max())
                     for _, chunk in _facts._chunks(values)),
                    default=0.0)
        if diagonal > _ZERO_DIAGONAL_RTOL * scale:
            raise ValueError(
                f"a 2-D distance matrix must have a zero diagonal, "
                f"within {_ZERO_DIAGONAL_RTOL:g} of the largest "
                f"distance ({scale:g}); the largest self-distance is "
                f"{diagonal:g}")
    if any((chunk < 0.0).any() for _, chunk in _facts._chunks(values)):
        raise ValueError("distance matrix contains negative values")


def _copied_params(params):
    """
    Copy ``from_condensed``'s ``params`` into a new dict.

    Whatever ``dict()`` accepts stays accepted. An exception ``dict`` raises
    is re-raised unchanged, with a note naming the parameter when it is one of
    the three classes ``dict`` itself raises: any other class may run user
    code on the way, which could alter what the caller receives.

    :param params: Mapping or iterable of key/value pairs, or None.
    :returns: A new dict.
    """
    if params is None:
        return {}
    try:
        return dict(params)
    except Exception as error:
        if type(error) in (TypeError, ValueError, KeyError):
            try:
                # Unbound, because ``error.add_note`` would find an
                # instance-level shadow even on an exact built-in.
                BaseException.add_note(
                    error,
                    "raised while reading from_condensed params=, "
                    "which must be a mapping or an iterable of "
                    "key/value pairs")
            except BaseException:  # noqa: BLE001 - the original error must propagate
                pass
        raise


def from_condensed(cls, values, *, labels=None, comparison_name="precomputed",
                   params=None, check=True, probe_triples=100000, seed=0):
    """
    Build a distance matrix from distances computed elsewhere.

    Accepts either a 1-D condensed array (upper triangle, row-major, as
    ``scipy.spatial.distance.pdist`` returns) or a 2-D square matrix, whose
    strict upper triangle is taken.

    Values must be finite and non-negative, a square input must also be
    symmetric with a diagonal near zero, and a sample of triples is tested
    against the triangle inequality. A violation found here is recorded and
    later refused by the clustering entry points unless
    ``allow_nonmetric=True``. ``is_distance``, ``zero_self`` and ``triangle``
    stay ``"unknown"``: there is no comparison to ask, and the probe result is
    the only claim this path makes.

    :param cls: The ``Matrix`` class.
    :param values: 1-D condensed array or 2-D square distance matrix. A square
        input must be symmetric to within ``rtol=1e-5, atol=1e-8`` and have a
        diagonal within ``3e-2`` of the largest distance; both halves beyond
        the upper triangle are discarded. Masked arrays with masked entries
        are refused. A length-0 condensed array is one item; a 0x0 square is
        none.
    :param labels: Optional item labels; must match the item count.
    :param comparison_name: Name recorded on the matrix.
    :param params: Optional provenance recorded on the matrix, copied.
    :param check: When False, skip the value checks and the probe, and leave
        ``data_integrity`` at ``"unknown"``. The checks that do not read the
        numbers still run.
    :param probe_triples: Triples to sample for the triangle probe; a
        non-positive count skips it.
    :param seed: Seed for the probe sampler.
    :returns: A ``Matrix`` over a ``DenseStorage``.
    :raises TypeError: If ``check`` is not a bool or ``numpy.bool_``, or
        ``probe_triples`` is not an integer, or ``params`` is not a mapping.
    :raises ValueError: If the shape, dtype, length, or values are invalid.
    """
    # Before the input is read: check=None reads as "unspecified" while
    # turning off every check that reads the numbers.
    if not isinstance(check, (bool, np.bool_)):
        raise TypeError(
            f"check must be True or False, not {type(check).__name__} "
            f"({check!r}). A falsy value would silently disable the value "
            f"checks and the probe.")

    # Before np.asarray, which hands back the data buffer and so reads the
    # entries the caller marked invalid as distances.
    if np.ma.isMaskedArray(values):
        masked = int(np.ma.getmaskarray(values).sum())
        if masked:
            raise ValueError(
                f"expected a plain array, got a masked array with "
                f"{masked} masked entries; the values behind the mask "
                f"would be read as distances")

    # Before the float64 conversion, which keeps the real part behind a
    # ComplexWarning the caller may have filtered.
    array = np.asarray(values)
    if np.iscomplexobj(array):
        raise ValueError(
            f"expected real distances, got a complex input (dtype "
            f"{array.dtype}); a distance is a real number")
    array = array.astype(np.float64, copy=False)

    square = None
    if array.ndim == 2:
        if array.shape[0] != array.shape[1]:
            raise ValueError(
                f"a 2-D input must be square, got shape "
                f"{tuple(array.shape)}")
        n = array.shape[0]
        square = array
        result = _upper_triangle(array)
    elif array.ndim == 1:
        length = array.shape[0]
        n = round((1.0 + np.sqrt(1.0 + 8.0 * length)) / 2.0)
        if n * (n - 1) // 2 != length:
            raise ValueError(
                f"{length} is not a valid condensed length: no item count "
                f"n satisfies n * (n - 1) / 2 == {length}")
        result = np.ascontiguousarray(array)
    else:
        raise ValueError(
            f"expected a 1-D or 2-D array, got {array.ndim} dimensions")

    # Before the value checks, so the answer to a miscounted labels= does
    # not depend on the data or on check=.
    if labels is not None:
        labels = list(labels)
        if len(labels) != n:
            raise ValueError(
                f"labels length {len(labels)} != item count {n}")

    if check:
        _check_condensed_values(array, square, result)

    facts = _facts.default_facts()
    # Unconditionally, so a nonsense value is refused even where the probe
    # would never read it (n < 3).
    try:
        probe_triples = operator.index(probe_triples)
    except TypeError as error:
        raise TypeError(
            f"from_condensed probe_triples= must be an integer count of "
            f"triples to sample, got {type(probe_triples).__name__}"
        ) from error
    if check:
        # Only once measured: under check=False nothing looked at the
        # numbers, and to_file would write the claim for from_file to read.
        facts['data_integrity'] = "complete"
        facts.update(_facts.probe_triangle(result, n, samples=probe_triples,
                                           seed=seed))

    storage = _distance.DenseStorage(n)
    _fill_dense_storage(storage, result)
    return cls(storage, comparison_name, labels, _copied_params(params), facts)
