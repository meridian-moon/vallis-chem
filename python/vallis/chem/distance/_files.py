"""
Matrix files: oecluster's ``.npz`` layout, read and written.

A symmetric file holds ``comparison_name``, ``params_json``, ``facts_json``,
``labels``, ``num_samples`` and ``storage_kind``, then either ``condensed``
(dense) or the sparse entry list ``sparse_cutoff``, ``sparse_i``, ``sparse_j``
and ``sparse_v``. A cross file carries ``matrix_kind="cross"``, ``matrix``,
``n_a``, ``n_b``, ``labels_a``, ``labels_b``, ``comparison_name``,
``params_json`` and ``facts_json``. Files written by oecluster load unchanged,
including the older ones without ``storage_kind`` or with ``num_items``.

The ``Matrix`` and ``CrossMatrix`` members in ``vallis.chem._distance`` call
these functions.
"""

import errno
import json
import os
import secrets
import stat
import zipfile
import zlib

import numpy as np

from vallis.chem import _distance
from vallis.chem.distance import _facts, _matrix


def _archive_count(data, key, subject):
    """
    Read a count an archive stores, as a non-negative integer scalar.

    ``to_file`` writes every count as a 0-d int64, so this refuses only what
    an edited or foreign archive could hold.

    :param data: Open ``.npz`` archive, loaded with ``allow_pickle=False``.
    :param key: The count's key.
    :param subject: Prefix naming the archive kind in the message.
    :returns: The count.
    :raises ValueError: If the key cannot be read, or holds anything but a
        0-d integer array with a value of at least 0.

    Any other error from the read, ``MemoryError`` and ``OSError`` included,
    propagates unchanged.
    """
    try:
        value = data[key]
    except (ValueError, zipfile.BadZipFile, zlib.error, EOFError) as error:
        # These mean the member itself is malformed: numpy's refusal of an
        # object array when pickling is off, or a damaged zip member. Errors
        # about the environment, such as MemoryError or OSError, say nothing
        # about the file and propagate.
        raise ValueError(
            f"{subject}: {key} must be a non-negative integer scalar, but "
            f"it cannot be read: {error}") from error
    if (not isinstance(value, np.ndarray) or value.ndim != 0
            or value.dtype.kind not in "iu" or value < 0):
        raise ValueError(
            f"{subject}: {key} must be a non-negative integer scalar, got "
            f"{value!r}")
    return int(value)


def _json_member(data, key, default):
    """
    Read a JSON text member, or ``default`` when it is missing or not JSON.

    :param data: Open ``.npz`` archive.
    :param key: The member's key.
    :param default: What a missing or unreadable member stands for.
    :returns: The decoded value.
    """
    try:
        return json.loads(str(data[key]))
    except (KeyError, json.JSONDecodeError):
        return default


def _stored_params(data):
    """
    Read the params member as the params a loaded matrix holds.

    oecluster wrote params with Python's ``json``, which writes a NaN or an
    infinity as ``NaN`` or ``Infinity``, which are not JSON. Such a file still
    loads with the value as read; ``to_file`` then refuses to write it.

    :param data: Open ``.npz`` archive.
    :returns: A :class:`~vallis.chem.distance._matrix.StoredParams`.
    """
    return _matrix.StoredParams(_json_member(data, 'params_json', {}))


def _labels_member(data, key):
    """
    Read a label list, empty when the member is missing.

    :param data: Open ``.npz`` archive.
    :param key: The member's key.
    :returns: List of ``str``.
    """
    return [str(label) for label in data.get(key, np.array([]))]


# A loaded stamp the data contradicts is corrected only towards caution, and
# only from these two. ``subset_scored`` answers a different question and is
# left alone, as pdist and cdist leave it. A clean scan never raises a stamp:
# a sparse matrix with a positive finite cutoff drops ``+inf``, so a scan
# that finds nothing cannot prove the matrix complete.
_LOAD_CORRECTABLE_INTEGRITY = ("complete", "unknown")


def _corrected_facts(facts, has_nonfinite):
    """
    Correct loaded facts that prove nothing or that the loaded values contradict.

    :param facts: Facts dictionary read from the file, or None.
    :param has_nonfinite: Zero-argument callable answering whether the loaded
        values hold a NaN or an infinity; called only when the stamp could
        change, so a stamp that cannot change costs no scan.
    :returns: The full facts dictionary to store.
    """
    merged = _facts.default_facts()
    if facts:
        merged.update(facts)
    # The facts are JSON of any shape. A capability that is neither boolean is
    # no evidence either way, as oecluster read it, so 0 is not a refusal.
    for key in ('is_distance', 'zero_self', 'triangle'):
        if merged[key] is not True and merged[key] is not False:
            merged[key] = "unknown"
    if (merged['data_integrity'] in _LOAD_CORRECTABLE_INTEGRITY
            and has_nonfinite()):
        merged['data_integrity'] = "nan_present"
    return merged


def validate_sparse_entries(rows, cols, values, num_samples, cutoff, subject):
    """
    Refuse a sparse entry list that would not replay into the same matrix.

    Shared by :func:`matrix_to_file` and :func:`matrix_from_file` so the write
    and read sides cannot drift: anything ``to_file`` accepts, ``from_file``
    accepts. ``SparseStorage.set`` silently drops a value above the cutoff,
    and the clustering code indexes an ``n``-element neighbour vector with
    the entry indices.

    Non-finite values are allowed: a sparse matrix may carry them, and the
    metric gate is what refuses them at clustering time.

    :param rows: First index of each entry.
    :param cols: Second index of each entry.
    :param values: Distance of each entry.
    :param num_samples: Number of samples the indices must fall below.
    :param cutoff: Sparse storage cutoff the values must not exceed.
    :param subject: Prefix naming what is being refused.
    :raises ValueError: If any entry would not survive a replay.
    """
    for name, array in (('sparse_i', rows), ('sparse_j', cols),
                        ('sparse_v', values)):
        if array.ndim != 1:
            raise ValueError(
                f"{subject}: {name} must be a 1-D array, not "
                f"{array.ndim}-D")
    # Ahead of the comparisons below, which only mean what they say for an
    # integer index: a float index passes all of them and is then truncated
    # by the ``int(i)`` of the replay, so (0.7, 1.9) would load as (0, 1).
    for name, array in (('sparse_i', rows), ('sparse_j', cols)):
        if not np.issubdtype(array.dtype, np.integer):
            raise ValueError(
                f"{subject}: {name} must hold integer indices, not "
                f"dtype {array.dtype}")
    if not (rows.shape[0] == cols.shape[0] == values.shape[0]):
        raise ValueError(
            f"{subject}: sparse entry arrays have lengths "
            f"{rows.shape[0]}, {cols.shape[0]}, {values.shape[0]}")

    # Elementwise, not ``values.max() > cutoff``: max() propagates NaN and
    # ``nan > cutoff`` is False, so one NaN entry would switch the check off.
    # The cutoff pass runs over every entry first, so an over-cutoff entry is
    # reported ahead of a bad pair at any position. _chunks yields nothing for
    # an empty array, so an empty one is compared whole: that allocates
    # nothing, and a dtype the comparison refuses raises the TypeError a
    # non-empty array of it would.
    if values.size == 0:
        np.greater(values, cutoff)
    for offset, chunk in _facts._chunks(values):
        above = np.flatnonzero(chunk > cutoff)
        if above.size:
            first = offset + int(above[0])
            raise ValueError(
                f"{subject}: sparse entry {first} has value "
                f"{float(values[first])}, above the cutoff {cutoff}")

    for offset, chunk_rows in _facts._chunks(rows):
        chunk_cols = cols[offset:offset + chunk_rows.size]
        bad = np.flatnonzero(
            (chunk_rows < 0) | (chunk_cols < 0)
            | (chunk_rows >= num_samples) | (chunk_cols >= num_samples)
            | (chunk_rows == chunk_cols))
        if bad.size:
            first = offset + int(bad[0])
            raise ValueError(
                f"{subject}: sparse entry {first} is "
                f"({int(rows[first])}, {int(cols[first])}), not a pair of "
                f"distinct indices below {num_samples}")


def _destination(path):
    """
    Return the file ``np.savez_compressed(path)`` would write.

    :param path: Output file path.
    :returns: The path, with ``.npz`` appended when it lacks that suffix, and
        a symbolic link resolved to the file it names.
    """
    final = os.fspath(path)
    if not final.endswith(".npz"):
        final += ".npz"
    # np.savez_compressed writes through a link; a replace would swap the
    # link itself for a regular file.
    return os.path.realpath(final)


def _open_temporary(final):
    """
    Create a new, uniquely named file beside ``final`` for writing.

    Opened with mode 0o666 so the umask applies as it does to the file
    ``np.savez_compressed`` creates; ``tempfile.mkstemp`` would make it 0o600.

    :param final: The file the archive will replace.
    :returns: ``(name, binary file object)``.
    :raises FileExistsError: If no free name was found.
    """
    directory, base = os.path.split(final)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0)
    for _ in range(100):
        name = os.path.join(directory, f".{base}.{secrets.token_hex(8)}.tmp")
        try:
            descriptor = os.open(name, flags, 0o666)
        except FileExistsError:
            continue
        try:
            return name, os.fdopen(descriptor, "wb")
        except BaseException:
            os.close(descriptor)
            os.remove(name)
            raise
    raise FileExistsError(f"No free temporary file name beside {final}")


def _save_archive(path, arrays):
    """
    Write ``arrays`` as a compressed ``.npz`` archive, replacing ``path`` whole.

    The archive goes to a temporary file in the destination's directory,
    which is flushed to disk and closed before it replaces the destination,
    so a failure or interrupt at any point leaves an existing file as it was
    and removes the temporary one. The file written is the one
    ``np.savez_compressed(path)`` writes: ``.npz`` is appended to a path
    without that suffix. An existing file keeps its permission bits, and one
    the caller may not write is refused, as ``np.savez_compressed`` refuses
    it. A file object is written directly, as ``np.savez_compressed`` does.

    :param path: Output file path, or a writable binary file object.
    :param arrays: Mapping of member names to arrays, in archive order.
    :raises PermissionError: If the file exists and may not be written.
    """
    if hasattr(path, "write"):
        np.savez_compressed(path, **arrays)
        return
    final = _destination(path)
    try:
        mode = stat.S_IMODE(os.stat(final).st_mode)
    except FileNotFoundError:
        mode = None
    # The directory would let the replace go through, but numpy opens the
    # file itself and fails on a read-only one; a file made read-only to keep
    # it is refused, as it was.
    if mode is not None and not os.access(final, os.W_OK):
        raise PermissionError(errno.EACCES, os.strerror(errno.EACCES), final)
    name, handle = _open_temporary(final)
    try:
        with handle:
            np.savez_compressed(handle, **arrays)
            handle.flush()
            os.fsync(handle.fileno())
        if mode is not None:
            os.chmod(name, mode)
        os.replace(name, final)
    except BaseException:
        try:
            os.remove(name)
        except FileNotFoundError:
            pass
        raise


def matrix_to_file(matrix, path):
    """
    Save a ``Matrix`` to a compressed ``.npz`` file in oecluster's layout.

    The labels and params written are the matrix's ``labels`` list and
    ``params`` dict as they are now, changes made to them in place included.
    Sparse storage is written as its entry list, duplicates included, rather
    than as a condensed array: ``condensed`` fills every pair the cutoff
    omitted with 0.0, and those are the farthest pairs. See
    :func:`_save_archive` for how the file is replaced.

    :param matrix: The ``Matrix``.
    :param path: Output file path.
    :raises TypeError: If a params value cannot be written as JSON, naming
        its key, a NaN or infinity loaded from an oecluster file included.
    :raises PermissionError: If the file exists and may not be written.
    :raises ValueError: If sparse storage holds an entry that could not be
        loaded back from the file.
    """
    arrays = {
        'comparison_name': np.array(matrix.comparison_name),
        'params_json': np.array(_matrix.params_json(matrix.params)),
        'facts_json': np.array(json.dumps(matrix.facts)),
        'labels': np.array(matrix.labels),
        'num_samples': np.array(matrix.num_samples),
    }
    storage = matrix.storage
    if isinstance(storage, _distance.SparseStorage):
        rows, cols, values = _matrix._sparse_columns(storage)
        cutoff = storage.cutoff()
        # Checked before anything is written, so a matrix from_file would
        # refuse is never written in place of the caller's data.
        validate_sparse_entries(
            rows, cols, values, matrix.num_samples, cutoff,
            "Refusing to write a malformed sparse matrix")
        arrays['storage_kind'] = np.array("sparse")
        arrays['sparse_cutoff'] = np.array(cutoff, dtype=np.float64)
        arrays['sparse_i'] = rows
        arrays['sparse_j'] = cols
        arrays['sparse_v'] = values
    else:
        arrays['storage_kind'] = np.array("dense")
        arrays['condensed'] = matrix.condensed
    _save_archive(path, arrays)


def _sparse_storage_from_file(data, num_samples):
    """
    Rebuild sparse storage from a saved entry list.

    :param data: Open ``.npz`` archive.
    :param num_samples: Sample count recorded in the file.
    :returns: A finalized ``SparseStorage``.
    :raises ValueError: If the saved entries cannot be replayed faithfully.
    """
    # ``ndim``, not ``size``: a one-element array is a single value but not
    # the 0-d scalar to_file writes, and float() raises TypeError on one.
    stored_cutoff = data['sparse_cutoff']
    if stored_cutoff.ndim != 0:
        raise ValueError(
            f"Malformed symmetric matrix: sparse_cutoff must be a scalar, "
            f"not a {stored_cutoff.ndim}-D array")
    cutoff = float(stored_cutoff)
    rows = data['sparse_i']
    cols = data['sparse_j']
    values = data['sparse_v']
    validate_sparse_entries(rows, cols, values, num_samples, cutoff,
                            "Malformed symmetric matrix")
    try:
        storage = _distance.SparseStorage(num_samples, cutoff)
    except (RuntimeError, OverflowError) as error:
        # The size refusal, re-raised as the malformed-file error from_file
        # documents; the limit itself stays in the chained native error.
        raise ValueError(
            f"Malformed symmetric matrix: SparseStorage refused "
            f"num_samples {num_samples}") from error
    for i, j, value in zip(rows, cols, values, strict=True):
        storage.set(int(i), int(j), float(value))
    storage.finalize()
    return storage


def matrix_from_file(cls, path):
    """
    Load a symmetric matrix from a ``.npz`` file.

    A ``data_integrity`` stamp of ``complete`` or ``unknown`` that the loaded
    values contradict, any NaN or infinity, reads back as ``nan_present``. No
    stamp is raised, and ``subset_scored`` is kept.

    :param cls: The ``Matrix`` class.
    :param path: Input file path.
    :returns: A ``Matrix``.
    :raises ValueError: If the file is a cross matrix or malformed, including
        a missing count or one that is not a non-negative integer scalar.
    """
    with np.load(path, allow_pickle=False) as data:
        return _matrix_from_archive(cls, data)


def _matrix_from_archive(cls, data):
    """
    Build a ``Matrix`` from an open archive, as :func:`matrix_from_file` does.

    :param cls: The ``Matrix`` class.
    :param data: Open ``.npz`` archive.
    :returns: A ``Matrix``.
    """
    if 'matrix_kind' in data:
        kind = str(data['matrix_kind'])
        if kind == "cross":
            raise ValueError(
                "File is a cross-distance matrix; use CrossMatrix.from_file "
                "or distance.load")
        raise ValueError(
            f"Unknown matrix_kind {kind!r}; a symmetric matrix file must not "
            f"carry a matrix_kind key")
    # No ``storage_kind`` means dense, so a file written before sparse
    # matrices could be saved loads as it always did.
    storage_kind = (str(data['storage_kind']) if 'storage_kind' in data
                    else "dense")
    if storage_kind not in ("dense", "sparse"):
        raise ValueError(
            f"Unknown storage_kind {storage_kind!r}; expected 'dense' or "
            f"'sparse'")
    if storage_kind == "sparse":
        required_keys = ('comparison_name', 'sparse_cutoff', 'sparse_i',
                         'sparse_j', 'sparse_v')
    else:
        required_keys = ('condensed', 'comparison_name')
    for required in required_keys:
        if required not in data:
            raise ValueError(
                f"Malformed symmetric matrix: missing required key {required!r}")

    comparison_name = str(data['comparison_name'])
    labels = _labels_member(data, 'labels')
    params = _stored_params(data)
    facts = _json_member(data, 'facts_json', None)

    # ``num_items`` is the key files used before the rename to num_samples.
    if 'num_samples' in data:
        num_samples = _archive_count(data, 'num_samples',
                                     "Malformed symmetric matrix")
    elif 'num_items' in data:
        num_samples = _archive_count(data, 'num_items',
                                     "Malformed symmetric matrix")
    else:
        raise ValueError(
            "Malformed symmetric matrix: missing required key 'num_samples'")

    if storage_kind == "sparse":
        storage = _sparse_storage_from_file(data, num_samples)
    else:
        condensed = data['condensed']
        expected = num_samples * (num_samples - 1) // 2
        if condensed.shape[0] != expected:
            raise ValueError(
                f"Malformed symmetric matrix: condensed length "
                f"{condensed.shape[0]} != expected {expected} for "
                f"{num_samples} samples")
        storage = _distance.DenseStorage(num_samples)
        _matrix._fill_dense_storage(storage, condensed)

    matrix = cls(storage, comparison_name, labels, params)
    # The storage is float64 whichever way it was rebuilt, and _has_nonfinite
    # reads sparse entries as the algorithms see them.
    matrix._set_facts(_facts.facts_to_native(
        _corrected_facts(facts, lambda: _facts._has_nonfinite(matrix))))
    return matrix


def cross_to_file(matrix, path):
    """
    Save a ``CrossMatrix`` to a compressed ``.npz`` file in oecluster's layout.

    See :func:`_save_archive` for how the file is replaced.

    :param matrix: The ``CrossMatrix``.
    :param path: Output file path.
    :raises TypeError: If a params value cannot be written as JSON, naming
        its key, a NaN or infinity loaded from an oecluster file included.
    :raises PermissionError: If the file exists and may not be written.
    """
    n_a, n_b = matrix.shape
    _save_archive(path, {
        'matrix_kind': np.array("cross"),
        'matrix': matrix.matrix,
        'n_a': np.array(n_a),
        'n_b': np.array(n_b),
        'labels_a': np.array(matrix.labels_a),
        'labels_b': np.array(matrix.labels_b),
        'comparison_name': np.array(matrix.comparison_name),
        'params_json': np.array(_matrix.params_json(matrix.params)),
        'facts_json': np.array(json.dumps(matrix.facts)),
    })


def cross_from_file(cls, path):
    """
    Load a cross matrix from a ``.npz`` file.

    A ``data_integrity`` stamp of ``complete`` or ``unknown`` that the loaded
    values contradict, any NaN or infinity, reads back as ``nan_present``. No
    stamp is raised, and ``subset_scored`` is kept.

    :param cls: The ``CrossMatrix`` class.
    :param path: Input file path.
    :returns: A ``CrossMatrix``.
    :raises ValueError: If the file is not a cross matrix or is malformed,
        including a count (``n_a`` or ``n_b``) that is not a non-negative
        integer scalar, or values that are not real numbers.
    """
    with np.load(path, allow_pickle=False) as data:
        return _cross_from_archive(cls, data)


def _cross_from_archive(cls, data):
    """
    Build a ``CrossMatrix`` from an open archive, as :func:`cross_from_file` does.

    :param cls: The ``CrossMatrix`` class.
    :param data: Open ``.npz`` archive.
    :returns: A ``CrossMatrix``.
    """
    if 'matrix_kind' not in data or str(data['matrix_kind']) != "cross":
        raise ValueError(
            "File is a symmetric distance matrix; use Matrix.from_file or "
            "distance.load")
    for required in ('matrix', 'n_a', 'n_b', 'comparison_name'):
        if required not in data:
            raise ValueError(
                f"Malformed cross matrix: missing required key {required!r}")
    values = data['matrix']
    n_a = _archive_count(data, 'n_a', "Malformed cross matrix")
    n_b = _archive_count(data, 'n_b', "Malformed cross matrix")
    if values.shape != (n_a, n_b):
        raise ValueError(
            f"Malformed cross matrix: matrix shape {tuple(values.shape)} "
            f"!= ({n_a}, {n_b})")
    # The C++ matrix holds float64. oecluster kept the array as saved, but a
    # string, complex or other array is no distance matrix.
    if values.dtype.kind not in "fiu":
        raise ValueError(
            f"Malformed cross matrix: matrix must hold real numbers, not "
            f"dtype {values.dtype}")
    labels_a = _labels_member(data, 'labels_a')
    labels_b = _labels_member(data, 'labels_b')
    if labels_a and len(labels_a) != n_a:
        raise ValueError(
            f"Malformed cross matrix: labels_a length {len(labels_a)} != {n_a}")
    if labels_b and len(labels_b) != n_b:
        raise ValueError(
            f"Malformed cross matrix: labels_b length {len(labels_b)} != {n_b}")
    params = _stored_params(data)
    facts = _json_member(data, 'facts_json', None)
    return cls(values, str(data['comparison_name']), labels_a, labels_b, params,
               _corrected_facts(facts, lambda: not _facts._all_finite(values)))


def load(path):
    """
    Load a matrix from a ``.npz`` file, as the kind it was saved as.

    Symmetric files, written by ``Matrix.to_file``, have no ``matrix_kind``
    key; cross files, written by ``CrossMatrix.to_file``, carry
    ``matrix_kind="cross"``. Files written by oecluster load the same way.

    :param path: Input file path.
    :returns: A ``Matrix`` or a ``CrossMatrix``.
    :raises ValueError: If the file names a ``matrix_kind`` other than
        ``"cross"``, or is malformed.
    """
    with np.load(path, allow_pickle=False) as data:
        kind = str(data['matrix_kind']) if 'matrix_kind' in data else None
    if kind is None:
        return matrix_from_file(_distance.Matrix, path)
    if kind == "cross":
        return cross_from_file(_distance.CrossMatrix, path)
    raise ValueError(f"Unknown matrix_kind {kind!r} in {path}")
