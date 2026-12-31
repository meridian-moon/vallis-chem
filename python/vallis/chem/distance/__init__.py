"""vallis.chem.distance - pairwise distances between molecules, and the matrices that hold them.

:func:`pdist` computes the distances within one set of items and returns a
:class:`Matrix`; :func:`cdist` computes those between two sets and returns a
:class:`CrossMatrix`. ``similarity.pdist`` returns a plain array instead.

A comparison scores pairs of the items it was built over:
:class:`FingerprintComparison`, :class:`DescriptorComparison`,
:class:`ROCSComparison`, :class:`RMSDComparison` and :class:`MCSComparison`,
all subclasses of the abstract :class:`Comparison`. A :class:`Matrix` holds the
condensed distances of one set in a :class:`DenseStorage`,
:class:`MMapStorage` or :class:`SparseStorage`, with the comparison's name,
the item labels, its parameters and its capability facts. Both matrix kinds
are saved with ``to_file`` in oecluster's ``.npz`` layout and read back with
:func:`load`, which also reads files written by oecluster.

Errors raised by the C++ code are :class:`ComparisonError` and
:class:`StorageError`, both subclasses of :class:`DistanceError`, which
derives from ``RuntimeError``.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_distance_ext`` extension
loads. It imports neither ``openeye.oechem`` nor SciPy.
"""

import contextlib
import errno
import math
import operator
import os
import secrets

import numpy as np

from vallis.chem import _distance, _io
from vallis.chem._distance import (
    CDistOptions,
    Comparison,
    ComparisonError,
    CrossMatrix,
    DenseStorage,
    DescriptorComparison,
    DescriptorOptions,
    DistanceError,
    Facts,
    FingerprintComparison,
    FingerprintOptions,
    Matrix,
    MCSComparison,
    MCSOptions,
    MMapStorage,
    PDistOptions,
    RMSDComparison,
    RMSDOptions,
    ROCSComparison,
    ROCSOptions,
    SparseStorage,
    StorageError,
)
from vallis.chem.distance import _comparisons, _facts
from vallis.chem.distance._files import load

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    "pdist",
    "cdist",
    "load",
    "descriptor_statistics",
    "Comparison",
    "FingerprintComparison",
    "DescriptorComparison",
    "ROCSComparison",
    "RMSDComparison",
    "MCSComparison",
    "FingerprintOptions",
    "DescriptorOptions",
    "ROCSOptions",
    "RMSDOptions",
    "MCSOptions",
    "Facts",
    "DenseStorage",
    "MMapStorage",
    "SparseStorage",
    "Matrix",
    "CrossMatrix",
    "PDistOptions",
    "CDistOptions",
    "DistanceError",
    "ComparisonError",
    "StorageError",
]


def _thread_count(num_threads):
    """
    Validate ``num_threads`` for pdist and cdist.

    ``operator.index`` refuses a float or a string rather than truncating it,
    and a negative value would otherwise reach a ``size_t`` field and raise
    ``OverflowError`` from the binding. Zero means "choose".

    :raises TypeError: If ``num_threads`` is not an integer.
    :raises ValueError: If ``num_threads`` is negative.
    """
    num_threads = operator.index(num_threads)
    if num_threads < 0:
        raise ValueError("num_threads must be non-negative")
    return num_threads


@contextlib.contextmanager
def _scoring():
    """
    Mark an exception raised while pairs are scored.

    A comparison raises the same types when it refuses its input and when a
    pair fails, and the command lines give the two different exit statuses, so
    the exception carries ``raised_while_scoring = True`` out of here.
    """
    try:
        yield
    except Exception as error:
        error.raised_while_scoring = True
        raise


def _read_reader(items):
    """Return a molecule reader's remaining molecules as a list, or ``items``."""
    if isinstance(items, _io.Reader):
        return list(items)
    return items


_SIMILARITY_CUTOFF_REFUSAL = (
    "cutoff > 0 is not supported with similarity=True: the cutoff zeroes "
    "values above the threshold, which would discard high similarities")


def pdist(items, comparison, *, similarity=False, num_threads=0, chunk_size=256,
          cutoff=0.0, output=None, progress=None, **kwargs):
    """
    Compute pairwise distances for a collection of items using a comparison.

    For ``rocs`` and ``mcs`` a list may mix ``OEMol`` and ``OEGraphMol`` in
    any order: each molecule is read by its own type, an ``OEMol`` with every
    conformer and an ``OEGraphMol`` as its one conformer.
    ``vallis.chem.similarity.pdist`` computes fingerprint similarities into a
    plain array instead of a matrix.

    Ctrl-C stops the run once the comparisons in progress have finished, and
    raises ``KeyboardInterrupt``. Python delivers it only to its main thread, so
    a call made on another thread runs to its end.

    With ``output``, the distances are written to a memory-mapped file of
    ``n * (n - 1) / 2`` doubles. An existing file, or the file a symbolic
    link at the path names, is resized and overwritten in place; when the
    computation fails or is interrupted it is left as it is, holding the
    pairs scored so far; every other entry is zero if the call extended the
    file, and otherwise what the file held before, and ``MMapStorage`` opens
    it later without complaint, so do not reuse such a file as a finished
    matrix.

    A new file is computed under a hidden temporary name,
    ``.pdist-<16 hex digits>.tmp``, in the destination's directory and takes
    the path only once the computation finishes. When the computation raises
    or is interrupted, the temporary file is removed and nothing is left at
    the path. A process that is killed outright (SIGKILL,
    a power loss) cannot remove it: a full-size hidden file of that pattern
    stays in the directory, where ``ls`` does not show it, and can be deleted
    by hand. A file that appears at the path in the meantime is never
    replaced: the call raises ``FileExistsError`` and discards the matrix.
    Giving the file its name takes a hard link, so on a file system without
    them (FAT or exFAT, or some network shares) the call raises ``OSError``
    before it scores any pair; create the file first to have it written in
    place, or write to a volume that supports hard links. A dangling
    symbolic link is written through: the file it names is created. A
    symbolic link loop, or a name too long for the file system, raises
    ``OSError`` before any pair is scored.

    :param items: List of molecules or other items, or an ``io.Reader``, which
        is read to its end first.
    :param comparison: Comparison name: "fingerprint", "descriptor", "rocs",
        "rmsd" or "mcs"; or a built :class:`Comparison`. Protein comparisons
        are vallis-bio's ``vallis.bio.compare.SuperposeComparison``.
    :param similarity: Return similarities instead of distances.
    :param num_threads: Number of threads (0 = auto).
    :param chunk_size: Pairs per work unit.
    :param cutoff: Distance cutoff for sparse storage (0 = store all).
    :param output: Optional file path for memory-mapped storage.
    :param progress: Optional callback(completed, total).
    :param kwargs: Comparison-specific options. A built comparison takes none
        of them -- it already carries the options it was built with -- and
        passing one is refused. ``similarity`` is the exception: it is a named
        parameter rather than a comparison option, and a built comparison
        ignores it, reading its own orientation instead. For
        ``"fingerprint"``, ``fp_type`` also accepts the OpenEye types
        "circular", "tree", "path" and "maccs"; see
        :class:`FingerprintComparison` for every fingerprint option.
    :returns: :class:`Matrix` with the computed distances or similarities.
    :raises TypeError: If unknown kwargs are passed, if any comparison option
        accompanies a built comparison, if ``items`` has no length alongside
        one, or if ``num_threads`` is not an integer (a float, a string or
        None is refused, not truncated).
    :raises ValueError: If there are no items, before or after normalizing
        them; if ``num_threads`` is negative; if cutoff > 0 with no ``output``
        and either similarity=True on a named comparison or a built
        comparison that reports similarities; if ``items`` and a built
        comparison describe different numbers of items; or for
        "superpose" and "sitehopper", which are in vallis-bio.
    :raises FileExistsError: If ``output`` named nothing and a file appeared
        there before the new one could take the path.
    :raises OSError: If ``output`` named nothing and the file system cannot
        give the new file its name with a hard link, or if ``output`` is a
        symbolic link loop or a name too long for its file system; all
        before any pair is scored.
    :raises StorageError: If the output file cannot be created, opened or
        sized, for example in a missing or read-only directory.
    """
    num_threads = _thread_count(num_threads)
    items = _read_reader(items)

    if isinstance(comparison, str):
        # Before normalization: filtering can empty the list, and the refusal
        # below would then answer for an argument no input could rescue.
        _comparisons.validate_request(comparison, similarity, kwargs)

        # Decided once, as a bool, and reused at the storage choice below: a
        # cutoff whose comparison is not stable could otherwise clear this
        # guard and still select sparse storage. Below validate_request,
        # because this message names dropping the cutoff as the remedy, which
        # cannot fix a misspelled argument. An mmap output never reads the
        # cutoff, so it skips the refusal.
        sparse = output is None and bool(cutoff > 0.0)
        if sparse and similarity:
            raise ValueError(_SIMILARITY_CUTOFF_REFUSAL)

        items = list(items)
        if not items:
            raise ValueError("pdist requires a non-empty input set")
        items, excluded = _comparisons.normalize_items(comparison, items, kwargs)
        if not items:
            raise ValueError(
                "pdist requires a non-empty input set, but normalizing the "
                f"inputs for the {comparison!r} comparison left 0 items")
        comparison_obj, comparison_name, params = _comparisons.build_comparison(
            items, comparison, similarity, kwargs, symmetric=True)
        # After the build: its conversion verifies each item, while reading a
        # title calls OEChem's own binding on an item that may only claim to
        # be a molecule.
        labels = _comparisons.extract_labels(items)
        if excluded:
            params['excluded_items'] = excluded
    else:
        # A built comparison carries its own items and options, so anything
        # passed beside it would otherwise be dropped in silence. Keywords are
        # refused first: no change to ``items`` makes a dropped option count.
        if kwargs:
            raise TypeError(
                "pdist does not take comparison options alongside a prebuilt "
                f"comparison, but got {sorted(kwargs)}: a prebuilt comparison "
                "already carries the options it was built with. Drop them, or "
                "pass a comparison name instead.")
        try:
            item_count = len(items)
        except TypeError:
            raise TypeError(
                "pdist requires items to be a sized sequence when a prebuilt "
                "comparison is passed, so the two can be checked against each "
                "other") from None
        if item_count != comparison.size():
            raise ValueError(
                f"pdist was given {item_count} items and a prebuilt comparison "
                f"over {comparison.size()}: a prebuilt comparison supplies its "
                "own items, so the two must describe the same set.")
        if item_count == 0:
            raise ValueError("pdist requires a non-empty input set")
        comparison_obj = comparison
        comparison_name = comparison_obj.comparison_name()
        labels = []
        params = {}
        sparse = output is None and bool(cutoff > 0.0)
        # Read before any pair is scored, which orientation allows and data
        # integrity does not. Only a reported False is refused; an object
        # without facts reports "unknown" and keeps working.
        if (sparse and _facts.facts_from_comparison(
                comparison_obj)['is_distance'] is False):
            raise ValueError(
                "cutoff > 0 is not supported for a prebuilt comparison that "
                "reports similarities: the cutoff zeroes values above the "
                "threshold, which would discard high similarities. Drop the "
                "cutoff or build the comparison with similarity=False")

    n = comparison_obj.size()
    options = PDistOptions()
    options.num_threads = num_threads
    options.chunk_size = chunk_size
    options.cutoff = cutoff
    if progress is not None:
        options.progress = progress

    if output is not None:
        storage = _mapped_pdist(comparison_obj, os.fspath(output), n, options)
    else:
        storage = SparseStorage(n, cutoff) if sparse else DenseStorage(n)
        with _scoring():
            _distance._pdist(comparison_obj, storage, options)

    # After the computation, never before it: a comparison can only discover a
    # non-finite distance while it scores pairs.
    facts = _facts.facts_from_comparison(comparison_obj)
    matrix = Matrix(storage, comparison_name, labels, params, facts)
    # The comparison stamps nan_present from its missing-value policy when it
    # has observed nothing, so the finished matrix gets the last word. Sparse
    # storage is excluded because it discards values above the cutoff, +inf
    # among them, so its contents are no witness to what was computed. A
    # stamp from a value no condensed matrix holds, such as a non-finite ROCS
    # self-score, describes nothing an algorithm can read; zero_self, stamped
    # beside it, keeps that record.
    if (facts['data_integrity'] == "nan_present" and not sparse
            and not _facts._has_nonfinite(matrix)):
        facts['data_integrity'] = "complete"
        matrix._set_facts(_facts.facts_to_native(facts))
    return matrix


def _mapped_pdist(comparison_obj, path, n, options):
    """
    Run pdist into a memory-mapped file at ``path``.

    An existing file, or the file a symbolic link names, is written in place
    and left as it is when the run fails. Otherwise the matrix is computed in
    a new hidden file beside the destination and published there by
    :func:`_publish_new`.

    :param comparison_obj: The comparison.
    :param path: File path.
    :param n: Number of items.
    :param options: The ``PDistOptions``.
    :returns: The ``MMapStorage``.
    """
    if _names_a_file(path):
        try:
            storage = MMapStorage(path, n, _distance.MMapOpenMode_EXISTING_ONLY)
        except StorageError:
            # Gone since the check: the open created nothing, so the file is
            # made as a new one. Any other refusal stands.
            if _names_a_file(path):
                raise
        else:
            with _scoring():
                _distance._pdist(comparison_obj, storage, options)
            return storage
    # A dangling link is written through, as an open of the path would.
    destination = os.path.realpath(path)
    directory = os.path.dirname(destination)
    temporary = _hidden_name(directory)
    # A constructor that fails removes the file it created itself. Its message
    # names the file it opened, which the caller never heard of.
    try:
        storage = MMapStorage(temporary, n,
                              _distance.MMapOpenMode_CREATE_EXCLUSIVE)
    except StorageError as error:
        raise StorageError(str(error).replace(temporary, path)) from None
    # Only the hidden name is removed, never ``path``, so a file at ``path``
    # is safe even when it appeared during the run. Removal is by name, here
    # and in the constructor: a process that deletes the hidden file and
    # creates its own under that name first loses it, an accepted limit that
    # macOS offers no portable way to close. BaseException, so a
    # KeyboardInterrupt is cleaned up too; the mapping is released first.
    try:
        # Before any pair is scored, so a volume that cannot publish the file
        # costs no computation.
        _check_hard_links(temporary, directory, path)
        with _scoring():
            _distance._pdist(comparison_obj, storage, options)
        _publish_new(temporary, destination, path)
    except BaseException:
        del storage
        _remove_if_present(temporary)
        raise
    # The destination names the file now, and the mapping stays valid.
    _remove_if_present(temporary)
    return storage


def _names_a_file(path):
    """
    Tell whether ``path`` names a file, following symbolic links.

    :raises OSError: If ``path`` is a symbolic link loop (ELOOP) or a name
        too long for its file system (ENAMETOOLONG). Such a path names no
        file, and no file made under another name could take it, so it is
        refused before any pair is scored.
    """
    try:
        os.stat(path)
    except OSError as error:
        if error.errno in (errno.ELOOP, errno.ENAMETOOLONG):
            raise
        return False
    return True


def _hidden_name(directory):
    # Short and of a fixed length, so any name the destination's file system
    # accepts leaves room for it. The pdist docstring gives the pattern.
    return os.path.join(directory, f".pdist-{secrets.token_hex(8)}.tmp")


def _remove_if_present(name):
    try:
        os.remove(name)
    except FileNotFoundError:
        pass


def _no_hard_link(error, path):
    return OSError(
        error.errno,
        f"pdist cannot create its output: the file system refused a hard "
        f"link ({error.strerror}), which pdist needs to create the file "
        f"without replacing one that appears meanwhile. To proceed, create "
        f"the file first, which pdist then writes in place, or write to a "
        f"volume that supports hard links", path)


def _check_hard_links(temporary, directory, path):
    """
    Refuse a destination whose file system cannot publish ``temporary``.

    The probe links ``temporary`` to a second hidden name and removes it.
    The check touches no file at the output path. It removes the probe by
    name, so a process that deletes the probe and creates its own file under
    that name in the meantime loses it.

    :param temporary: The new, still empty, hidden file.
    :param directory: The directory that holds it and the destination.
    :param path: The output path the caller passed, named in errors.
    :raises OSError: If the file system cannot link the file.
    """
    probe = _hidden_name(directory)
    try:
        os.link(temporary, probe)
    except FileExistsError:
        # Another file holds the random name, which is not this call's to
        # remove. Too rare to retry: publishing still refuses safely.
        return
    except OSError as error:
        raise _no_hard_link(error, path) from error
    try:
        os.remove(probe)
    except OSError as error:
        raise type(error)(error.errno, error.strerror, path) from error


def _publish_new(temporary, destination, path):
    """
    Give the finished file at ``temporary`` the name ``destination``, which
    must still name nothing.

    A hard link fails when the name is taken, so a file that appeared there
    during the run is never replaced. ``os.replace`` would replace it, and
    ``os.rename`` does on POSIX, so neither is a fallback.

    :param temporary: The finished file's hidden name.
    :param destination: The name to give it.
    :param path: The output path the caller passed, named in errors.
    :raises FileExistsError: If ``destination`` names something now.
    :raises OSError: If the file system cannot link the file.
    """
    try:
        os.link(temporary, destination)
    except FileExistsError as error:
        raise FileExistsError(
            error.errno,
            "pdist output appeared while the matrix was computed; it is left "
            "as it is and the computed matrix is discarded", path) from None
    except OSError as error:
        raise _no_hard_link(error, path) from error


def _check_cdist_class(comparison):
    """
    Refuse a ``comparison`` cdist cannot build over both sets.

    :raises TypeError: If ``comparison`` is a built comparison, or neither a
        name nor a :class:`Comparison` subclass.
    """
    if isinstance(comparison, Comparison):
        raise TypeError(
            "cdist requires a comparison name (e.g. 'fingerprint') or a "
            "Comparison class (e.g. distance.FingerprintComparison), not a "
            f"built {type(comparison).__name__}: cdist builds the combined "
            "A+B comparison itself, as comparison(items_a + items_b, "
            "similarity=similarity, **kwargs)")
    if not (isinstance(comparison, type) and issubclass(comparison, Comparison)):
        raise TypeError(
            "cdist requires a comparison name (e.g. 'fingerprint') or a "
            "Comparison class (e.g. distance.FingerprintComparison), not "
            f"{type(comparison).__name__}")


def cdist(items_a, items_b, comparison, *, similarity=False, num_threads=0,
          chunk_size=256, cutoff=0.0, progress=None, **kwargs):
    """
    Compute cross-distances between two item sets using a comparison.

    Entry ``[i, j]`` of the returned matrix compares ``items_a[i]``
    (reference) against ``items_b[j]`` (fit). For an asymmetric comparison
    ``cdist(A, B)`` is not guaranteed to equal ``cdist(B, A).T``.

    One comparison is built over the concatenation ``items_a + items_b``. For
    ``rocs`` and ``mcs`` each molecule in it is read by its own type, so
    neither set's contents change how the other is read.

    Ctrl-C stops the run as it stops :func:`pdist`.

    :param items_a: Reference items (rows of the result), or an
        ``io.Reader``, which is read to its end first.
    :param items_b: Fit items (columns of the result), or an ``io.Reader``.
    :param comparison: Comparison name: "fingerprint", "descriptor", "rocs",
        "rmsd" or "mcs"; or a :class:`Comparison` subclass, which is called
        as ``comparison(items_a + items_b, similarity=similarity, **kwargs)``,
        such as vallis-bio's ``vallis.bio.compare.SuperposeComparison``. A
        built comparison object is refused.
    :param similarity: Return similarities instead of distances.
    :param num_threads: Number of threads (0 = auto).
    :param chunk_size: Pairs per work unit.
    :param cutoff: Distance cutoff (0 = no cutoff); values above are zeroed.
    :param progress: Optional callback(completed, total).
    :param kwargs: Comparison-specific options. For ``"fingerprint"``,
        ``fp_type`` also accepts the OpenEye types "circular", "tree", "path"
        and "maccs"; see :class:`FingerprintComparison` for every fingerprint
        option.
    :returns: :class:`CrossMatrix` of shape (len(items_a), len(items_b)).
    :raises TypeError: If a built comparison object is passed, or unknown
        kwargs, or if an item is not one the comparison accepts. That message
        names the set and the item's index within it, as in ``items_b item 2
        is a int, not an OEMolBase``. Also raised if ``num_threads`` is not an
        integer (a float, a string or None is refused, not truncated).
    :raises ValueError: If either input is empty, if ``num_threads`` is
        negative, if cutoff > 0 with similarity=True, or for "superpose" and
        "sitehopper", which are in vallis-bio.
    """
    by_name = isinstance(comparison, str)
    if not by_name:
        _check_cdist_class(comparison)
    num_threads = _thread_count(num_threads)

    # Above the two guards below: both of them can describe the wrong
    # problem. The cutoff message names dropping the cutoff as the remedy,
    # which cannot work when similarity=True is itself the invalid argument,
    # and the arrived-empty message answers a shape question the caller did
    # not ask.
    if by_name:
        _comparisons.validate_request(comparison, similarity, kwargs)

    # The cutoff is converted to a C double once, here, and every later
    # reader works from that double: a float subclass whose __gt__ is not
    # stable could otherwise answer one way to the guard and another to the
    # stamp test, while native cdist filters with a value neither saw.
    options = CDistOptions()
    options.cutoff = cutoff
    cutoff = options.cutoff
    if cutoff > 0.0 and similarity:
        raise ValueError(_SIMILARITY_CUTOFF_REFUSAL)
    # Only a positive finite cutoff can hide a computed value: no double
    # exceeds +inf, so an infinite cutoff filters nothing.
    filtered = cutoff > 0.0 and math.isfinite(cutoff)

    a = list(_read_reader(items_a))
    b = list(_read_reader(items_b))
    if not a or not b:
        raise ValueError("cdist requires non-empty input sets (set A or B is empty)")

    # A refused element is reported by its index in the list the step was
    # given: one set while normalizing, and a + b while building. Either way
    # the index alone does not say which set the caller has to fix.
    if by_name:
        with _comparisons.items_named_by_set(("items_a", len(a))):
            a, excluded_a = _comparisons.normalize_items(comparison, a, kwargs)
        with _comparisons.items_named_by_set(("items_b", len(b))):
            b, excluded_b = _comparisons.normalize_items(comparison, b, kwargs)
    else:
        excluded_a = excluded_b = []
    n_a = len(a)
    n_b = len(b)
    if n_a == 0 or n_b == 0:
        raise ValueError(
            "cdist requires non-empty input sets, but normalizing the inputs "
            f"for the {comparison!r} comparison left {n_a} item(s) in set A "
            f"and {n_b} in set B")

    with _comparisons.items_named_by_set(("items_a", n_a), ("items_b", n_b)), \
            _comparisons.molecules_named_by_set(("first", n_a), ("second", n_b)):
        if by_name:
            comparison_obj, comparison_name, params = _comparisons.build_comparison(
                a + b, comparison, similarity, kwargs, symmetric=False)
        else:
            comparison_obj = comparison(a + b, similarity=similarity, **kwargs)
            comparison_name = comparison_obj.comparison_name()
            params = {'comparison_type': comparison_name, 'similarity': similarity}
    if excluded_a:
        params['excluded_items_a'] = excluded_a
    if excluded_b:
        params['excluded_items_b'] = excluded_b

    # Guards the raw-pointer write with a runtime check (not assert, which -O
    # strips).
    if comparison_obj.size() != n_a + n_b:
        raise RuntimeError(
            f"Combined comparison size {comparison_obj.size()} != "
            f"n_a + n_b ({n_a + n_b})")

    output = np.empty((n_a, n_b), dtype=np.float64)
    options.num_threads = num_threads
    options.chunk_size = chunk_size
    if progress is not None:
        options.progress = progress

    with _scoring():
        _distance._cdist_into_address(comparison_obj, n_a, output.ctypes.data, options)
    facts = _facts.facts_from_comparison(comparison_obj)
    # As in pdist: a nan_present stamped from the missing-value policy alone
    # is checked against the distances just computed. A filtered run rewrites
    # +inf to 0.0, so its output is no witness and keeps its stamp.
    if (facts['data_integrity'] == "nan_present" and not filtered
            and _facts._all_finite(output)):
        facts = dict(facts, data_integrity="complete")

    return CrossMatrix(
        output, comparison_name,
        labels_a=_comparisons.extract_labels(a),
        labels_b=_comparisons.extract_labels(b), params=params, facts=facts)


def descriptor_statistics(mols, *, sources=None, columns=None, groups=None,
                          inverse_covariance=False):
    """
    Compute per-column descriptor statistics over a molecule set.

    The statistics are the ones the descriptor comparison fits internally, so
    computing them here and passing them back to :func:`pdist` gives a
    reusable, explicitly scoped standardization. Two arguments have to travel
    with ``variances=`` or ``inverse_covariance=``: ``columns=stats['columns']``,
    because the values are matched to columns by position, and the same
    ``sources=`` these statistics were fitted over, because a column name from
    one source is not in another source's schema.

    :param mols: List of OEMolBase molecules.
    :param sources: Descriptor source names: "openeye" (default), "mordred",
        or "rdkit".
    :param columns: Optional explicit column names to restrict to.
    :param groups: Optional descriptor group names to restrict to.
    :param inverse_covariance: Also compute the pseudo-inverse covariance over
        the surviving columns, for use with ``metric="mahalanobis"``.
    :returns: Dict with keys ``columns``, ``mean``, ``variance``, ``minimum``,
        ``maximum``, ``present_count``, ``dropped`` (a list of
        ``(name, reason)`` pairs), ``num_rows``, ``inverse_covariance``
        (a ``(k, k)`` array or None), ``inverse_covariance_rank``, and
        ``inverse_covariance_rows``, the number of rows behind the fitted
        matrix: 0 when no matrix was requested, and not always ``num_rows``.
    :raises TypeError: If ``sources``, ``columns`` or ``groups`` cannot be
        iterated, or ``inverse_covariance`` is a str. All three are converted
        before any of them is judged empty.
    :raises ValueError: If ``sources``, ``columns`` or ``groups`` is passed as
        an empty sequence, which C++ cannot tell apart from an omitted option.
        Decided before the statistics are computed.
    :raises ComparisonError: If the descriptor layer refuses the request.
        Among the reasons: an unknown source, column, or group name; and
        fewer than two molecules, which is too few to fit a variance.
    """
    options = _distance.DescriptorStatisticsOptions()
    # Every sequence option is converted before any is judged, so that an
    # early empty one cannot stop a later one from being converted at all.
    empty = []
    for name, value in (('sources', sources), ('columns', columns),
                        ('groups', groups)):
        if value is None:
            continue
        vector = _comparisons._string_vector(value)
        setattr(options, name, vector)
        if len(vector) == 0:
            empty.append(name)
    if isinstance(inverse_covariance, str):
        raise TypeError(
            f"inverse_covariance must be a bool, not a str: every non-empty "
            f"string is true, so {inverse_covariance!r} would enable it")
    options.inverse_covariance = bool(inverse_covariance)
    if empty:
        raise _comparisons._empty_option_error(empty[0])

    native = _distance.descriptor_statistics(mols, options)
    names = list(native.columns)
    result = {
        'columns': names,
        'mean': list(native.mean),
        'variance': list(native.variance),
        'minimum': list(native.minimum),
        'maximum': list(native.maximum),
        'present_count': [int(count) for count in native.present_count],
        'dropped': list(zip(list(native.dropped_columns),
                            list(native.dropped_reasons), strict=True)),
        'num_rows': int(native.num_rows),
        'inverse_covariance': None,
        'inverse_covariance_rank': int(native.inverse_covariance_rank),
        'inverse_covariance_rows': int(native.inverse_covariance_rows),
    }
    flat = list(native.inverse_covariance)
    if flat:
        k = len(names)
        result['inverse_covariance'] = np.array(flat).reshape(k, k)
    return result
