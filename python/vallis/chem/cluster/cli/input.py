"""Load the input of a ``mol_cluster`` command: a distance matrix or molecules.

:func:`load` returns a ``Matrix`` either way. Whether the input is a matrix or
a molecule file is settled by ``--distance`` alone, never by the extension: a
``.csv`` can hold molecules or a table ``mol_distance`` wrote.

A matrix has two paths, deliberately different. A ``.npz`` already carries its
facts, so it is used as loaded; rebuilding it would discard the orientation
evidence the gate depends on. The raw formats carry nothing, so they are
reconstructed from their JSON sidecar.

A molecule file is read and compared as ``mol_distance`` does it, with the same
reports of the molecules left out. :class:`Items` then gives those a row in
the results.
"""
import functools
import json
import math
import os
import sys
from collections.abc import Callable, Sequence
from typing import Any, NoReturn

import numpy as np

from vallis.chem import distance
from vallis.chem.cluster.cli import render as cli_render
from vallis.chem.distance import _facts, _matrix
from vallis.chem.distance.cli import _report_problem, build_matrix, failure_of
from vallis.chem.distance.cli.options import DistanceSpec
from vallis.chem.distance.cli.reading import excluded_molecules, labels_of, read_molecules

PROG_NAME = "mol_cluster"

# Beside pdist's ``excluded_items``, which names the molecules by position
# only. Only a matrix computed here has it, so only one of those gives an
# excluded molecule a row.
_EXCLUDED_LABELS = "excluded_labels"


class InputError(Exception):
    """An input that cannot be used, with the reason.

    :ivar exit_code: 1 for a matrix file, as oecluster exited, and for a
        failure while computing a matrix; 2 for a molecule file, as
        ``mol_distance`` exits, and for an input the options do not fit.
    """

    def __init__(self, message: str, exit_code: int = 1) -> None:
        super().__init__(message)
        self.exit_code = exit_code


def _unreadable(path, error) -> NoReturn:
    """Report a failed library call as an unusable file.

    The catch around each library call is inverted rather than enumerated.
    Four rounds of review each found a new escaping type -- ``EOFError``,
    ``BadZipFile``, ``UnicodeDecodeError``, ``TypeError``, ``IndexError``
    from a 0-d ``condensed``, ``OverflowError`` from a negative
    ``num_samples`` reaching ``size_t`` -- because the metadata is decoded
    JSON of any shape and the arrays carry any dtype and rank. A list of
    types cannot win that race, so every failure of a library call on
    user-supplied bytes is an unusable file.

    :param path: The file being read, named in the message.
    :param error: The exception the library raised.
    :raises InputError: Always.
    """
    raise InputError(
        f"cannot read {os.path.basename(path)}: {error}") from None


def _holds_negative(matrix):
    """:returns: True if any stored distance is below zero."""
    if isinstance(matrix.storage, distance.SparseStorage):
        # The stored entries, not ``condensed``: that property answers the
        # question by densifying a sparse matrix into n(n-1)/2 floats, and
        # the omitted pairs it invents are zeros that cannot be negative.
        values = _matrix._sparse_columns(matrix.storage)[2]
    else:
        values = matrix.condensed
    # ``min`` propagates NaN and ``nan < 0`` is False, so a non-finite value
    # cannot switch this check off; refusing those is the gate's job.
    return bool(values.size and float(values.min()) < 0.0)


def _refuse_negative(matrix, path):
    """Refuse a matrix holding a negative distance.

    Shared by both paths so they cannot drift again. ``from_condensed``
    already refuses this on the raw path; a ``.npz`` is used as loaded and
    so never saw the check, and nothing downstream covers the difference --
    the clustering gate re-scans for non-finite values, not for negatives.
    A negative distance reaches an archive through the public API, not only
    by editing one: ``condensed`` is writeable and ``to_file`` writes the
    mutated values under the facts the matrix was built with.

    :param matrix: The loaded matrix.
    :param path: The file it came from, named in the message.
    :raises InputError: If any stored distance is below zero.
    """
    if _holds_negative(matrix):
        raise InputError(
            f"{os.path.basename(path)} holds negative values, so it is not "
            "a distance matrix; a distance cannot be below zero")


def _saved_labels(path):
    """Read a ``.npz`` archive's labels as they were saved.

    A loaded ``Matrix`` holds only text, made with ``str``: bytes read
    ``b'a'`` there, and two arrays can read alike. So what the checks below
    compare has to come from the archive.

    :param path: The archive.
    :returns: The labels, empty when it has none.
    """
    with np.load(path, allow_pickle=False) as archive:
        return list(archive["labels"]) if "labels" in archive else []


def _refuse_colliding_labels(labels, path):
    """Refuse labels the id column could not tell apart.

    Delegated to the renderer rather than reimplemented, so what is checked
    here is literally what will be exported: :func:`cli_render.check_ids`
    is the one function that turns a label into an id, and the command
    layer calls it again on the way out. Checking it here is what makes the
    refusal cheap -- it lands before the clustering rather than after it.

    :param labels: The labels, as the file holds them.
    :param path: The file they came from, named in the message.
    :returns: The labels as text.
    :raises InputError: If two distinct labels render as one id, or if an
        id cannot be encoded as UTF-8. Both are facts about this file, so
        they arrive as an unusable input like every other.
    """
    try:
        return cli_render.check_ids(labels)
    except ValueError as error:
        raise InputError(f"{os.path.basename(path)}: {error}") from None


def _refuse_unrenderable_labels(labels, path):
    """Refuse labels that have no distinct text form.

    A ``.npz`` restores whatever labels the Python API was handed, and numpy
    brings a bytes label back as ``np.bytes_``. Bytes that are not UTF-8
    have no faithful text form, and the lossy decodings are worse than the
    refusal: ``errors="replace"`` maps every undecodable byte onto the one
    replacement character, so two items export the same id and the result
    can no longer be joined back to what the user clustered. The raw path
    already refuses a non-UTF-8 title in its sidecar (:func:`_read_sidecar`)
    for the same reason; refusing here is what keeps the two paths from
    disagreeing about the same bad title.

    :param labels: The labels, as the file holds them.
    :param path: The file they came from, named in the message.
    :raises InputError: If a bytes label is not valid UTF-8.
    """
    for index, label in enumerate(labels):
        if not isinstance(label, bytes):
            continue
        try:
            label.decode("utf-8")
        except UnicodeDecodeError:
            raise InputError(
                f"{os.path.basename(path)} has a label at index {index} "
                "whose bytes are not valid UTF-8, so it has no text form "
                "that stays distinct from its neighbours; relabel the "
                "matrix through the Python API") from None


def _label_list(labels, sidecar):
    """Validate a sidecar's ``row_labels`` field.

    ``from_condensed`` runs ``list()`` over whatever it is handed, so a
    string becomes one label per character and an object becomes its keys.
    With a matching entry count both pass every length check and the labels
    reach the output as identities the user never wrote. A non-string entry
    is refused rather than coerced for the same reason: ``str(None)`` is an
    invented identity, and oepdist and ``mol_distance`` write every title as
    a JSON string.

    :param labels: The raw ``row_labels`` value, or None if absent.
    :param sidecar: Sidecar path, named in the message.
    :returns: The labels, or None if there are none to use.
    :raises InputError: If the field is present but not a list of strings.
    """
    if labels is None:
        return None
    if not isinstance(labels, list):
        raise InputError(
            f"{os.path.basename(sidecar)} has a 'row_labels' field that is "
            f"a {type(labels).__name__}, not an array of strings")
    for index, label in enumerate(labels):
        if not isinstance(label, str):
            raise InputError(
                f"{os.path.basename(sidecar)} has a 'row_labels' entry at "
                f"index {index} that is not a string: {label!r}")
    return labels or None


def _sidecar_path(path):
    stem, _ = os.path.splitext(path)
    return stem + ".json"


def _items_from_pairs(count):
    """:returns: n where count == n(n-1)/2, or None if there is no such n."""
    n = (1 + math.isqrt(1 + 8 * count)) // 2
    return n if n * (n - 1) // 2 == count else None


def _sidecar_orientation(params):
    """Read the sidecar's similarity flag as orientation evidence.

    Separated from the warning it may owe so that it can run before the
    values are read. Whether a file holds similarities is a fact about its
    metadata alone, and deciding it after :func:`_values` means an O(N^2)
    payload is pulled into memory before a refusal its sidecar already
    proved. The caller emits the warning instead, once the file has
    survived every refusal: warning about a file that is then refused
    anyway would be noise this never used to print.

    :param params: The sidecar's ``params`` object, already typed.
    :returns: True if the sidecar proves distances, False if it is silent
        and the caller owes an unproven-orientation warning.
    :raises InputError: If the flag proves a similarity, or is neither JSON
        boolean.
    """
    similarity = params.get("similarity")
    if similarity is True:
        raise InputError(
            "this file holds similarities, not distances; compute it again "
            "without --similarity, or convert it with the Python API")
    if similarity is False:
        return True
    if similarity is None:
        return False
    # Only the JSON booleans mean anything here. Tested by identity, so
    # 1 and "true" reach this refusal rather than either branch above:
    # neither refused nor warned about, they would be clustered as proven
    # distances on the strength of a flag that in fact says the opposite.
    raise InputError(
        f"sidecar records similarity={similarity!r}, which is neither "
        "true nor false; orientation cannot be read from it")


def _read_sidecar(path, raw_path):
    if not os.path.isfile(path):
        raise InputError(
            f"{os.path.basename(raw_path)} needs its sidecar "
            f"{os.path.basename(path)}, which is missing; it carries the "
            "shape and provenance the raw file does not")
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except UnicodeDecodeError:
        raise InputError(
            f"{os.path.basename(path)} is not valid UTF-8; a molecule title "
            "with non-UTF-8 bytes is the usual cause") from None
    except json.JSONDecodeError as error:
        # oepdist escaped only quotes and backslashes, so a molecule title
        # with a newline gave an unparseable sidecar.
        raise InputError(
            f"{os.path.basename(path)} is not valid JSON ({error.msg}); a "
            "molecule title containing a newline is the usual cause") from None
    except MemoryError:
        raise
    except Exception as error:  # noqa: BLE001
        _unreadable(path, error)


def _values(path, suffix):
    """Read ``path`` as a flat float64 array.

    :param path: The raw input file.
    :param suffix: Its lowercased extension, ``.npy`` or ``.bin``.
    :returns: The file's values as one-dimensional float64.
    :raises InputError: If the file cannot be read, holds anything but real
        numbers, or is not a one-dimensional array.
    """
    try:
        if suffix == ".npy":
            array = np.load(path, allow_pickle=False)
        else:
            with open(path, "rb") as handle:
                array = np.frombuffer(handle.read(), dtype=np.float64)
    except MemoryError:
        raise
    except Exception as error:  # noqa: BLE001
        _unreadable(path, error)
    # np.load reads the bytes, not the name: a .npz archive renamed .npy
    # comes back as a lazy NpzFile, and every check below is an ndarray's.
    if not isinstance(array, np.ndarray):
        array.close()
        raise InputError(
            f"{os.path.basename(path)} is a .npz archive under a .npy name; "
            "rename it to .npz so its own metadata is read")
    # Checked before the cast, which is where the evidence is lost:
    # float64(complex) keeps the real part behind a ComplexWarning the
    # caller may have filtered, float64(datetime64) yields epoch seconds,
    # and float64(bool) yields 0/1 -- an adjacency matrix read as distances
    # is a similarity, the one error this module exists to refuse.
    # from_condensed refuses complex for the same reason and never sees the
    # dtype, because the cast has already happened by the time it is called.
    if array.dtype.kind not in "fiu":
        raise InputError(
            f"{os.path.basename(path)} holds {array.dtype} values; a "
            "distance matrix must hold real numbers")
    # Checked before the ravel, which is where the rank is lost. oepdist
    # wrote a pdist array as 1-D and a cdist array as 2-D, as mol_distance
    # does, and it wrote the data file before its sidecar -- so an
    # interrupted run left a 2-D cdist file beside the previous run's pdist
    # sidecar. Flattened, a 2x3 cdist is six
    # values, which is exactly the pair count of four items: every length
    # check below then agrees and the cross-distances cluster as four
    # items. A .bin cannot be caught this way and does not reach here with
    # a rank: np.frombuffer yields 1-D whatever was written, because the
    # format records no shape at all.
    if array.ndim != 1:
        raise InputError(
            f"{os.path.basename(path)} holds an array of shape "
            f"{array.shape}, not a one-dimensional condensed array; "
            "a cross-distance matrix is written as 2-D, so this file and its "
            "pdist sidecar are from different runs")
    # Left outside the guard above: on an array already known to be
    # real-numeric the only failure left is MemoryError, which must reach
    # the caller as itself.
    return np.asarray(array, dtype=np.float64).ravel()


class Items:
    """The items of an input, one row each in the results, in input order.

    They are the matrix's own items, except for molecules a distance left out:
    those are in the input but not in the matrix, and have a row all the same.

    :ivar count: The number of items.
    :ivar labels: Their labels as text, or None when the matrix has none.
    :ivar excluded: ``[position, reason]`` for each molecule left out.
    """

    def __init__(self, matrix: Any) -> None:
        """
        :param matrix: What :func:`load` returned.
        :raises ValueError: If two distinct labels would read as one id.
        """
        # check_ids runs on the way out too: the function that makes the ids
        # is then the one that checks them.
        labels = cli_render.check_ids(list(matrix.labels))
        titles = matrix.params.get(_EXCLUDED_LABELS, [])
        self.excluded = [list(entry) for entry in matrix.params["excluded_items"]] if titles else []
        self.count = matrix.num_samples + len(self.excluded)
        self.labels = self.spread(labels, titles) if labels or titles else None

    def ids(self) -> list[Any]:
        """:returns: The labels, or the positions when there are none."""
        return self.labels or list(range(self.count))

    def spread(self, values: Sequence[Any], excluded: Sequence[Any]) -> list[Any]:
        """Put per-item values of the matrix at their positions in the input.

        :param values: One value per item of the matrix.
        :param excluded: One value per molecule left out.
        :returns: One value per item of the input.
        """
        rows = list(values)
        # In ascending order of position, so each insertion lands in place.
        for (position, _reason), value in zip(self.excluded, excluded, strict=True):
            rows.insert(position, value)
        return rows

    def spread_labels(self, labels: Sequence[int]) -> list[int]:
        """Give every item its cluster label.

        A molecule left out gets -1, the label the clustering functions give
        an item they list in ``excluded``.

        :param labels: One cluster label per item of the matrix.
        :returns: One cluster label per item of the input.
        """
        return self.spread(labels, [-1] * len(self.excluded))


def _load_molecules(path: str, spec: DistanceSpec, threads: int,
                    report: Callable[[str], None]) -> Any:
    """Read a molecule file and compute its matrix, as ``mol_distance`` does.

    :param path: The molecule file.
    :param spec: The distance and its options.
    :param threads: Threads for the computation, 0 to choose.
    :param report: Called with one line for each molecule or record left out.
    :returns: The ``Matrix``.
    :raises InputError: If the molecules cannot be read or compared, or the
        computation fails.
    """
    try:
        molecules = read_molecules(path, report)
    except (ValueError, OSError, RuntimeError) as error:
        raise InputError(f"{path}: {error}", exit_code=2) from None
    try:
        matrix = build_matrix(molecules, None, spec, num_threads=threads,
                              cutoff=0.0, progress=None)
    except Exception as error:
        status, message = failure_of(error)
        raise InputError(message, exit_code=status) from None
    for message in excluded_molecules(matrix.params, [(path, molecules)]):
        report(message)
    excluded = matrix.params.get("excluded_items")
    if excluded:
        titles = labels_of(molecules)
        matrix.params[_EXCLUDED_LABELS] = [titles[index] for index, _reason in excluded]
    if _holds_negative(matrix):
        raise InputError(
            f"{path}: the {spec.name} comparison gave negative values, so "
            "they are not distances; a distance cannot be below zero")
    return matrix


def load(path, spec: DistanceSpec | None = None, *, threads: int = 0,
         warn: Callable[[str], None] | None = None) -> Any:
    """Load a distance matrix, or compute the one of a molecule file.

    Repeated labels are kept from either kind of input. A matrix file is
    refused when two different labels in it would read as one id; a molecule's
    label is its title, or ``mol_<index>``, which is text already.

    :param path: A ``.npz``, ``.npy`` or ``.bin`` matrix; with ``spec``, a
        molecule file :mod:`vallis.chem.io` reads, whatever its extension.
    :param spec: The distance to compute between molecules, or None for a
        matrix.
    :param threads: Threads for that computation, 0 to choose.
    :param warn: Callable taking one message: an unproven orientation, or a
        molecule or record left out. Prints to standard error by default.
    :returns: A :class:`~vallis.chem.distance.Matrix`.
    :raises InputError: For any input that cannot be used, with the reason.
    """
    if spec is not None:
        return _load_molecules(os.fsdecode(path), spec, threads,
                               warn or functools.partial(_report_problem, PROG_NAME))
    warn = warn or (lambda message: print(message, file=sys.stderr))
    # click hands back a pathlib.Path when the argument is declared with
    # click.Path(path_type=Path), and every format check below is a string
    # operation that would raise AttributeError on one. Decoded rather than
    # just fspath'd, because fspath passes bytes straight through and the
    # checks would fail the same way on those.
    path = os.fsdecode(path)
    if not os.path.isfile(path):
        raise InputError(f"no such file: {path}")
    # Lowercased once and dispatched on throughout: mol_distance, as oepdist
    # did, lowercases the extension before choosing a writer, so `-o out.NPY`
    # writes a real .NPY that a case-sensitive check refuses as an
    # unsupported format.
    suffix = os.path.splitext(path)[1].lower()
    if suffix == ".csv":
        # The table holds 8 significant digits and no provenance.
        raise InputError(
            f"{path}: a .csv matrix is not accepted; write the matrix as "
            ".npz, or add --distance NAME if this file holds molecules",
            exit_code=2)
    if suffix == ".npz":
        try:
            saved = _saved_labels(path)
        except MemoryError:
            raise
        except Exception as error:  # noqa: BLE001
            _unreadable(path, error)
        # Ahead of the matrix, which cannot hold a label that is not UTF-8.
        _refuse_unrenderable_labels(saved, path)
        labels = _refuse_colliding_labels(saved, path)
        try:
            matrix = distance.load(path)
        except MemoryError:
            raise
        except Exception as error:  # noqa: BLE001
            _unreadable(path, error)
        if not isinstance(matrix, distance.Matrix):
            raise InputError(
                "this is a cross-distance matrix; clustering needs a "
                "symmetric one")
        # Unguarded: these three read state the call above already built,
        # and 34 corrupted archives produced none that loads and then fails
        # a read. A guard with no reachable catch is surface, not safety.
        labelled, items = len(labels), matrix.num_samples
        orientation = matrix.is_distance
        # from_condensed enforces this, but the .npz path restores state
        # directly and does not. A short list would silently truncate every
        # per-item output to its length.
        if labelled and labelled != items:
            raise InputError(
                f"{os.path.basename(path)} carries {labelled} labels for "
                f"{items} items")
        # Refused here rather than left to the library's clustering gate.
        # The gate raises ValueError, which the command layer maps to a
        # usage error -- exit 2, with Click's "try --help" advice, for a
        # fact recorded in the file that no change to the invocation can
        # answer. The sidecar path already refuses the byte-identical
        # evidence as an unusable input, so the same fact now gets the same
        # exit code whichever file carries it. The gate stays as the
        # library's own backstop for callers that do not come through here.
        if orientation is False:
            raise InputError(
                f"{os.path.basename(path)} holds similarities, not "
                "distances: its stored facts record is_distance false. "
                "Rebuild it from distances, or convert it with the Python "
                "API")
        # Tested by identity against True rather than for "unknown": facts
        # are arbitrary JSON here, so a corrupted fact of 0 -- falsy, and
        # plainly not a proven distance -- is neither a refusal nor a
        # proof. Anything that is not True is unproven.
        if orientation is not True:
            warn(f"{os.path.basename(path)}: orientation unproven, treating "
                 "values as distances")
        _refuse_negative(matrix, path)
        matrix.labels[:] = labels
        return matrix
    if suffix not in (".npy", ".bin"):
        raise InputError(
            f"unsupported input format: {path}; a matrix is .npz, .npy or "
            ".bin, and a file that holds molecules needs --distance NAME",
            exit_code=2)

    sidecar = _read_sidecar(_sidecar_path(path), path)
    if not isinstance(sidecar, dict):
        raise InputError(
            f"{os.path.basename(_sidecar_path(path))} is not a JSON object")
    if sidecar.get("mode") != "pdist":
        raise InputError(
            f"sidecar mode is {sidecar.get('mode')!r}, not 'pdist'; a "
            "cross-distance matrix cannot be clustered")
    rows, cols = sidecar.get("n_rows"), sidecar.get("n_cols")
    if rows != cols:
        raise InputError(f"sidecar is {rows}x{cols}, not square")
    # Every refusal the sidecar alone can settle runs here, ahead of
    # _values: that call reads the whole O(N^2) payload, so a file the
    # metadata already disqualifies -- a proven similarity above all --
    # used to cost its own size in memory before being refused on a fact
    # that was in the JSON all along.
    #
    # Typed before the default is applied, not after: `or {}` turned every
    # falsy non-object -- [], 0, "" and False -- into "no params", so a
    # producer fault read as a sidecar that simply recorded nothing.
    params = sidecar.get("params")
    if params is None:
        params = {}
    if not isinstance(params, dict):
        raise InputError(
            f"{os.path.basename(_sidecar_path(path))} has a non-object "
            "'params' field")
    proven = _sidecar_orientation(params)
    # oepdist recorded none and needs none: for one input it ignored
    # --cutoff and wrote every distance. A 0 is another program's way to say
    # that there was none: to --cutoff and pdist it means no cutoff, and the
    # commands leave it out of the sidecar.
    cutoff = sidecar.get("cutoff")
    if cutoff is not None and (type(cutoff) not in (int, float) or cutoff != 0):
        raise InputError(
            f"{os.path.basename(path)} was written with a cutoff of "
            f"{cutoff}, so a pair above it reads as 0, like two identical "
            "items; write the matrix as .npz, which keeps the cutoff")
    labels = _label_list(sidecar.get("row_labels"), _sidecar_path(path))
    # _label_list proves the labels are strings, not that they can be written.
    # A JSON "\udcff" escape decodes to a lone surrogate, which is a perfectly
    # ordinary str until something tries to encode it.
    _refuse_colliding_labels(labels or [], path)
    values = _values(path, suffix)
    items = _items_from_pairs(values.size)
    # Zero values fit both zero items and one. _items_from_pairs answers one,
    # which is right for a single-item pdist; a sidecar saying exactly the
    # integer 0 settles it the other way. False == 0, so the type is tested
    # rather than the value. from_condensed reads an empty 1-D array as one
    # item and a 0x0 square as none, so the square is what goes forward.
    if values.size == 0 and type(rows) is int and rows == 0:
        items = 0
        values = np.empty((0, 0), dtype=np.float64)
    if items is None:
        raise InputError(
            f"{values.size} values is not a condensed symmetric matrix")
    if items != rows:
        raise InputError(
            f"{values.size} values describe {items} items, but the sidecar "
            f"says {rows}")
    # Emitted here rather than beside the check it comes from, so that the
    # reordering above changed no output: a file that is about to be
    # refused never warned first, and still does not.
    if not proven:
        warn(f"{os.path.basename(path)}: orientation unproven (the sidecar "
             "records no similarity flag), treating values as distances")
    # from_condensed runs the library's own validation and metric probe; its
    # refusals are the user's problem with this file, so they arrive as
    # InputError like every other unusable input rather than as a bare
    # ValueError that the caller would map to a usage error.
    try:
        matrix = distance.Matrix.from_condensed(
            values, labels=labels,
            comparison_name=sidecar.get("comparison") or "precomputed",
            params=params or None)
    except MemoryError:
        raise
    except Exception as error:  # noqa: BLE001
        raise InputError(
            f"{os.path.basename(path)} is not a usable distance matrix: "
            f"{error}") from None
    # from_condensed stamps every capability "unknown" on principle -- it
    # has no metric object to interrogate and will not take a caller's word
    # -- and that principle is right for the generic entry point, so it is
    # left alone. This path is not generic: the producer recorded
    # similarity=false beside the data, which is the same evidence the
    # refusal two steps up acts on. Acting on it and then reporting
    # "unknown" put the CLI in the position of trusting evidence it
    # declined to publish, in a versioned schema; stamping it here is what
    # makes the orientation the document reports the orientation the
    # loader decided.
    if proven:
        matrix._set_facts(_facts.facts_to_native({**matrix.facts, "is_distance": True}))
    _refuse_negative(matrix, path)
    return matrix
