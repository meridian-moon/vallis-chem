"""Write a computed matrix in the format its file name's extension picks.

``.npz`` is the archive :meth:`vallis.chem.distance.Matrix.to_file` writes,
with labels, parameters and facts. ``.npy`` and ``.bin`` hold oepdist's
arrays: the condensed distances of one set, or the rows-by-columns matrix of
two, as an ``.npy`` file or raw little-endian doubles, each with oepdist's
``.json`` sidecar beside it, which also records the cutoff when there was one.
``.csv`` holds the labelled table, with titles quoted where CSV needs it.

Every file is written to a temporary file in its directory first and then
replaces its destination. The previous files are kept beside the new ones as
``.NAME.<16 hex digits>.bak`` until every new one is in place. A write that
fails or is interrupted before then puts them back, and leaves no file where
there was none. So does an interrupt just after the last replacement. Once the
backups are being removed the new files stay, and an interrupt during the
removal gives a ``RuntimeWarning`` that says so.

The limits:

- An array and its sidecar are replaced one after the other. A kill (SIGKILL,
  SIGTERM) between the two, or an interrupt while files are put back, can leave
  one of them new and the other not. A previous file that is then not in place
  is in its ``.bak`` file.
- A power loss can do the same, and the ``.bak`` files may be missing too, as
  the directory is not flushed.
- An interrupt just as a temporary file is created leaves it, empty. A kill, or
  an interrupt during the clean-up after a failure or another interrupt, can
  leave ``.tmp`` and ``.bak`` files.
- Where hard links are refused, and in a sticky directory, a file put back is a
  copy with the same bytes, permission bits and times.

``mol_cluster`` also publishes a file that a library function has filled, the
one of its ``--mmap`` (:func:`prepared_file`). It is not written here and can be
very large, so nothing here copies it or the file it replaces. Where a hard link
is not made, the previous file is renamed to its ``.bak`` name instead. Its own
name is then missing until the new file takes it, and a kill in between leaves
the previous file under the ``.bak`` name only.
"""

from __future__ import annotations

import contextlib
import csv
import dataclasses
import io
import json
import math
import mmap
import os
import shutil
import stat
import unicodedata
import warnings
from collections.abc import Callable, Iterator, Sequence
from typing import IO, Any, TypeAlias

import numpy as np

from vallis.chem import distance
from vallis.chem.distance import _files

__all__ = [
    "FORMATS",
    "PreparedFile",
    "check_output",
    "prepared_file",
    "refuse_special_file",
    "refuse_unwritable_directory",
    "refuse_unwritable_file",
    "sidecar_path",
    "write",
]

FORMATS = (".npz", ".npy", ".bin", ".csv")

_Body: TypeAlias = Callable[[IO[bytes]], Any]

# A multiple of every platform's allocation granularity, as a mapping's offset
# must be. The file is flushed in pieces so that it is never mapped whole.
_FLUSHED_AT_ONCE = 1 << 30


def _extension(path: str) -> str:
    # oepdist chose the format from the lowercased extension.
    return os.path.splitext(path)[1].lower()


def sidecar_path(path: str) -> str | None:
    """Return the sidecar written beside ``path``, or None for a format without one.

    The sidecar replaces the extension with ``.json``, as oepdist's did.
    """
    if _extension(path) not in (".npy", ".bin"):
        return None
    return os.path.splitext(path)[0] + ".json"


def _same_file(first: str, second: str) -> bool:
    # Files that exist are compared by identity, so a link or a relative path
    # matches its target; a file not written yet by its resolved path.
    if os.path.exists(first) and os.path.exists(second):
        return os.path.samefile(first, second)
    return os.path.realpath(first) == os.path.realpath(second)


def _folded(name: str) -> str:
    return unicodedata.normalize("NFD", name).casefold()


def _same_destination(first: str, second: str) -> bool:
    """Return whether replacing one resolved destination would replace the other.

    Not :func:`_same_file`: two hard links are one file, but each name is
    replaced on its own.
    """
    if not _same_file(os.path.dirname(first), os.path.dirname(second)):
        return False
    if _folded(os.path.basename(first)) != _folded(os.path.basename(second)):
        return False
    # Names that differ only in case are one entry on some file systems. Where
    # neither file is there to ask, they are taken to be.
    if os.path.exists(first) or os.path.exists(second):
        return os.path.exists(first) and os.path.exists(second) and os.path.samefile(first, second)
    return True


def _targets(path: str) -> list[str]:
    # The files written for ``path``, in the order write() replaces them.
    sidecar = sidecar_path(path)
    return [path] if sidecar is None else [path, sidecar]


def _refuse_one_file(path: str, destinations: Sequence[str]) -> None:
    # The sidecar is replaced second, so the matrix would be lost.
    if len(destinations) == 2 and _same_destination(*destinations):
        raise ValueError(f"{path} and its sidecar {sidecar_path(path)} are the same file")


def refuse_special_file(name: str, destination: str) -> None:
    """Refuse a destination that is there but is neither a file nor a directory.

    Call it ahead of :func:`refuse_unwritable_directory`, so that a link to a
    device is refused for what it names and not because /dev is not writable.

    :param name: The path as given, for the message.
    :param destination: The path with its links resolved.
    :raises ValueError: For a named pipe, a device or a socket.
    """
    if os.path.exists(destination) and not (
        os.path.isfile(destination) or os.path.isdir(destination)
    ):
        raise ValueError(f"{name} is not a regular file")


def refuse_unwritable_directory(name: str, directory: str) -> None:
    """Refuse a directory in which no file can be created and renamed.

    :param name: The output path as given, for the message.
    :param directory: The directory of its resolved destination.
    :raises ValueError: If the directory is not writable.
    """
    if not os.access(directory, os.W_OK | os.X_OK):
        raise ValueError(f"{name}: the directory {directory} is not writable")


def refuse_unwritable_file(name: str, destination: str) -> None:
    """Refuse a destination that is a directory or a file that may not be written.

    :param name: The path as given, for the message.
    :param destination: The path with its links resolved.
    :raises ValueError: For a directory or a read-only file.
    """
    if os.path.isdir(destination):
        raise ValueError(f"{name} is a directory")
    # A replace would go through, but a file made read-only to keep it is
    # refused, as Matrix.to_file refuses it.
    if os.path.exists(destination) and not os.access(destination, os.W_OK):
        raise ValueError(f"{name} exists and may not be written")


def check_output(path: str, inputs: Sequence[str]) -> list[str]:
    """Refuse an output that could not be written, before anything is computed.

    :param path: The output path.
    :param inputs: The input paths, which neither the output nor its sidecar
        may name.
    :returns: The files checked, with links resolved: the output's, then its
        sidecar's where the format has one. Give them to :func:`write`, so
        that a link put at one of them while the matrix is computed is
        replaced and not followed. A parent directory swapped meanwhile is
        followed.
    :raises ValueError: If the extension is not one of :data:`FORMATS`, the
        directory is missing or not writable, a file to write is a directory
        or another thing that is not a regular file (a named pipe, a device),
        an existing one may not be written, a file to write is an input, or
        links make the output and its sidecar one file.
    """
    extension = _extension(path)
    if extension not in FORMATS:
        raise ValueError(
            f"{path}: the output must end in .npz, .npy, .bin or .csv, not {extension or 'nothing'}"
        )
    targets = _targets(path)
    # Resolved once, and the checks are of the resolved names, which write()
    # replaces.
    destinations = [os.path.realpath(target) for target in targets]
    for target, destination in zip(targets, destinations, strict=True):
        refuse_special_file(target, destination)
    directory = os.path.dirname(destinations[0])
    if not os.path.isdir(directory):
        raise ValueError(f"{path}: the directory {directory} does not exist")
    refuse_unwritable_directory(path, directory)
    for target, destination in zip(targets, destinations, strict=True):
        refuse_unwritable_file(target, destination)
        for source in inputs:
            if _same_file(destination, source):
                raise ValueError(f"{target} is the input file {source}")
    _refuse_one_file(path, destinations)
    return destinations


def _values(matrix: distance.Matrix | distance.CrossMatrix) -> np.ndarray:
    if isinstance(matrix, distance.CrossMatrix):
        return np.ascontiguousarray(matrix.matrix, dtype="<f8")
    return np.ascontiguousarray(matrix.condensed, dtype="<f8")


def _labels(matrix: distance.Matrix | distance.CrossMatrix) -> tuple[list[str], list[str]]:
    if isinstance(matrix, distance.CrossMatrix):
        return list(matrix.labels_a), list(matrix.labels_b)
    return list(matrix.labels), list(matrix.labels)


def _sidecar(matrix: distance.Matrix | distance.CrossMatrix, cutoff: float) -> str:
    rows, cols = _labels(matrix)
    # comparison_type repeats "comparison"; oepdist's params never held it.
    params = {key: value for key, value in matrix.params.items() if key != "comparison_type"}
    body: dict[str, Any] = {
        "mode": "cdist" if isinstance(matrix, distance.CrossMatrix) else "pdist",
        "comparison": matrix.comparison_name,
        "params": params,
        "n_rows": len(rows),
        "n_cols": len(cols),
        "row_labels": rows,
        "col_labels": cols,
    }
    # The array holds 0 for a pair above the cutoff, as for identical items,
    # so mol_cluster needs this to refuse it. An infinite cutoff zeroes none.
    if 0.0 < cutoff < math.inf:
        body["cutoff"] = cutoff
    return json.dumps(body, indent=2, ensure_ascii=False) + "\n"


def _write_csv(matrix: distance.Matrix | distance.CrossMatrix, handle: IO[bytes]) -> None:
    rows, cols = _labels(matrix)
    if isinstance(matrix, distance.CrossMatrix):
        square = matrix.matrix
    else:
        square = matrix.squareform()
    text = io.TextIOWrapper(handle, encoding="utf-8", newline="")
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(["", *cols])
    for label, row in zip(rows, square, strict=True):
        # oepdist's %.8g, which also writes the zero diagonal as "0".
        writer.writerow([label, *(f"{value:.8g}" for value in row)])
    text.flush()
    # The temporary file is closed by its owner, not by the wrapper.
    text.detach()


def _status(name: str) -> os.stat_result | None:
    try:
        return os.lstat(name)
    except FileNotFoundError:
        return None


def _remove_if_present(name: str) -> None:
    try:
        os.remove(name)
    except FileNotFoundError:
        pass


@dataclasses.dataclass
class _Replacement:
    """One destination, the new file written for it, and what undoing it needs."""

    final: str
    temporary: str
    # Named before the file is created, so an interrupt cannot leave one that
    # is not known. None where there was no file to keep.
    backup: str | None = None
    started: bool = False
    # Set before the previous file is renamed to ``backup``.
    set_aside: bool = False

    def happened(self) -> bool:
        # Asked of the directory: an interrupt can arrive after the rename and
        # before anything could be recorded here.
        return self.started and not os.path.lexists(self.temporary)

    def displaced(self) -> bool:
        """Return whether the previous file is under its backup name only."""
        return self.set_aside and self.backup is not None and os.path.lexists(self.backup)


@dataclasses.dataclass(kw_only=True)
class PreparedFile(_Replacement):
    """A new file that the caller fills, by its name in ``temporary``.

    :ivar path: The destination as the user gave it, for messages.
    :ivar mode: The permission bits it gets where there is no file to replace.
    """

    path: str
    mode: int


@contextlib.contextmanager
def _reported_as(path: str) -> Iterator[None]:
    # The user never heard of the temporary file that the error names.
    try:
        yield
    except OSError as error:
        raise OSError(error.errno, error.strerror or str(error), path) from error


@contextlib.contextmanager
def prepared_file(path: str, destination: str) -> Iterator[PreparedFile]:
    """Give an empty hidden file beside ``destination``, and remove it at the end.

    Fill it, then have :func:`_write_files` publish it; after that there is
    nothing to remove. Only the user may read or write it until then, whatever
    the bits of the file it replaces.

    :param path: The destination as the user gave it, for messages.
    :param destination: The file to replace, with its links resolved.
    :raises OSError: If the file cannot be created.
    """
    with _reported_as(path):
        name, handle = _files._open_temporary(destination)
    try:
        with _reported_as(path):
            with handle:
                # As MMapStorage creates a file: 0o644, less the umask.
                mode = stat.S_IMODE(os.fstat(handle.fileno()).st_mode) & 0o644
            os.chmod(name, 0o600)
        yield PreparedFile(destination, name, path=path, mode=mode)
    finally:
        try:
            _remove_if_present(name)
        except OSError as error:
            warnings.warn(f"{name} could not be removed ({_text(error)})", RuntimeWarning,
                          stacklevel=2)


def _finish_prepared(entry: PreparedFile) -> None:
    """Flush a prepared file to disk and give it its permission bits."""
    with _reported_as(entry.path):
        # Windows refuses a second writer while the file is still mapped, and
        # writes the pages out by itself.
        if os.name != "nt":
            with open(entry.temporary, "r+b") as handle:
                size = os.fstat(handle.fileno()).st_size
                # fsync alone need not write what was stored through a mapping.
                for start in range(0, size, _FLUSHED_AT_ONCE):
                    length = min(_FLUSHED_AT_ONCE, size - start)
                    with mmap.mmap(handle.fileno(), length, offset=start) as window:
                        window.flush()
                os.fsync(handle.fileno())
        mode = entry.mode
        status = _status(entry.final)
        if status is not None and not stat.S_ISLNK(status.st_mode):
            mode = stat.S_IMODE(status.st_mode)
        os.chmod(entry.temporary, mode)


def _write_temporary(entries: list[_Replacement], final: str, write_body: _Body) -> None:
    """Write a new file beside ``final``, flushed to disk, and add its entry to ``entries``.

    It takes the permission bits of an existing ``final``, but not those of a
    file a link there names. The entry is added before anything is written, so
    the caller can remove the file when writing fails. An interrupt between
    creating the file and adding the entry leaves it, empty.
    """
    status = _status(final)
    name, handle = _files._open_temporary(final)
    entries.append(_Replacement(final, name))
    with handle:
        write_body(handle)
        handle.flush()
        os.fsync(handle.fileno())
    if status is not None and not stat.S_ISLNK(status.st_mode):
        os.chmod(name, stat.S_IMODE(status.st_mode))


def _back_up(entry: _Replacement) -> None:
    """Keep an existing destination under a second, hidden name, too.

    A hard link where the directory allows it, so the file keeps its name and
    a rollback restores the same file; a copy with its bytes, permission bits
    and times otherwise. The file a :class:`PreparedFile` replaces can be too
    large to copy, so it is renamed instead and loses its name for now.

    :raises OSError: If the destination is neither a regular file nor a link,
        or cannot be copied or renamed.
    """
    status = _status(entry.final)
    if status is None:
        return
    # Before anything is replaced, and not left to the copy below: a FIFO can be
    # linked, and would then be replaced as a file is.
    if not (stat.S_ISREG(status.st_mode) or stat.S_ISLNK(status.st_mode)):
        raise OSError(f"{entry.final} is not a regular file")
    # The temporary name is random, so nothing else uses the name made from it.
    entry.backup = entry.temporary.removesuffix(".tmp") + ".bak"
    # In a sticky directory a link to another user's file could not be removed.
    if not os.stat(os.path.dirname(entry.final)).st_mode & stat.S_ISVTX:
        try:
            os.link(entry.final, entry.backup, follow_symlinks=False)
            return
        except (OSError, NotImplementedError):
            pass  # No hard links here: FAT, exFAT and some network shares.
    if isinstance(entry, PreparedFile):
        entry.set_aside = True
        with _reported_as(entry.path):
            os.replace(entry.final, entry.backup)
        return
    if stat.S_ISLNK(status.st_mode):
        os.symlink(os.readlink(entry.final), entry.backup)
        return
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0)
    # Private until it is complete, whatever the umask: the original may be.
    descriptor = os.open(entry.backup, flags, 0o600)
    with os.fdopen(descriptor, "wb") as copy, open(entry.final, "rb") as original:
        shutil.copyfileobj(original, copy)
        copy.flush()
        os.fsync(copy.fileno())
    os.utime(entry.backup, ns=(status.st_atime_ns, status.st_mtime_ns))
    os.chmod(entry.backup, stat.S_IMODE(status.st_mode))


def _roll_back(entries: Sequence[_Replacement]) -> list[str]:
    """Undo the replacements that happened and return what could not be undone.

    A backup that could not be put back is no longer its entry's, so that
    :func:`_discard` keeps it.
    """
    problems = []
    for entry in reversed(entries):
        if not (entry.happened() or entry.displaced()):
            continue
        try:
            if entry.backup is None:
                _remove_if_present(entry.final)
            else:
                os.replace(entry.backup, entry.final)
        # An interrupt too: the other destination is still to be put back.
        except BaseException as error:
            if entry.backup is None:
                if os.path.lexists(entry.final):
                    problems.append(f"the new {entry.final} could not be removed ({_text(error)})")
            elif os.path.lexists(entry.backup):
                problems.append(f"{entry.final} could not be put back ({_text(error)}); "
                                f"the previous {entry.final} is kept as {entry.backup}")
                entry.backup = None
    return problems


def _discard(entries: Sequence[_Replacement]) -> list[str]:
    """Remove the temporary and backup files and return what could not be removed."""
    problems = []
    for entry in entries:
        for name in (entry.temporary, entry.backup):
            if name is None:
                continue
            try:
                _remove_if_present(name)
            except OSError as error:
                problems.append(f"{name} could not be removed ({_text(error)})")
    return problems


def _text(error: BaseException) -> str:
    return str(error) or type(error).__name__


def _write_files(
    files: Sequence[tuple[str, _Body]], prepared: Sequence[PreparedFile] = ()
) -> None:
    """Write every file and replace its destination, or leave every one as it was.

    An interrupt after the last replacement but before ``complete`` is set
    still puts every file back. One while the backups are removed does not: the
    new files stay, the removal is finished, and a ``RuntimeWarning`` says so
    before the interrupt goes on. The module's description gives the limits.

    :param files: The destinations, whose last component is not resolved if it
        is a link, each with the function that writes its contents.
    :param prepared: Files that are already filled, to be published with them.
    :raises OSError: If a file cannot be written, or a destination is neither
        a regular file nor a link. If a destination could not be put back
        either, after an interrupt too, the message names it and any backup
        kept of it.
    """
    entries: list[_Replacement] = []
    complete = False
    try:
        for final, body in files:
            _write_temporary(entries, final, body)
        # Last, so that a previous file that had to be renamed is away from its
        # name for as short a time as possible.
        entries.extend(prepared)
        for filled in prepared:
            _finish_prepared(filled)
        # For a single file too: an interrupt can arrive after its rename.
        for entry in entries:
            _back_up(entry)
        for entry in entries:
            entry.started = True
            if isinstance(entry, PreparedFile):
                with _reported_as(entry.path):
                    os.replace(entry.temporary, entry.final)
            else:
                os.replace(entry.temporary, entry.final)
        # From here on a backup may be gone, so nothing is rolled back.
        complete = True
        left = _discard(entries)
    except BaseException as error:
        problems = [] if complete else _roll_back(entries)
        problems += _discard(entries)
        if complete:
            written = " and ".join(entry.final for entry in entries)
            message = f"{_text(error)} after {written} had been written; the new contents are kept"
            warnings.warn("; ".join([message, *problems]), RuntimeWarning, stacklevel=3)
        elif problems:
            raise OSError("; ".join([_text(error), *problems])) from error
        raise
    # Every destination is new, so a leftover is no failure of the write.
    for problem in left:
        warnings.warn(problem, RuntimeWarning, stacklevel=3)


def write(
    matrix: distance.Matrix | distance.CrossMatrix,
    path: str,
    *,
    destinations: Sequence[str] | None = None,
    cutoff: float = 0.0,
) -> None:
    """Write ``matrix`` to ``path`` in the format the extension picks.

    The labels and parameters written are the matrix's own. A failure or
    interrupt before every file is in place leaves the destinations as they
    were, and one that did not exist absent; the module's description gives
    the limits. An existing file's permission bits are kept, and a link that
    was followed to find a destination stays a link.

    :param matrix: A ``Matrix`` or ``CrossMatrix``.
    :param path: The output path; see :func:`check_output`.
    :param destinations: What :func:`check_output` returned for ``path``: the
        files to replace, whose links are not followed again. By default the
        links at ``path`` and its sidecar are resolved now.
    :param cutoff: The cutoff the matrix was computed with, 0 for none, which
        a sidecar records.
    :raises ValueError: If the extension is not one of :data:`FORMATS`,
        ``destinations`` has not one name for each file, or links make the
        output and its sidecar one file.
    :raises OSError: If a file cannot be written, or a destination is neither
        a regular file nor a link. If a destination could not be put back
        either, after an interrupt too, the message names it and any backup
        kept of it.
    """
    extension = _extension(path)
    bodies: list[_Body]
    if extension == ".npz":
        bodies = [matrix.to_file]
    elif extension == ".npy":
        bodies = [lambda handle: np.save(handle, _values(matrix))]
    elif extension == ".bin":
        bodies = [lambda handle: handle.write(_values(matrix).tobytes())]
    elif extension == ".csv":
        bodies = [lambda handle: _write_csv(matrix, handle)]
    else:
        raise ValueError(f"{path}: unknown output format {extension!r}")
    if sidecar_path(path) is not None:
        text = _sidecar(matrix, cutoff).encode("utf-8")
        bodies.append(lambda handle: handle.write(text))
    if destinations is None:
        destinations = [os.path.realpath(target) for target in _targets(path)]
    elif len(destinations) != len(bodies):
        raise ValueError(f"{path}: needs {len(bodies)} destinations, got {len(destinations)}")
    _refuse_one_file(path, destinations)
    _write_files(list(zip(destinations, bodies, strict=True)))
