"""Write a computed matrix in the format its file name's extension picks.

``.npz`` is the archive :meth:`vallis.chem.distance.Matrix.to_file` writes,
with labels, parameters and facts. ``.npy`` and ``.bin`` hold oepdist's
arrays: the condensed distances of one set, or the rows-by-columns matrix of
two, as an ``.npy`` file or raw little-endian doubles, each with oepdist's
``.json`` sidecar beside it. ``.csv`` holds the labelled table, with titles
quoted where CSV needs it.

Every file is written to a temporary file in its directory first and then
replaces the destination, so a failed write leaves an existing file as it was
and removes the temporary one.
"""

from __future__ import annotations

import csv
import io
import json
import os
import stat
from collections.abc import Callable, Sequence
from typing import IO, Any

import numpy as np

from vallis.chem import distance
from vallis.chem.distance import _files

__all__ = ["FORMATS", "check_output", "sidecar_path", "write"]

FORMATS = (".npz", ".npy", ".bin", ".csv")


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


def check_output(path: str, inputs: Sequence[str]) -> None:
    """Refuse an output that could not be written, before anything is computed.

    :param path: The output path.
    :param inputs: The input paths, which neither the output nor its sidecar
        may name.
    :raises ValueError: If the extension is not one of :data:`FORMATS`, the
        directory is missing or not writable, a file to write is a directory,
        an existing one may not be written, or a file to write is an input.
    """
    extension = _extension(path)
    if extension not in FORMATS:
        raise ValueError(
            f"{path}: the output must end in .npz, .npy, .bin or .csv, not {extension or 'nothing'}"
        )
    directory = os.path.dirname(os.path.realpath(path))
    if not os.path.isdir(directory):
        raise ValueError(f"{path}: the directory {directory} does not exist")
    # The files are created in the directory and then renamed there.
    if not os.access(directory, os.W_OK | os.X_OK):
        raise ValueError(f"{path}: the directory {directory} is not writable")
    targets = [path]
    sidecar = sidecar_path(path)
    if sidecar is not None:
        targets.append(sidecar)
    for target in targets:
        if os.path.isdir(target):
            raise ValueError(f"{target} is a directory")
        # A replace would go through, but a file made read-only to keep it is
        # refused, as Matrix.to_file refuses it.
        if os.path.exists(target) and not os.access(target, os.W_OK):
            raise ValueError(f"{target} exists and may not be written")
        for source in inputs:
            if _same_file(target, source):
                raise ValueError(f"{target} is the input file {source}")


def _values(matrix: distance.Matrix | distance.CrossMatrix) -> np.ndarray:
    if isinstance(matrix, distance.CrossMatrix):
        return np.ascontiguousarray(matrix.matrix, dtype="<f8")
    return np.ascontiguousarray(matrix.condensed, dtype="<f8")


def _labels(matrix: distance.Matrix | distance.CrossMatrix) -> tuple[list[str], list[str]]:
    if isinstance(matrix, distance.CrossMatrix):
        return list(matrix.labels_a), list(matrix.labels_b)
    return list(matrix.labels), list(matrix.labels)


def _sidecar(matrix: distance.Matrix | distance.CrossMatrix) -> str:
    rows, cols = _labels(matrix)
    # comparison_type repeats "comparison"; oepdist's params never held it.
    params = {key: value for key, value in matrix.params.items() if key != "comparison_type"}
    body = {
        "mode": "cdist" if isinstance(matrix, distance.CrossMatrix) else "pdist",
        "comparison": matrix.comparison_name,
        "params": params,
        "n_rows": len(rows),
        "n_cols": len(cols),
        "row_labels": rows,
        "col_labels": cols,
    }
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


def _write_temporary(final: str, write_body: Callable[[IO[bytes]], Any]) -> str:
    """Write a new file beside ``final`` and return its name, flushed to disk.

    It takes the permission bits of an existing ``final``. On any failure it
    is removed and the error raised.
    """
    try:
        mode: int | None = stat.S_IMODE(os.stat(final).st_mode)
    except FileNotFoundError:
        mode = None
    name, handle = _files._open_temporary(final)
    try:
        with handle:
            write_body(handle)
            handle.flush()
            os.fsync(handle.fileno())
        if mode is not None:
            os.chmod(name, mode)
    except BaseException:
        _remove_if_present(name)
        raise
    return name


def _remove_if_present(name: str) -> None:
    try:
        os.remove(name)
    except FileNotFoundError:
        pass


def write(matrix: distance.Matrix | distance.CrossMatrix, path: str) -> None:
    """Write ``matrix`` to ``path`` in the format the extension picks.

    The labels and parameters written are the matrix's own. For ``.npy`` and
    ``.bin`` both files are written in full before either replaces its
    destination; the array replaces its file first, then the sidecar, as
    oepdist wrote them. A failure while writing leaves both destinations as
    they were; only a failure of the second rename, after the first, leaves a
    new array beside the old sidecar. A link at a destination is written
    through.

    :param matrix: A ``Matrix`` or ``CrossMatrix``.
    :param path: The output path; see :func:`check_output`.
    :raises ValueError: If the extension is not one of :data:`FORMATS`.
    :raises OSError: If a file cannot be written.
    """
    extension = _extension(path)
    bodies: list[tuple[str, Callable[[IO[bytes]], Any]]]
    if extension == ".npz":
        bodies = [(path, matrix.to_file)]
    elif extension == ".npy":
        bodies = [(path, lambda handle: np.save(handle, _values(matrix)))]
    elif extension == ".bin":
        bodies = [(path, lambda handle: handle.write(_values(matrix).tobytes()))]
    elif extension == ".csv":
        bodies = [(path, lambda handle: _write_csv(matrix, handle))]
    else:
        raise ValueError(f"{path}: unknown output format {extension!r}")
    sidecar = sidecar_path(path)
    if sidecar is not None:
        text = _sidecar(matrix).encode("utf-8")
        bodies.append((sidecar, lambda handle: handle.write(text)))

    written: list[tuple[str, str]] = []
    try:
        for destination, body in bodies:
            final = os.path.realpath(destination)
            written.append((_write_temporary(final, body), final))
        while written:
            name, final = written[0]
            os.replace(name, final)
            written.pop(0)
    finally:
        for name, _final in written:
            _remove_if_present(name)
