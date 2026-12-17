"""Write annotated copies of assessed molecules for ``check --annotate``.

The molecules go to a temporary file beside the output, which replaces the
output only when the run finishes, so a failed run leaves an existing file
as it was.
"""

from __future__ import annotations

import os
import tempfile
from typing import Any

from openeye import oechem

from vallis.chem import MolHealth

__all__ = ["ANNOTATION_EXTENSIONS", "AnnotationWriter", "is_annotation_path"]

# Formats that keep the residue B-factor annotate_molecule writes. SDF, MOL2
# and SMILES keep neither it nor per-atom data, so they are refused.
ANNOTATION_EXTENSIONS = (".pdb", ".ent", ".cif", ".oeb")


def is_annotation_path(path: str) -> bool:
    """Return whether a path ends in an accepted extension, optionally followed by ``.gz``."""
    name = path.lower().removesuffix(".gz")
    return name.endswith(ANNOTATION_EXTENSIONS)


def _annotation_suffix(path: str) -> str:
    """Return the path's format extension and any ``.gz``, in the case it was typed.

    The temporary file ends in this suffix because OEChem picks the format
    and the compression from the file name.
    """
    gz = path[-3:] if path.lower().endswith(".gz") else ""
    stem = path[: len(path) - len(gz)]
    for extension in ANNOTATION_EXTENSIONS:
        if stem.lower().endswith(extension):
            return stem[-len(extension) :] + gz
    return gz


def _default_mode() -> int:
    """Return the mode a new file gets under the current umask.

    mkstemp creates its file readable only by its owner; the output should
    get the mode it would have had if it were opened directly.
    """
    umask = os.umask(0)
    os.umask(umask)
    return 0o666 & ~umask


class AnnotationWriter:
    """Write each molecule, annotated with its result, to one structure file.

    The file appears at its path only on :meth:`commit`; :meth:`discard`
    drops what was written. Renaming the temporary file into place also
    replaces a symbolic link at the path rather than writing through it.
    """

    def __init__(self, path: str, by_residue: bool) -> None:
        """Create the temporary file and open it for writing.

        :param path: The output path; its extension sets the format.
        :param by_residue: Give every atom its residue's worst severity too.
        :raises OSError: If the file cannot be opened for writing.
        """
        self.path = path
        self._finished = False
        basename = os.path.basename(path)
        try:
            descriptor, self._temp = tempfile.mkstemp(
                prefix="." + basename + ".",
                suffix=_annotation_suffix(basename),
                dir=os.path.dirname(path) or ".",
            )
        except OSError as error:
            raise OSError(f"{path}: cannot be opened for writing") from error
        # Windows cannot open a file a second time while the descriptor holds it.
        os.close(descriptor)
        try:
            os.chmod(self._temp, _default_mode())
        except OSError:
            # A file system without POSIX modes keeps its own; the file is still usable.
            pass
        self._stream = oechem.oemolostream()
        if not self._stream.open(self._temp):
            self._remove_temp()
            raise OSError(f"{path}: cannot be opened for writing")
        self._options = MolHealth.AnnotationOptions()
        self._options.by_residue = by_residue

    def write(self, mol: oechem.OEMolBase, result: Any) -> None:
        """Write an annotated copy of a molecule; the molecule itself is not changed.

        :raises OSError: If OEChem does not write the molecule.
        """
        copy = oechem.OEGraphMol(mol)
        MolHealth.annotate_molecule(copy, result, self._options)
        status = oechem.OEWriteMolecule(self._stream, copy)
        if status != oechem.OEWriteMolReturnCode_Success:
            raise OSError(f"{self.path}: could not write molecule {mol.GetTitle()!r}")

    def commit(self) -> None:
        """Close the file and move it to the output path, replacing any file there.

        :raises OSError: If the file cannot be moved; it is removed.
        """
        self._finished = True
        self._stream.close()
        try:
            # os.replace, unlike os.rename, replaces an existing target on Windows too.
            os.replace(self._temp, self.path)
        except OSError as error:
            self._remove_temp()
            raise OSError(f"{self.path}: {error.strerror or error}") from error

    def discard(self) -> None:
        """Close and remove the file, leaving the output path as it was.

        Does nothing after :meth:`commit` or an earlier :meth:`discard`.
        """
        if self._finished:
            return
        self._finished = True
        self._stream.close()
        self._remove_temp()

    def _remove_temp(self) -> None:
        try:
            os.remove(self._temp)
        except OSError:
            pass
