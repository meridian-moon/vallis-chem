"""Write annotated copies of assessed molecules for ``check --annotate``."""

from __future__ import annotations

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


class AnnotationWriter:
    """Write each molecule, annotated with its result, to one structure file."""

    def __init__(self, path: str, by_residue: bool) -> None:
        """Open the output file.

        :param path: The output path; its extension sets the format.
        :param by_residue: Give every atom its residue's worst severity too.
        :raises OSError: If the file cannot be opened for writing.
        """
        self.path = path
        self._stream = oechem.oemolostream()
        if not self._stream.open(path):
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

    def close(self) -> None:
        self._stream.close()
