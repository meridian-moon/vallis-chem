"""Read the molecules of an input file for a distance command."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from vallis.chem import io

__all__ = ["labels_of", "read_molecules"]


def read_molecules(path: str) -> list[Any]:
    """Read every molecule of a file with :func:`vallis.chem.io.read`.

    Molecules are read as ``OEMol``, so a molecule of a multi-conformer file
    keeps every conformer for ``rocs``, ``rmsd`` and ``mcs``. A record OEChem
    cannot read is skipped, with OEChem's warning naming it on standard error,
    and reading goes on.

    :param path: A molecule file of a format :mod:`vallis.chem.io` reads.
    :returns: The molecules, in file order.
    :raises ValueError: If the file holds no readable molecule.
    :raises vallis.chem.io.Error: If the file cannot be opened or its format
        is not known.
    """
    molecules = list(io.read(path))
    if not molecules:
        raise ValueError(f"{path} holds no molecule")
    return molecules


def labels_of(mols: Sequence[Any]) -> list[str]:
    """Label each molecule by its title, or ``mol_<index>`` when it has none.

    The index counts from 0 within ``mols``, as oepdist's did. Repeated titles
    are kept, so every molecule has its own row.

    :param mols: Molecules.
    :returns: One label per molecule.
    """
    return [mol.GetTitle() or f"mol_{index}" for index, mol in enumerate(mols)]
