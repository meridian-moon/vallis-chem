"""Read every molecule of every input file for ``oehealth check``."""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator, Sequence

from openeye import oechem

__all__ = ["read_molecules", "same_file"]

# PDB input flavor that keeps every alternate location instead of only the first.
_ALTLOC_FLAVOR = (
    oechem.OEIFlavor_Generic_Default | oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC
)


def read_molecules(
    paths: Sequence[str], altloc: bool, problem: Callable[[str, str], None]
) -> Iterator[tuple[str, int, oechem.OEGraphMol]]:
    """Yield ``(source, index, molecule)`` for every molecule of every file.

    A file that cannot be opened, has no known format, or holds no molecules
    is passed to ``problem`` with a reason, and the next file is read.

    :param paths: Input paths, in command-line order.
    :param altloc: Keep every alternate location of PDB files.
    :param problem: Called as ``problem(path, reason)`` for each unreadable file.
    """
    for path in paths:
        # oemolistream reads a file with an unknown extension as SMILES, so the
        # extension is checked first.
        if oechem.OEGetFileType(oechem.OEGetFileExtension(path) or "") == oechem.OEFormat_UNDEFINED:
            problem(path, "has no known molecule file extension")
            continue
        stream = oechem.oemolistream()
        if not stream.open(path):
            problem(path, "cannot be opened")
            continue
        if altloc:
            stream.SetFlavor(oechem.OEFormat_PDB, _ALTLOC_FLAVOR)
        index = -1
        for index, mol in enumerate(stream.GetOEGraphMols()):
            # The generator reuses one molecule, so each one is copied.
            yield path, index, oechem.OEGraphMol(mol)
        stream.close()
        if index < 0:
            problem(path, "holds no molecules")


def same_file(first: str, second: str) -> bool:
    """Return whether two paths name the same file.

    Paths that both exist are compared by file identity, so a symlink or a
    relative path matches its target; otherwise their resolved paths are
    compared, which covers an output that does not exist yet.
    """
    if os.path.exists(first) and os.path.exists(second):
        return os.path.samefile(first, second)
    return os.path.realpath(first) == os.path.realpath(second)
