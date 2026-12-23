"""vallis.chem.desalt - removal of salt and solvent components from molecules.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_desalt_ext`` extension loads.
The desalting code and its bundled salt and solvent patterns are compiled into
``libvallis_chem``. Importing this module imports no ``openeye`` module.

Errors raised by the C++ code are :class:`PatternFileError` and
:class:`InvalidPatternError`, both subclasses of :class:`DesaltError`.

Example::

    from openeye import oechem
    from vallis.chem import desalt

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CC(=O)Oc1ccccc1C(=O)O.Cl")
    result = desalt.Desalter().desalt(mol)
    print(oechem.OEMolToSmiles(result.mol), result.stripped_names)
"""

from vallis.chem._desalt import (
    Desalter,
    DesaltError,
    DesaltResult,
    InvalidPatternError,
    PatternFileError,
)

# The order groups the names by role and is pinned by the package's tests.
__all__ = [  # noqa: RUF022
    "Desalter",
    "DesaltResult",
    "DesaltError",
    "PatternFileError",
    "InvalidPatternError",
]
