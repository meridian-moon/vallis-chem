"""vallis.chem.hierarchy - the residues and chains of a molecule.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_hierarchy_ext`` extension
loads.

:class:`ResidueTable` groups a molecule's atoms into residues.
:meth:`ResidueTable.residues` returns a list of :class:`Residue` records, and
the lookups return lists of positions in it. Everything is returned by value:
the table keeps no reference to the molecule, and changing a returned list or
key does not change the table.

A :class:`ResidueKey` names a residue by chain, number and insertion code. Its
``name`` takes no part in ``==``, so :meth:`ResidueTable.find` returns every
residue at a microheterogeneous position, and :meth:`ResidueTable.find_named`
the one with the key's name, or ``None``.

Example::

    from vallis.chem import hierarchy

    table = hierarchy.ResidueTable(mol)
    key = hierarchy.ResidueKey()
    key.chain = "A"
    key.number = 22
    names = [table.residues()[i].key.name for i in table.find(key)]
"""

from vallis.chem._hierarchy import (
    Residue,
    ResidueKey,
    ResidueTable,
    SameName,
    normalize_insertion_code,
    residue_order,
)

__all__ = [
    "Residue",
    "ResidueKey",
    "ResidueTable",
    "SameName",
    "normalize_insertion_code",
    "residue_order",
]
