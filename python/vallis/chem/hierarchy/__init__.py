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
the one with the key's name, or ``None``. Equal keys have equal hashes, so a key
can be in a dict or a set; do not change it there.

:func:`select_residues` finds the residues that a
:class:`vallis.chem.select.Selector`, or any of a set of them, matches, and
:func:`selector_of` gives the selector of a key. :func:`residues_near` finds the
residues within a radius of given atoms. Both searches return a list of residue
positions in table order.

:class:`ResidueRenumbering` maps the residues of a molecule from their old keys
to their new ones. It is built from one :class:`RenumberedResidue` for each
residue, whose old key is ``from_`` in Python, where ``from`` is a keyword. Its
fields come back as copies, so assign a whole key to change one.
:meth:`ResidueRenumbering.find` gives the new key of a residue of the molecule,
and :meth:`ResidueRenumbering.place` also that of a residue the molecule lacks,
from its neighbors in the chain. Both return ``None`` when there is none.

Example::

    from vallis.chem import hierarchy

    table = hierarchy.ResidueTable(mol)
    key = hierarchy.ResidueKey()
    key.chain = "A"
    key.number = 22
    names = [table.residues()[i].key.name for i in table.find(key)]

    from vallis.chem.select import Selector

    chain_a = hierarchy.select_residues(table, Selector.from_string(":::A"))
    query = table.residues()[chain_a[0]].atom_indices
    near = hierarchy.residues_near(table, mol, query, 5.0)
"""

from vallis.chem._hierarchy import (
    NearOptions,
    RenumberedResidue,
    Residue,
    ResidueKey,
    ResidueRenumbering,
    ResidueTable,
    SameName,
    normalize_insertion_code,
    residue_order,
    residues_near,
    select_residues,
    selector_of,
)

__all__ = [
    "NearOptions",
    "RenumberedResidue",
    "Residue",
    "ResidueKey",
    "ResidueRenumbering",
    "ResidueTable",
    "SameName",
    "normalize_insertion_code",
    "residue_order",
    "residues_near",
    "select_residues",
    "selector_of",
]
