hierarchy
=========

``vallis.chem.hierarchy`` holds the residues and chains of a molecule.
:class:`~vallis.chem.hierarchy.ResidueTable` groups the atoms into residues, and
:class:`~vallis.chem.hierarchy.ResidueKey` names a residue by chain, number and
insertion code.

Looking up residues
-------------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import hierarchy

   mol = oechem.OEGraphMol()
   with oechem.oemolistream("tests/data/1CBN.pdb") as ifs:
       flavor = oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC
       ifs.SetFlavor(oechem.OEFormat_PDB, flavor)
       oechem.OEReadMolecule(ifs, mol)

   table = hierarchy.ResidueTable(mol)
   residues = table.residues()  # a list of Residue
   print(table.chains())  # ['A']

   # Two residues share position 22 of this structure
   key = hierarchy.ResidueKey()
   key.chain = "A"
   key.number = 22
   print([residues[i].key.name for i in table.find(key)])  # ['SER', 'PRO']

   key.name = "PRO"
   index = table.find_named(key)  # an int, or None
   print(table.find_atoms(index, "CA"))  # one atom index per alternate location

Keys can be in a dict or a set. As in a comparison, the name does not count, so
``SER`` and ``PRO`` at position 22 are one key. Do not change a key while it is in
one.

The table copies what it needs and keeps no reference to the molecule. After a
change to the molecule's atoms or residue data, build a new one.

Selecting residues and finding neighbors
----------------------------------------

:func:`~vallis.chem.hierarchy.select_residues` takes a
:class:`~vallis.chem.select.Selector`, or a set of them, in which an empty field
matches anything. :func:`~vallis.chem.hierarchy.residues_near` returns the
residues with an atom within a radius of any of the given atoms. Both give
residue indices in table order:

.. code-block:: python

   from vallis.chem.select import Selector, parse_selector_set

   hierarchy.select_residues(table, Selector.from_string("PRO:22: :A"))  # [index]
   hierarchy.select_residues(table, parse_selector_set(":1::,:2::"))  # [0, 1]

   query = residues[index].atom_indices
   hierarchy.residues_near(table, mol, query, 4.0)  # without the query's own residue

:class:`~vallis.chem.hierarchy.NearOptions` includes hydrogens or the query's own
residues.

API reference
-------------

.. automodule:: vallis.chem.hierarchy
   :members:
