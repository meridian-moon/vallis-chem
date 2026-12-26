select
======

``vallis.chem.select`` evaluates PyMOL-style selection strings, such as
``protein and chain A`` or ``ligand around 5``, on OpenEye molecules. The
`README <https://github.com/meridian-moon/vallis-chem#selection-language-reference>`_
lists the keywords and operators.

Selecting atoms
---------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import select

   mol = oechem.OEGraphMol()
   with oechem.oemolistream("tests/data/6LU7.pdb") as ifs:
       oechem.OEReadMolecule(ifs, mol)

   # Atom indices of the atoms matching a query
   backbone_indices = select.select(mol, "backbone and chain A")

   # Number of matching atoms
   num_waters = select.count(mol, "water")

   # A molecule-bound predicate for OpenEye functions
   pred = select.Select(mol, "ligand around 5")
   for atom in mol.GetAtoms(pred):
       print(atom.GetName())

   # Parse and inspect a selection without a molecule
   sele = select.parse("protein and ligand around 5")
   print(sele.to_canonical())  # normalized form

A predicate costs one Python call per atom. Use :func:`~vallis.chem.select.select`
or :func:`~vallis.chem.select.count` when you need only the result.

Residues and atom-bond sets
---------------------------

A :class:`~vallis.chem.select.Selector` names one residue, for example
``ALA:123: :A``, or with an empty field every residue that fits: ``:300::`` is
residue 300 of every chain. A set of them can be stored and applied to a molecule
later:

.. code-block:: python

   selectors = select.selector_set(mol, "ligand around 5")
   for selector in selectors:
       print(selector.to_string())

   # Every atom of those residues
   for atom in mol.GetAtoms(select.ResidueSelector(selectors)):
       print(atom.GetName())

:func:`~vallis.chem.select.atom_bond_set` gives an ``OEAtomBondSet`` of the
selected atoms and the bonds between them:

.. code-block:: python

   abset = select.atom_bond_set(mol, "ligand")
   print(abset.NumAtoms(), abset.NumBonds())

Predicate types
---------------

``Selection.contains_predicate`` takes one of these members of
:class:`~vallis.chem.select.PredicateType`:

- atom properties: ``NAME``, ``RESN``, ``RESI``, ``CHAIN``, ``ELEM``, ``INDEX``,
  ``ID``, ``ALT``, ``B_FACTOR``, ``FRAGMENT``
- components: ``PROTEIN``, ``LIGAND``, ``WATER``, ``SOLVENT``, ``ORGANIC``,
  ``BACKBONE``, ``METAL``, ``CAPPING``
- atom types: ``HEAVY``, ``HYDROGEN``, ``POLAR_HYDROGEN``, ``NONPOLAR_HYDROGEN``
- secondary structure: ``HELIX``, ``SHEET``, ``TURN``, ``LOOP``,
  ``SECONDARY_STRUCTURE``
- distance and expansion: ``AROUND``, ``EXPAND``, ``BEYOND``, ``BY_RES``,
  ``BY_CHAIN``
- logic: ``AND``, ``OR``, ``NOT``, ``XOR``, ``ALL_MATCH``, ``NO_MATCH``

API reference
-------------

.. automodule:: vallis.chem.select
   :members:
