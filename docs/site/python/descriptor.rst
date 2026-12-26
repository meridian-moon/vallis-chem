descriptor
==========

``vallis.chem.descriptor`` computes Mordred-compatible and RDKit-compatible
descriptors, OpenEye molecular properties, counted fragment keys, and kallisto
atom and bond descriptors.

One molecule
------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import descriptor

   aspirin = oechem.OEGraphMol()
   oechem.OESmilesToMol(aspirin, "CC(=O)OC1=CC=CC=C1C(=O)O")

   row = descriptor.rdkit(aspirin)
   print(len(row.schema.names))    # 213 native RDKit 2D descriptors
   print(row["MolWt"])             # 180.157...

   row = descriptor.mordred(aspirin)
   print(row["MW"])
   print(row["GeomDiameter"])      # None: the molecule has no 3D coordinates

No function generates coordinates. A descriptor that needs coordinates the
molecule does not have is ``None``.

Many molecules
--------------

A :class:`~vallis.chem.descriptor.Calculator` computes batches from one or more
sources, each optionally narrowed to some columns:

.. code-block:: python

   mols = []
   for smiles in ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]:
       m = oechem.OEGraphMol()
       oechem.OESmilesToMol(m, smiles)
       mols.append(m)

   calc = descriptor.Calculator([
       descriptor.PropertySource(),
       (descriptor.RDKitSource(), ["MolLogP", "TPSA", "qed"]),
   ])
   batch = calc.calculate_batch(mols)
   print(batch[0]["MolLogP"])         # one value
   print(batch.column("TPSA"))        # one column, as a numpy array
   columns = batch.to_dict()          # {name: [value, ...]}

Columns that run the same computation share a ``canonical_id``, and the
calculator keeps the first of them. Two different columns with one name raise
``ValueError``: the Mordred and RDKit sources share many names, so select the
columns you want from one of the two.

:doc:`build` describes building batches from files, and :doc:`tables` writing
them to table files.

Atoms and bonds
---------------

The kallisto descriptors need a molecule with 3D coordinates and no element
past radon. For any other molecule the result is empty.

.. code-block:: python

   mol = oechem.OEGraphMol()
   oechem.OEReadMolecule(
       oechem.oemolistream("tests/data/descriptor/kallisto_panel/ethane.sdf"), mol
   )

   atoms = descriptor.kallisto_atoms(mol)
   print(atoms.atom_count)            # 8 atoms in ethane
   print(atoms["eeq"])                # EEQ partial charges (e)

   bonds = descriptor.kallisto_bonds(mol)
   print(bonds.bond_count)            # 14 directed bonds in ethane
   print(bonds["sterimol_L"])         # Bohr

Charges are in elementary charges, polarizabilities in cubic Bohr, and radii and
Sterimol parameters in Bohr.

Constants
---------

.. py:currentmodule:: vallis.chem.descriptor

.. py:data:: PREREQUISITE_NONE
             PREREQUISITE_GRAPH
             PREREQUISITE_COORDINATES_2D
             PREREQUISITE_COORDINATES_3D
             PREREQUISITE_ALL

   Bits that say what a descriptor needs from the molecule
   (``definition.prerequisites``).

.. py:data:: ATOM_PAIR_PREREQUISITES
             TOPOLOGICAL_TORSION_PREREQUISITES

   What :func:`atom_pair` and :func:`topological_torsion` need.

.. py:data:: ValueKind_BOOL
             ValueKind_INT
             ValueKind_FLOAT
             ValueKind_STRING

   Kinds of a column that holds one value per row (``definition.value_kind``).

.. py:data:: ValueKind_FLOAT_VECTOR
             ValueKind_INT_VECTOR
             ValueKind_FLOAT_MATRIX
             ValueKind_INT_MATRIX
             ValueKind_COUNTED_STRING_KEYS
             ValueKind_COUNTED_INTEGER_KEYS
             ValueKind_COUNTED_FLOAT_KEYS
             ValueKind_DENSE_BINARY_FINGERPRINT
             ValueKind_SPARSE_BINARY_FINGERPRINT
             ValueKind_DENSE_COUNT_FINGERPRINT
             ValueKind_SPARSE_COUNT_FINGERPRINT

   Kinds that C++ defines and a Python :class:`Value` cannot hold.

.. py:data:: ValueType_INTEGER
             ValueType_FLOAT
             ValueType_STRING

   Key types of a counted-key row (``row.value_type``).

.. py:data:: ComparisonMode_COUNT_OVERLAP
             ComparisonMode_EXACT_COUNT
             ComparisonMode_PRESENCE

   How two counted-key rows are compared. The functions of
   ``vallis.chem.similarity`` take the mode by name, for example
   ``descriptor_mode="presence"``.

API reference
-------------

.. automodule:: vallis.chem.descriptor
   :members:
   :exclude-members: +L, B1, B5
