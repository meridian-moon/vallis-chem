fingerprint
===========

``vallis.chem.fingerprint`` generates RDKit-compatible Morgan, atom pair and
topological torsion fingerprints, and OpenEye's own, one molecule at a time or in
batches.

One molecule
------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import fingerprint

   mol = oechem.OEGraphMol()
   oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")  # aspirin

   fp = fingerprint.morgan(mol, radius=2, num_bits=2048)
   print(fp.popcount)
   print(fp.words[:4])

   # Sparse and counted forms
   folded_count = fingerprint.morgan_count(mol)
   sparse_binary = fingerprint.morgan_sparse(mol)
   atom_pair_count = fingerprint.atom_pair_sparse_count(mol)
   print(folded_count.indices[:5], folded_count.counts[:5])

   # Which atoms set which bit
   result = fingerprint.morgan_with_mapping(mol)
   print(result.mapping.bit_info())

``use_features=True`` gives FCFP-style Morgan fingerprints instead of ECFP-style
ones, and ``use_chirality=True`` encodes stereochemistry in all three families.

Batches
-------

A generator holds the options for many molecules. A batch build takes one:

.. code-block:: python

   mols = []
   for smiles in ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]:
       m = oechem.OEGraphMol()
       oechem.OESmilesToMol(m, smiles)
       mols.append(m)

   generator = fingerprint.MorganGenerator(radius=2, num_bits=2048)
   batch = fingerprint.Batch.from_molecules(mols, generator)
   print(batch.words.shape)

   # Unfolded counts; those of topological torsions need 64-bit indices
   counts = fingerprint.CountBatch.from_molecules(mols, generator, unfolded=True)
   torsions = fingerprint.CountBatch64.from_molecules(
       mols, fingerprint.TopologicalTorsionGenerator()
   )

:class:`~vallis.chem.fingerprint.Batch` holds dense binary fingerprints,
:class:`~vallis.chem.fingerprint.SparseBatch` sparse binary ones, and
:class:`~vallis.chem.fingerprint.CountBatch` and
:class:`~vallis.chem.fingerprint.CountBatch64` counts. :doc:`build` describes
building them from files, and :doc:`tables` writing them to table files.

``batch.take([2, 0])`` returns a new batch of the chosen rows, with their titles
and record indices, in the order given.

The numpy arrays of a batch, such as ``batch.words``, are read-only views. A
view keeps the rows it was taken from when the batch grows.

OpenEye fingerprints
--------------------

:class:`~vallis.chem.fingerprint.OpenEyeGenerator` makes OpenEye's circular, tree,
path and MACCS fingerprints, with OpenEye's defaults for the options that are not
given. They hold no counts, so only ``Batch`` and ``SparseBatch`` take it:

.. code-block:: python

   generator = fingerprint.OpenEyeGenerator("tree", num_bits=2048)
   batch = fingerprint.Batch.from_molecules(mols, generator)
   print(generator.options().atom_type)

A batch build with this generator runs on several threads only while OpenEye's
memory pool is thread-safe, as it is by default. After a call to
``oechem.OESetMemPoolMode`` with a mode that has neither the ``ThreadLocal`` nor the
``Mutexed`` bit, the build runs on the calling thread and keeps the GIL.

A fingerprint OEGraphSim made converts both ways:

.. code-block:: python

   from openeye import oegraphsim

   oe_fp = oegraphsim.OEFingerPrint()
   oegraphsim.OEMakeCircularFP(oe_fp, mol)

   fp = fingerprint.from_openeye(oe_fp)
   round_tripped = fingerprint.to_openeye(fp)

Constants
---------

.. py:currentmodule:: vallis.chem.fingerprint

.. py:data:: ValueType_BINARY
             ValueType_COUNTED

   Whether a fingerprint holds bits or counts (``spec.value_type``).

.. py:data:: OpenEyeType_CIRCULAR
             OpenEyeType_TREE
             OpenEyeType_PATH
             OpenEyeType_MACCS

   Which fingerprint an :class:`OpenEyeGenerator` makes (``options().type``).

API reference
-------------

.. automodule:: vallis.chem.fingerprint
   :members:
