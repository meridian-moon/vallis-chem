similarity
==========

``vallis.chem.similarity`` compares fingerprints and descriptors.
:func:`~vallis.chem.similarity.compare` scores one object against another or
against a batch, :func:`~vallis.chem.similarity.cdist` compares every row of one
batch with every row of another, and :func:`~vallis.chem.similarity.pdist`
compares the rows of one batch with each other, in SciPy's condensed form. The
batch functions run on a thread pool.

.. code-block:: python

   from openeye import oechem
   from vallis.chem import descriptor, fingerprint, similarity

   mols = []
   for smiles in ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]:
       mol = oechem.OEGraphMol()
       oechem.OESmilesToMol(mol, smiles)
       mols.append(mol)

   a = fingerprint.morgan(mols[0])
   b = fingerprint.morgan(mols[1])
   print(similarity.compare(a, b, similarity.Metric.tanimoto()))

   generator = fingerprint.MorganGenerator()
   library = fingerprint.Batch.from_molecules(mols, generator)
   query = fingerprint.Batch.from_molecules(mols[:1], generator)
   print(similarity.cdist(query, library, similarity.Metric.tanimoto()))  # 1 x 3
   print(similarity.pdist(library, similarity.Metric.jaccard(), num_threads=4))

   # Descriptor batches compare numerically on the columns you name
   rdkit = descriptor.Calculator([descriptor.RDKitSource()]).calculate_batch(mols)
   print(similarity.pdist(rdkit, similarity.Metric.euclidean(), columns=["MolLogP", "TPSA"]))

Both batches of a ``cdist`` must be of the same type.

API reference
-------------

.. automodule:: vallis.chem.similarity
   :members:
