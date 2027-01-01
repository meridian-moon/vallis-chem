distance
========

``vallis.chem.distance`` computes the distance matrix of a set of molecules, or
between two sets, from fingerprints, descriptors, shape overlays, coordinates or
common substructures. :doc:`cluster` clusters the result.

Pairwise and cross distances
----------------------------

.. code-block:: python

   from vallis.chem import distance, io

   mols = list(io.read("tests/data/cluster/molecules.smi"))

   dm = distance.pdist(mols, "fingerprint", metric="tanimoto")
   print(dm.condensed[:4])       # SciPy's condensed form, without copying
   print(dm.squareform().shape)  # (500, 500)
   print(dm.labels[:2])          # ['CHEMBL81485', 'CHEMBL83658']

   cross = distance.cdist(mols[:3], mols, "fingerprint", metric="tanimoto")
   print(cross.matrix.shape)     # (3, 500)

Both take a list of molecules or an io reader. ``similarity=True`` returns
similarities instead of distances.

The comparisons
---------------

``"fingerprint"``
   Fingerprints of :doc:`fingerprint`. ``fp_type`` chooses ``"morgan"``,
   ``"atom_pair"`` or ``"topological_torsion"``, or OpenEye's ``"circular"``,
   ``"tree"``, ``"path"`` or ``"maccs"``.

``"descriptor"``
   Descriptors of :doc:`descriptor`, from the ``sources`` ``"openeye"``,
   ``"mordred"`` and ``"rdkit"``, standardized by default.

``"rocs"``
   The best overlay of shape and colour, for molecules with 3D coordinates.

``"rmsd"``
   The coordinates of poses or conformers of one molecule.

``"mcs"``
   The bonds of the maximum common substructure, as a Tanimoto.

Each name takes the options of its class below as keywords. An option that does
not apply is an error. A comparison can also be built first, to score single pairs
or to pass to :func:`~vallis.chem.distance.pdist`:

.. code-block:: python

   comparison = distance.FingerprintComparison(mols, fp_type="tree", num_bits=1024)
   print(comparison.compare(0, 1))
   dm = distance.pdist(mols, comparison)

:func:`~vallis.chem.distance.cdist` builds its own comparison over both sets, so it
takes a name or a class.

:func:`~vallis.chem.distance.descriptor_statistics` computes the variances of a
reference set, to standardize several sets alike:

.. code-block:: python

   stats = distance.descriptor_statistics(mols, sources=["rdkit"], columns=["MolLogP", "TPSA"])
   dm = distance.pdist(
       mols[:50],
       "descriptor",
       sources=["rdkit"],
       columns=stats["columns"],
       variances=stats["variance"],
   )

Storage and files
-----------------

.. code-block:: python

   near = distance.pdist(mols, "fingerprint", cutoff=0.4)  # sparse, in memory
   mapped = distance.pdist(mols, "fingerprint", output="distances.bin")  # memory-mapped

   dm.to_file("distances.npz")  # with labels, parameters and facts
   same = distance.load("distances.npz")

API reference
-------------

.. automodule:: vallis.chem.distance
   :members:
