Quickstart
==========

Short examples of the modules most programs start with. The other modules have
examples on their own pages, :doc:`/python/grid`, :doc:`/python/desalt`,
:doc:`/python/geometry`, :doc:`/python/hierarchy` and :doc:`/python/mmpa`. The
file paths are relative to the root of a vallis-chem checkout, which holds the
test data.

Read and write molecules
------------------------

``io.read`` iterates over the molecules in a file. They are ``OEMol`` objects
unless you ask for another type.

.. code-block:: python

   from openeye import oechem
   from vallis.chem import io

   # Default: multi-conformer OEMol
   for mol in io.read("tests/data/STI_ideal.sdf"):
       print(mol.GetTitle(), mol.NumConfs())

   # A different type for iteration
   with io.read("tests/data/STI_ideal.sdf") as reader:
       for mol in reader.as_type(oechem.OEGraphMol):
           print(mol.GetTitle(), mol.NumAtoms())

Molecules also convert to and from ``bytes`` and ``str``:

.. code-block:: python

   mol = oechem.OEGraphMol()
   oechem.OESmilesToMol(mol, "CCO")

   blob = io.to_bytes(mol)               # OEB bytes
   same = io.from_bytes(blob)            # -> OEMol
   text = io.to_string(mol, "sdf")
   same = io.from_string(text, "sdf")

In C++:

.. code-block:: cpp

   #include "vallis/chem/io.h"

   using namespace vallis::chem;

   for (auto& mol : io::read("molecules.oeb")) {
       std::cout << mol.GetTitle() << " " << mol.NumConfs() << "\n";
   }

Check a molecule
----------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import health

   mol = oechem.OEGraphMol()
   oechem.OEReadMolecule(oechem.oemolistream("tests/data/1A6M.pdb"), mol)

   result = health.ligand_geometry_suite().run(mol)
   for child in result.children:
       print(child.assessment, [(m.name, m.value) for m in child.metrics])
       for finding in child.findings:
           print("   ", finding.message)

   report = result.to_dict()  # the same content as health.to_json(result)

The ``mol_doctor`` command runs the same checks on files:

.. code-block:: bash

   mol_doctor list
   mol_doctor check tests/data/STI_ideal.sdf                      # summary table

Select atoms
------------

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

Annotate a structure
--------------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem.annotation import AnnotationSet, annotate_from_header

   # Annotate from the header of a structure file
   header_mol = oechem.OEGraphMol()
   oechem.OEReadMolecule(oechem.oemolistream("tests/data/6LU7.pdb"), header_mol)
   from_header = AnnotationSet()
   ids = annotate_from_header(header_mol, from_header)
   covalent = from_header.find(kind="connection", type="covalent")
   assert ids and covalent

Generate fingerprints
---------------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import fingerprint, similarity

   mol = oechem.OEGraphMol()
   oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")  # aspirin

   # An RDKit-compatible Morgan fingerprint
   fp = fingerprint.morgan(mol, radius=2, num_bits=2048)
   print(fp.popcount)
   print(fp.words[:4])

   print(similarity.compare(fp, fp, similarity.Metric.tanimoto()))

Compute descriptors
-------------------

A descriptor that needs 3D coordinates the molecule does not have is ``None``.

.. code-block:: python

   from openeye import oechem
   from vallis.chem import descriptor

   aspirin = oechem.OEGraphMol()
   oechem.OESmilesToMol(aspirin, "CC(=O)OC1=CC=CC=C1C(=O)O")

   row = descriptor.rdkit(aspirin)
   print(len(row.schema.names))    # 213 native RDKit 2D descriptors
   print(row["MolWt"])             # 180.157...
   print(row["TPSA"])              # 63.6

Compare a batch
---------------

``cdist`` compares every row of one batch with every row of another, and
``pdist`` compares the rows of one batch with each other, in SciPy's condensed
form.

.. code-block:: python

   from openeye import oechem
   from vallis.chem import fingerprint, similarity

   mols = []
   for smi in ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]:
       mol = oechem.OEGraphMol()
       oechem.OESmilesToMol(mol, smi)
       mols.append(mol)

   generator = fingerprint.MorganGenerator()
   library = fingerprint.Batch.from_molecules(mols, generator)
   query = fingerprint.Batch.from_molecules(mols[:1], generator)
   print(similarity.cdist(query, library, similarity.Metric.tanimoto()))  # 1 x 3
   print(similarity.pdist(library, similarity.Metric.jaccard(), num_threads=4))

Cluster molecules
-----------------

``distance.pdist`` computes a distance matrix from molecules, and the functions of
``cluster`` take it.

.. code-block:: python

   from vallis.chem import cluster, distance, io

   mols = list(io.read("tests/data/cluster/molecules.smi"))
   dm = distance.pdist(mols, "fingerprint")
   result = cluster.butina(dm, threshold=0.4)
   print(result.num_clusters)  # 148

The ``mol_distance`` and ``mol_cluster`` commands do the same with files:

.. code-block:: bash

   mol_distance tests/data/cluster/molecules.smi -o distances.npz --distance fingerprint
   mol_cluster cluster distances.npz --algorithm butina --set threshold=0.4 --output clusters.csv

More examples
-------------

Each module has a page in the :doc:`Python API reference <../python/index>` with
more examples and its documented classes and functions, including the
:doc:`selection language <../python/select>` and the
:doc:`annotation types <../python/annotation>`. :doc:`../python/build` covers
batches built straight from files, and :doc:`../python/tables` covers Parquet
and Arrow tables.
