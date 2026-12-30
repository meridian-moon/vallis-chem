io
==

``vallis.chem.io`` reads and writes molecule files, converts single molecules
to and from ``bytes`` and ``str``, and reads and writes table files. It also
renames and removes chains, and builds biological assemblies and symmetry
mates.

Reading
-------

:func:`~vallis.chem.io.read` opens a file and returns a
:class:`~vallis.chem.io.Reader`. It gives ``OEMol`` objects unless you choose
another type with ``as_type`` or pass your own molecule to ``read_into``. The
format comes from the file extension; :func:`~vallis.chem.io.formats` lists the
formats.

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

   # One reused molecule
   mol = oechem.OEMol()
   with io.read("tests/data/STI_ideal.sdf") as reader:
       while reader.read_into(mol):
           print(mol.GetTitle())

Writing
-------

:func:`~vallis.chem.io.write` returns a writer to use in a ``with`` statement.
Its ``append(mol, *grids)`` method writes one record.
:func:`~vallis.chem.io.filter` and :func:`~vallis.chem.io.transform` can come
between reading and writing:

.. code-block:: python

   big = io.filter(io.read("tests/data/STI_ideal.sdf"), lambda mol: mol.NumAtoms() > 10)
   prepared = io.transform(big, lambda mol: oechem.OEAddExplicitHydrogens(mol))
   with io.write("prepared.sdf") as writer:
       for mol in prepared:
           writer.append(mol)

Molecules in memory
-------------------

.. code-block:: python

   mol = oechem.OEGraphMol()
   oechem.OESmilesToMol(mol, "CCO")

   blob = io.to_bytes(mol)               # OEB bytes
   same = io.from_bytes(blob)            # -> OEMol
   text = io.to_string(mol, "sdf")
   same = io.from_string(text, "sdf")

Formats and flavors
-------------------

A :class:`~vallis.chem.io.ReaderConfig` or
:class:`~vallis.chem.io.WriterConfig` sets the OEChem format and flavor. A
reader's ``conf_test`` decides which records become conformers of one molecule:

.. code-block:: python

   config = io.ReaderConfig()
   config.conf_test = io.CONF_TEST_OMEGA
   mols = list(io.read("tests/data/STI_ideal.sdf", config))

.. py:currentmodule:: vallis.chem.io

.. py:data:: CONF_TEST_DEFAULT

   Every record is a molecule of its own.

.. py:data:: CONF_TEST_OMEGA
             CONF_TEST_ABSOLUTE
             CONF_TEST_ISOMERIC
             CONF_TEST_ABS_CANONICAL

   Consecutive records are joined as ``OEOmegaConfTest``,
   ``OEAbsoluteConfTest``, ``OEIsomericConfTest`` and
   ``OEAbsCanonicalConfTest`` decide.

Chains, assemblies and symmetry mates
-------------------------------------

:func:`rename_chains` and :func:`remove_chains` change the chains of a molecule
in place, in its atoms and in every header record that names a chain (SEQRES,
DBREF, HELIX, SHEET, SSBOND, LINK, SITE, REMARK 350, 465 and 470, the entities
and more). A chain is named by its whole id; ``""`` is the chain of atoms without
one. :func:`list_assemblies` reads the biological assemblies of REMARK 350 or of
mmCIF, :func:`expand_assembly` builds one as a new molecule, and
:func:`symmetry_mates` adds to a copy of the molecule every whole chain of its
crystal that comes within a distance of it. Both return an :class:`Expansion` of
the new molecule and one :class:`ChainCopy` for each of its chains, and leave the
input unchanged.

.. code-block:: python

   mol = oechem.OEGraphMol()
   oechem.OEReadMolecule(oechem.oemolistream("tests/data/4INS.pdb"), mol)

   [assembly.id for assembly in io.list_assemblies(mol)]  # ['1', '2', ..., '7']
   dodecamer = io.expand_assembly(mol, "3")
   [copy.chain for copy in dodecamer.copies][:6]  # ['A', 'B', 'C', 'D', 'A-2', 'B-2']
   mates = io.symmetry_mates(mol, 5.0)
   mates.copies[4].operation  # 'x,y,z-1'

   io.rename_chains(mol, {"A": "A1", "B": "B1"})
   io.remove_chains(mol, {"C", "D"})
   io.list_assemblies(mol)[0].parts[0].chains  # ['A1', 'B1']

Copies are named ``A-2``, ``A-3`` and so on, as in wwPDB's assembly files, which
an mmCIF file keeps. PDB and Maestro files hold one character for a chain:
OEChem's PDB writer gives a longer id a free character of its own choosing and
writes hardly any header, and a Maestro file keeps the first character. Pass
``names="short"`` to give every chain one character (at most 62 chains) for those
formats.

Atoms on a symmetry axis are copied like all others, so copies can lie on one
another, as in wwPDB's assembly files: assembly 3 of 4INS has three zinc ions at
each of two places, each with an occupancy of 0.33. The header of the new
molecule describes it, and lacks what is true of the input only: the crystal
cell, the space group, ORIGX, SCALE, MTRIX, links to symmetry mates and the
assemblies. The `README <https://github.com/meridian-moon/vallis-chem#chains-assemblies-and-symmetry-mates>`_
gives the rules and the limits.

:doc:`tables` describes :func:`read_table` and :func:`write_table`, and
:doc:`maestro` the Maestro readers and writer.

API reference
-------------

.. automodule:: vallis.chem.io
   :members:
