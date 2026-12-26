io
==

``vallis.chem.io`` reads and writes molecule files, converts single molecules
to and from ``bytes`` and ``str``, and reads and writes table files.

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

:doc:`tables` describes :func:`read_table` and :func:`write_table`, and
:doc:`maestro` the Maestro readers and writer.

API reference
-------------

.. automodule:: vallis.chem.io
   :members:
