Maestro files
=============

:func:`vallis.chem.io.read` and :func:`vallis.chem.io.write` handle Schrodinger
Maestro files (``.mae``, ``.mae.gz`` and ``.maegz``) like any other format. The
classes on this page add what only Maestro files need: how property keys become
data tags, which perception runs, reader threads, and design units. Their
settings are in ``vallis.chem.io.maestro``.

Reading
-------

A Maestro file holds one CT block per structure or conformer.
:class:`~vallis.chem.io.MaestroReader` returns an ``OEGraphMol`` for each block,
or an ``OEMol`` for each group of conformers when its
:class:`~vallis.chem.io.maestro.ReaderConfig` has a conformer test:

.. code-block:: python

   from openeye import oechem
   from vallis.chem import io
   from vallis.chem.io import maestro

   for mol in io.MaestroReader("tests/data/maestro/multi.mae"):
       print(mol.GetTitle(), mol.NumAtoms())  # Ethanol 9, Methane 5

   config = maestro.ReaderConfig()
   config.set_conf_test(io.CONF_TEST_ISOMERIC)
   config.set_tags(maestro.TAG_NAME)
   for mol in io.MaestroReader("tests/data/maestro/conformers.mae", config):
       print(mol.GetTitle(), mol.NumConfs())  # Ethanol 2

A malformed block raises :class:`~vallis.chem.io.FormatError`. When its text cannot
be parsed, nothing after it can be read. When it parses but describes no valid
molecule, for example a bond to an atom that does not exist, calling ``read`` again
goes on with the next block. Damaged or cut-off gzip data raises ``FormatError``
too, once the molecules decompressed before the damage was found have been read; for
a small file that can be none. :func:`vallis.chem.io.read` ends the input with a
warning in all these cases.

Writing
-------

:class:`~vallis.chem.io.MaestroWriter` writes one CT block per conformer and runs
no perception. A ``.mae.gz`` or ``.maegz`` name writes gzip:

.. code-block:: python

   mol = oechem.OEGraphMol()
   io.read_maestro("tests/data/maestro/simple.mae", mol)
   with io.MaestroWriter("copy.mae") as writer:
       writer.write(mol)
   with io.MaestroWriter("copy.mae", mode=maestro.WRITE_APPEND) as writer:
       writer.write(mol)

SD data becomes CT properties, whose keys name a type, an owner and a name. A tag
without an owner gets the owner of the :class:`~vallis.chem.io.maestro.WriterConfig`,
``user`` by default:

.. code-block:: python

   oechem.OESetSDData(mol, "foo", "bar")
   config = maestro.WriterConfig(maestro.TAG_ALL, maestro.WRITE_CREATE, "acme")
   io.write_maestro("copy.mae", mol, config)  # writes s_acme_foo

Only SD data is written. The reader stores a file's CT and atom properties as
generic data on the molecule and its atoms (``mol.GetData("r_user_score")``), and
the writer leaves generic data out, so reading a file and writing it again loses
those properties. Copy the ones to keep into SD data first.

Design units
------------

:class:`~vallis.chem.io.MaestroDesignUnitReader` splits each block into protein,
ligand, solvent and cofactors, as an ``oechem.OEDesignUnit``. By default the
ligand is the atoms that Maestro marked as one. A predicate replaces that rule:

.. code-block:: python

   reader = io.MaestroDesignUnitReader("tests/data/maestro/8G66.maegz")
   reader.set_ligand_predicate(oechem.OEAtomMatchResidue("YOT.*:.*:.*:.*:.*"))
   for du in reader:
       ligand = oechem.OEGraphMol()
       du.GetLigand(ligand)
       print(ligand.NumAtoms())  # 44

Constants
---------

.. py:currentmodule:: vallis.chem.io.maestro

The tag and perception constants are bit flags: combine them with ``|``.

.. py:data:: TAG_TYPE
             TAG_OWNER
             TAG_NAME

   The parts of a Maestro property key that a data tag keeps when a file is read:
   ``r``, ``m`` and ``x_coord`` in ``r_m_x_coord``. The writer does not use these
   flags and writes every data tag.

.. py:data:: TAG_ALL
             TAG_NONE

   The whole key, which is the default, or, when a file is read, no data tags at
   all.

.. py:data:: PERCEPTION_CONNECTIVITY
             PERCEPTION_RINGS
             PERCEPTION_BOND_ORDERS
             PERCEPTION_IMPLICIT_HYDROGENS
             PERCEPTION_FORMAL_CHARGES

   The steps a reader can run on each molecule, in this order.

.. py:data:: PERCEPTION_DEFAULT
             PERCEPTION_ALL
             PERCEPTION_NONE

   Rings, implicit hydrogens and formal charges; every step; or none.

.. py:data:: WRITE_CREATE
             WRITE_APPEND

   Write a new file, which is the default, or add CT blocks to an existing one.
   A gzip name cannot be appended to.

API reference
-------------

The readers, the writer and the functions
:func:`~vallis.chem.io.read_maestro`, :func:`~vallis.chem.io.write_maestro` and
:func:`~vallis.chem.io.read_maestro_design_unit` are on the :doc:`io` page.

.. automodule:: vallis.chem.io.maestro
   :members:
