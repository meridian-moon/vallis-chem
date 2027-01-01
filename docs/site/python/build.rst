Building batches
================

The fingerprint batches' ``from_reader``,
:meth:`Calculator.calculate_batch <vallis.chem.descriptor.Calculator.calculate_batch>`,
:func:`~vallis.chem.descriptor.kallisto_atom_batch` and
:func:`~vallis.chem.descriptor.kallisto_bond_batch` build a batch from an
:class:`vallis.chem.io.Reader` or from any iterable of molecules. The work runs
in C++ on several threads without the GIL, and the rows are in input order.

.. code-block:: python

   from vallis.chem import descriptor, fingerprint, io

   # A file
   batch = fingerprint.Batch.from_reader(
       io.read("tests/data/STI_ideal.sdf"), fingerprint.MorganGenerator()
   )

   # Any iterable of molecules
   mols = list(io.read("tests/data/STI_ideal.sdf"))
   batch = fingerprint.Batch.from_reader(mols, fingerprint.MorganGenerator())

   # The same for descriptors
   calc = descriptor.Calculator([descriptor.PropertySource()])
   table = calc.calculate_batch(io.read("tests/data/STI_ideal.sdf"))

Options
-------

All of them take the same keywords:

``threads``
   Number of worker threads. 0, the default, uses one per hardware thread.
   OpenEye's memory pool is thread-safe by default. After a call to
   ``oechem.OESetMemPoolMode`` with a mode that has neither the ``ThreadLocal`` nor
   the ``Mutexed`` bit it is not, and every build runs on the calling thread,
   whatever ``threads`` is, and keeps the GIL.

``chunk_size``
   Number of records given to a worker at a time; 256 by default.

``on_error``
   What to do with a record that cannot be read or computed. ``"skip"``, the
   default, leaves it out and lists the skipped records in one OpenEye warning.
   ``"raise"`` stops the build with :class:`~vallis.chem.BuildError`.

Finding the source of a row
---------------------------

A batch has fewer rows than its input when records were skipped.
``record_indices()`` gives each row's position in the input, and ``titles()`` its
molecule's title:

.. code-block:: python

   batch = fingerprint.Batch.from_reader(  # mixed.cif: any file whose record 1 fails
       io.read("mixed.cif"), fingerprint.MorganGenerator(), threads=4
   )
   print(batch.record_indices())    # [0, 2] when record 1 of three failed

With ``on_error="raise"``, the error names the failing record with the lowest
index:

.. code-block:: python

   from vallis.chem import BuildError

   try:
       fingerprint.Batch.from_reader(
           io.read("mixed.cif"), fingerprint.MorganGenerator(), on_error="raise"
       )
   except BuildError as err:
       print(err.record_index)      # 1

OEChem skips malformed records of some formats, such as SDF, without reporting
them. Such a record takes no index, so the records after it have lower indices
than their positions in the file.

API reference
-------------

.. autoexception:: vallis.chem.BuildError
