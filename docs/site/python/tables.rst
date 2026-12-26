Tables
======

Every batch can be exported as an Arrow table, and rebuilt from one with its
``from_arrow`` class method. :func:`vallis.chem.io.write_table` and
:func:`vallis.chem.io.read_table` write and read Parquet (``.parquet``) and
Arrow IPC (``.arrow``, ``.feather``) files. None of this needs pyarrow.

Files
-----

.. code-block:: python

   from vallis.chem import descriptor, fingerprint, io

   fps = fingerprint.Batch.from_reader(
       io.read("tests/data/STI_ideal.sdf"), fingerprint.MorganGenerator()
   )
   props = descriptor.Calculator([descriptor.PropertySource()]).calculate_batch(
       io.read("tests/data/STI_ideal.sdf")
   )

   io.write_table("descriptors.parquet", props)  # zstd by default
   io.write_table("fingerprints.arrow", fps, compression="lz4")

   again = descriptor.Batch.from_arrow(io.read_table("descriptors.parquet"))
   print(again.titles(), again.record_indices())

:func:`~vallis.chem.io.read_table` returns an
:class:`~vallis.chem.io.ArrowStream`, which can be read once.

pyarrow and polars
------------------

pyarrow and polars read batches and table files, and ``write_table`` accepts
their tables. The exchange uses the ``__arrow_c_stream__`` method, so any other
library that supports it works as well.

.. code-block:: python

   import polars as pl
   import pyarrow as pa

   table = pa.table(props)
   frame = pl.from_arrow(pa.table(fps))
   plain = pa.table(io.read_table("fingerprints.arrow"))
   io.write_table("frame.parquet", frame)

Columns
-------

Each table has one row per molecule. The first two columns are ``record_index``
(uint64) and ``title`` (large_string). The others depend on the batch:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Batch
     - Columns
   * - :class:`fingerprint.Batch <vallis.chem.fingerprint.Batch>`
     - ``fingerprint``: the words, as ``fixed_size_list<uint64>``
   * - :class:`fingerprint.SparseBatch <vallis.chem.fingerprint.SparseBatch>`
     - ``indices``: ``large_list<uint32>``
   * - :class:`fingerprint.CountBatch <vallis.chem.fingerprint.CountBatch>`
     - ``indices`` and ``counts``: ``large_list<uint32>``
   * - :class:`fingerprint.CountBatch64 <vallis.chem.fingerprint.CountBatch64>`
     - ``indices``: ``large_list<uint64>``; ``counts``: ``large_list<uint32>``
   * - :class:`descriptor.Batch <vallis.chem.descriptor.Batch>`
     - one float64, int64, bool or large_string column per descriptor, with
       nulls for missing values
   * - :class:`descriptor.AtomBatch <vallis.chem.descriptor.AtomBatch>`
     - ``atom_index``: ``large_list<uint32>``; one ``large_list<double>`` per
       descriptor
   * - :class:`descriptor.BondBatch <vallis.chem.descriptor.BondBatch>`
     - ``begin`` and ``end``: ``large_list<uint32>``; one ``large_list<double>``
       per descriptor

The schema metadata holds the fingerprint spec or the descriptor schema under
keys that start with ``vallis.``. ``from_arrow`` needs them, so a table without
them cannot become a batch. Row identifiers (``row_ids``) are not exported, and a
batch of counted-key descriptor rows cannot be exported at all.
