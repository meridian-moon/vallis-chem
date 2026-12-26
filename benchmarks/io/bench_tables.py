"""Time Arrow export and Parquet writes of fingerprint and descriptor batches.

Run it with an interpreter that has a release build of vallis-chem and
pyarrow installed::

    python benchmarks/io/bench_tables.py --sdf <path>

Measures:

- ``to_arrow_<type>_<rows>``: one ``batch.__arrow_c_stream__()`` call (the
  C++ ``ToArrow`` and its PyCapsule) for a ``fingerprint.Batch``,
  ``SparseBatch`` and ``CountBatch`` of Morgan radius 2, 2048 bits, built from
  the first 100 and the first 100,000 records; ``pa_table_<type>_<rows>`` is
  ``pyarrow.table(batch)``, export plus pyarrow's import, for reference.
- ``to_arrow_mordred_<rows>`` against ``memcpy_mordred_validity_<rows>``: the
  export of a Mordred descriptor batch against a copy of as many bytes as the
  batch holds validity flags (one byte per row and column), done with
  ``numpy.copyto`` between two preallocated buffers.
- ``parquet_vallis_mordred_<rows>`` against ``parquet_pyarrow_mordred_<rows>``:
  ``io.write_table(path, batch)`` against ``pyarrow.parquet.write_table`` of
  ``pyarrow.table(batch)`` (built beforehand, untimed), both zstd with 65,536
  rows per row group. ``parquet_vallis_table_mordred_<rows>`` is
  ``io.write_table`` of that same pyarrow table, which separates the writer
  from the export.
- ``to_arrow_floatint_<rows>`` and ``to_arrow_boolstring_<rows>``: export of a
  16-column batch of float and int columns against one of bool and string
  columns.

A descriptor batch packs its validity bitmaps, bool bits and strings on its
first export and keeps them, with its schema's JSON, for the next ones. The
``to_arrow_<type>`` measures call the export at least once before they are
timed, so for descriptor batches they are repeated exports of an unchanged
batch. ``to_arrow_first_<type>_<rows>`` times the first export: one call on a
batch built afresh for each run, whose schema is new as well.

Descriptor batches of 100,000 rows are made by repeating a smaller batch (the
first 240 records for Mordred, which stop below the record that hangs oefp's
calculator and hung vallis-chem's before 0.5.0; see
``benchmarks/fingerprint/dataset.md``) through pyarrow and
``Batch.from_arrow``, because computing Mordred on 100,000 records is out of
reach. Repeated rows compress far better than real ones, which favours both
Parquet writers alike.

Timed calls print one tab-separated line each: name, median microseconds per
call, calls per run, rows, runs; whole-file writes print name, median
seconds, file bytes, rows, runs. Lines starting with ``#`` carry metadata and
the ratios the spec's targets use.

Every measure, the first export and the file writes included, runs once untimed
before its timed runs. Results recorded before that warm-up run was added have
none.
"""

from __future__ import annotations

import argparse
import os
import platform
import sys
import tempfile
import time
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa  # type: ignore[import-untyped]
import pyarrow.parquet as pq  # type: ignore[import-untyped]
from openeye import oechem

from vallis.chem import __version__ as vallis_version
from vallis.chem import descriptor, fingerprint, io

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _timing import measure

ROW_COUNTS = (100, 100_000)


def per_call(name: str, rows: int, runs: int, func: Callable[[], Any]) -> float:
    """Time one call of ``func`` and print the median over ``runs`` runs.

    The number of calls per run is doubled from 1 until a run lasts at least
    0.2 s, so short calls are averaged over many repetitions.

    :param name: Measure name printed in the first column.
    :param rows: Rows the call covers, for the record.
    :param runs: Number of timed runs, after one untimed warm-up run.
    :param func: Call to time; its result is discarded.
    :returns: The median seconds per call.
    """
    calls = 1

    def repeat() -> None:
        for _ in range(calls):
            func()

    while True:
        start = time.perf_counter()
        repeat()
        if time.perf_counter() - start >= 0.2 or calls >= 1 << 20:
            break
        calls *= 2
    median = measure(repeat, runs=runs, count=rows).wall / calls
    print(f"{name}\t{median * 1e6:.2f}\t{calls}\t{rows}\t{runs}", flush=True)
    return median


def first_export(name: str, rows: int, runs: int, build: Callable[[], Any]) -> Any:
    """Time a descriptor batch's first export and print the median over ``runs`` runs.

    :param name: Measure name printed in the first column.
    :param rows: Rows the batch holds, for the record.
    :param runs: Number of timed runs, after one untimed warm-up run, each on a new
        batch.
    :param build: Builds a batch, with its own schema, that was never exported; not timed.
    :returns: The last run's batch, which has been exported once.
    """
    batch: Any = None

    def build_afresh() -> None:
        nonlocal batch
        # Release the previous run's batch first; at 100,000 rows it holds 1.6 GB.
        batch = None
        batch = build()

    def export() -> None:
        batch.__arrow_c_stream__()

    wall = measure(export, runs=runs, count=rows, setup=build_afresh).wall
    print(f"{name}\t{wall * 1e6:.2f}\t1\t{rows}\t{runs}", flush=True)
    return batch


def whole_file(name: str, rows: int, runs: int, path: Path, func: Callable[[], Any]) -> float:
    """Time a file write and print the median seconds and the file size.

    :param name: Measure name printed in the first column.
    :param rows: Rows written, for the record.
    :param runs: Number of timed runs, after one untimed warm-up run.
    :param path: File the write produces; removed before every run.
    :param func: The write.
    :returns: The median seconds.
    """
    median = measure(func, runs=runs, count=rows, setup=partial(path.unlink, missing_ok=True)).wall
    print(f"{name}\t{median:.3f}\t{path.stat().st_size}\t{rows}\t{runs}", flush=True)
    return median


def read_molecules(path: str, limit: int) -> list[Any]:
    """Read the first ``limit`` records of an SDF file into memory."""
    mols: list[Any] = []
    ifs = oechem.oemolistream(path)
    mol = oechem.OEGraphMol()
    while len(mols) < limit and oechem.OEReadMolecule(ifs, mol):
        mols.append(oechem.OEGraphMol(mol))
    return mols


def repeated(batch: Any, rows: int) -> Any:
    """Return a descriptor batch of ``rows`` rows that repeats ``batch``'s rows.

    The record indices are renumbered 0 to ``rows - 1``.

    :param batch: Schema-backed descriptor batch to repeat.
    :param rows: Rows of the result.
    """
    table = pa.table(batch)
    copies = -(-rows // table.num_rows)
    tiled = pa.concat_tables([table] * copies).slice(0, rows).combine_chunks()
    position = tiled.schema.get_field_index("record_index")
    tiled = tiled.set_column(
        position, tiled.schema.field(position), pa.array(np.arange(rows, dtype=np.uint64))
    )
    return descriptor.Batch.from_arrow(tiled)


def fingerprint_exports(sdf: str, runs: int) -> None:
    """Time the export of each fingerprint batch type at 100 and 100,000 rows."""
    generator = fingerprint.MorganGenerator(radius=2, num_bits=2048)
    kinds = (
        ("dense", fingerprint.Batch),
        ("sparse", fingerprint.SparseBatch),
        ("count", fingerprint.CountBatch),
    )
    small_mols = read_molecules(sdf, ROW_COUNTS[0])
    for label, batch_type in kinds:
        with io.read(sdf) as reader:
            large = batch_type.from_reader(reader, generator)
        small = batch_type.from_molecules(small_mols, generator)
        times = {}
        for batch in (small, large):
            rows = batch.size
            times[rows] = per_call(f"to_arrow_{label}_{rows}", rows, runs, batch.__arrow_c_stream__)
            per_call(f"pa_table_{label}_{rows}", rows, runs, partial(pa.table, batch))
        ratio = times[large.size] / times[small.size]
        print(
            f"# to_arrow {label}: {large.size} rows / {small.size} rows = {ratio:.2f}x "
            "(target <= 2x)",
            flush=True,
        )


def scalar_batch(schema: Any, rows: list[dict[str, Any]]) -> Any:
    """Build a schema-backed descriptor batch by appending rows."""
    batch = descriptor.Batch.empty(schema)
    for index, values in enumerate(rows):
        batch.append(descriptor.Row(schema, values), f"mol-{index}", index)
    return batch


def packed_column_exports(runs: int) -> None:
    """Time the export of float/int columns against bool/string columns."""
    width = 8
    floatint = descriptor.Schema(
        [descriptor.Definition(f"f{i}", "float") for i in range(width)]
        + [descriptor.Definition(f"i{i}", "int") for i in range(width)]
    )
    boolstring = descriptor.Schema(
        [descriptor.Definition(f"b{i}", "bool") for i in range(width)]
        + [descriptor.Definition(f"s{i}", "string") for i in range(width)]
    )
    rng = np.random.default_rng(0)
    floatint_rows = []
    boolstring_rows = []
    for _ in range(ROW_COUNTS[0]):
        present = rng.random(2 * width) > 0.1
        floatint_rows.append(
            {f"f{i}": float(rng.random()) if present[i] else None for i in range(width)}
            | {
                f"i{i}": int(rng.integers(0, 1000)) if present[width + i] else None
                for i in range(width)
            }
        )
        boolstring_rows.append(
            {f"b{i}": bool(rng.random() > 0.5) if present[i] else None for i in range(width)}
            | {
                f"s{i}": f"value-{int(rng.integers(0, 1000))}" if present[width + i] else None
                for i in range(width)
            }
        )
    bases = {
        "floatint": scalar_batch(floatint, floatint_rows),
        "boolstring": scalar_batch(boolstring, boolstring_rows),
    }
    for label, base in bases.items():
        times = {}
        for rows in ROW_COUNTS:
            batch = first_export(
                f"to_arrow_first_{label}_{rows}", rows, runs, partial(repeated, base, rows)
            )
            times[rows] = per_call(f"to_arrow_{label}_{rows}", rows, runs, batch.__arrow_c_stream__)
        ratio = times[ROW_COUNTS[1]] / times[ROW_COUNTS[0]]
        print(
            f"# to_arrow {label}: {ROW_COUNTS[1]} rows / {ROW_COUNTS[0]} rows = {ratio:.1f}x",
            flush=True,
        )


def mordred_exports(sdf: str, records: int, runs: int, scratch: Path) -> None:
    """Time the Mordred export against memcpy, then the Parquet writers at 100,000 rows."""
    calculator = descriptor.Calculator([descriptor.MordredSource()])
    start = time.perf_counter()
    base = calculator.calculate_batch(read_molecules(sdf, records), chunk_size=8)
    print(
        f"# mordred base batch: {len(base)} rows, {len(calculator.schema.names)} columns, "
        f"built in {time.perf_counter() - start:.1f} s",
        flush=True,
    )
    columns = len(calculator.schema.names)
    for rows in ROW_COUNTS:
        batch = first_export(
            f"to_arrow_first_mordred_{rows}", rows, runs, partial(repeated, base, rows)
        )
        export = per_call(f"to_arrow_mordred_{rows}", rows, runs, batch.__arrow_c_stream__)
        source = np.ones(rows * columns, dtype=np.uint8)
        target = np.zeros_like(source)
        copy = per_call(
            f"memcpy_mordred_validity_{rows}",
            rows,
            runs,
            partial(np.copyto, target, source),
        )
        print(
            f"# to_arrow mordred {rows} rows / memcpy of {rows * columns} validity bytes = "
            f"{export / copy:.2f}x (target <= 2x at 100000 rows)",
            flush=True,
        )
        del source, target
    parquet_writes(batch, runs, scratch)


def parquet_writes(batch: Any, runs: int, scratch: Path) -> None:
    """Time ``io.write_table`` of a descriptor batch against pyarrow's Parquet writer."""
    rows = len(batch)
    table = pa.table(batch)
    vallis_path = scratch / "vallis.parquet"
    pyarrow_path = scratch / "pyarrow.parquet"
    table_path = scratch / "vallis-table.parquet"
    vallis = whole_file(
        f"parquet_vallis_mordred_{rows}",
        rows,
        runs,
        vallis_path,
        lambda: io.write_table(vallis_path, batch),
    )
    pyarrow = whole_file(
        f"parquet_pyarrow_mordred_{rows}",
        rows,
        runs,
        pyarrow_path,
        lambda: pq.write_table(table, pyarrow_path, compression="zstd", row_group_size=65536),
    )
    whole_file(
        f"parquet_vallis_table_mordred_{rows}",
        rows,
        runs,
        table_path,
        lambda: io.write_table(table_path, table),
    )
    print(f"# parquet vallis / pyarrow = {vallis / pyarrow:.3f} (target <= 1.10)", flush=True)


def main() -> None:
    """Parse the command line and run every measure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdf", required=True, help="SDF file (at least 100,000 records)")
    parser.add_argument("--runs", type=int, default=3, help="runs per measure (median is printed)")
    parser.add_argument(
        "--mordred-records", type=int, default=240, help="records the Mordred batch repeats"
    )
    parser.add_argument(
        "--only",
        choices=["fingerprint", "packed", "mordred"],
        default=None,
        help="run one group of measures only",
    )
    args = parser.parse_args()

    print(
        f"# vallis-chem {vallis_version}, python {platform.python_version()}, "
        f"pyarrow {pa.__version__}"
    )
    print(f"# machine {platform.machine()}, {platform.platform()}, cpu count {os.cpu_count()}")
    print(f"# sdf {args.sdf}, runs {args.runs}")
    print(
        "# columns: measure, median us per call, calls per run, rows, runs "
        "(parquet rows: median s, file bytes, rows, runs)"
    )

    if args.only in (None, "fingerprint"):
        fingerprint_exports(args.sdf, args.runs)
    if args.only in (None, "packed"):
        packed_column_exports(args.runs)
    if args.only in (None, "mordred"):
        with tempfile.TemporaryDirectory() as scratch:
            mordred_exports(args.sdf, args.mordred_records, args.runs, Path(scratch))


if __name__ == "__main__":
    main()
