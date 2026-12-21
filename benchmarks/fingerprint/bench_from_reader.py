"""Time vallis-chem's file-to-Morgan builds against the parse-only ceiling.

Run it with an interpreter that has a release build of vallis-chem installed::

    python benchmarks/fingerprint/bench_from_reader.py --sdf <path>

It prints one tab-separated line per measure, in the layout of
``oefp_baseline.py``: name, median wall seconds, median CPU seconds (user plus
system, all threads), the number of molecules, and the number of runs. Lines
starting with ``#`` carry the run's metadata and the derived ratios.

Measures:

- ``parse_only_oereadmolecule``: oefp's parse-only measure, a Python
  ``OEReadMolecule`` loop over the file.
- ``parse_only_io_reader_rt<R>``: a Python ``io.Reader.read_into`` loop, with
  ``ReaderConfig.num_threads`` set to ``R``.
- ``parse_only_oemolithread``: a Python loop over OEChem's threaded reader,
  ``oemolithread``, for reference.
- ``file_to_morgan2048_python_read``: oefp's path in vallis-chem: read the file
  in Python into a list, then ``Batch.from_molecules`` on one thread.
- ``morgan2048_from_molecules_threads1``: ``Batch.from_molecules`` on molecules
  already in memory, on one thread.
- ``from_reader_morgan2048_t<T>_rt<R>``: ``Batch.from_reader`` on an
  ``io.Reader`` opened with ``ReaderConfig.num_threads`` set to ``R``, on ``T``
  worker threads.

Morgan is folded binary Morgan, radius 2, 2048 bits, as in the oefp baseline.
"""

from __future__ import annotations

import argparse
import os
import platform
import resource
import statistics
import time
from collections.abc import Callable
from functools import partial
from typing import Any

from openeye import oechem

from vallis.chem import __version__ as vallis_version
from vallis.chem import fingerprint, io


def cpu_seconds() -> float:
    """Return user plus system CPU time of this process, all threads included."""
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime


def measure(name: str, runs: int, func: Callable[[], int]) -> float:
    """Run ``func`` several times and print the medians on one line.

    :param name: Measure name printed in the first column.
    :param runs: Number of timed runs.
    :param func: Work to time; returns the number of molecules it processed.
    :returns: The median wall time in seconds.
    """
    walls = []
    cpus = []
    count = 0
    for _ in range(runs):
        cpu_start = cpu_seconds()
        start = time.perf_counter()
        count = func()
        walls.append(time.perf_counter() - start)
        cpus.append(cpu_seconds() - cpu_start)
    wall = statistics.median(walls)
    cpu = statistics.median(cpus)
    print(f"{name}\t{wall:.3f}\t{cpu:.3f}\t{count}\t{runs}", flush=True)
    return wall


def reader_config(num_threads: int) -> Any:
    """Return an ``io.ReaderConfig`` with ``num_threads`` set.

    :param num_threads: Value for ``ReaderConfig.num_threads``.
    """
    config = io.ReaderConfig()
    config.num_threads = num_threads
    return config


def parse_oereadmolecule(path: str) -> int:
    """Read every record with ``OEReadMolecule``; returns the record count."""
    ifs = oechem.oemolistream(path)
    mol = oechem.OEGraphMol()
    count = 0
    while oechem.OEReadMolecule(ifs, mol):
        count += 1
    return count


def parse_io_reader(path: str, num_threads: int) -> int:
    """Read every record with ``io.Reader.read_into``; returns the record count."""
    mol = oechem.OEGraphMol()
    count = 0
    with io.read(path, reader_config(num_threads)) as reader:
        while reader.read_into(mol):
            count += 1
    return count


def parse_oemolithread(path: str) -> int:
    """Read every record with OEChem's threaded reader; returns the record count."""
    ifs = oechem.oemolithread(path)
    mol = oechem.OEGraphMol()
    count = 0
    while oechem.OEReadMolecule(ifs, mol):
        count += 1
    ifs.close()
    return count


def read_molecules(path: str) -> list[Any]:
    """Read every record of an SDF file into memory, in file order."""
    mols = []
    ifs = oechem.oemolistream(path)
    mol = oechem.OEGraphMol()
    while oechem.OEReadMolecule(ifs, mol):
        mols.append(oechem.OEGraphMol(mol))
    return mols


def main() -> None:
    """Parse the command line and run every measure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdf", required=True, help="SDF file to benchmark")
    parser.add_argument("--runs", type=int, default=3, help="runs per measure (median is printed)")
    parser.add_argument(
        "--threads", default="1,2,4,8", help="worker thread counts, comma separated"
    )
    parser.add_argument(
        "--reader-threads",
        default="0,4",
        help="ReaderConfig.num_threads values, comma separated (0 is the default)",
    )
    args = parser.parse_args()

    thread_counts = [int(value) for value in args.threads.split(",")]
    reader_threads = [int(value) for value in args.reader_threads.split(",")]
    runs = args.runs
    generator = fingerprint.MorganGenerator(radius=2, num_bits=2048)

    print(f"# vallis-chem {vallis_version}, python {platform.python_version()}")
    print(f"# machine {platform.machine()}, {platform.platform()}, cpu count {os.cpu_count()}")
    print(f"# openeye {oechem.OEChemGetVersion()}")
    print(f"# sdf {args.sdf}, runs {runs}")
    print(f"# threads {thread_counts}, ReaderConfig.num_threads {reader_threads}, chunk_size 256")
    print("# columns: measure, median wall s, median cpu s, molecules, runs")

    parse_walls = {
        "parse_only_oereadmolecule": measure(
            "parse_only_oereadmolecule", runs, lambda: parse_oereadmolecule(args.sdf)
        )
    }
    for rt in reader_threads:
        name = f"parse_only_io_reader_rt{rt}"
        parse_walls[name] = measure(name, runs, partial(parse_io_reader, args.sdf, rt))
    oemolithread_wall = measure(
        "parse_only_oemolithread", runs, lambda: parse_oemolithread(args.sdf)
    )

    def python_read_then_build() -> int:
        mols = read_molecules(args.sdf)
        fingerprint.Batch.from_molecules(mols, generator, threads=1)
        return len(mols)

    measure("file_to_morgan2048_python_read", runs, python_read_then_build)

    mols = read_molecules(args.sdf)
    measure(
        "morgan2048_from_molecules_threads1",
        runs,
        lambda: fingerprint.Batch.from_molecules(mols, generator, threads=1).size,
    )
    # Free the 100,000 molecules before the reader builds.
    mols.clear()

    build_walls = {}
    for rt in reader_threads:
        for threads in thread_counts:
            name = f"from_reader_morgan2048_t{threads}_rt{rt}"

            def build(threads: int = threads, rt: int = rt) -> int:
                with io.read(args.sdf, reader_config(rt)) as reader:
                    batch = fingerprint.Batch.from_reader(reader, generator, threads=threads)
                    return int(batch.size)

            build_walls[name] = measure(name, runs, build)

    ceiling_name = min(parse_walls, key=lambda name: parse_walls[name])
    ceiling = parse_walls[ceiling_name]
    best_name = min(build_walls, key=lambda name: build_walls[name])
    best = build_walls[best_name]
    print(f"# parse-only ceiling: {ceiling_name} {ceiling:.3f} s")
    print(f"# parse_only_oemolithread {oemolithread_wall:.3f} s (OEChem's threaded reader)")
    print(f"# best build: {best_name} {best:.3f} s")
    print(f"# best build throughput / ceiling throughput: {ceiling / best:.1%} (target >= 80%)")


if __name__ == "__main__":
    main()
