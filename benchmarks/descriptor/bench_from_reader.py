"""Time vallis-chem's file-to-descriptor builds at several thread counts.

Run it with an interpreter that has a release build of vallis-chem installed::

    python benchmarks/descriptor/bench_from_reader.py --sdf <path> --source mordred

The build reads a prefix of the SDF file (the first ``--records`` records,
copied byte for byte into a temporary file) through ``io.read`` and runs
``Calculator.calculate_batch`` on it. The default prefix is the 240 records of
the oefp baseline: record index 244 hangs both oefp calculators, and hung
vallis-chem's before 0.5.0 (see ``benchmarks/fingerprint/dataset.md``). The
default ``chunk_size`` of 8 splits 240 records into 30 chunks, so 8 threads have
work; at the library default of 256 the prefix is one chunk.

It prints one tab-separated line per measure, in the layout of
``oefp_baseline.py``: name, median wall seconds, median CPU seconds (user plus
system, all threads), the number of rows built, and the number of runs.
Lines starting with ``#`` carry the run's metadata and the speed-ups.
"""

from __future__ import annotations

import argparse
import os
import platform
import resource
import statistics
import tempfile
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

from openeye import oechem

from vallis.chem import __version__ as vallis_version
from vallis.chem import descriptor, io

SOURCES = {
    "mordred": descriptor.MordredSource,
    "rdkit": descriptor.RDKitSource,
}


def cpu_seconds() -> float:
    """Return user plus system CPU time of this process, all threads included."""
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime


def measure(name: str, runs: int, func: Callable[[], int]) -> float:
    """Run ``func`` several times and print the medians on one line.

    :param name: Measure name printed in the first column.
    :param runs: Number of timed runs.
    :param func: Work to time; returns the number of rows it built.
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


def write_prefix(sdf: Path, records: int, out: Path) -> int:
    """Copy the first ``records`` records of an SDF file, byte for byte.

    :param sdf: Source SDF file.
    :param records: Number of records to copy.
    :param out: File to write.
    :returns: The number of records copied.
    """
    copied = 0
    with sdf.open("rb") as source, out.open("wb") as target:
        for line in source:
            target.write(line)
            if line.startswith(b"$$$$"):
                copied += 1
                if copied == records:
                    break
    return copied


def main() -> None:
    """Parse the command line and run every measure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdf", required=True, type=Path, help="SDF file to read from")
    parser.add_argument("--records", type=int, default=240, help="leading records to build")
    parser.add_argument(
        "--source",
        choices=[*SOURCES, "both"],
        default="both",
        help="descriptor source to time",
    )
    parser.add_argument("--threads", default="1,8", help="worker thread counts, comma separated")
    parser.add_argument("--chunk-size", type=int, default=8, help="BuildOptions.chunk_size")
    parser.add_argument("--runs", type=int, default=3, help="runs per measure (median is printed)")
    args = parser.parse_args()

    thread_counts = [int(value) for value in args.threads.split(",")]
    labels = list(SOURCES) if args.source == "both" else [args.source]

    print(f"# vallis-chem {vallis_version}, python {platform.python_version()}")
    print(f"# machine {platform.machine()}, {platform.platform()}, cpu count {os.cpu_count()}")
    print(f"# openeye {oechem.OEChemGetVersion()}")
    print(f"# sdf {args.sdf}, first {args.records} records, runs {args.runs}")
    print(f"# threads {thread_counts}, chunk_size {args.chunk_size}")
    print("# columns: measure, median wall s, median cpu s, rows, runs")

    with tempfile.TemporaryDirectory() as scratch:
        prefix = Path(scratch) / f"first{args.records}.sdf"
        copied = write_prefix(args.sdf, args.records, prefix)
        print(f"# prefix: {copied} records copied to a temporary file", flush=True)
        for label in labels:
            calculator = descriptor.Calculator([SOURCES[label]()])
            walls = {}
            for threads in thread_counts:

                def build(threads: int = threads, calculator: Any = calculator) -> int:
                    with io.read(str(prefix)) as reader:
                        batch = calculator.calculate_batch(
                            reader, threads=threads, chunk_size=args.chunk_size
                        )
                    return len(batch)

                name = f"{label}_from_reader_t{threads}_chunk{args.chunk_size}"
                walls[threads] = measure(name, args.runs, build)
            if 1 in walls:
                for threads, wall in walls.items():
                    if threads != 1:
                        print(f"# {label}: {threads} threads are {walls[1] / wall:.2f}x 1 thread")


if __name__ == "__main__":
    main()
