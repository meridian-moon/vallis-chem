"""Time oefp's fingerprint, descriptor and distance paths on an SDF file.

Run it with oefp's own interpreter, not vallis-chem's::

    <oefp-venv>/bin/python benchmarks/fingerprint/oefp_baseline.py --sdf <path>

It prints one tab-separated line per measure: name, median wall seconds, median
CPU seconds (user + system, all threads), the number of molecules, and the
number of runs. Lines starting with ``#`` carry the run's metadata.
"""

import argparse
import os
import platform
import resource
import statistics
import time
from collections.abc import Callable

import oefp
from openeye import oechem


def read_molecules(path: str, limit: int | None = None) -> list:
    """Read records from an SDF file into memory.

    :param path: SDF file to read.
    :param limit: Stop after this many records; ``None`` reads them all.
    :returns: The molecules, in file order.
    """
    mols = []
    ifs = oechem.oemolistream(path)
    mol = oechem.OEGraphMol()
    while oechem.OEReadMolecule(ifs, mol):
        mols.append(oechem.OEGraphMol(mol))
        if limit is not None and len(mols) >= limit:
            break
    return mols


def cpu_seconds() -> float:
    """Return user plus system CPU time of this process, all threads included."""
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime


def measure(name: str, runs: int, count: int | None, func: Callable[[], object]) -> None:
    """Run ``func`` several times and print the medians on one line.

    :param name: Measure name printed in the first column.
    :param runs: Number of timed runs.
    :param count: Number of molecules the measure covers, for the record. ``None``
        means ``func`` returns the count it processed.
    :param func: Work to time; its result is discarded unless ``count`` is ``None``.
    """
    walls = []
    cpus = []
    processed = 0
    for _ in range(runs):
        cpu_start = cpu_seconds()
        start = time.perf_counter()
        result = func()
        walls.append(time.perf_counter() - start)
        if count is None:
            processed = result
        cpus.append(cpu_seconds() - cpu_start)
    if count is None:
        count = processed
    wall = statistics.median(walls)
    cpu = statistics.median(cpus)
    print(f"{name}\t{wall:.3f}\t{cpu:.3f}\t{count}\t{runs}", flush=True)


def parse_only(path: str) -> int:
    """Read every record without computing anything.

    :param path: SDF file to read.
    :returns: Number of records read.
    """
    ifs = oechem.oemolistream(path)
    mol = oechem.OEGraphMol()
    count = 0
    while oechem.OEReadMolecule(ifs, mol):
        count += 1
    return count


def file_to_morgan(path: str) -> int:
    """Read the file in Python, then build a Morgan-2048 batch.

    :param path: SDF file to read.
    :returns: Number of molecules read and fingerprinted (folded binary Morgan,
        radius 2, 2048 bits).
    """
    mols = read_molecules(path)
    oefp.OEFPBatch.from_molecules(mols, oefp.morgan_fingerprint, radius=2, num_bits=2048)
    return len(mols)


def main() -> None:
    """Parse the command line and run every measure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdf", required=True, help="SDF file to benchmark")
    parser.add_argument("--runs", type=int, default=3, help="runs per measure (median is printed)")
    parser.add_argument("--mordred-mols", type=int, default=240, help="Mordred prefix size")
    parser.add_argument("--rdkit-mols", type=int, default=240, help="RDKit prefix size")
    parser.add_argument("--pdist-mols", type=int, default=10000, help="prefix size for pdist")
    parser.add_argument("--cdist-queries", type=int, default=1000, help="query rows for cdist")
    args = parser.parse_args()

    runs = args.runs
    print(f"# oefp {oefp.__version__}, python {platform.python_version()}")
    print(f"# machine {platform.machine()}, {platform.platform()}")
    print(f"# sdf {args.sdf}, runs {runs}")
    print(f"# openeye {oechem.OEChemGetVersion()}, cpu count {os.cpu_count()}")
    print(f"# prefixes: mordred {args.mordred_mols}, rdkit {args.rdkit_mols}, "
          f"pdist {args.pdist_mols}, cdist queries {args.cdist_queries}")
    print(f"# descriptor build threads: oefp default (all {os.cpu_count()} cores); "
          "pdist/cdist as below")
    print("# threads: threads1 = num_threads=1; threads0 = num_threads=0 (oefp default); "
          "batch builds, parsing and Morgan builds use oefp's own default threading")
    print("# columns: measure, median wall s, median cpu s, molecules, runs")

    measure("parse_only", runs, None, lambda: parse_only(args.sdf))
    measure("file_to_morgan2048_batch", runs, None, lambda: file_to_morgan(args.sdf))

    # The remaining measures start from molecules already in memory. The descriptor
    # prefixes stop below record index 244 (CHEMBL439119): both the RDKit and the
    # Mordred calculators hang on that molecule (no result after 15 minutes), so any
    # batch that reaches it never finishes. See benchmarks/fingerprint/dataset.md.
    mols = read_molecules(args.sdf)
    total = len(mols)
    morgan = oefp.OEFPBatch.from_molecules(mols, oefp.morgan_fingerprint, radius=2, num_bits=2048)
    measure("morgan2048_from_molecules", runs, total, lambda: oefp.OEFPBatch.from_molecules(
        mols, oefp.morgan_fingerprint, radius=2, num_bits=2048))

    n_pdist = min(args.pdist_mols, total)
    n_query = min(args.cdist_queries, total)
    jaccard = oefp.Metric.jaccard()
    morgan_args = {"radius": 2, "num_bits": 2048}
    small = oefp.OEFPBatch.from_molecules(mols[:n_pdist], oefp.morgan_fingerprint, **morgan_args)
    queries = oefp.OEFPBatch.from_molecules(mols[:n_query], oefp.morgan_fingerprint, **morgan_args)
    # num_threads=1 is the single-thread figure; 0 lets oefp pick its default.
    for threads in (1, 0):
        measure(f"morgan2048_pdist_jaccard_threads{threads}", runs, n_pdist,
                lambda t=threads: oefp.pdist(small, jaccard, num_threads=t))
        measure(f"morgan2048_cdist_jaccard_threads{threads}", runs, n_query,
                lambda t=threads: oefp.cdist(queries, morgan, jaccard, num_threads=t))

    euclidean = oefp.Metric.euclidean()
    sources = (
        ("mordred", oefp.MordredDescriptorSource, args.mordred_mols),
        ("rdkit", oefp.RDKitDescriptorSource, args.rdkit_mols),
    )
    for label, source, prefix in sources:
        count = min(prefix, total)
        calc = oefp.DescriptorCalculator([source()])
        columns = list(calc.schema.names)
        subset = mols[:count]
        measure(f"{label}_batch_build", runs, count, lambda c=calc, m=subset: c.calculate_batch(m))
        batch = calc.calculate_batch(subset)
        # Descriptor pdist and cdist (prefix against itself) cover the whole built prefix.
        for threads in (1, 0):
            measure(f"{label}_pdist_euclidean_threads{threads}", runs, count,
                    lambda t=threads, b=batch, cols=columns: oefp.pdist(
                        b, euclidean, columns=cols, missing="ignore", num_threads=t))
            measure(f"{label}_cdist_euclidean_threads{threads}", runs, count,
                    lambda t=threads, b=batch, cols=columns: oefp.cdist(
                        b, b, euclidean, columns=cols, missing="ignore", num_threads=t))


if __name__ == "__main__":
    main()
