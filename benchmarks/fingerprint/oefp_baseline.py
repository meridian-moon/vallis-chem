"""Time oefp's fingerprint, descriptor and distance paths on an SDF file.

Run it with oefp's own interpreter, not vallis-chem's::

    <oefp-venv>/bin/python benchmarks/fingerprint/oefp_baseline.py --sdf <path>

It prints one tab-separated line per measure: name, median wall seconds, median
CPU seconds (user + system, all threads), pairs or molecules, and the number
of runs. A cdist row holds queries times library rows; a pdist row holds n
molecules, which make n(n-1)/2 pairs; other rows hold the molecules covered.
Lines starting with ``#`` carry the run's metadata.

Each measure runs once untimed before its timed runs. Results recorded before
that change have no warm-up run, and their cdist rows hold the query count in
the ``pairs_or_molecules`` column, then headed ``molecules``.
"""

import argparse
import os
import platform
import sys
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any

import oefp  # type: ignore[import-not-found, unused-ignore]
from openeye import oechem

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _timing import measure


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


def report(name: str, runs: int, count: int | None, func: Callable[[], Any]) -> None:
    """Time ``func`` and print the medians on one line.

    :param name: Measure name printed in the first column.
    :param runs: Number of timed runs, after one untimed warm-up run.
    :param count: Pairs or molecules the measure covers, for the record. ``None``
        means ``func`` returns the count it processed.
    :param func: Work to time; its result is discarded unless ``count`` is ``None``.
    """
    wall, cpu, count = measure(func, runs=runs, count=count)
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


def read_skip_list(path: str) -> dict[int, str]:
    """Read the descriptor skip list written by ``build_skip_list.py``.

    :param path: Tab-separated file of record index and ChEMBL ID; ``#`` lines
        are comments.
    :returns: Mapping from 0-based record index to ChEMBL ID.
    """
    skips = {}
    for line in Path(path).read_text().splitlines():
        if line and not line.startswith("#"):
            index, chembl_id = line.split("\t")
            skips[int(index)] = chembl_id
    return skips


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
    parser.add_argument("--rdkit-mols", type=int, default=240, help="RDKit build prefix size")
    parser.add_argument("--descriptor-records", type=int, default=10000,
                        help="leading records the RDKit distance batch is drawn from")
    default_skips = Path(__file__).with_name("descriptor_skip.tsv")
    parser.add_argument("--skip-records", default=str(default_skips),
                        help="skip list of records excluded from the RDKit distance batch")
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
    print(f"# rdkit distance batch: first {args.descriptor_records} records minus skip list "
          f"{args.skip_records}")
    print(f"# descriptor build threads: oefp default (all {os.cpu_count()} cores); "
          "pdist/cdist as below")
    print("# threads: threads1 = num_threads=1; threads0 = num_threads=0 (oefp default); "
          "batch builds, parsing and Morgan builds use oefp's own default threading")
    print("# columns: measure, median wall s, median cpu s, pairs_or_molecules, runs")
    print("# pairs_or_molecules: cdist rows hold queries times library rows; pdist rows "
          "hold n molecules, which make n(n-1)/2 pairs; other rows hold the molecules covered")

    report("parse_only", runs, None, lambda: parse_only(args.sdf))
    report("file_to_morgan2048_batch", runs, None, lambda: file_to_morgan(args.sdf))

    # The remaining measures start from molecules already in memory. The descriptor
    # build prefixes stop below record index 244 (CHEMBL439119): both the RDKit and
    # the Mordred calculators hang on that molecule, so any batch that reaches it
    # never finishes. The RDKit distance batch instead skips the records on the
    # skip list. See benchmarks/fingerprint/dataset.md.
    mols = read_molecules(args.sdf)
    total = len(mols)
    morgan = oefp.OEFPBatch.from_molecules(mols, oefp.morgan_fingerprint, radius=2, num_bits=2048)
    report("morgan2048_from_molecules", runs, total, lambda: oefp.OEFPBatch.from_molecules(
        mols, oefp.morgan_fingerprint, radius=2, num_bits=2048))

    n_pdist = min(args.pdist_mols, total)
    n_query = min(args.cdist_queries, total)
    jaccard = oefp.Metric.jaccard()
    morgan_args = {"radius": 2, "num_bits": 2048}
    small = oefp.OEFPBatch.from_molecules(mols[:n_pdist], oefp.morgan_fingerprint, **morgan_args)
    queries = oefp.OEFPBatch.from_molecules(mols[:n_query], oefp.morgan_fingerprint, **morgan_args)
    # num_threads=1 is the single-thread figure; 0 lets oefp pick its default.
    for threads in (1, 0):
        report(f"morgan2048_pdist_jaccard_threads{threads}", runs, n_pdist,
               partial(oefp.pdist, small, jaccard, num_threads=threads))
        report(f"morgan2048_cdist_jaccard_threads{threads}", runs, n_query * total,
               partial(oefp.cdist, queries, morgan, jaccard, num_threads=threads))

    euclidean = oefp.Metric.euclidean()
    # The 240-record builds are the descriptor build baseline; Mordred has no
    # distance rows because a 10,000-record Mordred batch is out of reach.
    sources = (
        ("mordred", oefp.MordredDescriptorSource, args.mordred_mols),
        ("rdkit", oefp.RDKitDescriptorSource, args.rdkit_mols),
    )
    for label, source, prefix in sources:
        count = min(prefix, total)
        build_calc = oefp.DescriptorCalculator([source()])
        subset = mols[:count]
        report(f"{label}_batch_build", runs, count,
               partial(build_calc.calculate_batch, subset))

    # Descriptor distances run on a batch built once, untimed, from the leading
    # records minus the skip list; cdist uses its first rows as queries.
    skips = read_skip_list(args.skip_records)
    pool = mols[:args.descriptor_records]
    for index, chembl_id in skips.items():
        if index < len(pool) and pool[index].GetTitle() != chembl_id:
            raise SystemExit(f"skip list mismatch at record {index}: {chembl_id}")
    kept = [m for i, m in enumerate(pool) if i not in skips]
    calc = oefp.DescriptorCalculator([oefp.RDKitDescriptorSource()])
    columns = list(calc.schema.names)
    batch = calc.calculate_batch(kept)
    query_batch = calc.calculate_batch(kept[:args.cdist_queries])
    n_batch = len(kept)
    n_queries = min(args.cdist_queries, n_batch)
    print(f"# rdkit distance batch: {n_batch} molecules, {len(pool) - n_batch} skipped, "
          f"{n_queries} cdist queries")
    for threads in (1, 0):
        report(f"rdkit_pdist_euclidean_threads{threads}", runs, n_batch,
               partial(oefp.pdist, batch, euclidean, columns=columns,
                       missing="ignore", num_threads=threads))
        report(f"rdkit_cdist_euclidean_threads{threads}", runs, n_queries * n_batch,
               partial(oefp.cdist, query_batch, batch, euclidean, columns=columns,
                       missing="ignore", num_threads=threads))


if __name__ == "__main__":
    main()
