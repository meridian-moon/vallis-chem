"""Time vallis-chem's pdist and cdist kernels on the oefp baseline's inputs.

Run it with an interpreter that has a release build of vallis-chem installed::

    python benchmarks/similarity/bench_kernels.py --sdf <path>

The inputs and measure names are those of
``benchmarks/fingerprint/oefp_baseline.py``, so each line compares directly
with the recorded oefp row of the same name:

- Morgan-2048 (radius 2) Jaccard: ``pdist`` over the first 10,000 molecules,
  ``cdist`` of the first 1,000 against all of them;
- RDKit descriptors, Euclidean over every column with ``missing="ignore"``:
  ``pdist`` over the first 10,000 records minus the skip list
  (``benchmarks/fingerprint/descriptor_skip.tsv``), ``cdist`` of its first
  1,000 rows against the whole batch.

``threads1`` is ``num_threads=1``; ``threads0`` is ``num_threads=0``, the
default thread count. The batches are built once, untimed.

It prints one tab-separated line per measure: name, median wall seconds,
median CPU seconds (user plus system, all threads), pairs or molecules, and
the number of runs. A cdist row holds queries times library rows; a pdist row
holds n molecules, which make n(n-1)/2 pairs. Lines starting with ``#`` carry
the run's metadata.

Each measure runs once untimed before its timed runs. Results recorded before
that change have no warm-up run, and their cdist rows hold the query count in
the ``pairs_or_molecules`` column, then headed ``molecules``.
"""

from __future__ import annotations

import argparse
import os
import platform
import sys
import time
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any

from openeye import oechem

from vallis.chem import __version__ as vallis_version
from vallis.chem import descriptor, fingerprint, similarity

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _timing import measure

DEFAULT_SKIPS = Path(__file__).resolve().parents[1] / "fingerprint" / "descriptor_skip.tsv"


def report(name: str, runs: int, count: int, func: Callable[[], Any]) -> None:
    """Time ``func`` and print the medians on one line.

    :param name: Measure name printed in the first column.
    :param runs: Number of timed runs, after one untimed warm-up run.
    :param count: Pairs or molecules the measure covers, for the record.
    :param func: Work to time; its result is discarded.
    """
    wall, cpu, count = measure(func, runs=runs, count=count)
    print(f"{name}\t{wall:.3f}\t{cpu:.3f}\t{count}\t{runs}", flush=True)


def read_molecules(path: str, limit: int | None = None) -> list[Any]:
    """Read records from an SDF file into memory, in file order.

    :param path: SDF file to read.
    :param limit: Stop after this many records; ``None`` reads them all.
    """
    mols = []
    ifs = oechem.oemolistream(path)
    mol = oechem.OEGraphMol()
    while oechem.OEReadMolecule(ifs, mol):
        mols.append(oechem.OEGraphMol(mol))
        if limit is not None and len(mols) >= limit:
            break
    return mols


def read_skip_list(path: Path) -> dict[int, str]:
    """Read the descriptor skip list: 0-based record index to ChEMBL ID."""
    skips = {}
    for line in path.read_text().splitlines():
        if line and not line.startswith("#"):
            index, chembl_id = line.split("\t")
            skips[int(index)] = chembl_id
    return skips


def main() -> None:
    """Parse the command line and run every measure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdf", required=True, help="SDF file to benchmark")
    parser.add_argument("--runs", type=int, default=3, help="runs per measure (median is printed)")
    parser.add_argument("--pdist-mols", type=int, default=10000, help="prefix size for pdist")
    parser.add_argument("--cdist-queries", type=int, default=1000, help="query rows for cdist")
    parser.add_argument(
        "--descriptor-records",
        type=int,
        default=10000,
        help="leading records the RDKit distance batch is drawn from",
    )
    parser.add_argument(
        "--skip-records",
        type=Path,
        default=DEFAULT_SKIPS,
        help="skip list of records excluded from the RDKit distance batch",
    )
    parser.add_argument(
        "--only", choices=["morgan", "rdkit"], default=None, help="run one half only"
    )
    args = parser.parse_args()
    runs = args.runs

    print(f"# vallis-chem {vallis_version}, python {platform.python_version()}")
    print(f"# machine {platform.machine()}, {platform.platform()}, cpu count {os.cpu_count()}")
    print(f"# openeye {oechem.OEChemGetVersion()}")
    print(f"# sdf {args.sdf}, runs {runs}")
    print("# threads1 = num_threads=1; threads0 = num_threads=0 (vallis-chem default)")
    print("# columns: measure, median wall s, median cpu s, pairs_or_molecules, runs")
    print(
        "# pairs_or_molecules: cdist rows hold queries times library rows; pdist rows "
        "hold n molecules, which make n(n-1)/2 pairs"
    )

    mols = read_molecules(args.sdf)
    total = len(mols)

    if args.only in (None, "morgan"):
        generator = fingerprint.MorganGenerator(radius=2, num_bits=2048)
        morgan = fingerprint.Batch.from_molecules(mols, generator)
        n_pdist = min(args.pdist_mols, total)
        n_query = min(args.cdist_queries, total)
        small = fingerprint.Batch.from_molecules(mols[:n_pdist], generator)
        queries = fingerprint.Batch.from_molecules(mols[:n_query], generator)
        jaccard = similarity.Metric.jaccard()
        for threads in (1, 0):
            report(
                f"morgan2048_pdist_jaccard_threads{threads}",
                runs,
                n_pdist,
                partial(similarity.pdist, small, jaccard, num_threads=threads),
            )
            report(
                f"morgan2048_cdist_jaccard_threads{threads}",
                runs,
                n_query * total,
                partial(similarity.cdist, queries, morgan, jaccard, num_threads=threads),
            )

    if args.only in (None, "rdkit"):
        skips = read_skip_list(args.skip_records)
        pool = mols[: args.descriptor_records]
        for index, chembl_id in skips.items():
            if index < len(pool) and pool[index].GetTitle() != chembl_id:
                raise SystemExit(f"skip list mismatch at record {index}: {chembl_id}")
        kept = [mol for index, mol in enumerate(pool) if index not in skips]
        calculator = descriptor.Calculator([descriptor.RDKitSource()])
        columns = list(calculator.schema.names)
        start = time.perf_counter()
        # Small chunks spread the slow molecules (up to 30 s each) over the threads.
        batch = calculator.calculate_batch(kept, chunk_size=16)
        query_batch = calculator.calculate_batch(kept[: args.cdist_queries], chunk_size=16)
        built = time.perf_counter() - start
        n_batch = len(batch)
        n_queries = len(query_batch)
        print(
            f"# rdkit distance batch: {n_batch} molecules, {len(pool) - len(kept)} skipped, "
            f"{n_queries} cdist queries, {len(columns)} columns, built in {built:.1f} s",
            flush=True,
        )
        euclidean = similarity.Metric.euclidean()
        for threads in (1, 0):
            report(
                f"rdkit_pdist_euclidean_threads{threads}",
                runs,
                n_batch,
                partial(
                    similarity.pdist,
                    batch,
                    euclidean,
                    columns=columns,
                    missing="ignore",
                    num_threads=threads,
                ),
            )
            report(
                f"rdkit_cdist_euclidean_threads{threads}",
                runs,
                n_queries * n_batch,
                partial(
                    similarity.cdist,
                    query_batch,
                    batch,
                    euclidean,
                    columns=columns,
                    missing="ignore",
                    num_threads=threads,
                ),
            )


if __name__ == "__main__":
    main()
