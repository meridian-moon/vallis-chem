"""Time one distance or clustering call in oecluster 5.30.0 or in vallis-chem.

Prints one JSON line with the wall time of every timed call. Both libraries run the same cases, on
the same inputs, through the ``Api`` of ``tests/python/cluster/golden_cases.py``, so run the script
once per library, with the interpreter that has it::

    <env>/bin/python benchmarks/cluster/bench_against_oecluster.py \\
        --library oecluster --case butina-matrix --runs 7 --sdf <path to the 100k SDF>

``--case all`` runs the cases one after the other, one line each. Reading molecules and computing
the matrix a clustering starts from are not timed. A case that starts from a comparison takes
molecules and the comparison's name, so its time includes the fingerprints.

Descriptors make OpenEye print a warning for some molecules. Send standard error to ``/dev/null``
for both libraries, so that the terminal's speed is not part of a timing.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPOSITORY / "scripts"), str(REPOSITORY / "tests" / "python")]

from cluster import golden_cases  # noqa: E402
from cluster.golden_cases import Api  # noqa: E402

THREADS = 8

Call = Callable[[], Any]


class BenchCase(NamedTuple):
    """One timed call.

    :ivar items: Number of items it takes.
    :ivar prepare: Builds the call from the library, the SDF path and the number of items.
    """

    items: int
    prepare: Callable[[Api, Path, int], Call]


def read_molecules(sdf: Path, count: int) -> list[Any]:
    """Return the first ``count`` molecules of an SD file as ``OEGraphMol``."""
    from openeye import oechem

    # ChEMBL has thousands of records whose stereo marks OEChem corrects, a warning each.
    oechem.OEThrow.SetLevel(oechem.OEErrorLevel_Error)
    stream = oechem.oemolistream()
    if not stream.open(str(sdf)):
        raise SystemExit(f"cannot open {sdf}")
    mols: list[Any] = []
    for mol in stream.GetOEGraphMols():
        mols.append(oechem.OEGraphMol(mol))
        if len(mols) == count:
            return mols
    raise SystemExit(f"{sdf} holds {len(mols)} molecules, the case needs {count}")


def make_poses(count: int) -> list[Any]:
    """Return ``count`` poses of one molecule, for the RMSD comparison.

    They are the committed conformers of one molecule with seeded noise added, because OMEGA's
    conformers depend on its release.
    """
    from openeye import oechem

    source = next(mol for mol in golden_cases.conformers() if mol.NumConfs() == 5)
    conformers = list(source.GetConfs())
    noise = np.random.default_rng(0)
    poses = []
    for index in range(count):
        pose = oechem.OEMol(oechem.OEGraphMol(conformers[index % len(conformers)]))
        for atom in pose.GetAtoms():
            x, y, z = np.array(pose.GetCoords(atom)) + noise.normal(scale=0.2, size=3)
            pose.SetCoords(atom, (float(x), float(y), float(z)))
        poses.append(pose)
    return poses


def _pdist(comparison: str, **options: Any) -> Callable[[Api, Path, int], Call]:
    def prepare(api: Api, sdf: Path, count: int) -> Call:
        if comparison == "rocs":
            items = golden_cases.conformers()[:count]
        elif comparison == "rmsd":
            items = make_poses(count)
        elif comparison == "mcs":
            # A few very large molecules at the start of ChEMBL would take all the time.
            items = golden_cases.molecules()[:count]
        else:
            items = read_molecules(sdf, count)
        return lambda: api.pdist(items, comparison, num_threads=THREADS, **options)

    return prepare


def _from_matrix(algorithm: str, options: dict[str, Any]) -> Callable[[Api, Path, int], Call]:
    def prepare(api: Api, sdf: Path, count: int) -> Call:
        matrix = api.pdist(read_molecules(sdf, count), "fingerprint", num_threads=THREADS)
        run = getattr(api, algorithm)
        return lambda: run(matrix, num_threads=THREADS, **options)

    return prepare


def _from_comparison(algorithm: str, options: dict[str, Any]) -> Callable[[Api, Path, int], Call]:
    def prepare(api: Api, sdf: Path, count: int) -> Call:
        mols = read_molecules(sdf, count)
        run = getattr(api, algorithm)
        return lambda: run(mols, comparison="fingerprint", num_threads=THREADS, **options)

    return prepare


def _from_batch(algorithm: str, options: dict[str, Any]) -> Callable[[Api, Path, int], Call]:
    def prepare(api: Api, sdf: Path, count: int) -> Call:
        batch = api.morgan_batch(read_molecules(sdf, count), radius=2, num_bits=2048)
        run = getattr(api, algorithm)
        return lambda: run(batch, num_threads=THREADS, **options)

    return prepare


def _murcko(api: Api, sdf: Path, count: int) -> Call:
    mols = read_molecules(sdf, count)
    return lambda: api.murcko(mols, num_threads=THREADS)


# The item counts make a call of oecluster take 0.2 to 2 seconds with 8 threads.
CASES: dict[str, BenchCase] = {
    "pdist-fingerprint": BenchCase(10000, _pdist("fingerprint")),
    "pdist-descriptor": BenchCase(10000, _pdist("descriptor")),
    # At the default size so few pairs would fill too few chunks to use every thread.
    "pdist-mcs": BenchCase(100, _pdist("mcs", chunk_size=32)),
    "pdist-rocs": BenchCase(12, _pdist("rocs", chunk_size=8)),
    "pdist-rmsd": BenchCase(400, _pdist("rmsd")),
}


def _add_clustering(
    algorithm: str, matrix_items: int, comparison_items: int, **options: Any
) -> None:
    CASES[f"{algorithm}-matrix"] = BenchCase(matrix_items, _from_matrix(algorithm, options))
    CASES[f"{algorithm}-comparison"] = BenchCase(
        comparison_items, _from_comparison(algorithm, options)
    )


_add_clustering("butina", 25000, 10000, threshold=0.6)
_add_clustering("dbscan", 25000, 10000, eps=0.5, min_samples=5)
_add_clustering("hdbscan", 8000, 5000, min_cluster_size=5)
# Single linkage is the one that also runs from a comparison.
_add_clustering("agglomerative", 8000, 5000, linkage="single", distance_threshold=0.5)
CASES["agglomerative-average-matrix"] = BenchCase(
    5000, _from_matrix("agglomerative", {"linkage": "average", "distance_threshold": 0.7})
)
_add_clustering("k_medoids", 2500, 1000, n_clusters=20)
_add_clustering("sphere_exclusion", 28000, 10000, threshold=0.6)
_add_clustering("jarvis_patrick", 20000, 10000, k=16, kmin=8)
_add_clustering("leiden", 15000, 10000, k=10, seed=0)
# These have one form each: BitBIRCH reads fingerprints and Murcko molecules.
for _name, _options in {
    "bitbirch": {"threshold": 0.4},
    "bitbirch_recluster": {"initial_threshold": 0.4, "second_threshold": 0.5},
    "bitbirch_refine": {"threshold": 0.4, "reassign_top_clusters": 5},
}.items():
    CASES[_name] = BenchCase(30000, _from_batch(_name, _options))
CASES["murcko"] = BenchCase(15000, _murcko)


def load_api(library: str) -> tuple[Api, str]:
    """Return a library's ``Api`` and its version, importing only that library."""
    if library == "oecluster":
        import oecluster
        from generate_cluster_golden import OeclusterApi

        return OeclusterApi(), oecluster.__version__
    from vallis import chem

    return golden_cases.VallisApi(), chem.__version__


def time_case(api: Api, case: BenchCase, sdf: Path, runs: int) -> list[float]:
    """Return the wall time of ``runs`` calls, after one that is discarded."""
    call = case.prepare(api, sdf, case.items)
    walls = []
    for _ in range(runs + 1):
        start = time.perf_counter()
        result = call()
        walls.append(time.perf_counter() - start)
        # Freeing a large matrix is not part of the call.
        del result
    return walls[1:]


def main() -> None:
    """Run the command line."""
    parser = argparse.ArgumentParser(description=__doc__.partition("\n")[0])
    parser.add_argument("--library", choices=("oecluster", "vallis"), required=True)
    parser.add_argument("--case", choices=(*CASES, "all"), required=True)
    parser.add_argument("--runs", type=int, default=7, help="timed calls, after a discarded one")
    parser.add_argument(
        "--sdf", type=Path, required=True, help="SD file with at least 30,000 molecules"
    )
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be at least 1")

    api, version = load_api(args.library)
    for name in CASES if args.case == "all" else [args.case]:
        case = CASES[name]
        load = os.getloadavg()[0]
        try:
            walls = time_case(api, case, args.sdf, args.runs)
        except NotImplementedError as error:
            raise SystemExit(f"{name}: {error}") from None
        line = {
            "library": args.library,
            "version": version,
            "case": name,
            "items": case.items,
            "threads": THREADS,
            "load_average": round(load, 1),
            "median_s": round(float(np.median(walls)), 4),
            "wall_s": [round(wall, 4) for wall in walls],
        }
        print(json.dumps(line), flush=True)


if __name__ == "__main__":
    main()
