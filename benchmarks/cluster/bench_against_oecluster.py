"""Time distances and clustering in oecluster 5.30.0 and in vallis-chem, call by call in turn.

Each library runs in a process of its own, with the interpreter that has it. Both processes load a
case's inputs and keep them, then run one call at a time in turn, so that a change in the machine's
load meets both. The first call of each is discarded; its results are compared, outside the timing::

    <any python with NumPy> benchmarks/cluster/bench_against_oecluster.py \\
        --oecluster <oecluster-env>/bin/python --vallis <vallis-env>/bin/python \\
        --sdf <path to the 100k SDF> 2>/dev/null

Prints one JSON line per measurement. A case that is 3% to 8% slower in vallis-chem is measured
again with 21 calls, and that second line decides. The inputs and calls come from the ``Api`` of
``tests/python/cluster/golden_cases.py``. Reading molecules and computing the matrix a clustering
starts from are not timed. A case that starts from a comparison takes molecules and the
comparison's name, so its time includes the fingerprints.

Descriptors make OpenEye print a warning for some molecules. Send standard error to ``/dev/null``,
so that the terminal's speed is not part of a timing.
"""

from __future__ import annotations

import argparse
import functools
import json
import os
import subprocess
import sys
import tempfile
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

# A ratio in this range is too near the 5% limit for 7 calls, so more calls decide.
REPEAT_ABOVE = 1.03
REPEAT_UP_TO = 1.08
REPEAT_RUNS = 21

Call = Callable[[], Any]


class BenchCase(NamedTuple):
    """One timed call.

    :ivar items: Number of items it takes.
    :ivar prepare: Builds the call from the library, the SDF path and the number of items.
    """

    items: int
    prepare: Callable[[Api, Path, int], Call]


@functools.cache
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


def read_result(name: str, result: Any) -> dict[str, golden_cases.Part]:
    """Return the parts of a case's result that the golden cases compare, by name."""
    algorithm, _, comparison = name.partition("-")
    if algorithm == "pdist":
        exact = comparison == "fingerprint"
        distances = golden_cases._value_array("condensed")._replace(exact=exact)
        return {"distances": distances, "facts": golden_cases._facts()}
    return {
        "labels": golden_cases._index_array("labels"),
        **golden_cases._CLUSTERING_PARTS[algorithm],
    }


def work(library: str, sdf: Path) -> None:
    """Serve one library: read a JSON request per line and answer each with a JSON line.

    ``{"prepare": <case>}`` loads the inputs of a case. ``{"call": <path or null>}`` runs its call
    once and, after the clock has stopped, writes the results to the path when there is one.
    """
    # Nothing a library prints may land between the answers.
    answers = os.fdopen(os.dup(sys.stdout.fileno()), "w", encoding="utf-8")
    os.dup2(sys.stderr.fileno(), sys.stdout.fileno())

    api, version = load_api(library)
    print(json.dumps({"version": version}), file=answers, flush=True)
    name = ""
    call: Call | None = None
    for line in sys.stdin:
        request = json.loads(line)
        answer = {}
        if "prepare" in request:
            # The last case's matrix goes before the next one is made.
            call = None
            name = request["prepare"]
            call = CASES[name].prepare(api, sdf, CASES[name].items)
        else:
            assert call is not None
            start = time.perf_counter()
            result = call()
            answer["wall"] = time.perf_counter() - start
            if request["call"]:
                parts = read_result(name, result)
                arrays = {part_name: part.read(result) for part_name, part in parts.items()}
                np.savez(request["call"], allow_pickle=False, **arrays)
            # Freeing a large matrix is not part of the call.
            del result
        print(json.dumps(answer), file=answers, flush=True)


class Worker:
    """A process that runs one library's calls on request."""

    def __init__(self, library: str, python: Path, sdf: Path) -> None:
        self.library = library
        self._process = subprocess.Popen(
            [python, __file__, "--worker", library, "--sdf", sdf],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        )
        self.version: str = self._answer()["version"]

    def _answer(self) -> dict[str, Any]:
        assert self._process.stdout is not None
        line = self._process.stdout.readline()
        if not line:
            raise SystemExit(f"the {self.library} process ended, see its standard error")
        answer: dict[str, Any] = json.loads(line)
        return answer

    def _ask(self, **request: str | None) -> dict[str, Any]:
        assert self._process.stdin is not None
        self._process.stdin.write(json.dumps(request) + "\n")
        self._process.stdin.flush()
        return self._answer()

    def prepare(self, name: str) -> None:
        """Load the inputs of a case."""
        self._ask(prepare=name)

    def call(self, save: Path | None = None) -> float:
        """Run the case's call once and return its wall time in seconds."""
        wall: float = self._ask(call=str(save) if save else None)["wall"]
        return wall

    def close(self) -> None:
        """End the process."""
        assert self._process.stdin is not None
        self._process.stdin.close()
        self._process.wait()


def check_same_results(name: str, saved: dict[str, Path]) -> None:
    """Compare what the two libraries returned, by the rules of the golden cases.

    :param name: Name of the case.
    :param saved: The file each library's results were written to.
    :raises AssertionError: When they differ.
    """
    parts = read_result(name, None)
    rocs = name == "pdist-rocs"
    with np.load(saved["oecluster"]) as expected, np.load(saved["vallis"]) as actual:
        for part_name, part in parts.items():
            message = f"{name}: {part_name}"
            if part.exact:
                np.testing.assert_array_equal(
                    actual[part_name], expected[part_name], err_msg=message, strict=True
                )
            else:
                np.testing.assert_allclose(
                    actual[part_name],
                    expected[part_name],
                    rtol=0 if rocs else golden_cases.RELATIVE_TOLERANCE,
                    atol=golden_cases.ROCS_TOLERANCE if rocs else 0,
                    err_msg=message,
                )


def measure(workers: list[Worker], name: str, runs: int) -> dict[str, Any]:
    """Time ``runs`` calls of a prepared case in each library, in turn, after a discarded one."""
    load = os.getloadavg()[0]
    with tempfile.TemporaryDirectory() as directory:
        saved = {worker.library: Path(directory) / f"{worker.library}.npz" for worker in workers}
        for worker in workers:
            worker.call(save=saved[worker.library])
        check_same_results(name, saved)
    walls: dict[str, list[float]] = {worker.library: [] for worker in workers}
    for _ in range(runs):
        for worker in workers:
            walls[worker.library].append(worker.call())
    medians = {library: float(np.median(times)) for library, times in walls.items()}
    return {
        "case": name,
        "items": CASES[name].items,
        "runs": runs,
        "load_average": round(load, 1),
        "ratio": round(medians["vallis"] / medians["oecluster"], 4),
        "median_s": {library: round(median, 4) for library, median in medians.items()},
        "wall_s": {library: [round(w, 4) for w in times] for library, times in walls.items()},
    }


def main() -> None:
    """Run the command line."""
    parser = argparse.ArgumentParser(description=__doc__.partition("\n")[0])
    parser.add_argument("--oecluster", type=Path, help="interpreter that has oecluster 5.30.0")
    parser.add_argument("--vallis", type=Path, help="interpreter that has vallis-chem")
    parser.add_argument(
        "--case", choices=tuple(CASES), action="append", help="repeatable; every case by default"
    )
    parser.add_argument("--runs", type=int, default=7, help="timed calls, after a discarded one")
    parser.add_argument(
        "--sdf", type=Path, required=True, help="SD file with at least 30,000 molecules"
    )
    parser.add_argument("--worker", choices=("oecluster", "vallis"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        work(args.worker, args.sdf)
        return
    if args.oecluster is None or args.vallis is None:
        parser.error("--oecluster and --vallis are required")
    if args.runs < 1:
        parser.error("--runs must be at least 1")

    workers = [
        Worker("oecluster", args.oecluster, args.sdf),
        Worker("vallis", args.vallis, args.sdf),
    ]
    versions = {worker.library: worker.version for worker in workers}
    print(json.dumps({"versions": versions, "threads": THREADS}), flush=True)
    for name in args.case or CASES:
        for worker in workers:
            worker.prepare(name)
        line = measure(workers, name, args.runs)
        print(json.dumps(line), flush=True)
        if args.runs < REPEAT_RUNS and REPEAT_ABOVE < line["ratio"] <= REPEAT_UP_TO:
            print(json.dumps(measure(workers, name, REPEAT_RUNS)), flush=True)
    for worker in workers:
        worker.close()


if __name__ == "__main__":
    main()
