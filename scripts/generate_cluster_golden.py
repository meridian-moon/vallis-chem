#!/usr/bin/env python3
"""Record what oecluster 5.30.0 computes, for the comparison with vallis-chem.

Runs in an environment that has oecluster 5.30.0 and oefp 0.3.0, not vallis-chem's own::

    <oecluster-env>/bin/python scripts/generate_cluster_golden.py golden --output <directory>
    <oecluster-env>/bin/python scripts/generate_cluster_golden.py compare <directory> \\
        tests/data/cluster

``golden`` runs the cases of ``tests/python/cluster/golden_cases.py`` on the inputs committed in
``tests/data/cluster``, and ``compare`` checks that two such directories hold the same results.
``inputs`` made those inputs, once, from the ``examples/assets/Bender.csv`` of oecluster. OMEGA
need not give the same conformers in another release, so do not make them again.
"""

from __future__ import annotations

import argparse
import csv
import functools
import json
import platform
import sys
from collections import Counter
from collections.abc import Callable, Iterator
from importlib.metadata import version
from numbers import Real
from pathlib import Path
from typing import Any

import numpy as np
import oecluster  # type: ignore[import-not-found]
import oefp  # type: ignore[import-not-found]
from openeye import oechem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "python"))

from cluster import golden_cases

NUM_MOLECULES = 500
NUM_CONFORMER_MOLECULES = 40
MAX_CONFORMERS = 5

# The saved matrices only need to be large enough to tell rows and columns apart.
MATRIX_ROWS = slice(0, 20)
CROSS_ROWS = slice(0, 8)
CROSS_COLUMNS = slice(20, 32)

# The selected row of a sweep, which ``rows`` holds as well.
REPEATED = frozenset({"select_parameter.winner"})


def _is_oecluster(value: Any) -> bool:
    return type(value).__module__.partition(".")[0] == "oecluster"


def _is_table(value: Any) -> bool:
    return isinstance(value, (list, tuple)) and bool(value) and _is_oecluster(value[0])


def _holds_numbers(value: Any) -> bool:
    if isinstance(value, np.ndarray):
        return value.dtype.kind in "iuf"
    if isinstance(value, (list, tuple)):
        return any(_holds_numbers(item) for item in value)
    return isinstance(value, Real) and not isinstance(value, bool)


def numeric_paths(result: Any, path: str) -> Iterator[str]:
    """List the public attributes of a score's result that hold numbers.

    A row of a table and a report inside a result are searched as well. A clustering or a matrix
    inside one is a single entry, because other cases compare what those hold.

    :param result: What a score function of oecluster returned.
    :param path: Name of the function, the first component of every path.
    :returns: Dotted paths; the rows of a table share theirs.
    """
    # The reports serve their scalars from ``__getattr__``, so dir() shows only the private copies.
    for name in sorted({name.removeprefix("_") for name in dir(result)}):
        if name.startswith("_") or not hasattr(result, name):
            continue
        value = getattr(result, name)
        inner = f"{path}.{name}"
        if callable(value) or inner in REPEATED:
            continue
        if isinstance(value, (oecluster.ClusteringResult, oecluster.DistanceMatrix)):
            yield inner
        elif _is_table(value):
            for row in value:
                yield from numeric_paths(row, inner)
        elif _is_oecluster(value):
            yield from numeric_paths(value, inner)
        elif _holds_numbers(value):
            yield inner


class RecordedResult:
    """A score's result that notes which attributes the cases read from it.

    :ivar wrapped: The result itself.
    """

    def __init__(self, wrapped: Any, path: str, reads: set[str]) -> None:
        self.wrapped = wrapped
        self._path = path
        self._reads = reads

    def __getattr__(self, name: str) -> Any:
        value = getattr(self.wrapped, name)
        path = f"{self._path}.{name}"
        self._reads.add(path)
        if _is_table(value):
            return [RecordedResult(row, path, self._reads) for row in value]
        return RecordedResult(value, path, self._reads) if _is_oecluster(value) else value


def _score(method: Callable[..., Any]) -> Callable[..., Any]:
    """Let an :class:`OeclusterApi` compare the numbers a score holds with those the cases read."""

    @functools.wraps(method)
    def call(self: OeclusterApi, *args: Any, **options: Any) -> RecordedResult:
        result = method(self, *args, **options)
        self.numbers.update(numeric_paths(result, method.__name__))
        return RecordedResult(result, method.__name__, self.reads)

    return call


class OeclusterApi(golden_cases.Api):
    """The cases' calls, made to oecluster 5.30.0 under its own names.

    :ivar numbers: Path of every number in the scores returned so far.
    :ivar reads: Path of every attribute the cases have read from them.
    """

    def __init__(self) -> None:
        self.numbers: set[str] = set()
        self.reads: set[str] = set()

    def morgan_batch(self, mols: Any, *, radius: int, num_bits: int) -> Any:
        generator = oefp.MorganGenerator(radius=radius, num_bits=num_bits)
        return oefp.OEFPBatch.from_fingerprints([generator.fingerprint(mol) for mol in mols])

    def pdist(self, items: Any, comparison: str, **options: Any) -> Any:
        if options.get("fp_type") == "topological_torsion":
            options["fp_type"] = "topological_torsions"
        if "num_bits" in options:
            options["numbits"] = options.pop("num_bits")
        return oecluster.pdist(items, comparison, **options)

    def butina(self, items: Any, **options: Any) -> Any:
        return oecluster.butina(items, **options)

    def dbscan(self, items: Any, **options: Any) -> Any:
        return oecluster.dbscan(items, **options)

    def hdbscan(self, items: Any, **options: Any) -> Any:
        return oecluster.hdbscan(items, **options)

    def agglomerative(self, items: Any, **options: Any) -> Any:
        return oecluster.agglomerative(items, **options)

    def k_medoids(self, items: Any, **options: Any) -> Any:
        return oecluster.k_medoids(items, **options)

    def sphere_exclusion(self, items: Any, **options: Any) -> Any:
        return oecluster.sphere_exclusion(items, **options)

    def jarvis_patrick(self, items: Any, **options: Any) -> Any:
        return oecluster.jarvis_patrick(items, **options)

    def leiden(self, items: Any, **options: Any) -> Any:
        return oecluster.leiden(items, **options)

    def bitbirch(self, batch: Any, **options: Any) -> Any:
        return oecluster.bitbirch(batch, **options)

    def bitbirch_recluster(self, batch: Any, **options: Any) -> Any:
        return oecluster.bitbirch_recluster(batch, **options)

    def bitbirch_refine(self, batch: Any, **options: Any) -> Any:
        return oecluster.bitbirch_refine(batch, **options)

    def murcko(self, mols: Any, **options: Any) -> Any:
        return oecluster.murcko(mols, **options)

    @_score
    def report(self, result: Any, items: Any, **options: Any) -> Any:
        return oecluster.cluster_report(result, items, **options)

    @_score
    def isim_report(self, result: Any, batch: Any, **options: Any) -> Any:
        return oecluster.isim_report(result, batch, **options)

    @_score
    def partition_agreement(self, a: Any, b: Any, **options: Any) -> Any:
        return oecluster.partition_agreement(a, b, **options)

    @_score
    def sar_coherence(self, result: Any, activity: Any, **options: Any) -> Any:
        return oecluster.sar_coherence(result, activity, **options)

    @_score
    def activity_landscape(self, items: Any, activity: Any, **options: Any) -> Any:
        return oecluster.activity_landscape(items, activity, **options)

    @_score
    def modelability(self, items: Any, activity_classes: Any, **options: Any) -> Any:
        return oecluster.modelability(items, activity_classes, **options)

    @_score
    def vendi_score(self, items: Any, **options: Any) -> Any:
        return oecluster.vendi_score(items, **options)

    @_score
    def logdet_diversity(self, items: Any, **options: Any) -> Any:
        return oecluster.logdet_diversity(items, **options)

    @_score
    def circles(self, items: Any, **options: Any) -> Any:
        return oecluster.circles(items, **options)

    @_score
    def maxmin_select(self, items: Any, **options: Any) -> Any:
        return oecluster.maxmin_select(items, **options)

    def spec(self, algorithm: str, **options: Any) -> Any:
        return oecluster.ClusteringSpec(algorithm, **options)

    @_score
    def stability(self, spec: Any, items: Any, **options: Any) -> Any:
        return oecluster.cluster_stability(spec, items, **options)

    @_score
    def consensus(self, ensemble: Any, **options: Any) -> Any:
        if isinstance(ensemble, RecordedResult):
            ensemble = ensemble.wrapped
        return oecluster.consensus(ensemble, **options)

    @_score
    def select_parameter(
        self, spec: Any, items: Any, parameter: str, values: Any, **options: Any
    ) -> Any:
        return oecluster.select_parameter(spec, items, parameter, values, **options)


def write_inputs(bender: Path, output: Path) -> None:
    """Write the molecules, their activities and the conformers.

    :param bender: oecluster's ``examples/assets/Bender.csv``.
    :param output: Directory that receives the three files.
    :raises RuntimeError: When OMEGA cannot build conformers for a molecule.
    """
    from openeye import oeomega

    rows = []
    with bender.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            mol = oechem.OEMol()
            if oechem.OESmilesToMol(mol, row["Molecule"]):
                mol.SetTitle(row["Title"])
                rows.append((row, mol))
            if len(rows) == NUM_MOLECULES:
                break
    (output / "molecules.smi").write_text(
        "".join(f"{row['Molecule']} {row['Title']}\n" for row, _ in rows), encoding="utf-8"
    )
    (output / "activities.csv").write_text(
        "title,pIC50\n" + "".join(f"{row['Title']},{row['pIC50']}\n" for row, _ in rows),
        encoding="utf-8",
    )

    options = oeomega.OEOmegaOptions()
    options.SetMaxConfs(MAX_CONFORMERS)
    # The SMILES leave most stereocentres open; OMEGA then picks one form.
    options.SetStrictStereo(False)
    omega = oeomega.OEOmega(options)
    stream = oechem.oemolostream(str(output / "conformers.sdf"))
    for row, mol in rows[:NUM_CONFORMER_MOLECULES]:
        code = omega.Build(mol)
        if code != oeomega.OEOmegaReturnCode_Success:
            raise RuntimeError(f"{row['Title']}: {oeomega.OEGetOmegaError(code)}")
        oechem.OEWriteMolecule(stream, mol)
    stream.close()


def check_clustering(name: str, labels: np.ndarray) -> None:
    """Refuse a clustering that would match another library's by being trivial.

    :param name: Name of the case.
    :param labels: Its labels, negative for noise.
    :raises ValueError: When fewer than two clusters have more than one member.
    """
    sizes = Counter(labels[labels >= 0].tolist()).values()
    if sum(size > 1 for size in sizes) < 2:
        raise ValueError(f"{name} is trivial: cluster sizes {sorted(sizes, reverse=True)[:10]}")


def write_matrices(output: Path) -> dict[str, dict[str, Any]]:
    """Save one matrix of each kind with oecluster's own writers.

    :param output: Directory that receives the three files.
    :returns: What each file must read back as, by file name.
    """
    mols = golden_cases.molecules()
    options = {"num_threads": golden_cases.THREADS}

    symmetric = oecluster.pdist(mols[MATRIX_ROWS], "fingerprint", **options)
    symmetric.to_file(str(output / "matrix_5_30_0.npz"))
    cross = oecluster.cdist(mols[CROSS_ROWS], mols[CROSS_COLUMNS], "fingerprint", **options)
    cross.to_file(str(output / "matrix_5_30_0_cross.npz"))
    mapped_path = output / "matrix_5_30_0.mmap"
    mapped = oecluster.pdist(mols[MATRIX_ROWS], "fingerprint", output=str(mapped_path), **options)
    return {
        "matrix_5_30_0.npz": {
            "comparison_name": symmetric.comparison_name,
            "num_samples": symmetric.num_samples,
            "values": symmetric.condensed.tolist(),
            "labels": list(symmetric.labels),
            "params": symmetric.params,
            "facts": symmetric.facts,
        },
        "matrix_5_30_0_cross.npz": {
            "comparison_name": cross.comparison_name,
            "matrix": cross.matrix.tolist(),
            "labels_a": list(cross.labels_a),
            "labels_b": list(cross.labels_b),
            "params": cross.params,
            "facts": cross.facts,
        },
        # The file holds nothing but the distances, so a reader has to know the item count.
        "matrix_5_30_0.mmap": {
            "num_samples": mapped.num_samples,
            "values": mapped.condensed.tolist(),
        },
    }


def write_golden(output: Path) -> None:
    """Run every case and write ``golden.npz``, ``golden.json`` and the saved matrices.

    :param output: Directory that receives the files.
    :raises ValueError: When a score holds a number that no case records.
    """
    api = OeclusterApi()
    results = {}
    cases = {}
    for name, case in golden_cases.CASES.items():
        array = case(api)
        if name.startswith("labels.") or name.endswith(".labels"):
            check_clustering(name, array)
        results[name] = array
        cases[name] = {
            **golden_cases.describe(name),
            "shape": list(array.shape),
            "dtype": str(array.dtype),
        }
    if unread := sorted(api.numbers - api.reads):
        raise ValueError(f"no case records {', '.join(unread)}")
    golden_cases.save_golden(output / "golden.npz", results)
    record = {
        "versions": {
            "oecluster": oecluster.__version__,
            "oefp": oefp.__version__,
            "openeye-toolkits": version("openeye-toolkits"),
            "numpy": np.__version__,
            "python": platform.python_version(),
            "platform": f"{platform.system()} {platform.machine()}",
        },
        "inputs": {
            "molecules": len(golden_cases.molecules()),
            "conformers": [mol.NumConfs() for mol in golden_cases.conformers()],
        },
        "cases": cases,
        "matrices": write_matrices(output),
    }
    (output / "golden.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(f"{len(cases)} cases written to {output}")


def compare_directories(first: Path, second: Path) -> int:
    """Check that two runs of ``golden`` stored the same bits.

    :param first: Directory of one run.
    :param second: Directory of the other.
    :returns: The exit status: 0 when they agree.
    """
    problems = []
    for name in ("golden.npz", "matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"):
        with np.load(first / name) as a, np.load(second / name) as b:
            problems += [f"{name}: only one has {key}" for key in set(a.files) ^ set(b.files)]
            shared = [key for key in a.files if key in b.files]
            for key in shared:
                x, y = a[key], b[key]
                if (x.dtype, x.shape, x.tobytes()) != (y.dtype, y.shape, y.tobytes()):
                    problems.append(f"{name}: {key} differs")
            print(f"{name}: {len(shared)} arrays compared")
    for name in ("golden.json", "matrix_5_30_0.mmap"):
        if (first / name).read_bytes() != (second / name).read_bytes():
            problems.append(f"{name} differs")
    print("\n".join(problems) if problems else "identical")
    return 1 if problems else 0


def main() -> int:
    """Run the command line."""
    parser = argparse.ArgumentParser(description=__doc__.partition("\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    inputs = commands.add_parser("inputs", help="make the committed input files")
    inputs.add_argument("--bender", type=Path, required=True, help="oecluster's Bender.csv")
    inputs.add_argument("--output", type=Path, required=True)
    golden = commands.add_parser("golden", help="run the cases and store their results")
    golden.add_argument("--output", type=Path, required=True)
    compare = commands.add_parser("compare", help="compare the results of two runs")
    compare.add_argument("first", type=Path)
    compare.add_argument("second", type=Path)
    args = parser.parse_args()

    if args.command == "compare":
        return compare_directories(args.first, args.second)
    if oecluster.__version__ != "5.30.0":
        parser.error(f"needs oecluster 5.30.0, found {oecluster.__version__}")
    args.output.mkdir(parents=True, exist_ok=True)
    if args.command == "inputs":
        write_inputs(args.bender, args.output)
    else:
        write_golden(args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
