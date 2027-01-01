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
import json
import platform
import sys
from collections import Counter
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
import oecluster  # type: ignore[import-not-found]
import oefp  # type: ignore[import-not-found]
from openeye import oechem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "python"))

from cluster import golden_cases, golden_coverage
from cluster.golden_coverage import Exemption

NUM_MOLECULES = 500
NUM_CONFORMER_MOLECULES = 40
MAX_CONFORMERS = 5

# The saved matrices only need to be large enough to tell rows and columns apart.
MATRIX_ROWS = slice(0, 20)
CROSS_ROWS = slice(0, 8)
CROSS_COLUMNS = slice(20, 32)


class OeclusterApi(golden_cases.Api):
    """The cases' calls, made to oecluster 5.30.0 under its own names."""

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

    def report(self, result: Any, items: Any, **options: Any) -> Any:
        return oecluster.cluster_report(result, items, **options)

    def isim_report(self, result: Any, batch: Any, **options: Any) -> Any:
        return oecluster.isim_report(result, batch, **options)

    def partition_agreement(self, a: Any, b: Any, **options: Any) -> Any:
        return oecluster.partition_agreement(a, b, **options)

    def sar_coherence(self, result: Any, activity: Any, **options: Any) -> Any:
        return oecluster.sar_coherence(result, activity, **options)

    def activity_landscape(self, items: Any, activity: Any, **options: Any) -> Any:
        return oecluster.activity_landscape(items, activity, **options)

    def modelability(self, items: Any, activity_classes: Any, **options: Any) -> Any:
        return oecluster.modelability(items, activity_classes, **options)

    def vendi_score(self, items: Any, **options: Any) -> Any:
        return oecluster.vendi_score(items, **options)

    def logdet_diversity(self, items: Any, **options: Any) -> Any:
        return oecluster.logdet_diversity(items, **options)

    def circles(self, items: Any, **options: Any) -> Any:
        return oecluster.circles(items, **options)

    def maxmin_select(self, items: Any, **options: Any) -> Any:
        return oecluster.maxmin_select(items, **options)

    def spec(self, algorithm: str, **options: Any) -> Any:
        return oecluster.ClusteringSpec(algorithm, **options)

    def stability(self, spec: Any, items: Any, **options: Any) -> Any:
        return oecluster.cluster_stability(spec, items, **options)

    def consensus(self, ensemble: Any, **options: Any) -> Any:
        return oecluster.consensus(ensemble, **options)

    def select_parameter(
        self, spec: Any, items: Any, parameter: str, values: Any, **options: Any
    ) -> Any:
        return oecluster.select_parameter(spec, items, parameter, values, **options)


def is_result(value: Any) -> bool:
    """Tell whether oecluster or oefp computed ``value``, so that the cases must read it."""
    package = type(value).__module__.partition(".")[0]
    # A spec only holds the options of a call, and a storage backend the buffer of a matrix.
    held = (oecluster.ClusteringSpec, oecluster.DenseStorage, oefp.FingerprintSpec)
    return package in ("oecluster", "oefp") and not isinstance(value, held)


_PROBE = ("probe_violations", "probe_sampled")


def _pair_count(matrix: Any) -> int:
    return int(matrix.num_samples * (matrix.num_samples - 1) // 2)


# What the cases need not read, each with a condition that the generator checks on every result.
EXEMPTIONS = (
    *golden_coverage.clustering_exemptions(oecluster.ClusteringResult),
    Exemption(
        oecluster.BitBirchResult,
        ("cluster_sizes",),
        "they count the items of each label",
        lambda result: list(result.cluster_sizes) == np.bincount(result.labels).tolist(),
    ),
    Exemption(
        oecluster.SymmetricDistanceMatrix,
        ("num_pairs", "num_samples", "shape"),
        "they follow from the number of distances",
        lambda matrix: (
            matrix.condensed.shape == (matrix.num_pairs,) == (_pair_count(matrix),)
            and matrix.shape == (matrix.num_samples, matrix.num_samples)
        ),
    ),
    Exemption(
        oecluster.SymmetricDistanceMatrix,
        ("sparse", "storage"),
        "they are other forms of the distances",
        lambda matrix: (
            np.array_equal(matrix.sparse.toarray(), np.triu(matrix.squareform()))
            and matrix.storage._data_ptr() == matrix.condensed.ctypes.data
        ),
    ),
    Exemption(
        oecluster.SymmetricDistanceMatrix,
        ("is_distance", "metric_capabilities", "probe_violations", "probe_sampled"),
        "they are entries of the facts",
        lambda matrix: (
            {name: getattr(matrix, name) for name in ("is_distance", *_PROBE)}.items()
            <= matrix.facts.items()
            and matrix.metric_capabilities.items() <= matrix.facts.items()
        ),
    ),
    Exemption(
        oecluster.SymmetricDistanceMatrix,
        ("params",),
        "they are options of the call, or the number of partitions that the consensus holds too",
        lambda matrix: (
            matrix.params.keys() <= {"comparison_type", "similarity", "missing", "num_partitions"}
        ),
    ),
    Exemption(
        oecluster.SymmetricDistanceMatrix,
        ("labels",),
        "they are the titles of the molecules, and a consensus has none",
        lambda matrix: (
            not matrix.labels
            if matrix.comparison_name == "consensus"
            else len(matrix.labels) == matrix.num_samples
        ),
    ),
    Exemption(
        oefp.OEFPBatch,
        ("num_bits", "popcounts", "size"),
        "they follow from the words",
        lambda batch: (
            batch.words.shape == (batch.size, batch.num_bits // 64)
            and np.array_equal(batch.popcounts, np.bitwise_count(batch.words).sum(axis=1))
        ),
    ),
    Exemption(
        oefp.OEFPBatch,
        ("spec",),
        "it names the fingerprint that the cases ask for",
        lambda batch: batch.spec.source_type == "Morgan",
    ),
    Exemption(
        oecluster.ClusterReport,
        ("records",),
        "they are empty because the call did not ask for them",
        lambda report: not report.records and not report.requested.per_cluster_records,
    ),
    Exemption(
        oecluster.ParameterSelection,
        ("winner",),
        "it is the row that winner_index names",
        lambda selection: selection.winner is selection.rows[selection.winner_index],
    ),
    Exemption(
        oecluster.ParameterSelection,
        ("spec",),
        "it is an argument of the call",
        lambda selection: isinstance(selection.spec, oecluster.ClusteringSpec),
    ),
    Exemption(
        oecluster.ClusterStability,
        ("spec",),
        "it is an argument of the call",
        lambda stability: isinstance(stability.spec, oecluster.ClusteringSpec),
    ),
    Exemption(
        oecluster.ConsensusResult,
        ("spec",),
        "it is an argument of the call, given exactly where there is no threshold",
        lambda consensus: (consensus.spec is None) == (consensus.threshold is not None),
    ),
)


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


def check_members(name: str, labels: np.ndarray, members: np.ndarray) -> None:
    """Refuse a consensus whose clusters are not those of its labels.

    The exemption of ``num_clusters`` checks this for the other clusterings, whose cases do not
    record that number.

    :param name: Name of the case with the labels.
    :param labels: Its labels, negative for noise.
    :param members: The members in cluster order.
    :raises ValueError: When the two disagree.
    """
    if not np.array_equal(labels[members], np.sort(labels[labels >= 0])):
        raise ValueError(f"{name}: the clusters are not those of the labels")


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
    :raises ValueError: When a result holds a number that no case records.
    """
    api = golden_coverage.RecordedApi(OeclusterApi(), is_result, EXEMPTIONS)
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
    for name in results:
        if name.endswith(".labels"):
            check_members(name, results[name], results[name.removesuffix("labels") + "members"])
    if unread := api.unread():
        raise ValueError("no case records\n" + "\n".join(unread))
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
