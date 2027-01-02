"""The calls whose results are compared with oecluster 5.30.0, and the rule for comparing them.

``scripts/generate_cluster_golden.py`` runs :data:`CASES` through oecluster and stores the
results in ``tests/data/cluster``. The same cases then run through vallis-chem, and
:func:`compare` decides whether the two agree. This module imports neither library, so that it
loads in both environments.
"""

from __future__ import annotations

import csv
import functools
import hashlib
import platform
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from operator import attrgetter
from pathlib import Path
from typing import Any, NamedTuple, Protocol

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data" / "cluster"

# Every distance is written to its own slot, so its value does not depend on the thread count.
DISTANCE_THREADS = 8
# Sums can depend on the order in which threads finish, so everything else runs on one thread.
THREADS = 1

RELATIVE_TOLERANCE = 1e-12
# Overlay scores are single precision on a scale of 0 to 2, so this one is an absolute difference.
# It covers the OEShape build, not the port: vallis-chem and oecluster give bit-identical ROCS
# distances on the same OpenEye libraries, but the builds inside one openeye-toolkits release
# differ. In 2026.1.0 on macOS arm64 the cp311, cp312 and cp314 wheels reproduce golden.npz
# exactly, while the cp313 wheel's liboeshape moves 2 to 6 of the 780 values per score type, by
# at most 1.7e-3 (combo). Each run is deterministic: no change across runs or thread counts. A
# port defect moves hundreds of values by more than this tolerance (hydrogens left out of the
# prep, another color force field, one overlay orientation instead of the better of two).
ROCS_TOLERANCE = 5e-3

# golden.npz was recorded on macOS on arm64. Other compilers, math libraries and processors round
# floats differently, so an exact float case gets RELATIVE_TOLERANCE there, and a value that is
# zero but for rounding gets an absolute one.
RECORDED_HERE = (platform.system(), platform.machine()) == ("Darwin", "arm64")
NOISE_ELSEWHERE = 1e-12
# OpenEye's overlay optimizer ends at another score for about one pair in a hundred; the largest
# difference seen on Linux was 0.0053.
ROCS_TOLERANCE_ELSEWHERE = 1e-2

# An exact float array longer than this is stored as a digest and this many of its values.
SAMPLE_SIZE = 1000


# --- The calls ----------------------------------------------------------------


class Api(Protocol):
    """The calls the cases make, under vallis-chem's names.

    Arguments, options and the attributes of the returned objects are those of
    ``vallis.chem.distance`` and ``vallis.chem.cluster``. A subclass overrides every method; one
    it leaves out raises :class:`NotImplementedError`.
    """

    # Matrices and clusterings that several cases start from are cached per instance.
    def __hash__(self) -> int:
        return object.__hash__(self)

    def _missing(self, name: str) -> NotImplementedError:
        return NotImplementedError(f"{type(self).__name__}.{name} is not ported yet")

    def morgan_batch(self, mols: Sequence[Any], *, radius: int, num_bits: int) -> Any:
        """Return the binary Morgan fingerprints of ``mols`` as one batch."""
        raise self._missing("morgan_batch")

    def pdist(self, items: Sequence[Any], comparison: str, **options: Any) -> Any:
        """``distance.pdist``."""
        raise self._missing("pdist")

    def butina(self, items: Any, **options: Any) -> Any:
        """``cluster.butina``."""
        raise self._missing("butina")

    def dbscan(self, items: Any, **options: Any) -> Any:
        """``cluster.dbscan``."""
        raise self._missing("dbscan")

    def hdbscan(self, items: Any, **options: Any) -> Any:
        """``cluster.hdbscan``."""
        raise self._missing("hdbscan")

    def agglomerative(self, items: Any, **options: Any) -> Any:
        """``cluster.agglomerative``."""
        raise self._missing("agglomerative")

    def k_medoids(self, items: Any, **options: Any) -> Any:
        """``cluster.k_medoids``."""
        raise self._missing("k_medoids")

    def sphere_exclusion(self, items: Any, **options: Any) -> Any:
        """``cluster.sphere_exclusion``."""
        raise self._missing("sphere_exclusion")

    def jarvis_patrick(self, items: Any, **options: Any) -> Any:
        """``cluster.jarvis_patrick``."""
        raise self._missing("jarvis_patrick")

    def leiden(self, items: Any, **options: Any) -> Any:
        """``cluster.leiden``."""
        raise self._missing("leiden")

    def bitbirch(self, batch: Any, **options: Any) -> Any:
        """``cluster.bitbirch``."""
        raise self._missing("bitbirch")

    def bitbirch_recluster(self, batch: Any, **options: Any) -> Any:
        """``cluster.bitbirch_recluster``."""
        raise self._missing("bitbirch_recluster")

    def bitbirch_refine(self, batch: Any, **options: Any) -> Any:
        """``cluster.bitbirch_refine``."""
        raise self._missing("bitbirch_refine")

    def murcko(self, mols: Sequence[Any], **options: Any) -> Any:
        """``cluster.murcko``."""
        raise self._missing("murcko")

    def report(self, result: Any, items: Any, **options: Any) -> Any:
        """``cluster.report``."""
        raise self._missing("report")

    def isim_report(self, result: Any, batch: Any, **options: Any) -> Any:
        """``cluster.isim_report``."""
        raise self._missing("isim_report")

    def partition_agreement(self, a: Any, b: Any, **options: Any) -> Any:
        """``cluster.partition_agreement``."""
        raise self._missing("partition_agreement")

    def sar_coherence(self, result: Any, activity: Any, **options: Any) -> Any:
        """``cluster.sar_coherence``."""
        raise self._missing("sar_coherence")

    def activity_landscape(self, items: Any, activity: Any, **options: Any) -> Any:
        """``cluster.activity_landscape``."""
        raise self._missing("activity_landscape")

    def modelability(self, items: Any, activity_classes: Sequence[str], **options: Any) -> Any:
        """``cluster.modelability``."""
        raise self._missing("modelability")

    def vendi_score(self, items: Any, **options: Any) -> Any:
        """``cluster.vendi_score``."""
        raise self._missing("vendi_score")

    def logdet_diversity(self, items: Any, **options: Any) -> Any:
        """``cluster.logdet_diversity``."""
        raise self._missing("logdet_diversity")

    def circles(self, items: Any, **options: Any) -> Any:
        """``cluster.circles``."""
        raise self._missing("circles")

    def maxmin_select(self, items: Any, **options: Any) -> Any:
        """``cluster.maxmin_select``."""
        raise self._missing("maxmin_select")

    def spec(self, algorithm: str, **options: Any) -> Any:
        """``cluster.Spec``."""
        raise self._missing("spec")

    def stability(self, spec: Any, items: Any, **options: Any) -> Any:
        """``cluster.stability``."""
        raise self._missing("stability")

    def consensus(self, ensemble: Any, **options: Any) -> Any:
        """``cluster.consensus``."""
        raise self._missing("consensus")

    def select_parameter(
        self, spec: Any, items: Any, parameter: str, values: Sequence[float], **options: Any
    ) -> Any:
        """``cluster.select_parameter``."""
        raise self._missing("select_parameter")


class VallisApi(Api):
    """The cases' calls, made to vallis-chem.

    The packages are imported on first use, so that this module still loads where vallis-chem
    is not installed, as in the generator's environment.
    """

    @staticmethod
    def _distance() -> Any:
        from vallis.chem import distance

        return distance

    @staticmethod
    def _cluster() -> Any:
        from vallis.chem import cluster

        return cluster

    def morgan_batch(self, mols: Sequence[Any], *, radius: int, num_bits: int) -> Any:
        from vallis.chem import fingerprint

        # One fingerprint at a time, as the generator builds oefp's batch.
        generator = fingerprint.MorganGenerator(radius=radius, num_bits=num_bits)
        return fingerprint.Batch.from_fingerprints([generator.fingerprint(mol) for mol in mols])

    def pdist(self, items: Sequence[Any], comparison: str, **options: Any) -> Any:
        return self._distance().pdist(items, comparison, **options)

    def butina(self, items: Any, **options: Any) -> Any:
        return self._cluster().butina(items, **options)

    def dbscan(self, items: Any, **options: Any) -> Any:
        return self._cluster().dbscan(items, **options)

    def hdbscan(self, items: Any, **options: Any) -> Any:
        return self._cluster().hdbscan(items, **options)

    def agglomerative(self, items: Any, **options: Any) -> Any:
        return self._cluster().agglomerative(items, **options)

    def k_medoids(self, items: Any, **options: Any) -> Any:
        return self._cluster().k_medoids(items, **options)

    def sphere_exclusion(self, items: Any, **options: Any) -> Any:
        return self._cluster().sphere_exclusion(items, **options)

    def jarvis_patrick(self, items: Any, **options: Any) -> Any:
        return self._cluster().jarvis_patrick(items, **options)

    def leiden(self, items: Any, **options: Any) -> Any:
        return self._cluster().leiden(items, **options)

    def bitbirch(self, batch: Any, **options: Any) -> Any:
        return self._cluster().bitbirch(batch, **options)

    def bitbirch_recluster(self, batch: Any, **options: Any) -> Any:
        return self._cluster().bitbirch_recluster(batch, **options)

    def bitbirch_refine(self, batch: Any, **options: Any) -> Any:
        return self._cluster().bitbirch_refine(batch, **options)

    def murcko(self, mols: Sequence[Any], **options: Any) -> Any:
        return self._cluster().murcko(mols, **options)

    def report(self, result: Any, items: Any, **options: Any) -> Any:
        return self._cluster().report(result, items, **options)

    def isim_report(self, result: Any, batch: Any, **options: Any) -> Any:
        return self._cluster().isim_report(result, batch, **options)

    def partition_agreement(self, a: Any, b: Any, **options: Any) -> Any:
        return self._cluster().partition_agreement(a, b, **options)

    def sar_coherence(self, result: Any, activity: Any, **options: Any) -> Any:
        return self._cluster().sar_coherence(result, activity, **options)

    def activity_landscape(self, items: Any, activity: Any, **options: Any) -> Any:
        return self._cluster().activity_landscape(items, activity, **options)

    def modelability(self, items: Any, activity_classes: Sequence[str], **options: Any) -> Any:
        return self._cluster().modelability(items, activity_classes, **options)

    def vendi_score(self, items: Any, **options: Any) -> Any:
        return self._cluster().vendi_score(items, **options)

    def logdet_diversity(self, items: Any, **options: Any) -> Any:
        return self._cluster().logdet_diversity(items, **options)

    def circles(self, items: Any, **options: Any) -> Any:
        return self._cluster().circles(items, **options)

    def maxmin_select(self, items: Any, **options: Any) -> Any:
        return self._cluster().maxmin_select(items, **options)

    def spec(self, algorithm: str, **options: Any) -> Any:
        return self._cluster().Spec(algorithm, **options)

    def stability(self, spec: Any, items: Any, **options: Any) -> Any:
        return self._cluster().stability(spec, items, **options)

    def consensus(self, ensemble: Any, **options: Any) -> Any:
        return self._cluster().consensus(ensemble, **options)

    def select_parameter(
        self, spec: Any, items: Any, parameter: str, values: Sequence[float], **options: Any
    ) -> Any:
        return self._cluster().select_parameter(spec, items, parameter, values, **options)


# --- The inputs ---------------------------------------------------------------


@functools.cache
def molecules() -> list[Any]:
    """Return the 500 molecules of ``molecules.smi``, titled, as ``OEGraphMol``."""
    from openeye import oechem

    mols = []
    for line in (DATA / "molecules.smi").read_text(encoding="utf-8").splitlines():
        smiles, title = line.split(maxsplit=1)
        mol = oechem.OEGraphMol()
        if not oechem.OESmilesToMol(mol, smiles):
            raise ValueError(f"molecules.smi holds a SMILES that does not parse: {smiles}")
        mol.SetTitle(title)
        mols.append(mol)
    return mols


@functools.cache
def conformers() -> list[Any]:
    """Return the molecules of ``conformers.sdf`` as multi-conformer ``OEMol``."""
    from openeye import oechem

    stream = oechem.oemolistream()
    # The test compares titles too, so two molecules never merge into one.
    stream.SetConfTest(oechem.OEAbsoluteConfTest())
    if not stream.open(str(DATA / "conformers.sdf")):
        raise OSError("cannot open conformers.sdf")
    return [oechem.OEMol(mol) for mol in stream.GetOEMols()]


@functools.cache
def _distinct_molecules() -> list[Any]:
    return molecules()[::5]


@functools.cache
def _molecules_with_gap() -> list[Any]:
    """Return 100 molecules and, at position 10, an empty one, which has no descriptors.

    A named descriptor comparison drops it, so that a result has an excluded item to report.
    """
    from openeye import oechem

    mols = list(_distinct_molecules())
    mols.insert(10, oechem.OEGraphMol())
    return mols


@functools.cache
def activities() -> list[float]:
    """Return the pIC50 of each molecule of :func:`molecules`, in the same order."""
    with (DATA / "activities.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [row["title"] for row in rows] != [mol.GetTitle() for mol in molecules()]:
        raise ValueError("activities.csv and molecules.smi do not name the same molecules")
    return [float(row["pIC50"]) for row in rows]


ACTIVITY_CLASS_SPLIT = 6.5


def activity_classes() -> list[str]:
    """Return ``"active"`` or ``"inactive"`` for each molecule, split at 6.5."""
    return ["active" if value >= ACTIVITY_CLASS_SPLIT else "inactive" for value in activities()]


# --- Intermediate results the scores start from -------------------------------


@functools.cache
def _distances(
    api: Api, items: Callable[[], Sequence[Any]], comparison: str, **options: Any
) -> Any:
    """Call ``pdist`` once, so that a score starts from the very matrix that a case records."""
    return api.pdist(items(), comparison, num_threads=DISTANCE_THREADS, **options)


def _matrix(api: Api) -> Any:
    return _distances(api, molecules, "fingerprint", fp_type="morgan", metric="tanimoto")


def _distinct_matrix(api: Api) -> Any:
    """Return the matrix of every fifth molecule.

    The full set has pairs at distance zero, whose kernel is singular. Its smallest eigenvalue is
    then rounding noise around zero, which no relative tolerance can judge.
    """
    return _distances(api, _distinct_molecules, "fingerprint", fp_type="morgan", metric="tanimoto")


@functools.cache
def _batch(api: Api) -> Any:
    return api.morgan_batch(molecules(), radius=2, num_bits=2048)


@functools.cache
def _clustering(api: Api, algorithm: str, source: str, **options: Any) -> Any:
    """Run an algorithm once, so that a score starts from the very result that a case records."""
    items: Any
    comparison: dict[str, Any] = {}
    if source == "matrix":
        items = _matrix(api)
    elif source == "batch":
        items = _batch(api)
    else:
        items = molecules()
        if source == "comparison":
            comparison = {"comparison": "fingerprint", "fp_type": "morgan"}
        elif source == "descriptor":
            items = _molecules_with_gap()
            comparison = {"comparison": "descriptor"}
    return getattr(api, algorithm)(items, num_threads=THREADS, **comparison, **options)


def _with_noise(api: Api) -> Any:
    return _clustering(api, "dbscan", "matrix", eps=0.4, min_samples=5)


def _without_noise(api: Api) -> Any:
    return _clustering(api, "butina", "matrix", threshold=0.4)


@functools.cache
def _stability(api: Api, algorithm: str, n_clusters: int, **options: Any) -> Any:
    spec = api.spec(algorithm, n_clusters=n_clusters, num_threads=THREADS)
    return api.stability(spec, _matrix(api), num_threads=THREADS, **options)


# --- The cases ----------------------------------------------------------------


@dataclass(frozen=True)
class Case:
    """One call and how its result is compared.

    :ivar compute: Makes the call and returns an int64 or a float64 array.
    :ivar tolerance: Largest accepted difference, or ``None`` when every bit must be the same.
    :ivar absolute: Whether ``tolerance`` is an absolute difference rather than a relative one.
    :ivar threads: Number of threads of the call that produces the result.
    :ivar settings: The call's options, for the record in ``golden.json``.
    :ivar fields: Names of the entries along the array's last axis, for messages.
    """

    compute: Callable[[Api], np.ndarray]
    tolerance: float | None = None
    absolute: bool = False
    threads: int = THREADS
    settings: Mapping[str, Any] = field(default_factory=dict)
    fields: tuple[str, ...] = ()

    def __call__(self, api: Api) -> np.ndarray:
        """Run the case through ``api``."""
        return self.compute(api)


class Part(NamedTuple):
    """One array read from a result; the numbers of a result are split into several cases.

    Counts and floats are compared by different rules, so they never share an array.
    """

    read: Callable[[Any], np.ndarray]
    exact: bool
    fields: tuple[str, ...] = ()


def _attributes(source: Any, names: Sequence[str]) -> list[Any]:
    return [attrgetter(name)(source) for name in names]


def _counts(*names: str) -> Part:
    return Part(lambda result: np.array(_attributes(result, names), dtype=np.int64), True, names)


def _values(*names: str) -> Part:
    """Read floats. One the result leaves as None is stored as NaN."""
    return Part(lambda result: np.array(_attributes(result, names), dtype=np.float64), False, names)


def _row_counts(rows: str, *names: str) -> Part:
    return Part(
        lambda result: np.array(
            [_attributes(row, names) for row in getattr(result, rows)], dtype=np.int64
        ),
        True,
        names,
    )


def _row_values(rows: str, *names: str) -> Part:
    return Part(
        lambda result: np.array(
            [_attributes(row, names) for row in getattr(result, rows)], dtype=np.float64
        ),
        False,
        names,
    )


def _index_array(name: str) -> Part:
    return Part(lambda result: np.asarray(attrgetter(name)(result)).astype(np.int64), True)


def _value_array(name: str) -> Part:
    return Part(lambda result: np.array(attrgetter(name)(result), dtype=np.float64), False)


def _text(read: Callable[[Any], Sequence[str | None]]) -> Part:
    """Read strings as the SHA-256 of their lines, in four integers. None is an empty line."""

    def compute(result: Any) -> np.ndarray:
        lines = "\n".join(line or "" for line in read(result))
        words = np.frombuffer(hashlib.sha256(lines.encode()).digest(), dtype="<i8")
        return words.astype(np.int64)

    return Part(compute, True)


def _member_array(result: Any) -> np.ndarray:
    """Return the members in cluster order, which with the labels gives back the clusters."""
    return np.concatenate(result.clusters).astype(np.int64)


def _members() -> Part:
    return Part(_member_array, True)


def _excluded() -> Part:
    """Read the positions of the dropped items; :func:`_excluded_reasons` reads the rest."""
    return Part(
        lambda result: np.array([position for position, _ in result.excluded], dtype=np.int64),
        True,
    )


def _excluded_reasons() -> Part:
    return _text(lambda result: [reason for _, reason in result.excluded])


_FACT_CODES = {
    False: 0,
    True: 1,
    "unknown": -1,
    "complete": 0,
    "nan_present": 1,
    "subset_scored": 2,
    "not_run": 0,
    "no_violations_found": 1,
    "violations_found": 2,
}
_FACTS = (
    "is_distance",
    "zero_self",
    "triangle",
    "data_integrity",
    "metric_probe",
    "probe_violations",
    "probe_sampled",
)


def _facts(matrix: str = "") -> Part:
    """Read what a matrix says about its distances, on which clustering it can depend.

    :param matrix: Name of the attribute that holds the matrix; empty for the result itself.
    """

    def read(result: Any) -> np.ndarray:
        facts = (getattr(result, matrix) if matrix else result).facts
        codes = [_FACT_CODES.get(facts[name], facts[name]) for name in _FACTS]
        return np.array(codes, dtype=np.int64)

    return Part(read, True, _FACTS)


def _one_flexible_molecule() -> Sequence[Any]:
    """Return the first molecule with five conformers, which ``rmsd`` compares pairwise."""
    return [next(mol for mol in conformers() if mol.NumConfs() == 5)]


def _distance_cases() -> dict[str, Case]:
    cases = {}

    def add(
        name: str,
        items: Callable[[], Sequence[Any]],
        comparison: str,
        *,
        tolerance: float | None,
        absolute: bool = False,
        **options: Any,
    ) -> None:
        """Add one case for the distances and one for what the matrix says about them."""
        condensed = _value_array("condensed")
        facts = _facts()
        case = Case(
            lambda api: condensed.read(_distances(api, items, comparison, **options)),
            tolerance=tolerance,
            absolute=absolute,
            threads=DISTANCE_THREADS,
            settings={"comparison": comparison, **options},
        )
        cases[f"distance.{name}"] = case
        cases[f"distance.{name}.facts"] = Case(
            lambda api: facts.read(_distances(api, items, comparison, **options)),
            threads=case.threads,
            settings=case.settings,
            fields=facts.fields,
        )

    def fingerprint(name: str, **options: Any) -> None:
        add(f"fingerprint.{name}", molecules, "fingerprint", tolerance=None, **options)

    for fp_type in (
        "morgan",
        "atom_pair",
        "topological_torsion",
        "circular",
        "tree",
        "path",
        "maccs",
    ):
        fingerprint(f"{fp_type}.binary.tanimoto", fp_type=fp_type, metric="tanimoto")
    fingerprint("morgan.sparse.tanimoto", fp_type="morgan", storage="sparse", metric="tanimoto")
    # Counted storage refuses tanimoto, a metric on bit sets, so it takes two metrics on counts.
    for metric in ("bray_curtis", "manhattan"):
        fingerprint(f"morgan.count.{metric}", fp_type="morgan", storage="count", metric=metric)
    metrics: dict[str, dict[str, Any]] = {
        "jaccard": {},
        "dice": {},
        "sokal_sneath": {},
        "matching": {},
        "rogers_tanimoto": {},
        "russell_rao": {},
        "kulsinski": {},
        "sokal_michener": {},
        "euclidean": {},
        "manhattan": {},
        "chebyshev": {},
        "hamming": {},
        "canberra": {},
        "bray_curtis": {},
        "minkowski": {"p": 3.0},
        # Tversky has no distance form, and pdist takes it only with equal weights.
        "tversky": {"tversky_alpha": 0.7, "tversky_beta": 0.7, "similarity": True},
    }
    for metric, options in metrics.items():
        fingerprint(f"morgan.binary.{metric}", fp_type="morgan", metric=metric, **options)

    descriptor_metrics: dict[str, dict[str, Any]] = {
        "euclidean": {},
        "mahalanobis": {},
        "minkowski": {"p": 3.0},
    }
    for metric, options in descriptor_metrics.items():
        add(
            f"descriptor.{metric}",
            molecules,
            "descriptor",
            tolerance=RELATIVE_TOLERANCE,
            metric=metric,
            **options,
        )
    add("mcs", molecules, "mcs", tolerance=RELATIVE_TOLERANCE)
    for score_type in ("combo_norm", "combo", "shape", "color"):
        add(
            f"rocs.{score_type}",
            conformers,
            "rocs",
            tolerance=ROCS_TOLERANCE,
            absolute=True,
            score_type=score_type,
        )
    add("rmsd", _one_flexible_molecule, "rmsd", tolerance=RELATIVE_TOLERANCE)
    # The matrix that the Vendi and log-determinant scores start from.
    add(
        "fingerprint.every_fifth",
        _distinct_molecules,
        "fingerprint",
        tolerance=None,
        fp_type="morgan",
        metric="tanimoto",
    )
    return cases


# At least two settings per algorithm. On the 500 molecules each gives several clusters of
# several members, which generate_cluster_golden.py checks.
_MATRIX_ALGORITHMS: dict[str, tuple[dict[str, Any], ...]] = {
    "butina": ({"threshold": 0.4}, {"threshold": 0.6, "reordering": True}),
    "dbscan": ({"eps": 0.4, "min_samples": 5}, {"eps": 0.3, "min_samples": 3}),
    "hdbscan": (
        {"min_cluster_size": 5},
        {"min_cluster_size": 8, "min_samples": 2, "cluster_selection_method": "leaf"},
    ),
    "k_medoids": (
        {"n_clusters": 6},
        {"n_clusters": 20},
        # Stops before it converges.
        {"n_clusters": 20, "max_iterations": 1},
    ),
    "sphere_exclusion": (
        {"threshold": 0.5},
        {"threshold": 0.6, "order": "neighbors", "assignment": "nearest"},
    ),
    "jarvis_patrick": ({"k": 12, "kmin": 5}, {"k": 16, "kmin": 8}),
    "leiden": (
        {"k": 10, "resolution": 2.0, "seed": 0},
        {"k": 10, "objective": "cpm", "resolution": 0.1, "seed": 7},
    ),
}

# Straight from a descriptor comparison, which drops an item.
_WITH_DROPPED_ITEM: dict[str, dict[str, Any]] = {
    "sphere_exclusion": {"threshold": 2.0},
    "jarvis_patrick": {"k": 8, "kmin": 4},
    "leiden": {"k": 8, "seed": 0},
}

# Each linkage from a matrix; only single linkage also runs straight from a comparison.
_AGGLOMERATIVE: dict[str, tuple[dict[str, Any], dict[str, Any]]] = {
    "single": ({"n_clusters": 150}, {"distance_threshold": 0.45}),
    "complete": ({"n_clusters": 20}, {"distance_threshold": 0.8}),
    "average": ({"n_clusters": 20}, {"distance_threshold": 0.7}),
    "weighted": ({"n_clusters": 20}, {"distance_threshold": 0.7}),
}

_BATCH_ALGORITHMS: dict[str, tuple[dict[str, Any], dict[str, Any]]] = {
    "bitbirch": ({"threshold": 0.4}, {"threshold": 0.3, "merge_criterion": "radius"}),
    "bitbirch_recluster": (
        {"initial_threshold": 0.3, "second_threshold": 0.4},
        {"initial_threshold": 0.4, "second_threshold": 0.5},
    ),
    "bitbirch_refine": (
        {"threshold": 0.3, "reassign_top_clusters": 5},
        {"threshold": 0.4, "redistribute_largest_cluster": True},
    ),
}


_BITBIRCH_PARTS = {"members": _members(), "centroids": _index_array("centroids.words")}

# What each clustering holds beside its labels, apart from what only restates them.
_CLUSTERING_PARTS: dict[str, dict[str, Part]] = {
    # The first member of a cluster is its representative.
    "butina": {"members": _members()},
    "dbscan": {"core_sample_indices": _index_array("core_sample_indices")},
    "hdbscan": {"probabilities": _value_array("probabilities")},
    "agglomerative": {
        "children": _index_array("children"),
        "distances": _value_array("distances"),
        # The size each merge gives, not the size of a cluster of the labels.
        "merge_sizes": _index_array("cluster_sizes"),
    },
    "k_medoids": {
        "medoids": _index_array("medoids"),
        "counts": _counts("n_iterations", "converged"),
        "values": _values("cost"),
    },
    "sphere_exclusion": {
        "members": _members(),
        "centers": _index_array("centers"),
        "excluded": _excluded(),
    },
    "jarvis_patrick": {"counts": _counts("k", "kmin"), "excluded": _excluded()},
    "leiden": {
        "counts": _counts("k", "iterations"),
        "values": _values("quality", "resolution"),
        "excluded": _excluded(),
    },
    "murcko": {
        "scaffolds": _text(lambda result: result.scaffolds),
        "cluster_scaffolds": _text(lambda result: result.cluster_scaffolds),
    },
    "bitbirch": _BITBIRCH_PARTS,
    "bitbirch_recluster": _BITBIRCH_PARTS,
    "bitbirch_refine": _BITBIRCH_PARTS,
}


def _clustering_cases() -> dict[str, Case]:
    """Return the labels of each clustering as ``labels.*`` and the rest as ``clustering.*``."""
    # The fingerprints that BitBirch and the iSIM report start from.
    batch = _index_array("words")
    cases = {
        "fingerprint.morgan_batch": Case(
            lambda api: batch.read(_batch(api)), settings={"radius": 2, "num_bits": 2048}
        )
    }

    def add(name: str, algorithm: str, source: str, options: dict[str, Any]) -> None:
        parts = {f"labels.{name}": _index_array("labels")}
        for part_name, part in _CLUSTERING_PARTS[algorithm].items():
            parts[f"clustering.{name}.{part_name}"] = part
        if source == "descriptor":
            parts[f"clustering.{name}.excluded_reasons"] = _excluded_reasons()
        for case_name, part in parts.items():

            def compute(api: Api, read: Callable[[Any], np.ndarray] = part.read) -> np.ndarray:
                return read(_clustering(api, algorithm, source, **options))

            cases[case_name] = Case(
                compute,
                tolerance=None if part.exact else RELATIVE_TOLERANCE,
                settings={"algorithm": algorithm, "source": source, **options},
                fields=part.fields,
            )

    for algorithm, settings in _MATRIX_ALGORITHMS.items():
        for number, options in enumerate(settings, start=1):
            for source in ("matrix", "comparison"):
                add(f"{algorithm}.{source}.{number}", algorithm, source, options)
    for linkage, settings in _AGGLOMERATIVE.items():
        for number, options in enumerate(settings, start=1):
            for source in ("matrix", "comparison") if linkage == "single" else ("matrix",):
                add(
                    f"agglomerative.{linkage}.{source}.{number}",
                    "agglomerative",
                    source,
                    {"linkage": linkage, **options},
                )
    for algorithm, settings in _BATCH_ALGORITHMS.items():
        for number, options in enumerate(settings, start=1):
            add(f"{algorithm}.{number}", algorithm, "batch", options)
    for scaffold in ("framework", "generic"):
        add(f"murcko.{scaffold}", "murcko", "molecules", {"scaffold": scaffold})
    for algorithm, options in _WITH_DROPPED_ITEM.items():
        add(f"{algorithm}.dropped", algorithm, "descriptor", options)
    return cases


_COVERAGE = ("coverage_thresholds", "coverage_at", "noise_coverage_at")


def _coverage_table(report: Any) -> np.ndarray:
    return np.array(_attributes(report, _COVERAGE), dtype=np.float64).T


def _coverage() -> Part:
    return Part(_coverage_table, False, _COVERAGE)


_REPORT_COUNTS = (
    "num_samples",
    "num_clusters",
    "num_noise",
    "num_singletons",
    "boundary_violations",
)
_REPORT_VALUES = (
    "noise_fraction",
    "singleton_fraction",
    "largest_cluster_fraction",
    "cluster_size_median",
    "cluster_size_p90",
    "size_gini",
    "size_entropy",
    "mean_intra_distance",
    "median_intra_distance",
    "median_radius",
    "p95_diameter",
    "silhouette",
    "dunn_index",
    "median_medoid_member_distance",
    "representative_redundancy",
    "calinski_harabasz_medoid",
    "davies_bouldin_medoid",
    "dunn_mean_separation_mean_diameter",
    "dunn_medoid_separation_medoid_spread",
    "point_biserial",
    "c_index",
    "baker_hubert_gamma",
)


_REPORT_REQUESTED = ("requested.pair_rank_indices", "requested.per_cluster_records")


def _report_parts() -> dict[str, Part]:
    return {
        "counts": _counts(*_REPORT_COUNTS),
        "values": _values(*_REPORT_VALUES),
        "coverage": _coverage(),
        "requested": _counts(*_REPORT_REQUESTED),
        "record_counts": _row_counts(
            "records", "label", "size", "representative", "nearest_cluster", "boundary_violations"
        ),
        "record_values": _row_values(
            "records",
            "mean_intra_distance",
            "median_intra_distance",
            "radius",
            "diameter",
            "mean_representative_distance",
            "nearest_cluster_distance",
            "silhouette",
        ),
    }


def _isim_report_parts() -> dict[str, Part]:
    return {
        "counts": _counts("num_samples", "num_clusters", "num_noise", "num_singletons"),
        "values": _values(
            "noise_fraction",
            "singleton_fraction",
            "largest_cluster_fraction",
            "cluster_size_median",
            "cluster_size_p90",
            "size_gini",
            "size_entropy",
            "isim_intra_distance",
            "isim_inter_distance",
            "median_radius",
            "median_medoid_member_distance",
            "calinski_harabasz_medoid",
            "isim_silhouette",
            "davies_bouldin_medoid",
            "dunn_medoid_separation_medoid_spread",
        ),
        "coverage": _coverage(),
        "requested": _counts("requested.centroid_indices", "requested.per_cluster_records"),
        "record_counts": _row_counts("records", "label", "size", "medoid", "nearest_cluster"),
        "record_values": _row_values(
            "records",
            "isim_intra_distance",
            "isim_separation",
            "radius",
            "mean_medoid_distance",
            "isim_silhouette",
            "nearest_cluster_similarity",
        ),
    }


_DIVERSITY_PARTS: dict[str, dict[str, Part]] = {
    "vendi_score": {
        "counts": _counts("size", "order"),
        # Order 2 needs no eigenvalues, so the last two are None there.
        "values": _values("score", "min_eigenvalue", "negative_mass"),
        "excluded": _excluded(),
    },
    "logdet_diversity": {
        "counts": _counts("size", "nonpositive_count"),
        "values": _values("score", "min_eigenvalue", "ridge"),
        "excluded": _excluded(),
    },
    "circles": {
        "counts": _counts("count"),
        "values": _values("threshold"),
        "members": _index_array("members"),
        "excluded": _excluded(),
    },
    "maxmin_select": {
        "indices": _index_array("indices"),
        "pick_distances": _value_array("pick_distances"),
        "stop": _text(lambda selection: [selection.stop]),
        "excluded": _excluded(),
    },
}


def _consensus_parts() -> dict[str, Part]:
    return {
        "labels": _index_array("labels"),
        "members": _members(),
        "counts": _counts("num_samples", "num_clusters", "num_partitions", "unobserved_pairs"),
        # A consensus made by another method has no threshold.
        "values": _values("threshold", "mean_agreement"),
        "matrix": _value_array("matrix.condensed"),
        "matrix_facts": _facts("matrix"),
        "item_consensus": _value_array("item_consensus"),
        "agreement": _value_array("agreement"),
        "record_counts": _row_counts("records", "label", "size"),
        "record_values": _row_values("records", "cluster_consensus"),
    }


def _selection_parts() -> dict[str, Part]:
    return {
        "winner": _counts("winner_index"),
        "rows": _row_values("rows", "value", "score"),
        "row_flags": _row_counts("rows", "eligible"),
        "row_rejections": _text(lambda selection: [row.rejection for row in selection.rows]),
        "row_report_counts": _row_counts("rows", *(f"report.{name}" for name in _REPORT_COUNTS)),
        "row_report_values": _row_values("rows", *(f"report.{name}" for name in _REPORT_VALUES)),
        "row_report_coverage": Part(
            lambda selection: np.array([_coverage_table(row.report) for row in selection.rows]),
            exact=False,
            fields=_COVERAGE,
        ),
        "row_report_requested": _row_counts(
            "rows", *(f"report.{name}" for name in _REPORT_REQUESTED)
        ),
        "row_labels": Part(
            lambda selection: np.array(
                [np.asarray(row.result.labels) for row in selection.rows], dtype=np.int64
            ),
            exact=True,
        ),
        "row_members": Part(
            lambda selection: np.array([_member_array(row.result) for row in selection.rows]),
            exact=True,
        ),
    }


_RESAMPLED: dict[str, Any] = {
    "algorithm": "k_medoids",
    "n_clusters": 6,
    "resamples": 20,
    "seed": 0,
}


def _score_cases() -> dict[str, Case]:
    cases = {}

    def add(
        name: str, run: Callable[..., Any], options: dict[str, Any], parts: dict[str, Part]
    ) -> None:
        """Add one case per part of what ``run(api, **options)`` returns."""
        result = functools.cache(lambda api: run(api, **options))
        for part_name, part in parts.items():

            def compute(api: Api, read: Callable[[Any], np.ndarray] = part.read) -> np.ndarray:
                return read(result(api))

            cases[f"scores.{name}.{part_name}"] = Case(
                compute,
                tolerance=None if part.exact else RELATIVE_TOLERANCE,
                settings=options,
                fields=part.fields,
            )

    # The optional stages are switched on, so that every number a report can hold is compared.
    add(
        "report",
        lambda api, **options: api.report(
            _with_noise(api), _matrix(api), num_threads=THREADS, **options
        ),
        {
            "boundary_threshold": 0.4,
            "compute_pair_rank_indices": True,
            "compute_per_cluster_records": True,
        },
        _report_parts(),
    )
    add(
        "isim_report",
        lambda api, **options: api.isim_report(
            _with_noise(api), _batch(api), num_threads=THREADS, **options
        ),
        {"compute_centroid_indices": True, "compute_per_cluster_records": True},
        _isim_report_parts(),
    )
    add(
        "partition_agreement",
        lambda api, **options: api.partition_agreement(
            _with_noise(api), _without_noise(api), **options
        ),
        {"adjusted_mutual_information": True},
        {
            "counts": _counts("num_samples", "num_clusters_a", "num_clusters_b"),
            "requested": _counts("requested.adjusted_mutual_information"),
            "values": _values(
                "adjusted_rand_index",
                "fowlkes_mallows",
                "normalized_mutual_information",
                "homogeneity",
                "completeness",
                "v_measure",
                "adjusted_mutual_information",
            ),
        },
    )
    for name, noise in {"sar_coherence": "excluded", "sar_coherence.grouped": "grouped"}.items():
        add(
            name,
            lambda api, **options: api.sar_coherence(_with_noise(api), activities(), **options),
            {"noise": noise},
            {
                "counts": _counts("num_samples", "num_scored", "num_clusters"),
                "values": _values("eta_squared", "omega_squared"),
                "cluster_counts": _row_counts("clusters", "label", "num_scored"),
                "cluster_values": _row_values("clusters", "mean_activity", "stddev_activity"),
            },
        )
    add(
        "activity_landscape",
        lambda api, **options: api.activity_landscape(
            _matrix(api), activities(), num_threads=THREADS, **options
        ),
        {"distance_threshold": 0.4, "activity_threshold": 1.5},
        {
            "counts": _counts(
                "num_samples",
                "num_scored",
                "num_pairs_scored",
                "num_cliffs",
                "num_zero_distance_pairs",
            ),
            "values": _values("cliff_density", "max_sali", "mean_sali", "rmodi", "activity_stddev"),
        },
    )
    add(
        "modelability",
        lambda api: api.modelability(_matrix(api), activity_classes(), num_threads=THREADS),
        {},
        {
            "counts": _counts("num_samples", "num_scored", "num_classes"),
            "values": _values("modi"),
            "class_labels": _text(lambda result: [row.label for row in result.classes]),
            "class_counts": _row_counts("classes", "num_members"),
            "class_values": _row_values("classes", "fraction_same_class"),
        },
    )
    diversities: dict[str, tuple[Callable[[Api], Any], dict[str, Any]]] = {
        "vendi_score.complement": (_distinct_matrix, {"order": 1, "kernel": "complement"}),
        "vendi_score.laplacian": (
            _distinct_matrix,
            {"order": 1, "kernel": "laplacian", "bandwidth": 0.5},
        ),
        "vendi_score.order_2": (_matrix, {"order": 2, "kernel": "complement"}),
        "logdet_diversity.complement": (_distinct_matrix, {"kernel": "complement", "ridge": 0.0}),
        "logdet_diversity.laplacian": (
            _distinct_matrix,
            {"kernel": "laplacian", "bandwidth": 0.3, "ridge": 0.1},
        ),
        "circles.maxmin": (_matrix, {"threshold": 0.7, "method": "maxmin"}),
        "circles.sequential": (_matrix, {"threshold": 0.7, "method": "sequential"}),
        "maxmin_select.count": (_matrix, {"count": 25}),
        "maxmin_select.threshold": (_matrix, {"threshold": 0.7, "seed": 3}),
    }
    for name, (matrix, options) in diversities.items():
        function = name.partition(".")[0]
        add(
            name,
            lambda api, function=function, matrix=matrix, **options: getattr(api, function)(
                matrix(api), num_threads=THREADS, **options
            ),
            options,
            _DIVERSITY_PARTS[function],
        )
    # Straight from a descriptor comparison, which drops an item.
    with_dropped_item: dict[str, dict[str, Any]] = {
        "vendi_score": {"order": 1, "kernel": "laplacian", "bandwidth": 2.0},
        "logdet_diversity": {"kernel": "laplacian", "bandwidth": 2.0, "ridge": 0.1},
        "circles": {"threshold": 3.0},
        "maxmin_select": {"count": 10},
    }
    for function, options in with_dropped_item.items():
        add(
            f"{function}.dropped",
            lambda api, function=function, **options: getattr(api, function)(
                _molecules_with_gap(), num_threads=THREADS, **options
            ),
            {"comparison": "descriptor", **options},
            {**_DIVERSITY_PARTS[function], "excluded_reasons": _excluded_reasons()},
        )
    for name, options in {
        "stability": _RESAMPLED,
        "stability.fraction": {**_RESAMPLED, "seed": 7, "fraction": 0.8},
    }.items():
        add(
            name,
            _stability,
            options,
            {
                "counts": _counts("resamples", "seed"),
                "values": _values("mean_jaccard", "mean_agreement", "fraction"),
                "jaccard": _value_array("jaccard"),
                "agreement": _value_array("agreement"),
                "record_counts": _row_counts("records", "label", "size", "evaluated"),
                "record_values": _row_values("records", "mean_jaccard", "dissolved", "recovered"),
                "reference_labels": _index_array("reference.labels"),
                "reference_medoids": _index_array("reference.medoids"),
                "reference_counts": _counts("reference.n_iterations", "reference.converged"),
                "reference_values": _values("reference.cost"),
                "indices": _index_array("indices"),
                "resample_labels": _index_array("labels"),
            },
        )
    add(
        "consensus.threshold",
        lambda api, **options: api.consensus(
            [
                _without_noise(api),
                _clustering(api, "k_medoids", "matrix", n_clusters=20),
                _with_noise(api),
            ],
            num_threads=THREADS,
            **options,
        ),
        {"threshold": 0.5},
        _consensus_parts(),
    )
    add(
        "consensus.average_linkage",
        lambda api, **options: api.consensus(
            _stability(api, **_RESAMPLED),
            method=api.spec("agglomerative", num_threads=THREADS, **options),
            num_threads=THREADS,
        ),
        # Co-association distances break the triangle inequality, which this method checks.
        {"linkage": "average", "n_clusters": 6, "allow_nonmetric": True},
        _consensus_parts(),
    )
    swept: dict[str, Any] = {
        "algorithm": "butina",
        "parameter": "threshold",
        "values": [0.3, 0.4, 0.5, 0.6, 0.7],
        "report_options": {"boundary_threshold": 0.4, "compute_pair_rank_indices": True},
    }
    for name, options in {
        "select_parameter": swept,
        # The bounds reject the row that would win without them.
        "select_parameter.bounded": {**swept, "min_clusters": 100, "max_clusters": 200},
    }.items():
        add(
            name,
            lambda api, algorithm, parameter, values, report_options, **bounds: (
                api.select_parameter(
                    api.spec(algorithm, num_threads=THREADS),
                    _matrix(api),
                    parameter,
                    values,
                    report_options={"num_threads": THREADS, **report_options},
                    **bounds,
                )
            ),
            options,
            _selection_parts(),
        )
    return cases


_CASES: dict[str, Case] = {**_distance_cases(), **_clustering_cases(), **_score_cases()}

CASES: dict[str, Callable[[Api], np.ndarray]] = dict(_CASES)
EXACT: frozenset[str] = frozenset(name for name, case in _CASES.items() if case.tolerance is None)
TOLERANCE: dict[str, float] = {
    name: case.tolerance for name, case in _CASES.items() if case.tolerance is not None
}


def describe(name: str) -> dict[str, Any]:
    """Return how a case is computed and compared, for ``golden.json``."""
    case = _CASES[name]
    if case.tolerance is None:
        rule = "exact"
    else:
        rule = "absolute" if case.absolute else "relative"
    return {
        "rule": rule,
        "tolerance": case.tolerance,
        "threads": case.threads,
        "settings": dict(case.settings),
        "fields": list(case.fields),
    }


# --- Storing and comparing ----------------------------------------------------


class Digest(NamedTuple):
    """Stands in for a long exact float array.

    The digest covers every value. The sample shows how far off a result that fails is.

    :ivar sha256: Hexadecimal SHA-256 of the values as little-endian float64.
    :ivar shape: Shape of the array.
    :ivar sample: Its values at :func:`sample_positions`.
    """

    sha256: str
    shape: tuple[int, ...]
    sample: np.ndarray


def sample_positions(size: int) -> np.ndarray:
    """Return the evenly spaced flat positions a :class:`Digest` keeps the values of."""
    return np.linspace(0, size - 1, SAMPLE_SIZE).round().astype(np.int64)


def digest(array: np.ndarray) -> Digest:
    """Return the :class:`Digest` of a float64 array."""
    values = np.ascontiguousarray(array, dtype="<f8")
    return Digest(
        hashlib.sha256(values.tobytes()).hexdigest(),
        values.shape,
        values.ravel()[sample_positions(values.size)],
    )


def save_golden(path: Path, results: Mapping[str, np.ndarray]) -> None:
    """Write the results of the cases as ``golden.npz``.

    :param path: File to write.
    :param results: One array per case.
    """
    entries: dict[str, np.ndarray] = {}
    for name, array in results.items():
        if name in EXACT and array.dtype == np.float64 and array.size > SAMPLE_SIZE:
            summary = digest(array)
            entries[f"{name}#sha256"] = np.array(summary.sha256)
            entries[f"{name}#shape"] = np.array(summary.shape, dtype=np.int64)
            entries[f"{name}#sample"] = summary.sample
        else:
            entries[name] = array
    # The stub declares ``allow_pickle`` as the only keyword that is not an array.
    np.savez_compressed(path, **entries)  # type: ignore[arg-type]


def load_golden(path: Path = DATA / "golden.npz") -> dict[str, np.ndarray | Digest]:
    """Read what :func:`save_golden` wrote.

    :param path: File to read.
    :returns: What :func:`compare` takes as ``golden``, by case name.
    """
    golden: dict[str, np.ndarray | Digest] = {}
    with np.load(path, allow_pickle=False) as archive:
        for key in archive.files:
            name, _, part = key.partition("#")
            if not part:
                golden[name] = archive[key]
            elif part == "sha256":
                golden[name] = Digest(
                    str(archive[key]),
                    tuple(int(length) for length in archive[f"{name}#shape"]),
                    archive[f"{name}#sample"],
                )
    return golden


def compare(
    name: str,
    actual: np.ndarray,
    golden: np.ndarray | Digest,
    *,
    recorded_here: bool = RECORDED_HERE,
) -> None:
    """Check a result against the stored one by the case's rule.

    An exact case needs the same bits everywhere. Another case accepts a difference up to its
    tolerance, relative to the stored value unless the case is marked absolute; a stored zero
    then needs a zero. NaN matches only NaN.

    Away from the platform of the recording, integers still need to be equal, but every float has
    a tolerance, and of a :class:`Digest` only the sample is compared.

    :param name: Name of the case, a key of :data:`CASES`.
    :param actual: The array the case returned.
    :param golden: The stored result, from :func:`load_golden`.
    :param recorded_here: Whether this is the platform that ``golden`` was recorded on.
    :raises AssertionError: When they differ, naming the worst difference.
    """
    case = _CASES[name]
    kind = "f" if isinstance(golden, Digest) else golden.dtype.kind
    if actual.dtype.kind != kind:
        raise AssertionError(f"{name}: got {actual.dtype} values, expected kind {kind!r}")
    if actual.shape != golden.shape:
        raise AssertionError(f"{name}: got shape {actual.shape}, expected {golden.shape}")

    tolerance, noise = case.tolerance, 0.0
    if kind == "f" and not recorded_here:
        if case.absolute:
            tolerance = ROCS_TOLERANCE_ELSEWHERE
        else:
            tolerance, noise = case.tolerance or RELATIVE_TOLERANCE, NOISE_ELSEWHERE

    positions = np.arange(actual.size)
    if isinstance(golden, Digest):
        if digest(actual).sha256 == golden.sha256:
            return
        positions = sample_positions(actual.size)
        expected = golden.sample
    else:
        expected = golden.ravel()
    values = actual.ravel()[positions]

    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        difference = np.abs(values - expected)
        if noise:
            difference = np.where(difference <= noise, 0.0, difference)
        if not case.absolute:
            # A zero stored value makes any difference infinite, and 0/0 is no difference.
            difference = np.where(difference == 0, 0.0, difference / np.abs(expected))
    # Equal infinities subtract to NaN.
    difference = np.where(values == expected, 0.0, difference)
    if kind == "f":
        missing = np.isnan(values), np.isnan(expected)
        difference = np.where(missing[0] | missing[1], np.inf, difference)
        difference = np.where(missing[0] & missing[1], 0.0, difference)
    if tolerance is not None:
        wrong = difference > tolerance
    elif kind == "f":
        wrong = values.view(np.int64) != expected.view(np.int64)
    else:
        wrong = values != expected

    if not wrong.any():
        if isinstance(golden, Digest) and recorded_here:
            raise AssertionError(
                f"{name}: the digest of the {actual.size} values differs, but none of the "
                f"{positions.size} sampled values does"
            )
        return
    worst = int(np.argmax(np.where(wrong, difference, -1.0)))
    where = tuple(int(index) for index in np.unravel_index(int(positions[worst]), actual.shape))
    column = f" ({case.fields[where[-1]]})" if case.fields else ""
    scope = "sampled values" if isinstance(golden, Digest) else "values"
    if tolerance is None:
        rule = "differ"
    else:
        scale = "absolute" if case.absolute else "relative"
        rule = f"differ by more than {tolerance:g} {scale}"
    raise AssertionError(
        f"{name}: {int(wrong.sum())} of {positions.size} {scope} {rule}; the worst is at "
        f"{where}{column}: got {values[worst].item()!r}, expected {expected[worst].item()!r}, "
        f"{'absolute' if case.absolute else 'relative'} difference {difference[worst]:.3g}"
    )
