"""Compare vallis-chem's distances, clusterings and scores with those of oecluster 5.30.0.

``tests/data/cluster/golden.npz`` holds what oecluster 5.30.0 computed for each case of
:mod:`golden_cases`, made by ``scripts/generate_cluster_golden.py``. Each case runs here through
:class:`golden_cases.VallisApi` and is compared by its own rule: exact for fingerprint distances,
labels and counts, a relative tolerance for other floats and an absolute one for ROCS.
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
from cluster import golden_cases

GOLDEN_JSON = golden_cases.DATA / "golden.json"

# Fingerprint storage that only these cases pin bit for bit (count and sparse).
STORAGE_CASES = (
    "distance.fingerprint.morgan.sparse.tanimoto",
    "distance.fingerprint.morgan.count.bray_curtis",
    "distance.fingerprint.morgan.count.manhattan",
)


@pytest.fixture(scope="module")
def golden() -> dict[str, np.ndarray | golden_cases.Digest]:
    return golden_cases.load_golden()


@pytest.fixture(scope="module")
def api() -> golden_cases.VallisApi:
    # One instance for the whole module: the cases cache the matrices and clusterings that
    # several of them read, per instance.
    return golden_cases.VallisApi()


@pytest.mark.parametrize("name", sorted(golden_cases.CASES))
def test_golden(name: str, api: golden_cases.VallisApi, golden: dict) -> None:
    golden_cases.compare(name, golden_cases.CASES[name](api), golden[name])


def test_every_case_has_a_golden_result_and_no_more(golden: dict) -> None:
    record = json.loads(GOLDEN_JSON.read_text(encoding="utf-8"))
    assert record["versions"]["oecluster"] == "5.30.0"
    assert sorted(record["cases"]) == sorted(golden_cases.CASES)
    assert sorted(golden) == sorted(golden_cases.CASES)


def test_count_and_sparse_storage_are_compared_bit_for_bit() -> None:
    assert set(STORAGE_CASES) <= golden_cases.EXACT


def _clustering(api: golden_cases.VallisApi, algorithm: str, source: str, **options):
    return golden_cases._clustering(api, algorithm, source, **options)


def test_what_oecluster_left_as_none_is_none(api: golden_cases.VallisApi) -> None:
    # golden.npz stores None as NaN, which cannot tell the two apart.
    vendi = api.vendi_score(
        golden_cases._matrix(api), order=2, kernel="complement", num_threads=golden_cases.THREADS
    )
    assert vendi.min_eigenvalue is None
    assert vendi.negative_mass is None
    consensus = api.consensus(
        golden_cases._stability(api, **golden_cases._RESAMPLED),
        method=api.spec(
            "agglomerative",
            num_threads=golden_cases.THREADS,
            linkage="average",
            n_clusters=6,
            allow_nonmetric=True,
        ),
        num_threads=golden_cases.THREADS,
    )
    assert consensus.threshold is None
    assert consensus.spec is not None


def test_a_consensus_matrix_counts_the_partitions_of_its_consensus(
    api: golden_cases.VallisApi,
) -> None:
    consensus = api.consensus(
        [
            golden_cases._without_noise(api),
            _clustering(api, "k_medoids", "matrix", n_clusters=20),
            golden_cases._with_noise(api),
        ],
        num_threads=golden_cases.THREADS,
        threshold=0.5,
    )
    assert consensus.spec is None
    assert consensus.matrix.params["num_partitions"] == consensus.num_partitions == 3
    assert consensus.matrix.comparison_name == "consensus"
    assert not consensus.matrix.labels


def test_matrix_params_and_labels_hold_what_oecluster_held(api: golden_cases.VallisApi) -> None:
    # The cases read the distances and the facts; these are the matrix's other fields, which
    # oecluster's golden data records only by key or count.
    matrix = golden_cases._matrix(api)
    assert matrix.params.keys() <= {"comparison_type", "similarity", "missing", "num_partitions"}
    assert list(matrix.labels) == [mol.GetTitle() for mol in golden_cases.molecules()]
    assert matrix.condensed.shape == (matrix.num_samples * (matrix.num_samples - 1) // 2,)


def test_sweeps_and_resamples_name_their_spec(api: golden_cases.VallisApi) -> None:
    from vallis.chem import cluster

    stability = golden_cases._stability(api, **golden_cases._RESAMPLED)
    assert isinstance(stability.spec, cluster.Spec)
    selection = api.select_parameter(
        api.spec("butina", num_threads=golden_cases.THREADS),
        golden_cases._matrix(api),
        "threshold",
        [0.3, 0.4],
        report_options={"num_threads": golden_cases.THREADS},
    )
    assert isinstance(selection.spec, cluster.Spec)
    assert selection.winner is selection.rows[selection.winner_index]
    assert not math.isnan(selection.winner.score)
