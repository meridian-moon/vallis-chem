"""Python surface of jarvis_patrick: graph and raw input, results, refusals."""

import math

import numpy as np
import pytest
from openeye import oechem

from vallis.chem import cluster, distance

FP_SMILES = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1",
             "CC(=O)O", "CC(=O)OC", "CCN", "CCCN", "C1CCCCC1", "c1ccncc1"]

DESCRIPTOR_SMILES = ["CCO", "CCC", "CCCC", "c1ccccc1", "CCN", "CCOC",
                     "CC(=O)O", "CCCCCC"]

# With k = 2: 0, 1 and 2 are pairwise mutual and share one item; 4 and 5 are
# mutual and share 3; 3 names 2 and 1 but neither names it back.
_POINTS = (0.0, 1.0, 2.0, 4.0, 7.0, 8.0)


def _mols(smiles_list):
    mols = []
    for idx, smi in enumerate(smiles_list):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mol.SetTitle(f"mol{idx}")
        mols.append(mol)
    return mols


def _empty_matrix(*, similarity=False):
    """A zero-item matrix, built on its storage because pdist refuses no items.

    The similarity form carries the facts pdist(similarity=True) stamps.
    """
    facts = ({"is_distance": False, "zero_self": False, "triangle": False,
              "data_integrity": "complete"} if similarity else None)
    return distance.Matrix(distance.DenseStorage(0), "fingerprint", facts=facts)


def _square(points):
    return [[abs(a - b) for b in points] for a in points]


def _dense_distance_matrix(square):
    storage = distance.DenseStorage(len(square))
    for i in range(len(square)):
        for j in range(i + 1, len(square)):
            storage.set(i, j, float(square[i][j]))
    return distance.Matrix(
        storage, "test", [f"item_{i}" for i in range(len(square))], {})


def _sparse_distance_matrix(square, cutoff, facts=None):
    storage = distance.SparseStorage(len(square), cutoff)
    for i in range(len(square)):
        for j in range(i + 1, len(square)):
            storage.set(i, j, float(square[i][j]))
    storage.finalize()
    return distance.Matrix(
        storage, "test", [f"item_{i}" for i in range(len(square))], {},
        facts)


def _oracle_labels(square, k, kmin):
    """Classic Jarvis-Patrick by brute force over a NumPy neighbor table."""
    n = len(square)
    rows = []
    for i in range(n):
        ranked = sorted((square[i][j], j) for j in range(n) if j != i)[:k]
        rows.append({j for _, j in ranked})
    component = list(range(n))
    for i in range(n):
        for j in range(i + 1, n):
            if j in rows[i] and i in rows[j] and len(rows[i] & rows[j]) >= kmin:
                old, new = max(component[i], component[j]), min(component[i],
                                                                component[j])
                component = [new if c == old else c for c in component]
    order = {root: label for label, root in enumerate(sorted(set(component)))}
    return [order[c] for c in component]


def test_a_hand_worked_example():
    result = cluster.jarvis_patrick(
        _dense_distance_matrix(_square(_POINTS)), k=2, kmin=1)
    assert result.clusters == ((0, 1, 2), (3,), (4, 5))
    assert result.labels.tolist() == [0, 0, 0, 1, 2, 2]
    assert result.k == 2
    assert result.kmin == 1
    assert result.method == "jarvis_patrick"
    assert result.excluded == []


def test_every_path_matches_the_oracle():
    rng = np.random.default_rng(3)
    points = rng.integers(0, 12, size=14).astype(float).tolist()
    square = _square(points)
    for k, kmin in ((3, 1), (4, 2), (5, 3)):
        expected = _oracle_labels(square, k, kmin)
        dense = cluster.jarvis_patrick(_dense_distance_matrix(square), k=k,
                                         kmin=kmin)
        sparse = cluster.jarvis_patrick(
            _sparse_distance_matrix(square, 100.0), k=k, kmin=kmin)
        graph = cluster.jarvis_patrick(
            cluster.knn_graph(_dense_distance_matrix(square), k), kmin=kmin)
        for result in (dense, sparse, graph):
            assert result.labels.tolist() == expected


def test_the_three_call_styles_and_the_graph_agree():
    mols = _mols(FP_SMILES)
    by_matrix = cluster.jarvis_patrick(distance.pdist(mols, "fingerprint"),
                                         k=3, kmin=1)
    by_name = cluster.jarvis_patrick(mols, k=3, kmin=1,
                                       comparison="fingerprint")
    prebuilt = cluster.jarvis_patrick(distance.FingerprintComparison(mols),
                                        k=3, kmin=1)
    graph = cluster.jarvis_patrick(
        cluster.knn_graph(mols, 3, comparison="fingerprint"), kmin=1)
    for other in (by_name, prebuilt, graph):
        assert other.clusters == by_matrix.clusters
        assert other.labels.tolist() == by_matrix.labels.tolist()


def test_a_graph_ignores_valid_threading_options():
    graph = cluster.knn_graph(_dense_distance_matrix(_square(_POINTS)), 2)
    expected = cluster.jarvis_patrick(graph, kmin=1)
    other = cluster.jarvis_patrick(graph, kmin=1, k=2, num_threads=3,
                                     chunk_size=1)
    assert other.clusters == expected.clusters


def test_positions_refer_to_the_callers_items_after_normalization_drops_one():
    mols = _mols(["O", *DESCRIPTOR_SMILES])
    by_matrix = cluster.jarvis_patrick(distance.pdist(mols, "descriptor"),
                                         k=2, kmin=0)
    for by_name in (
            cluster.jarvis_patrick(mols, k=2, kmin=0,
                                     comparison="descriptor"),
            cluster.jarvis_patrick(
                cluster.knn_graph(mols, 2, comparison="descriptor"),
                kmin=0)):
        assert by_name.excluded == [[0, "missing-descriptor"]]
        assert by_name.num_samples == 9
        assert by_name.labels[0] == -1
        assert by_name.labels[1:].tolist() == by_matrix.labels.tolist()
        assert by_name.clusters == tuple(
            tuple(i + 1 for i in cluster) for cluster in by_matrix.clusters)


def test_empty_input_gives_an_empty_result():
    for items in (_empty_matrix(),
                  distance.FingerprintComparison([])):
        result = cluster.jarvis_patrick(items, k=3, kmin=7)
        assert result.num_samples == 0
        assert result.clusters == ()
        graph = cluster.knn_graph(items, 3)
        assert cluster.jarvis_patrick(graph, kmin=9).clusters == ()


@pytest.mark.parametrize(("kwargs", "match"), [
    ({"k": 2, "kmin": 2}, "kmin must be less than k = 2, got 2"),
    ({"k": 2, "kmin": 5}, "kmin must be less than k = 2, got 5"),
    ({"k": 6, "kmin": 1}, "k must be between 1 and 5 for 6 items, got 6"),
    ({"k": 0, "kmin": 0}, "k must be between 1 and 5 for 6 items, got 0"),
    ({"k": 2.0, "kmin": 1}, "k must be an integer"),
    ({"k": 2, "kmin": 1.5}, "kmin must be an integer"),
    ({"k": 2, "kmin": True}, "kmin must be an integer"),
    ({"k": 2, "kmin": -1}, "kmin must be at least 0"),
    ({"k": 2, "kmin": 1, "num_threads": -1}, "num_threads must be at least 0"),
    ({"k": 2, "kmin": 1, "chunk_size": 0}, "chunk_size must be at least 1"),
    ({"k": 2, "kmin": 1, "similarity": True},
     "similarity=True is not supported"),
])
def test_invalid_options_are_value_errors(kwargs, match):
    matrix = _dense_distance_matrix(_square(_POINTS))
    with pytest.raises(ValueError, match=match):
        cluster.jarvis_patrick(matrix, **kwargs)


def test_graph_specific_refusals():
    graph = cluster.knn_graph(_dense_distance_matrix(_square(_POINTS)), 2)
    with pytest.raises(ValueError, match="k=3 does not match the graph's k=2"):
        cluster.jarvis_patrick(graph, k=3, kmin=1)
    with pytest.raises(ValueError, match="kmin must be less than k = 2"):
        cluster.jarvis_patrick(graph, kmin=2)
    with pytest.raises(ValueError, match="chunk_size must be at least 1"):
        cluster.jarvis_patrick(graph, kmin=1, chunk_size=0)
    with pytest.raises(TypeError, match="already fixes the neighbors"):
        cluster.jarvis_patrick(graph, kmin=1, comparison="fingerprint")
    with pytest.raises(TypeError, match="already fixes the neighbors"):
        cluster.jarvis_patrick(graph, kmin=1, radius=2)


def test_raw_input_requires_k():
    with pytest.raises(TypeError, match="requires k= unless items is a KNNGraph"):
        cluster.jarvis_patrick(_dense_distance_matrix(_square(_POINTS)),
                                 kmin=1)


def test_k_and_kmin_are_keyword_only():
    with pytest.raises(TypeError):
        cluster.jarvis_patrick(_dense_distance_matrix(_square(_POINTS)), 2, 1)


def test_a_single_item_is_refused():
    with pytest.raises(ValueError, match="a single item has no neighbors"):
        cluster.jarvis_patrick(_dense_distance_matrix([[0.0]]), k=1, kmin=0)


def test_an_empty_sequence_is_refused():
    with pytest.raises(ValueError, match="requires at least one item"):
        cluster.jarvis_patrick([], k=1, kmin=0, comparison="fingerprint")


def test_a_sparse_short_item_is_a_runtime_error():
    matrix = _sparse_distance_matrix(_square(_POINTS), 1.0)
    with pytest.raises(ValueError, match="raise the cutoff or lower k"):
        cluster.jarvis_patrick(matrix, k=2, kmin=1)


def test_matrices_the_gate_refuses_are_value_errors():
    similarity = distance.pdist(_mols(FP_SMILES), "fingerprint",
                                 similarity=True)
    with pytest.raises(ValueError, match="holds a similarity"):
        cluster.jarvis_patrick(similarity, k=2, kmin=1)
    stamped = _sparse_distance_matrix(_square(_POINTS), 100.0,
                                      facts={"is_distance": False})
    with pytest.raises(ValueError, match="holds a similarity"):
        cluster.jarvis_patrick(stamped, k=2, kmin=1)
    square = _square(_POINTS)
    square[1][3] = square[3][1] = math.nan
    with pytest.raises(ValueError, match="non-finite"):
        cluster.jarvis_patrick(_dense_distance_matrix(square), k=2, kmin=1)
    with pytest.raises(ValueError, match="non-finite"):
        cluster.jarvis_patrick(_sparse_distance_matrix(square, 100.0), k=2,
                                 kmin=1)


def test_a_similarity_comparison_is_refused():
    prebuilt = distance.FingerprintComparison(_mols(FP_SMILES),
                                               similarity=True)
    with pytest.raises(ValueError, match="requires distances"):
        cluster.jarvis_patrick(prebuilt, k=2, kmin=1)


@pytest.mark.parametrize("call", [
    lambda mols: cluster.jarvis_patrick(
        distance.pdist(mols, "fingerprint"), k=2, kmin=1,
        comparison="fingerprint"),
    lambda mols: cluster.jarvis_patrick(mols, k=2, kmin=1),
    lambda mols: cluster.jarvis_patrick(
        distance.cdist(mols[:2], mols[2:4], "fingerprint"), k=1, kmin=0),
])
def test_arguments_that_fit_no_path_are_type_errors(call):
    with pytest.raises(TypeError):
        call(_mols(FP_SMILES))


def test_an_empty_similarity_matrix_returns_an_empty_result():
    matrix = _empty_matrix(similarity=True)
    result = cluster.jarvis_patrick(matrix, k=7, kmin=3)
    assert result.num_samples == 0
    assert result.clusters == ()
    assert result.k == 7
    assert result.kmin == 3


def test_an_empty_similarity_comparison_returns_an_empty_result():
    comparison = distance.FingerprintComparison([], similarity=True)
    result = cluster.jarvis_patrick(comparison, k=7, kmin=3)
    assert result.num_samples == 0
    assert result.clusters == ()
    assert result.k == 7
    assert result.kmin == 3


def test_non_empty_similarity_input_is_still_refused():
    matrix = distance.pdist(_mols(FP_SMILES), "fingerprint", similarity=True)
    with pytest.raises(ValueError, match="holds a similarity"):
        cluster.jarvis_patrick(matrix, k=2, kmin=1)


def test_the_jarvis_patrick_surface_is_exported():
    assert "jarvis_patrick" in cluster.__all__
    assert "JarvisPatrickResult" in cluster.__all__
    assert issubclass(cluster.JarvisPatrickResult,
                      cluster.Result)
