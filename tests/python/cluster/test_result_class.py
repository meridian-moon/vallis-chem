"""The result classes are SWIG classes that behave as oecluster's Python ones did."""

import copy
import gc
import inspect
import json
import pickle
import weakref
from pathlib import Path

import numpy as np
import pytest
from openeye import oechem

from vallis.chem import _cluster, cluster, distance, fingerprint

FP_SMILES = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1",
             "CC(=O)O", "CC(=O)OC", "CCN", "CCCN", "C1CCCCC1", "c1ccncc1"]

# Prefixing water makes the descriptor complete-case mask drop position 0.
DESCRIPTOR_SMILES = ["CCO", "CCC", "CCCC", "c1ccccc1", "CCN", "CCOC", "CC(=O)O", "CCCCCC"]


def _mols(smiles_list):
    mols = []
    for index, smiles in enumerate(smiles_list):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smiles)
        mol.SetTitle(f"mol{index}")
        mols.append(mol)
    return mols


@pytest.fixture
def mols():
    return _mols(FP_SMILES)


@pytest.fixture
def matrix(mols):
    return distance.pdist(mols, "fingerprint")


def _descriptor_mols():
    return _mols(["O", *DESCRIPTOR_SMILES])


def _batch():
    return fingerprint.Batch.from_fingerprints(
        [fingerprint.Fingerprint.from_on_bits(16, bits)
         for bits in ([0, 1, 2], [0, 1, 3], [8, 9, 10], [8, 9, 11])])


# Each builds one result of each class, from a matrix where an algorithm
# makes it, by hand for the base class, and once with an item that
# normalization dropped, so `excluded` is not empty. BitBirchResult is built by
# hand without centroids: a fingerprint.Batch does not pickle, so a result
# bitbirch() returns does not either, as in oecluster 5.30.0.
_RESULTS = {
    "Result": lambda: cluster.Result([0, -1, 1, 0], [[0, 3], [2]]),
    "ButinaResult": lambda: cluster.butina(distance.pdist(_mols(FP_SMILES), "fingerprint"), 0.6),
    "DBSCANResult": lambda: cluster.dbscan(distance.pdist(_mols(FP_SMILES), "fingerprint"), 0.6,
                                           min_samples=2),
    "SphereExclusionResult": lambda: cluster.sphere_exclusion(
        _descriptor_mols(), 1.0, comparison="descriptor"),
    "JarvisPatrickResult": lambda: cluster.jarvis_patrick(
        _descriptor_mols(), k=3, kmin=1, comparison="descriptor"),
    "LeidenResult": lambda: cluster.leiden(_descriptor_mols(), k=3, objective="cpm",
                                           resolution=0.25, comparison="descriptor"),
    "HDBSCANResult": lambda: cluster.hdbscan(distance.pdist(_mols(FP_SMILES), "fingerprint"),
                                             min_cluster_size=2),
    "AgglomerativeResult": lambda: cluster.agglomerative(
        distance.pdist(_mols(FP_SMILES), "fingerprint"), n_clusters=3),
    "KMedoidsResult": lambda: cluster.k_medoids(
        distance.pdist(_mols(FP_SMILES), "fingerprint"), n_clusters=3),
    "MurckoResult": lambda: cluster.murcko(_mols(FP_SMILES)),
    "BitBirchResult": lambda: cluster.BitBirchResult([0, 1, 0], [[0, 2], [1]],
                                                     cluster_sizes=[2, 1]),
}


# The constructor signatures oecluster 5.30.0 had, read with inspect.signature.
_SIGNATURES = json.loads(
    (Path(__file__).resolve().parents[3] / "docs" / "migration" / "oecluster-signatures.json")
    .read_text())
# oecluster's ClusteringResult is cluster.Result; the other classes kept their names.
_OLD_NAMES = {"Result": "ClusteringResult"}


def _public_properties(result):
    return sorted(name for name in dir(type(result))
                  if not name.startswith("_") and isinstance(getattr(type(result), name), property)
                  and name != "thisown")


def _assert_same_result(copied, original):
    assert type(copied) is type(original)
    for name in _public_properties(original):
        expected, actual = getattr(original, name), getattr(copied, name)
        if isinstance(expected, np.ndarray):
            assert actual.dtype == expected.dtype, name
            np.testing.assert_array_equal(actual, expected, err_msg=name)
        else:
            assert actual == expected, name
    assert copied.labels is not original.labels


def test_labels_is_one_writable_intp_array(matrix):
    r = cluster.butina(matrix, 0.3)
    assert r.labels is r.labels and r.labels.dtype == np.intp and r.labels.flags.writeable


def test_an_edited_label_counts(matrix):
    r = cluster.butina(matrix, 0.3)
    r.labels[0] = 1
    assert pickle.loads(pickle.dumps(r)).labels[0] == 1
    assert copy.deepcopy(r).labels[0] == 1


def test_labels_outlive_the_result(matrix):
    result = cluster.butina(matrix, 0.3)
    labels = result.labels
    before = labels.copy()
    del result
    gc.collect()
    np.testing.assert_array_equal(labels, before)


@pytest.mark.parametrize("name", ["labels", "clusters", "method", "num_clusters",
                                  "num_samples"])
def test_properties_cannot_be_rebound(matrix, name):
    with pytest.raises(AttributeError):
        setattr(cluster.butina(matrix, 0.3), name, [])


@pytest.mark.parametrize("name", ["centers", "excluded"])
def test_subclass_properties_cannot_be_rebound(name):
    result = cluster.SphereExclusionResult([0], [[0]], centers=[0])
    with pytest.raises(AttributeError):
        setattr(result, name, [])


@pytest.mark.parametrize("name", list(_RESULTS))
def test_pickle_and_deepcopy(name):
    result = _RESULTS[name]()
    assert type(result).__name__ == name
    for copied in (pickle.loads(pickle.dumps(result)), copy.deepcopy(result),
                   copy.copy(result)):
        _assert_same_result(copied, result)


def test_the_dropped_item_survives_pickling():
    result = _RESULTS["SphereExclusionResult"]()
    assert result.excluded == [[0, "missing-descriptor"]]
    assert pickle.loads(pickle.dumps(result)).excluded == [[0, "missing-descriptor"]]


def test_a_bitbirch_result_holds_its_centroids_as_a_batch():
    result = cluster.bitbirch(_batch(), threshold=0.5)
    assert isinstance(result.centroids, fingerprint.Batch)
    assert len(result.centroids) == result.num_clusters
    assert cluster.BitBirchResult([0], [[0]]).centroids is None


def test_a_bitbirch_result_with_centroids_does_not_pickle():
    # oecluster 5.30.0 could not pickle an OEFPBatch either, so its bitbirch
    # results refused pickle and deepcopy in the same way.
    result = cluster.bitbirch(_batch(), threshold=0.5)
    with pytest.raises(TypeError):
        pickle.dumps(result)
    with pytest.raises(TypeError):
        copy.deepcopy(result)


def test_a_knn_graph_does_not_pickle(matrix):
    graph = cluster.knn_graph(matrix, 2)
    with pytest.raises(TypeError):
        pickle.dumps(graph)


def test_excluded_is_empty_unless_the_function_set_it(matrix):
    assert cluster.sphere_exclusion(matrix, 0.5).excluded == []
    assert cluster.JarvisPatrickResult([0], [[0]]).excluded == []
    assert cluster.LeidenResult([0], [[0]]).excluded == []


def test_a_hand_built_result_names_its_method():
    assert cluster.Result([0], [[0]]).method == ""
    assert cluster.ButinaResult([0], [[0]]).method == "butina"
    assert cluster.DBSCANResult([0], [[0]]).method == "dbscan"
    assert cluster.SphereExclusionResult([0], [[0]]).method == "sphere_exclusion"
    assert cluster.JarvisPatrickResult([0], [[0]]).method == "jarvis_patrick"
    assert cluster.LeidenResult([0], [[0]]).method == "leiden"
    assert cluster.HDBSCANResult([0], [[0]]).method == "hdbscan"
    assert cluster.AgglomerativeResult([0], [[0]]).method == "agglomerative"
    assert cluster.KMedoidsResult([0], [[0]]).method == "k_medoids"
    assert cluster.MurckoResult([0], [[0]]).method == "murcko"
    assert cluster.BitBirchResult([0], [[0]]).method == "bitbirch"


def test_one_item(mols):
    assert cluster.butina(mols[:1], 0.3, comparison="fingerprint").clusters == ((0,),)


def test_dropped_items_keep_the_callers_positions():
    mols = _descriptor_mols()
    for result in (cluster.sphere_exclusion(mols, 1.0, comparison="descriptor"),
                   cluster.jarvis_patrick(mols, k=3, kmin=1, comparison="descriptor"),
                   cluster.leiden(mols, k=3, comparison="descriptor")):
        assert result.num_samples == len(mols)
        assert result.labels[0] == -1
        assert all(0 not in members for members in result.clusters)
        assert sorted(m for members in result.clusters for m in members) == list(
            range(1, len(mols)))
        assert result.excluded == [[0, "missing-descriptor"]]


def test_matrix_from_distance_and_comparison_give_the_same_labels(mols):
    comparison = distance.FingerprintComparison(mols)
    matrix = distance.pdist(mols, "fingerprint")
    for function, threshold in ((cluster.butina, 0.6), (cluster.dbscan, 0.6)):
        from_matrix = function(matrix, threshold)
        from_comparison = function(comparison, threshold)
        assert from_comparison.labels.tolist() == from_matrix.labels.tolist()
        assert from_comparison.clusters == from_matrix.clusters


class _Owner:
    """A small object a weak reference can follow."""


@pytest.mark.parametrize("name", list(_RESULTS))
def test_a_native_owner_lives_as_long_as_the_result(name):
    cls = getattr(cluster, name)
    assert type(cls([0], [[0]], native_owner=None)) is cls
    owner = _Owner()
    alive = weakref.ref(owner)
    result = cls([0], [[0]], native_owner=owner)
    del owner
    gc.collect()
    assert alive() is not None
    # oecluster pickled the owner with the rest of the instance.
    assert type(pickle.loads(pickle.dumps(result)).__dict__["_native_owner"]) is _Owner
    del result
    gc.collect()
    assert alive() is None


@pytest.mark.parametrize("name", list(_RESULTS))
def test_the_constructor_signature_is_oeclusters(name):
    parameters = inspect.signature(getattr(cluster, name)).parameters.values()
    actual = [[p.name, p.kind.name, None if p.default is p.empty else repr(p.default)]
              for p in parameters]
    assert actual == _SIGNATURES[f"oecluster.{_OLD_NAMES.get(name, name)}"]


# _cluster._native_partition takes a `const Result&` through the conversion
# every such parameter uses, and returns (labels, clusters) as C++ received
# them, so these tests see what a native consumer such as report() reads.
def _native(result):
    return _cluster._native_partition(result)


def _python(result):
    return result.labels.tolist(), result.clusters


@pytest.mark.parametrize("name", list(_RESULTS))
def test_the_native_side_reads_the_python_partition(name):
    result = _RESULTS[name]()
    assert _native(result) == _python(result)


def test_the_native_side_reads_a_bitbirch_partition():
    result = cluster.bitbirch(_batch(), threshold=0.5)
    assert _native(result) == _python(result)


def test_the_native_side_reads_a_hand_built_result():
    result = cluster.Result([0, 0], [[0, 1]])
    assert _native(result) == ([0, 0], ((0, 1),))


def test_the_native_side_reads_an_edited_label(matrix):
    result = cluster.butina(matrix, 0.3)
    _native(result)
    result.labels[0] = 7
    labels, clusters = _native(result)
    assert labels[0] == 7
    assert (labels, clusters) == _python(result)


def test_the_native_side_reads_an_unpickled_result(matrix):
    original = cluster.butina(matrix, 0.3)
    original.labels[0] = 7
    for copied in (pickle.loads(pickle.dumps(original)), copy.deepcopy(original)):
        assert _native(copied) == _python(original)


def test_a_label_beyond_int_is_an_overflow_error():
    # oecluster's IntVector refused it with OverflowError. Where a C long is no
    # wider than an int, as on Windows, Python refuses it first in its own words.
    refused = "label does not fit a C int|too large to convert to C long"
    with pytest.raises(OverflowError, match=refused):
        _native(cluster.Result([2**40], [[0]]))
    result = cluster.butina(distance.pdist(_mols(FP_SMILES), "fingerprint"), 0.3)
    result.labels[0] = -(2**40)
    with pytest.raises(OverflowError, match=refused):
        _native(result)


def test_a_negative_member_is_an_overflow_error():
    # oecluster's SizeTVector refused it with OverflowError.
    with pytest.raises(OverflowError):
        _native(cluster.Result([0, 0], [[0, -1]]))


def test_a_member_past_the_labels_is_left_to_the_consumer():
    # oecluster's conversion passed it on, and the consumers that read members
    # refuse it with their own name in the message.
    assert _native(cluster.Result([0], [[0, 5]])) == ([0], ((0, 5),))


class _LooksLikeAResult:
    labels = np.array([0], dtype=np.intp)
    clusters = ((0,),)


@pytest.mark.parametrize("value", [None, object(), [0, 0], _LooksLikeAResult()],
                         ids=["None", "object", "list", "lookalike"])
def test_a_non_result_is_a_type_error(value):
    with pytest.raises(TypeError, match="argument 1 of _native_partition must be a clustering "
                                        "result"):
        _native(value)


def test_a_knn_graph_is_not_a_result(matrix):
    with pytest.raises(TypeError, match="must be a clustering result"):
        _native(cluster.knn_graph(matrix, 2))
