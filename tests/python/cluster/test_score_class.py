"""The SAR and diversity result classes behave as oecluster's did."""

import copy
import inspect
import json
import math
import pickle
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
from openeye import oechem

from vallis.chem import _cluster, cluster, distance
from vallis.chem.cluster._diversity import _SEED_UNSET
from vallis.chem.cluster._input import MISSING

FP_SMILES = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1",
             "CC(=O)O", "CC(=O)OC", "CCN", "CCCN", "C1CCCCC1", "c1ccncc1"]

_LABELS = [0, 0, 1, 1, 2, 2, 0, 1, 2, -1, 0, 1]
_ACTIVITY = [1.0, 1.5, 4.0, 4.5, 8.0, 7.0, float("nan"), 5.0, 9.0, 3.0, 2.0, 4.2]
_CLASSES = ["a", "a", "b", "b", "c", "c", "", "b", "c", "a", "a", "b"]


def _mols():
    mols = []
    for smiles in FP_SMILES:
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smiles)
        mols.append(mol)
    return mols


@pytest.fixture
def matrix():
    return distance.pdist(_mols(), "fingerprint")


def _same(actual, expected):
    """Equality that counts two NaNs, and two sequences of them, as equal."""
    if isinstance(expected, float) and math.isnan(expected):
        return isinstance(actual, float) and math.isnan(actual)
    if isinstance(expected, (tuple, list)) and type(actual) is type(expected):
        return len(actual) == len(expected) and all(map(_same, actual, expected))
    return actual == expected


def _scores(matrix):
    """One of each class, each with a field that tells it from a default."""
    return [
        cluster.sar_coherence(_LABELS, _ACTIVITY, noise="singletons"),
        cluster.activity_landscape(matrix, _ACTIVITY, distance_threshold=0.6),
        cluster.modelability(matrix, _CLASSES),
        cluster.maxmin_select(matrix, count=4),
        cluster.circles(matrix, threshold=0.75, method="sequential"),
        cluster.vendi_score(matrix),
        cluster.vendi_score(matrix, order=2),
        cluster.logdet_diversity(matrix, ridge=0.1),
    ]


def _assert_same_score(actual, expected):
    assert type(actual) is type(expected)
    for name in type(expected)._FIELDS:
        assert _same(getattr(actual, name), getattr(expected, name)), name
    assert repr(actual) == repr(expected)


_COPIES: dict[str, Callable[[Any], Any]] = {
    "pickle": lambda value: pickle.loads(pickle.dumps(value)),
    "deepcopy": copy.deepcopy,
    "copy": copy.copy,
}


@pytest.mark.parametrize("how", list(_COPIES))
def test_scores_pickle(matrix, how):
    scores = _scores(matrix)
    # Fields that would read the same on a default-constructed object prove
    # nothing, so each class shows one of its own first.
    assert scores[0].clusters and scores[0].num_clusters == 4
    assert scores[1].num_cliffs > 0
    assert scores[2].classes and scores[2].num_classes == 3
    assert scores[3].indices and scores[3].stop == "count"
    assert scores[4].members and scores[4].method == "sequential"
    assert scores[5].min_eigenvalue is not None and scores[6].min_eigenvalue is None
    assert scores[7].score != 0.0
    for score in scores:
        _assert_same_score(_COPIES[how](score), score)


def test_the_row_tables_pickle_as_their_named_tuples(matrix):
    coherence = pickle.loads(pickle.dumps(cluster.sar_coherence(_LABELS, _ACTIVITY)))
    assert all(type(row) is cluster.ClusterActivity for row in coherence.clusters)
    concordance = pickle.loads(pickle.dumps(cluster.modelability(matrix, _CLASSES)))
    assert all(type(row) is cluster.ClassConcordance for row in concordance.classes)


def test_an_edited_field_pickles_as_edited(matrix):
    selection = cluster.maxmin_select(matrix, count=3)
    selection.stop = "edited"
    assert pickle.loads(pickle.dumps(selection)).stop == "edited"
    coherence = cluster.sar_coherence(_LABELS, _ACTIVITY)
    coherence.eta_squared = 0.25
    assert copy.deepcopy(coherence).eta_squared == 0.25


@pytest.mark.parametrize("index", range(8))
def test_a_new_attribute_is_refused_as_oeclusters_slots_refused_it(matrix, index):
    score = _scores(matrix)[index]
    with pytest.raises(AttributeError, match="has no attribute 'nmu_samples'"):
        score.nmu_samples = 1


@pytest.mark.parametrize("name", ["SARCoherence", "ActivityLandscape", "Modelability",
                                  "MaxMinSelection", "CirclesResult", "VendiResult",
                                  "LogDetResult"])
def test_the_public_classes_are_the_swig_classes(name):
    assert getattr(cluster, name) is getattr(_cluster, name)


@pytest.mark.parametrize("name", ["ClusterActivity", "ClassConcordance"])
def test_the_row_tables_are_named_tuples(name):
    row_type = getattr(cluster, name)
    assert issubclass(row_type, tuple)
    assert row_type._fields == tuple(row_type.__annotations__)


def test_the_scores_hold_python_values(matrix):
    for score in _scores(matrix):
        for name in type(score)._FIELDS:
            assert name in score.__dict__, (type(score).__name__, name)


# sar_coherence reads a result's labels as Python holds them, through the
# const Result& conversion, never the C++ object behind the proxy.
def _coherence_fields(coherence):
    return tuple(getattr(coherence, name) for name in cluster.SARCoherence._FIELDS)


def test_sar_coherence_reads_a_hand_built_result(matrix):
    algorithm = cluster.butina(matrix, 0.6)
    assert algorithm.num_clusters > 1
    activity = [float(i % 5) for i in range(algorithm.num_samples)]
    by_hand = cluster.Result(algorithm.labels.copy(), algorithm.clusters)
    expected = cluster.sar_coherence(algorithm, activity)
    assert _same(_coherence_fields(cluster.sar_coherence(by_hand, activity)),
                 _coherence_fields(expected))
    assert _same(_coherence_fields(cluster.sar_coherence(list(algorithm.labels), activity)),
                 _coherence_fields(expected))


def test_sar_coherence_reads_an_edited_label(matrix):
    result = cluster.butina(matrix, 0.6)
    activity = [float(i % 5) for i in range(result.num_samples)]
    before = cluster.sar_coherence(result, activity)
    result.labels[:] = 0
    result.labels[0] = 1
    after = cluster.sar_coherence(result, activity)
    assert after.num_clusters == 2
    assert after.eta_squared != before.eta_squared
    assert _same(_coherence_fields(after),
                 _coherence_fields(cluster.sar_coherence(list(result.labels), activity)))


def test_sar_coherence_reads_an_unpickled_result(matrix):
    result = cluster.butina(matrix, 0.6)
    result.labels[0] = 7
    activity = [float(i % 5) for i in range(result.num_samples)]
    expected = cluster.sar_coherence(list(result.labels), activity)
    for copied in (pickle.loads(pickle.dumps(result)), copy.deepcopy(result)):
        assert _same(_coherence_fields(cluster.sar_coherence(copied, activity)),
                     _coherence_fields(expected))


def test_sar_coherence_refuses_a_negative_member_as_value_error():
    """The conversion's OverflowError is reported as the label branch reports
    a label too wide, so both overloads raise one exception type."""
    with pytest.raises(ValueError, match="member indices that fit a native size_t"):
        cluster.sar_coherence(cluster.Result([0, 0], [[0, -1]]), [1.0, 2.0])


@pytest.mark.parametrize(("result", "match"), [
    (object(), "result must be a clustering result or a sequence of ints"),
    ([0.5, 1.0], "result must be a clustering result or a sequence of ints"),
    ({0: 0, 1: 1}, "not a mapping"),
    (None, "result must be a clustering result or a sequence of ints"),
])
def test_sar_coherence_names_a_result_it_cannot_read(result, match):
    with pytest.raises(TypeError, match=match):
        cluster.sar_coherence(result, [1.0, 2.0])


# The signatures oecluster 5.30.0 had, read with inspect.signature.
_SIGNATURES = json.loads(
    (Path(__file__).resolve().parents[3] / "docs" / "migration" / "oecluster-signatures.json")
    .read_text())
_NAMES = ["sar_coherence", "activity_landscape", "modelability", "maxmin_select", "circles",
          "vendi_score", "logdet_diversity", "SARCoherence", "ActivityLandscape",
          "Modelability", "ClusterActivity", "ClassConcordance", "MaxMinSelection",
          "CirclesResult", "VendiResult", "LogDetResult"]


def _default_repr(default):
    if default is inspect.Parameter.empty:
        return None
    if default is MISSING:
        return "<_MISSING>"
    if default is _SEED_UNSET:
        return "<_SEED_UNSET>"
    return repr(default)


@pytest.mark.parametrize("name", _NAMES)
def test_the_signature_is_oeclusters(name):
    parameters = inspect.signature(getattr(cluster, name)).parameters.values()
    actual = [[p.name, p.kind.name, _default_repr(p.default)] for p in parameters]
    assert actual == _SIGNATURES[f"oecluster.{name}"]
