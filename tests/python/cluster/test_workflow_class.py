"""The workflow names as vallis-chem defines them: signatures, and ConsensusResult as a Result."""

import copy
import inspect
import json
import pickle
from pathlib import Path

import numpy as np
import pytest

from vallis.chem import _cluster, cluster, distance

# The signatures oecluster 5.30.0 had, read with inspect.signature, under the
# names the API map gives them now.
_SIGNATURES = json.loads(
    (Path(__file__).resolve().parents[3] / "docs" / "migration" / "oecluster-signatures.json")
    .read_text())
_RENAMED = {
    "Spec": "ClusteringSpec",
    "stability": "cluster_stability",
    "Stability": "ClusterStability",
    "StabilityRecord": "ClusterStabilityRecord",
}
_NAMES = ["Spec", "select_parameter", "ParameterSelection", "SweepRow", "stability",
          "Stability", "StabilityRecord", "consensus", "ConsensusResult", "ConsensusRecord"]


def _default_repr(default):
    return None if default is inspect.Parameter.empty else repr(default)


@pytest.mark.parametrize("name", _NAMES)
def test_the_signature_is_oeclusters(name):
    parameters = inspect.signature(getattr(cluster, name)).parameters.values()
    actual = [[p.name, p.kind.name, _default_repr(p.default)] for p in parameters]
    assert actual == _SIGNATURES[f"oecluster.{_RENAMED.get(name, name)}"]


def _blobs():
    """Eight points, two blobs of four: intra-blob 0.1, inter-blob 0.9."""
    values = [0.1 if (i < 4) == (j < 4) else 0.9
              for i in range(8) for j in range(i + 1, 8)]
    return distance.Matrix.from_condensed(np.array(values))


def _consensus():
    blobs = cluster.butina(_blobs(), threshold=0.2)
    return cluster.consensus([blobs, blobs])


def _hand_built():
    return cluster.ConsensusResult(
        [0, 0, 1, 1], [[0, 1], [2, 3]], matrix=None, threshold=0.5, spec=None,
        num_partitions=2, unobserved_pairs=0,
        records=(cluster.ConsensusRecord(0, 2, 1.0), cluster.ConsensusRecord(1, 2, 1.0)),
        item_consensus=np.ones(4), agreement=(1.0, 1.0))


def _evidence(result):
    return (result.threshold, result.spec, result.num_partitions,
            result.unobserved_pairs, result.records, result.item_consensus.tolist(),
            result.agreement, result.method, result.clusters)


def test_a_consensus_result_is_a_result_with_one_labels_array():
    result = _consensus()
    assert isinstance(result, cluster.Result)
    assert result.labels is result.labels
    assert result.labels.dtype == np.intp
    assert result.labels.flags.writeable
    assert result.method == "consensus"


def test_the_native_side_reads_an_edited_consensus_label():
    # report and the other C++ consumers read the labels Python holds, so an
    # edit counts, as it does for every other result.
    result = _consensus()
    result.labels[0] = 7
    labels, clusters = _cluster._native_partition(result)
    assert labels == result.labels.tolist()
    assert labels[0] == 7
    assert clusters == result.clusters
    with pytest.raises(ValueError):
        cluster.report(result, _blobs())


def test_a_consensus_result_copies_with_its_evidence():
    result = _consensus()
    result.labels[0] = 1
    copied = copy.copy(result)
    assert type(copied) is cluster.ConsensusResult
    assert copied.labels.tolist() == result.labels.tolist()
    assert copied.matrix is result.matrix
    assert _evidence(copied) == _evidence(result)


@pytest.mark.parametrize("roundtrip", [lambda value: pickle.loads(pickle.dumps(value)),
                                       copy.deepcopy], ids=["pickle", "deepcopy"])
def test_a_hand_built_consensus_result_pickles_as_edited(roundtrip):
    result = _hand_built()
    result.labels[3] = -1
    rebuilt = roundtrip(result)
    assert type(rebuilt) is cluster.ConsensusResult
    assert rebuilt.labels.tolist() == [0, 0, 1, -1]
    assert rebuilt.matrix is None
    assert _evidence(rebuilt) == _evidence(result)
    with pytest.raises(ValueError):
        rebuilt.item_consensus[0] = 0.0


def test_a_consensus_result_with_its_matrix_does_not_pickle():
    # The matrix does not pickle, as oecluster's did not.
    with pytest.raises(TypeError):
        pickle.dumps(_consensus())
