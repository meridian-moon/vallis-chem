"""The report, agreement and representative classes behave as oecluster's did."""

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

from vallis.chem import _cluster, cluster, distance, fingerprint
from vallis.chem.cluster._input import MISSING

FP_SMILES = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1",
             "CC(=O)O", "CC(=O)OC", "CCN", "CCCN", "C1CCCCC1", "c1ccncc1"]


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


def _batch(num_items):
    return fingerprint.Batch.from_fingerprints(
        [fingerprint.Fingerprint.from_on_bits(64, [index % 8, 8 + index % 3, 20 + index])
         for index in range(num_items)])


def _same(actual, expected):
    """Equality that counts two NaNs, and two tuples of them, as equal."""
    if isinstance(expected, float) and math.isnan(expected):
        return isinstance(actual, float) and math.isnan(actual)
    if isinstance(expected, tuple) and type(actual) is type(expected):
        return len(actual) == len(expected) and all(map(_same, actual, expected))
    return actual == expected


def _report_values(report):
    names = [*type(report)._SCALAR_FIELDS, "method", "coverage_thresholds", "coverage_at",
             "noise_coverage_at", "records", "requested"]
    return {name: getattr(report, name) for name in names}


def _assert_same_report(actual, expected):
    assert type(actual) is type(expected)
    expected_values = _report_values(expected)
    actual_values = _report_values(actual)
    for name, value in expected_values.items():
        assert _same(actual_values[name], value), name
    assert repr(actual) == repr(expected)


def _assert_same_agreement(actual, expected):
    assert type(actual) is type(expected)
    for name in (*expected._TABLE_FIELDS, "requested"):
        assert _same(getattr(actual, name), getattr(expected, name)), name
    assert repr(actual) == repr(expected)


def _assert_same_representative(actual, expected):
    assert type(actual) is type(expected)
    assert actual.member == expected.member
    assert _same(actual.score, expected.score)
    assert type(actual.metrics) is type(expected.metrics)
    for name in expected.metrics._FIELDS:
        assert _same(getattr(actual.metrics, name), getattr(expected.metrics, name)), name


def _full_report(matrix):
    r = cluster.butina(matrix, 0.6)
    return cluster.report(r, matrix, compute_pair_rank_indices=True,
                          compute_per_cluster_records=True)


def _full_isim_report():
    batch = _batch(9)
    r = cluster.Result([0, 0, 0, 1, 1, 1, 2, 2, -1], [[0, 1, 2], [3, 4, 5], [6, 7]])
    return cluster.isim_report(r, batch, compute_centroid_indices=True,
                               compute_per_cluster_records=True)


def _agreement():
    return cluster.partition_agreement([0, 0, 1, 1, 2, -1], [0, 0, 1, 2, 2, 2],
                                       adjusted_mutual_information=True)


_COPIES: dict[str, Callable[[Any], Any]] = {
    "pickle": lambda value: pickle.loads(pickle.dumps(value)),
    "deepcopy": copy.deepcopy,
    "copy": copy.copy,
}


@pytest.mark.parametrize("how", list(_COPIES))
def test_reports_pickle(matrix, how):
    report = _full_report(matrix)
    assert report.records and report.requested.pair_rank_indices
    _assert_same_report(_COPIES[how](report), report)

    isim_report = _full_isim_report()
    assert isim_report.records and isim_report.coverage_at
    _assert_same_report(_COPIES[how](isim_report), isim_report)

    agreement = _agreement()
    _assert_same_agreement(_COPIES[how](agreement), agreement)


@pytest.mark.parametrize("how", list(_COPIES))
def test_representatives_and_comparisons_pickle(matrix, how):
    ranked = cluster.rank_representatives(range(6), matrix, threshold=0.5)
    assert len(ranked) == 6
    for each in ranked:
        _assert_same_representative(_COPIES[how](each), each)
    metrics = ranked[0].metrics
    copied = _COPIES[how](metrics)
    for name in metrics._FIELDS:
        assert _same(getattr(copied, name), getattr(metrics, name)), name

    comparison = cluster.compare_reports(
        cluster.report(cluster.butina(matrix, 0.4), matrix),
        cluster.report(cluster.butina(matrix, 0.7), matrix))
    copied = _COPIES[how](comparison)
    assert type(copied) is cluster.ReportComparison
    assert repr(copied) == repr(comparison)


def test_an_edited_agreement_pickles_as_edited():
    agreement = _agreement()
    agreement.homogeneity = 0.25
    assert pickle.loads(pickle.dumps(agreement)).homogeneity == 0.25


def test_report_accepts_a_result_built_by_hand(matrix):
    r = cluster.butina(matrix, 0.6)
    by_hand = cluster.Result(r.labels.copy(), r.clusters)
    options = {"compute_pair_rank_indices": True, "compute_per_cluster_records": True}
    expected = cluster.report(r, matrix, **options)
    actual = cluster.report(by_hand, matrix, **options)
    # The method names the result's class, which is all that differs.
    assert actual.method != expected.method
    _assert_same_report(actual, cluster.Report(expected, actual.method))


def test_report_accepts_an_unpickled_result(matrix):
    r = cluster.butina(matrix, 0.6)
    _assert_same_report(cluster.report(pickle.loads(pickle.dumps(r)), matrix),
                        cluster.report(r, matrix))


def test_agreement_reads_an_edited_label(matrix):
    r = cluster.butina(matrix, 0.6)
    assert r.num_clusters > 1
    snapshot = cluster.Result(r.labels.copy(), r.clusters)
    before = cluster.partition_agreement(r, snapshot)
    assert before.adjusted_rand_index == 1.0
    r.labels[0] = 1 if r.labels[0] != 1 else 0
    after = cluster.partition_agreement(r, snapshot)
    assert after.adjusted_rand_index < 1.0


def test_report_reads_an_edited_label(matrix):
    r = cluster.butina(matrix, 0.6)
    r.labels[0] = r.labels[0] + 1
    with pytest.raises(ValueError, match="sample 0"):
        cluster.report(r, matrix)


def test_isim_report_reads_an_edited_label():
    r = cluster.Result([0, 0, 1, 1], [[0, 1], [2, 3]])
    batch = _batch(4)
    cluster.isim_report(r, batch)
    r.labels[3] = 0
    with pytest.raises(ValueError, match="sample 3"):
        cluster.isim_report(r, batch)


def test_reports_are_read_only(matrix):
    report = _full_report(matrix)
    with pytest.raises(AttributeError, match="read-only"):
        report.silhouette = 0.0
    isim_report = _full_isim_report()
    with pytest.raises(AttributeError, match="read-only"):
        isim_report.num_clusters = 0


@pytest.mark.parametrize("name", ["Report", "ISimReport", "PartitionAgreement", "Representative",
                                  "RepresentativeMetrics", "RepresentativeOptions",
                                  "RepresentativeWeights"])
def test_the_public_classes_are_the_swig_classes(name):
    assert getattr(cluster, name) is getattr(_cluster, name)
    assert getattr(cluster, name).__module__ == "vallis.chem._cluster"


def test_a_report_holds_python_values(matrix):
    report = _full_report(matrix)
    assert isinstance(report.coverage_thresholds, tuple)
    assert all(type(record) is cluster.Record for record in report.records)
    assert type(report.requested) is cluster.ReportRequested
    isim_report = _full_isim_report()
    assert all(type(record) is cluster.ISimClusterRecord for record in isim_report.records)
    assert type(isim_report.requested) is cluster.ISimReportRequested
    assert type(_agreement().requested) is cluster.PartitionAgreementRequested


# The signatures oecluster 5.30.0 had, read with inspect.signature.
_SIGNATURES = json.loads(
    (Path(__file__).resolve().parents[3] / "docs" / "migration" / "oecluster-signatures.json")
    .read_text())
# Where the name changed (the API map's Python rows); the others kept theirs.
_OLD_NAMES = {
    "report": "cluster_report",
    "Record": "ClusterRecord",
    "Report": "ClusterReport",
    "ReportComparison": "ClusterReportComparison",
    "ReportRequested": "ClusterReportRequested",
    "Representative": "ClusterRepresentative",
}
_NAMES = ["report", "compare_reports", "isim", "isim_report", "partition_agreement",
          "scaffold_agreement", "representative", "rank_representatives",
          "select_representatives", "Record", "Report", "ReportComparison", "ReportRequested",
          "ISimClusterRecord", "ISimReport", "ISimReportRequested", "PartitionAgreement",
          "PartitionAgreementRequested", "Representative", "RepresentativeMetrics"]


def _default_repr(default):
    if default is inspect.Parameter.empty:
        return None
    if default is MISSING:
        return "<_MISSING>"
    return repr(default)


@pytest.mark.parametrize("name", _NAMES)
def test_the_signature_is_oeclusters(name):
    parameters = inspect.signature(getattr(cluster, name)).parameters.values()
    actual = [[p.name, p.kind.name, _default_repr(p.default)] for p in parameters]
    assert actual == _SIGNATURES[f"oecluster.{_OLD_NAMES.get(name, name)}"]


@pytest.mark.parametrize("name", ["RepresentativeOptions", "RepresentativeWeights"])
def test_the_options_construct_without_arguments(name):
    getattr(cluster, name)()
