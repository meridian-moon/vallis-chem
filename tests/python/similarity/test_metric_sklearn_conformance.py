"""Conformance tests against scikit-learn DistanceMetric formulas."""

from __future__ import annotations

import math

import numpy as np
import pytest

sklearn_metrics = pytest.importorskip(
    "sklearn.metrics",
    reason="scikit-learn is required for DistanceMetric conformance tests",
)


def _assert_close_or_nan(actual: float, expected: float) -> None:
    if math.isnan(expected):
        assert math.isnan(actual)
    else:
        assert actual == pytest.approx(expected)


DENSE_BINARY_METRICS = [
    "euclidean",
    "manhattan",
    "chebyshev",
    "minkowski",
    "seuclidean",
    "mahalanobis",
    "hamming",
    "canberra",
    "braycurtis",
    "jaccard",
    "matching",
    "dice",
    "kulsinski",
    "rogerstanimoto",
    "russellrao",
    "sokalmichener",
    "sokalsneath",
]


@pytest.mark.parametrize("sklearn_name", DENSE_BINARY_METRICS)
def test_dense_binary_distances_match_sklearn_distance_metric(sklearn_name):
    import sklearn  # type: ignore[import-untyped]

    from vallis.chem import fingerprint, similarity

    left = np.array([[1.0, 0.0, 1.0, 0.0, 0.0, 1.0]])
    right = np.array([[1.0, 1.0, 0.0, 0.0, 0.0, 0.0]])
    fp_left = fingerprint.Fingerprint.from_on_bits(6, [0, 2, 5], algorithm="unit-test")
    fp_right = fingerprint.Fingerprint.from_on_bits(6, [0, 1], algorithm="unit-test")
    weights = np.array([1.0, 0.5, 2.0, 1.5, 3.0, 4.0])
    variances = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
    inverse_covariance = np.diag([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])

    # (vallis metric, scikit-learn name, scikit-learn kwargs, matrix scikit-learn sees)
    cases = {
        "euclidean": (similarity.Metric.euclidean(), "euclidean", {}, None),
        "manhattan": (similarity.Metric.manhattan(), "manhattan", {}, None),
        "chebyshev": (similarity.Metric.chebyshev(), "chebyshev", {}, None),
        "minkowski": (
            similarity.Metric.minkowski(3.0, weights),
            "minkowski",
            {"p": 3.0, "w": weights},
            None,
        ),
        "seuclidean": (
            similarity.Metric.standardized_euclidean(variances),
            "seuclidean",
            {"V": variances},
            None,
        ),
        "mahalanobis": (
            similarity.Metric.mahalanobis(inverse_covariance.ravel()),
            "mahalanobis",
            {"VI": inverse_covariance},
            None,
        ),
        "hamming": (similarity.Metric.hamming(), "hamming", {}, None),
        "canberra": (similarity.Metric.canberra(), "canberra", {}, None),
        "braycurtis": (similarity.Metric.bray_curtis(), "braycurtis", {}, None),
        "jaccard": (similarity.Metric.jaccard(), "jaccard", {}, None),
        # scikit-learn 1.10 dropped "matching", which was the same function as
        # "hamming"; the boolean matrix keeps the comparison on the binary path.
        "matching": (similarity.Metric.matching(), "hamming", {}, bool),
        "dice": (similarity.Metric.dice(), "dice", {}, None),
        "kulsinski": (similarity.Metric.kulsinski(), "kulsinski", {}, None),
        "rogerstanimoto": (similarity.Metric.rogers_tanimoto(), "rogerstanimoto", {}, None),
        "russellrao": (similarity.Metric.russell_rao(), "russellrao", {}, None),
        "sokalmichener": (similarity.Metric.sokal_michener(), "sokalmichener", {}, None),
        "sokalsneath": (similarity.Metric.sokal_sneath(), "sokalsneath", {}, None),
    }
    metric, name, kwargs, dtype = cases[sklearn_name]
    try:
        sklearn_metric = sklearn_metrics.DistanceMetric.get_metric(name, **kwargs)
    except ValueError:
        pytest.skip(f"scikit-learn {sklearn.__version__} lacks {sklearn_name}")
    if dtype is not None:
        left, right = left.astype(dtype), right.astype(dtype)
    expected = sklearn_metric.pairwise(left, right)[0, 0]
    _assert_close_or_nan(similarity.compare(fp_left, fp_right, metric), expected)


def test_haversine_distance_matches_sklearn_distance_metric():
    from vallis.chem import fingerprint, similarity

    left = np.array([[1.0, 0.0]])
    right = np.array([[0.0, 1.0]])
    fp_left = fingerprint.Fingerprint.from_on_bits(2, [0], algorithm="unit-test")
    fp_right = fingerprint.Fingerprint.from_on_bits(2, [1], algorithm="unit-test")

    expected = sklearn_metrics.DistanceMetric.get_metric("haversine").pairwise(left, right)[0, 0]

    assert similarity.compare(fp_left, fp_right, similarity.Metric.haversine()) == pytest.approx(
        expected
    )
