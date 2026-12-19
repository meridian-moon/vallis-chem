"""Metric capability predicates and the degenerate-input conventions they depend on."""

import math

import pytest

# Every metric factory that takes no arguments, with the capability answers it must report.
# Parameterized metrics are covered separately because their answers assume valid parameters.
CAPABILITIES = [
    # (factory name, has_zero_self_distance, satisfies_triangle_inequality)
    ("euclidean", True, True),
    ("manhattan", True, True),
    ("chebyshev", True, True),
    ("haversine", True, True),
    ("hamming", True, True),
    ("canberra", True, True),
    ("bray_curtis", True, False),
    ("jaccard", True, True),
    ("matching", True, True),
    ("dice", True, False),
    ("kulsinski", False, True),
    ("rogers_tanimoto", True, True),
    ("russell_rao", False, True),
    ("sokal_michener", True, True),
    ("sokal_sneath", True, True),
    ("tanimoto", False, False),
]


@pytest.mark.parametrize(("factory", "zero_self", "triangle"), CAPABILITIES)
def test_capability_predicates_report_the_documented_table(factory, zero_self, triangle):
    from vallis.chem import similarity

    metric = getattr(similarity.Metric, factory)()

    assert metric.has_zero_self_distance is zero_self
    assert metric.satisfies_triangle_inequality is triangle
    assert metric.is_symmetric is True


def test_parameterized_metric_capabilities_assume_valid_parameters():
    from vallis.chem import similarity

    minkowski_sub_one = similarity.Metric.minkowski(0.5)
    assert minkowski_sub_one.has_zero_self_distance is True
    assert minkowski_sub_one.satisfies_triangle_inequality is False

    for p in (1.0, 1.5, 3.0):
        assert similarity.Metric.minkowski(p).satisfies_triangle_inequality is True

    # Weights scale each term and change neither answer.
    assert similarity.Metric.minkowski(0.5, [1.0, 2.0]).satisfies_triangle_inequality is False
    assert similarity.Metric.minkowski(2.0, [1.0, 2.0]).satisfies_triangle_inequality is True

    standardized = similarity.Metric.standardized_euclidean([1.0, 2.0])
    assert standardized.has_zero_self_distance is True
    assert standardized.satisfies_triangle_inequality is True

    mahalanobis = similarity.Metric.mahalanobis([1.0, 0.0, 0.0, 1.0])
    assert mahalanobis.has_zero_self_distance is True
    assert mahalanobis.satisfies_triangle_inequality is True

    symmetric_tversky = similarity.Metric.tversky(0.5, 0.5)
    assert symmetric_tversky.is_symmetric is True
    assert symmetric_tversky.has_zero_self_distance is False
    assert symmetric_tversky.satisfies_triangle_inequality is False

    assert similarity.Metric.tversky(0.2, 0.8).is_symmetric is False


def test_validate_as_distance_metric_accepts_only_true_metrics():
    from vallis.chem import similarity

    for factory in (
        "euclidean",
        "manhattan",
        "chebyshev",
        "hamming",
        "canberra",
        "jaccard",
        "matching",
        "rogers_tanimoto",
        "sokal_michener",
        "sokal_sneath",
    ):
        getattr(similarity.Metric, factory)().validate_as_distance_metric()

    similarity.Metric.minkowski(1.0).validate_as_distance_metric()

    with pytest.raises(ValueError, match="Similarity metrics"):
        similarity.Metric.tanimoto().validate_as_distance_metric()
    with pytest.raises(ValueError, match="Similarity metrics"):
        similarity.Metric.tversky(0.5, 0.5).validate_as_distance_metric()
    with pytest.raises(ValueError, match="zero self-distance"):
        similarity.Metric.kulsinski().validate_as_distance_metric()
    with pytest.raises(ValueError, match="zero self-distance"):
        similarity.Metric.russell_rao().validate_as_distance_metric()
    with pytest.raises(ValueError, match="triangle inequality"):
        similarity.Metric.dice().validate_as_distance_metric()
    with pytest.raises(ValueError, match="triangle inequality"):
        similarity.Metric.bray_curtis().validate_as_distance_metric()
    with pytest.raises(ValueError, match="triangle inequality"):
        similarity.Metric.minkowski(0.5).validate_as_distance_metric()


def test_zero_self_distance_holds_for_two_empty_fingerprints():
    from vallis.chem import fingerprint, similarity

    empty = fingerprint.Fingerprint.from_on_bits(8, [], algorithm="unit-test")

    # The degenerate all-zero pair makes every boolean quotient 0/0. Metrics that claim
    # zero self-distance must still return 0.0 there rather than NaN.
    for factory in (
        "jaccard",
        "matching",
        "dice",
        "rogers_tanimoto",
        "sokal_michener",
        "sokal_sneath",
    ):
        metric = getattr(similarity.Metric, factory)()
        assert metric.has_zero_self_distance is True
        assert similarity.compare(empty, empty, metric) == 0.0


def test_nested_sets_violate_the_triangle_inequality_at_every_width():
    from vallis.chem import fingerprint, similarity

    # Random fingerprints do not expose this: sweeps at 64 and 2048 bits found zero Dice
    # violations. The violation needs nested sets, and it is dimension-independent.
    for width in (2, 8, 64, 2048):
        a = fingerprint.Fingerprint.from_on_bits(width, [0], algorithm="unit-test")
        b = fingerprint.Fingerprint.from_on_bits(width, [0, 1], algorithm="unit-test")
        c = fingerprint.Fingerprint.from_on_bits(width, [1], algorithm="unit-test")

        for factory, args in (("dice", ()), ("bray_curtis", ()), ("minkowski", (0.5,))):
            metric = getattr(similarity.Metric, factory)(*args)
            direct = similarity.compare(a, c, metric)
            detour = similarity.compare(a, b, metric) + similarity.compare(b, c, metric)

            assert direct > detour, f"{factory} at width {width}"
            assert metric.satisfies_triangle_inequality is False


def test_mahalanobis_rejects_a_negative_quadratic_form():
    from vallis.chem import fingerprint, similarity

    a = fingerprint.Fingerprint.from_on_bits(2, [0], algorithm="unit-test")
    b = fingerprint.Fingerprint.from_on_bits(2, [1], algorithm="unit-test")

    with pytest.raises(ValueError, match="positive semidefinite"):
        similarity.compare(a, b, similarity.Metric.mahalanobis([-1.0, 0.0, 0.0, -1.0]))
    with pytest.raises(ValueError, match="positive semidefinite"):
        similarity.compare(a, b, similarity.Metric.mahalanobis([1.0, 0.0, 0.0, -4.0]))

    assert similarity.compare(
        a, b, similarity.Metric.mahalanobis([1.0, 0.0, 0.0, 1.0])
    ) == pytest.approx(math.sqrt(2.0))

    # NaN is not a negative value, so the guard leaves genuine NaN propagation alone.
    nan = float("nan")
    assert math.isnan(similarity.compare(a, b, similarity.Metric.mahalanobis([nan, 0.0, 0.0, 1.0])))
