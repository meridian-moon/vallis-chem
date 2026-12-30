"""Matrices of precomputed distances, clustered by Butina, which reads the probe's verdict.

``tests/python/distance/test_from_condensed.py`` holds the rest of oecluster's
tests of the precomputed-distance ingress and the probe.
"""

import numpy as np
import pytest

from vallis.chem import cluster, distance
from vallis.chem.distance import Matrix


def _metric_condensed(n=6, seed=1):
    """A genuine Euclidean distance matrix, in condensed form."""
    rng = np.random.default_rng(seed)
    points = rng.normal(size=(n, 3))
    diff = points[:, None, :] - points[None, :, :]
    square = np.sqrt((diff ** 2).sum(axis=-1))
    return square[np.triu_indices(n, k=1)], square


def test_a_metric_matrix_probes_clean_and_clusters():
    """Both capabilities stay unknown; the probe carries the whole burden.

    There is no metric object to interrogate here, so stamping ``zero_self``
    True would assert something the caller never said. Unknown is permissive,
    so the matrix still clusters. ``is_distance`` is unknown for the same
    reason: the argument's name is not evidence about the numbers in it.
    """
    condensed, _ = _metric_condensed(n=12)
    dm = Matrix.from_condensed(condensed)
    assert dm.metric_probe == "no_violations_found"
    assert dm.probe_violations == 0
    assert dm.probe_sampled > 0
    assert dm.is_distance == "unknown"
    assert dm.metric_capabilities == {'zero_self': "unknown",
                                      'triangle': "unknown"}
    assert dm.data_integrity == "complete"
    cluster.butina(dm, 1.0)


def test_a_planted_violation_is_found_and_refused():
    condensed = np.full(6, 0.1)   # n = 4
    condensed[1] = 10.0           # d(0, 2) >> d(0, 1) + d(1, 2)
    dm = Matrix.from_condensed(condensed, probe_triples=2000)
    assert dm.metric_probe == "violations_found"
    assert dm.probe_violations > 0
    with pytest.raises(ValueError, match="sampled triples"):
        cluster.butina(dm, 0.5)
    cluster.butina(dm, 0.5, allow_nonmetric=True)


def test_a_planted_violation_is_found_through_the_square_path():
    """Square input is a first-class ingress, and only the 1-D path was pinned.

    Forcing ``probe_triples=0`` whenever ``values.ndim == 2`` left every other
    test in this file passing, so a regression that skipped the probe for
    square matrices would have shipped: non-metric square input would cluster
    without ``allow_nonmetric=True``.
    """
    square = np.full((4, 4), 0.1)
    np.fill_diagonal(square, 0.0)
    square[0, 2] = square[2, 0] = 10.0   # d(0, 2) >> d(0, 1) + d(1, 2)
    dm = Matrix.from_condensed(square, probe_triples=2000)
    assert dm.metric_probe == "violations_found"
    assert dm.probe_violations > 0
    assert dm.probe_sampled > 0
    with pytest.raises(ValueError, match="sampled triples"):
        cluster.butina(dm, 0.5)
    cluster.butina(dm, 0.5, allow_nonmetric=True)


def test_the_probe_can_be_disabled():
    condensed = np.full(6, 0.1)
    condensed[1] = 10.0
    dm = Matrix.from_condensed(condensed, probe_triples=0)
    assert dm.metric_probe == "not_run"
    cluster.butina(dm, 0.5)


def test_check_false_skips_validation_and_the_probe():
    """The user-asserted-safe escape hatch.

    A negative entry and a planted violation both pass, and the probe does not
    run. The matrix is then indistinguishable at the gate from a 4.x matrix
    with no recorded provenance.
    """
    condensed = np.full(6, 0.1)
    condensed[1] = 10.0
    condensed[2] = -1.0
    dm = Matrix.from_condensed(condensed, check=False)
    assert dm.metric_probe == "not_run"
    assert dm.metric_capabilities == {'zero_self': "unknown",
                                      'triangle': "unknown"}
    assert dm.data_integrity == "unknown"
    cluster.butina(dm, 0.5)


def test_check_false_leaves_data_integrity_unknown(tmp_path):
    """A check that did not run must not stamp a positive fact.

    ``"complete"`` under ``check=False`` asserted a finiteness nothing had
    measured, and ``to_file`` wrote that claim into the ``.npz`` for
    ``from_file`` to read back verbatim, so it outlived the process that made
    it. ``"unknown"`` is what ``default_facts`` supplies and it never refuses
    on its own, so the same clean data still clusters under either flag.
    """
    condensed, _ = _metric_condensed(n=4)
    checked = Matrix.from_condensed(condensed, check=True)
    assert checked.data_integrity == "complete"

    dm = Matrix.from_condensed(condensed, check=False)
    assert dm.data_integrity == "unknown"
    cluster.butina(dm, 1.0)

    path = tmp_path / "unchecked.npz"
    dm.to_file(str(path))
    reloaded = distance.load(str(path))
    assert reloaded.data_integrity == "unknown"


@pytest.mark.parametrize("metric", ["cosine", "correlation", "sqeuclidean"])
def test_three_non_metric_scipy_distances_are_caught(metric):
    """Three of scipy's non-metric distances, among them, are caught here.

    A planted violation proves the arithmetic; this proves the sampler finds
    violations at the density these three produce. Measured on this 60-point
    set, out of 62129 distinct triples: cosine 7708 violations, correlation
    10440, sqeuclidean 9790.

    The probe tests the triangle inequality and nothing else, so a measure can
    be non-metric in a way no condensed input can reveal. ``russellrao`` is
    one: its self-distance is the fraction of features an item lacks (measured
    0.125, 0.375, 0.625 and 0.75 on individual boolean points), and a
    condensed array carries no diagonal to measure that on. It is also why
    ``zero_self`` stays ``"unknown"`` on this path.
    """
    scipy_distance = pytest.importorskip("scipy.spatial.distance")
    rng = np.random.default_rng(7)
    points = rng.normal(size=(60, 4))
    condensed = scipy_distance.pdist(points, metric=metric)
    dm = Matrix.from_condensed(condensed)
    assert dm.metric_probe == "violations_found"
    assert dm.probe_violations > 0
    with pytest.raises(ValueError, match="sampled triples"):
        cluster.butina(dm, 0.5)
    cluster.butina(dm, 0.5, allow_nonmetric=True)

