"""Tests for vallis.chem.geometry.superpose_points and its records."""

import gc
import inspect
import math

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

import numpy as np

from vallis.chem import geometry

IDENTITY = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
CORNERS = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 2.0, 0.0), (0.0, 0.0, 3.0)]


def kabsch(reference, mobile, weights):
    """Superpose with numpy's SVD: rotation, translation and weighted RMSD."""
    share = weights / weights.sum()
    reference_center = share @ reference
    mobile_center = share @ mobile
    x = mobile - mobile_center
    y = reference - reference_center
    u, _, vt = np.linalg.svd(y.T @ (share[:, None] * x))
    sign = np.sign(np.linalg.det(u) * np.linalg.det(vt))
    rotation = u @ np.diag([1.0, 1.0, sign]) @ vt
    squares = ((x @ rotation.T - y) ** 2).sum(axis=1)
    translation = reference_center - rotation @ mobile_center
    return rotation, translation, math.sqrt(share @ squares)


@pytest.mark.parametrize("seed", range(50))
def test_matches_numpy(seed):
    generator = np.random.default_rng(seed)
    count = int(generator.integers(4, 40))
    reference = generator.uniform(-20.0, 20.0, (count, 3))
    mobile = generator.uniform(-20.0, 20.0, (count, 3))
    if seed % 2:
        # Related by a rotation, or a reflection, with noise.
        orthogonal, _ = np.linalg.qr(generator.normal(size=(3, 3)))
        mobile = reference @ orthogonal + generator.normal(scale=0.5, size=(count, 3)) + 100.0
    weights = generator.uniform(0.01, 5.0, count)
    fit = geometry.superpose_points(reference, mobile, weights)
    rotation, translation, rmsd = kabsch(reference, mobile, weights)
    np.testing.assert_allclose(fit.transform.rotation, rotation, rtol=0, atol=1e-9)
    np.testing.assert_allclose(fit.transform.translation, translation, rtol=0, atol=1e-9)
    assert fit.rmsd == pytest.approx(rmsd, abs=1e-9)


def test_numpy_arrays_and_lists():
    shifted = [(x + 1.0, y, z) for x, y, z in CORNERS]
    from_lists = geometry.superpose_points(shifted, CORNERS, [1, 2, 3, 4])
    from_arrays = geometry.superpose_points(
        np.array(shifted, dtype=np.float32), np.array(CORNERS, dtype=int), np.array([1, 2, 3, 4])
    )
    for fit in (from_lists, from_arrays):
        assert type(fit) is geometry.PointSuperposition
        assert type(fit.transform) is geometry.RigidTransform
        rotation = fit.transform.rotation
        translation = fit.transform.translation
        assert type(rotation) is list
        assert all(type(row) is list for row in rotation)
        assert all(type(value) is float for row in rotation for value in row)
        assert type(translation) is list
        assert type(fit.rmsd) is float
        np.testing.assert_allclose(rotation, IDENTITY, atol=1e-12)
        np.testing.assert_allclose(translation, [1.0, 0.0, 0.0], atol=1e-12)
        assert fit.rmsd < 1e-9


def test_signature_and_keywords():
    signature = inspect.signature(geometry.superpose_points)
    assert list(signature.parameters) == ["reference", "mobile", "weights"]
    assert signature.parameters["weights"].default is None
    fit = geometry.superpose_points(mobile=CORNERS, reference=CORNERS, weights=None)
    assert fit.rmsd < 1e-9


def test_weights_choose_what_fits():
    reference = [*CORNERS, (50.0, 50.0, 50.0)]
    mobile = [*CORNERS, (0.0, 0.0, 0.0)]
    assert geometry.superpose_points(reference, mobile).rmsd > 1.0
    assert geometry.superpose_points(reference, mobile, [1, 1, 1, 1, 0]).rmsd < 1e-9


def test_empty_weights_are_all_one():
    reference = [(2.0 * x, y, z) for x, y, z in CORNERS]
    plain = geometry.superpose_points(reference, CORNERS)
    for weights in ([], (), np.zeros(0), [1.0] * 4):
        assert geometry.superpose_points(reference, CORNERS, weights).rmsd == plain.rmsd


def test_transform_apply_and_inverse():
    transform = geometry.superpose_points(
        [(5.0, 0.0, 0.0), (5.0, 1.0, 0.0), (3.0, 0.0, 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 2.0, 0.0)],
    ).transform
    image = transform.apply((1.0, 0.0, 0.0))
    assert type(image) is list
    assert image == pytest.approx([5.0, 1.0, 0.0], abs=1e-12)
    assert transform.apply(np.array([0, 2, 0])) == pytest.approx([3.0, 0.0, 0.0], abs=1e-12)
    assert transform.inverse().apply(image) == pytest.approx([1.0, 0.0, 0.0], abs=1e-12)


def test_transform_is_the_identity_until_set():
    transform = geometry.RigidTransform()
    assert transform.rotation == IDENTITY
    assert transform.translation == [0.0, 0.0, 0.0]
    transform.rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    transform.translation = (1, 2, 3)
    assert transform.rotation == [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
    assert transform.apply((1.0, 0.0, 0.0)) == [1.0, 3.0, 3.0]


@pytest.mark.parametrize("rotation", [None, 1.0, "abc", [[1, 0, 0]] * 2, [[1, 0]] * 3])
def test_bad_rotation_raises_value_error(rotation):
    transform = geometry.RigidTransform()
    with pytest.raises(ValueError, match="rotation"):
        transform.rotation = rotation
    assert transform.rotation == IDENTITY


def test_transform_outlives_the_superposition():
    fit = geometry.superpose_points([(1.0, 2.0, 3.0)], [(0.0, 0.0, 0.0)])
    transform = fit.transform
    del fit
    gc.collect()
    assert transform.translation == [1.0, 2.0, 3.0]
    # The copy is the caller's own.
    fit = geometry.superpose_points([(1.0, 2.0, 3.0)], [(0.0, 0.0, 0.0)])
    fit.transform.translation = (0.0, 0.0, 0.0)
    assert fit.transform.translation == [1.0, 2.0, 3.0]


def test_superposition_is_read_only():
    fit = geometry.superpose_points(CORNERS, CORNERS)
    with pytest.raises(AttributeError):
        fit.rmsd = 1.0
    with pytest.raises(AttributeError):
        fit.transform = geometry.RigidTransform()


@pytest.mark.parametrize(
    ("reference", "mobile", "weights"),
    [
        ([], [], None),
        (CORNERS, CORNERS[:3], None),
        (CORNERS, [*CORNERS[:3], (0.0, math.nan, 0.0)], None),
        ([*CORNERS[:3], (0.0, math.inf, 0.0)], CORNERS, None),
        (CORNERS, CORNERS, [1.0, 1.0, 1.0, -1.0]),
        (CORNERS, CORNERS, [1.0, 1.0, 1.0, math.nan]),
        (CORNERS, CORNERS, [0.0] * 4),
        (CORNERS, CORNERS, [1.0] * 3),
        (CORNERS, CORNERS, [1.0, 1.0, 1.0, None]),
        (CORNERS, CORNERS, [1.0, 1.0, 1.0, "1.0"]),
        (CORNERS, CORNERS, [[1.0], [1.0], [1.0], [1.0]]),
        (CORNERS, CORNERS, np.ones(4, dtype=complex)),
        (CORNERS, CORNERS, "abcd"),
        (CORNERS, CORNERS, 1.0),
        (CORNERS, "abc", None),
        (None, CORNERS, None),
        (np.zeros((4, 2)), CORNERS, None),
        ([(0.0, 0.0, "1.0")], [(0.0, 0.0, 0.0)], None),
    ],
)
def test_bad_input_raises_value_error(reference, mobile, weights):
    with pytest.raises(ValueError):
        geometry.superpose_points(reference, mobile, weights)


def test_error_names_the_argument():
    with pytest.raises(ValueError, match="mobile"):
        geometry.superpose_points(CORNERS, "abc")
    with pytest.raises(ValueError, match="point must"):
        geometry.RigidTransform().apply((1.0, 2.0))
