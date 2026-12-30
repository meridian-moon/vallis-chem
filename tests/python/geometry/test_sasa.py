"""Tests for vallis.chem.geometry.solvent_accessible_areas."""

import inspect
import math

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

import numpy as np

from vallis.chem import geometry

CENTERS = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (2.5, 1.5, 0.0)]
RADII = [1.7, 1.5, 1.6]


def sphere_area(radius):
    return 4.0 * math.pi * radius**2


def area_without_cap(radius, other, distance):
    """Area of a sphere outside another one that cuts off a cap of it."""
    height = radius - (distance**2 + radius**2 - other**2) / (2.0 * distance)
    return sphere_area(radius) - 2.0 * math.pi * radius * height


def test_one_sphere():
    areas = geometry.solvent_accessible_areas([(1.0, 2.0, 3.0)], [1.5])
    assert areas == pytest.approx([4 * math.pi * 2.9**2], rel=1e-9)


def test_two_spheres_analytic():
    areas = geometry.solvent_accessible_areas([(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)], [1.7, 1.5])
    expected = [area_without_cap(3.1, 2.9, 2.0), area_without_cap(2.9, 3.1, 2.0)]
    assert areas == pytest.approx(expected, rel=0.01)


def test_alternates_do_not_shield_each_other():
    centers = [(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)]
    areas = geometry.solvent_accessible_areas(
        centers, [1.5, 1.5], probe_radius=1.4, alternate_locations=["A", "B"]
    )
    assert areas == pytest.approx([sphere_area(2.9)] * 2, rel=1e-9)
    # A blank sphere shields both, however blank is written.
    centers.append((2.0, 0.0, 0.0))
    for blank in (" ", "", "\0"):
        areas = geometry.solvent_accessible_areas(
            centers, [1.5] * 3, alternate_locations=["A", "B", blank]
        )
        assert areas[0] == areas[1]
        assert areas[0] == pytest.approx(area_without_cap(2.9, 2.9, 2.0), rel=0.01)


def test_targets_and_types():
    every = geometry.solvent_accessible_areas(CENTERS, RADII)
    assert type(every) is np.ndarray
    assert every.dtype == np.float64
    assert every.shape == (3,)
    assert len(set(every.tolist())) == 3

    chosen = geometry.solvent_accessible_areas(CENTERS, RADII, targets=[2, 0])
    assert chosen.dtype == np.float64
    assert chosen.tolist() == [every[2], every[0]]

    from_arrays = geometry.solvent_accessible_areas(
        np.array(CENTERS),
        np.array(RADII),
        probe_radius=np.float64(1.4),
        alternate_locations=np.array([" ", " ", " "]),
        targets=np.array([2, 0]),
        point_count=np.int64(960),
    )
    assert from_arrays.tolist() == chosen.tolist()

    for targets in ([], np.array([], dtype=int)):
        none = geometry.solvent_accessible_areas(CENTERS, RADII, targets=targets)
        assert none.dtype == np.float64
        assert none.shape == (0,)
    assert geometry.solvent_accessible_areas([], []).shape == (0,)


def test_signature():
    parameters = inspect.signature(geometry.solvent_accessible_areas).parameters
    assert {name: p.default for name, p in parameters.items()} == {
        "centers": inspect.Parameter.empty,
        "radii": inspect.Parameter.empty,
        "probe_radius": 1.4,
        "alternate_locations": None,
        "targets": None,
        "point_count": 960,
    }


def test_probe_radius_and_point_count_are_used():
    bare = geometry.solvent_accessible_areas(CENTERS[:1], [1.5], probe_radius=0)
    assert bare == pytest.approx([sphere_area(1.5)], rel=1e-9)
    # The area is a whole number of tenths of the sphere.
    areas = geometry.solvent_accessible_areas(CENTERS, RADII, point_count=10)
    tenths = areas / [sphere_area(radius + 1.4) / 10 for radius in RADII]
    np.testing.assert_allclose(tenths, np.round(tenths), atol=1e-9)


def test_sphere_that_is_not_finite_gives_nan():
    areas = geometry.solvent_accessible_areas(
        [(0.0, 0.0, 0.0), (math.nan, 0.0, 0.0), (0.0, 0.0, 0.0)], [1.5, 1.5, math.nan]
    )
    assert areas[0] == pytest.approx(sphere_area(2.9), rel=1e-9)
    assert np.isnan(areas[1:]).all()


def test_refuses_lengths_and_shapes():
    for radii in (RADII[:2], [*RADII, 1.0], [[1.7], [1.5], [1.6]], 1.5):
        with pytest.raises(ValueError, match="radii"):
            geometry.solvent_accessible_areas(CENTERS, radii)
    for centers in (np.zeros((3, 2)), np.zeros(3), np.zeros((1, 3, 3)), 1.0):
        with pytest.raises(ValueError, match="centers"):
            geometry.solvent_accessible_areas(centers, RADII)
    for codes in ([" "] * 2, [" "] * 4, [], [[" "], [" "], [" "]]):
        with pytest.raises(ValueError, match="alternate_locations"):
            geometry.solvent_accessible_areas(CENTERS, RADII, alternate_locations=codes)
    for targets in ([[0, 1]], 0):
        with pytest.raises(ValueError, match="targets"):
            geometry.solvent_accessible_areas(CENTERS, RADII, targets=targets)
    with pytest.raises(ValueError, match="probe_radius"):
        geometry.solvent_accessible_areas(CENTERS, RADII, probe_radius=[1.4])
    with pytest.raises(ValueError, match="point_count"):
        geometry.solvent_accessible_areas(CENTERS, RADII, point_count=[960])


@pytest.mark.parametrize(
    ("name", "value"),
    [
        ("centers", [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (2.5, None, 0.0)]),
        ("centers", "abc"),
        ("radii", [1.7, 1.5, None]),
        ("radii", ["1.7", "1.5", "1.6"]),
        ("radii", np.ones(3, dtype=complex)),
        ("probe_radius", -1.0),
        ("probe_radius", math.nan),
        ("probe_radius", math.inf),
        ("probe_radius", None),
        ("probe_radius", "1.4"),
        ("alternate_locations", ["A", "B", "AB"]),
        ("alternate_locations", ["A", "B", "\u00e9"]),
        ("alternate_locations", ["A", "B", None]),
        ("alternate_locations", [0, 0, 0]),
        ("alternate_locations", 1),
        ("targets", [0, 3]),
        ("targets", [-1]),
        ("targets", [0.0]),
        ("targets", ["0"]),
        # A mask would be read as the indices 0 and 1.
        ("targets", [True, False, True]),
        ("targets", [2**70]),
        ("point_count", 0),
        ("point_count", -1),
        ("point_count", 960.0),
        ("point_count", None),
        ("point_count", 2**70),
    ],
)
def test_bad_values_raise_value_error(name, value):
    arguments = {"centers": CENTERS, "radii": RADII, name: value}
    with pytest.raises(ValueError):
        geometry.solvent_accessible_areas(**arguments)
