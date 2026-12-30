"""Tests for vallis.chem.geometry.NeighborGrid."""

import math

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

import numpy as np

from vallis.chem import geometry

ORIGIN = (0.0, 0.0, 0.0)


def test_namespace():
    assert geometry.__all__ == [
        "NeighborGrid",
        "PointSuperposition",
        "RigidTransform",
        "solvent_accessible_areas",
        "superpose_points",
    ]


def test_accepts_numpy_array():
    found = geometry.NeighborGrid(np.zeros((3, 3)), 1.0).candidates(ORIGIN, 1.0)
    assert found == [0, 1, 2]
    assert type(found) is list
    assert all(type(index) is int for index in found)


def test_accepts_list_of_tuples():
    grid = geometry.NeighborGrid([(0.0, 0.0, 0.0), (50.0, 0.0, 0.0)], 2.0)
    assert grid.candidates(ORIGIN, 1.0) == [0]
    assert grid.candidates([50, 0, 0], 1) == [1]


@pytest.mark.parametrize("dtype", [np.float32, np.int64])
def test_accepts_other_real_dtypes(dtype):
    points = np.array([[0, 0, 0], [50, 0, 0]], dtype=dtype)
    grid = geometry.NeighborGrid(points, 2.0)
    assert grid.candidates(np.array([50, 0, 0], dtype=dtype), 1.0) == [1]


@pytest.mark.parametrize("points", [[], (), np.zeros((0, 3))])
def test_empty_points_give_an_empty_grid(points):
    assert geometry.NeighborGrid(points, 1.0).candidates(ORIGIN, 1e9) == []


def test_keyword_arguments():
    grid = geometry.NeighborGrid(points=[ORIGIN], cell_size=1.0)
    assert grid.candidates(center=ORIGIN, reach=1.0) == [0]


def test_non_finite_points_are_left_out():
    grid = geometry.NeighborGrid([(math.nan, 0.0, 0.0), ORIGIN], 1.0)
    assert grid.candidates(ORIGIN, 1e9) == [1]


@pytest.mark.parametrize(
    ("center", "reach"),
    [
        ((math.nan, 0.0, 0.0), 1.0),
        ((math.inf, 0.0, 0.0), 1.0),
        (ORIGIN, math.nan),
        (ORIGIN, math.inf),
        (ORIGIN, -1.0),
    ],
)
def test_non_finite_or_negative_query_returns_nothing(center, reach):
    assert geometry.NeighborGrid([ORIGIN], 1.0).candidates(center, reach) == []


@pytest.mark.parametrize("cell_size", [0.0, -1.0, math.nan, math.inf])
def test_bad_cell_size_raises_value_error(cell_size):
    with pytest.raises(ValueError, match="cell size"):
        geometry.NeighborGrid([ORIGIN], cell_size)


@pytest.mark.parametrize("points", [np.zeros((3, 2)), np.zeros(6), np.zeros((0, 2))])
def test_wrong_shape_raises_value_error(points):
    with pytest.raises(ValueError):
        geometry.NeighborGrid(points, 1.0)


@pytest.mark.parametrize(
    "points",
    [
        [(0.0, 0.0, "a")],
        [(0.0, 0.0, "1.0")],
        [(0, 0, None)],
        [ORIGIN, (0.0, 0.0)],
        np.zeros((2, 3), dtype=complex),
        [(1j, 0.0, 0.0)],
        "abc",
        None,
        1.0,
    ],
)
def test_bad_points_raise_value_error(points):
    with pytest.raises(ValueError):
        geometry.NeighborGrid(points, 1.0)


@pytest.mark.parametrize(
    "center",
    [
        (0.0, 0.0),
        (0.0, 0.0, 0.0, 0.0),
        (0.0, 0.0, "1.0"),
        (0.0, 0.0, None),
        (0.0, 0.0, [1.0]),
        np.zeros(3, dtype=complex),
        np.zeros(3, dtype=np.complex64),
        np.zeros((3, 1)),
        "abc",
        b"abc",
        None,
        1.0,
    ],
)
def test_bad_center_raises_value_error(center):
    with pytest.raises(ValueError):
        geometry.NeighborGrid([ORIGIN], 1.0).candidates(center, 1.0)
