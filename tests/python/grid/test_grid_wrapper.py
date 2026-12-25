"""Grids returned to Python must be independently owned copies.

The wrapper used to delete OpenEye's allocation and swap in maptitude's
pointer, so the two runtimes freed each other's memory. These tests verify
that the returned grid is a correct, independently owned copy with the right
values and geometry.
"""

from __future__ import annotations

import gc

import pytest

from vallis.chem import grid

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")


def _fill(skew_grid, value: float):
    """Set every node of *skew_grid* to *value*.

    OESkewGrid has no per-element setter, so the whole array goes across in one
    SetValues call. GetValues hands back a copy, so writing to that would be
    discarded.
    """
    values = oechem.OEFloatArray(skew_grid.GetSize())
    for i in range(skew_grid.GetSize()):
        values[i] = value
    assert skew_grid.SetValues(values, skew_grid.GetSize())
    return skew_grid


def _make_grid(value: float = 1.0):
    # The 9x9x9 dims and the (0, 0, 0) midpoint are what the extents-box
    # constructor derived from [-4, -4, -4, 4, 4, 4] at a 1.0 A interval.
    skew_grid = oegrid.OESkewGrid()
    assert skew_grid.SetDim(9, 9, 9)
    assert skew_grid.SetUnitCell(9.0, 9.0, 9.0, 90.0, 90.0, 90.0, 9, 9, 9)
    assert skew_grid.SetMid(0.0, 0.0, 0.0)
    return _fill(skew_grid, value)


def _make_degenerate_grid(cell_edge: float, value: float):
    """Build a 9x9x9 grid whose node coordinates are all NaN.

    A zero or infinite cell edge leaves the sampling undefined, so every node
    coordinate comes back NaN and no geometry can be derived from the grid.
    """
    skew_grid = oegrid.OESkewGrid()
    assert skew_grid.SetDim(9, 9, 9)
    assert skew_grid.SetUnitCell(cell_edge, cell_edge, cell_edge, 90.0, 90.0, 90.0, 9, 9, 9)
    return _fill(skew_grid, value)


def test_combined_grid_has_the_expected_values() -> None:
    a = _make_grid(1.0)
    b = _make_grid(2.0)
    result = grid.combine_maps(a, b, grid.MapOp.ADD)
    assert result.GetSize() == a.GetSize()
    values = result.GetValues()
    for i in range(result.GetSize()):
        assert values[i] == pytest.approx(3.0)


def test_returned_grid_survives_its_inputs() -> None:
    """The result must still be readable and correct after its inputs are gone."""
    result = grid.combine_maps(_make_grid(1.0), _make_grid(2.0), grid.MapOp.ADD)
    # Belt and braces: refcounting has already freed the temporaries above.
    gc.collect()
    assert result.GetValues()[0] == pytest.approx(3.0)


def test_returned_grid_geometry_matches_the_input() -> None:
    a = _make_grid()
    result = grid.combine_maps(a, _make_grid(), grid.MapOp.ADD)
    assert result.GetXDim() == a.GetXDim()
    assert result.GetYDim() == a.GetYDim()
    assert result.GetZDim() == a.GetZDim()
    assert grid.same_grid_geometry(result, a)
    assert result.GetXMid() == pytest.approx(a.GetXMid())
    assert result.GetYMid() == pytest.approx(a.GetYMid())
    assert result.GetZMid() == pytest.approx(a.GetZMid())


def test_returned_grid_is_an_independent_copy() -> None:
    """Writing to the returned grid must not reach back into either input.

    The out typemap copy-assigns into a Python-owned grid rather than swapping
    pointers, so the result and the inputs must not share storage. Every other
    test in this file only reads the result, so an aliased buffer would satisfy
    all of them; it shows up here, as a wrong value in an input rather than as a
    crash.

    This file also used to reach the typemap's copy validation on its failing
    branch, through the two degenerate-grid tests below. Those now throw inside
    combine_maps, before it returns, and an out typemap only runs on a return.
    """
    a = _make_grid(1.0)
    b = _make_grid(2.0)
    result = grid.combine_maps(a, b, grid.MapOp.ADD)

    assert result.GetSize() == a.GetSize()
    assert grid.same_grid_geometry(result, a)
    assert result.GetValues()[0] == pytest.approx(3.0)

    _fill(result, 99.0)

    assert result.GetValues()[0] == pytest.approx(99.0)
    assert a.GetValues()[0] == pytest.approx(1.0)
    assert b.GetValues()[0] == pytest.approx(2.0)


def test_repeated_allocation_completes_without_error() -> None:
    """The return path must not throw or crash under repeated use."""
    for _ in range(300):
        result = grid.combine_maps(_make_grid(1.0), _make_grid(2.0), grid.MapOp.ADD)
        assert result.GetValues()[0] == pytest.approx(3.0)
        del result
    gc.collect()


def test_combine_maps_rejects_zero_cell_edge() -> None:
    """A zero cell edge leaves every node coordinate NaN.

    combine_maps gates on same_grid_geometry, which routes through
    get_grid_params and refuses a grid whose sampling cannot be measured, so
    the call is rejected before it computes anything.
    """
    grid_a = _make_degenerate_grid(0.0, 1.0)
    grid_b = _make_degenerate_grid(0.0, 2.0)
    with pytest.raises(grid.GridError):
        grid.combine_maps(grid_a, grid_b, grid.MapOp.ADD)


def test_combine_maps_rejects_infinite_cell_edge() -> None:
    """An infinite cell edge is refused on the same path as a zero one.

    OpenEye warns on stderr that SetSpacing cannot handle the value and leaves
    the node coordinates NaN, which get_grid_params then rejects.

    Whether an infinite edge reaches SetUnitCell at all is decided by
    OpenEye's own binding, and that differs by wheel: the 2026.1.0 macOS arm64
    and Windows x64 wheels pass it through, while the Linux aarch64 wheel's
    float argument check raises OverflowError first, so no such grid can be
    built there. Where that happens there is nothing for combine_maps to
    refuse, and the case is skipped rather than asserted against OpenEye.
    """
    try:
        grid_a = _make_degenerate_grid(float("inf"), 1.0)
        grid_b = _make_degenerate_grid(float("inf"), 2.0)
    except OverflowError as error:
        pytest.skip(f"this OpenEye build refuses an infinite cell edge: {error}")
    with pytest.raises(grid.GridError):
        grid.combine_maps(grid_a, grid_b, grid.MapOp.ADD)


def _make_anisotropic_grid(value: float = 1.0):
    """Build a grid with all three axes distinct in both dim and spacing.

    Uses dims (4, 5, 6) and spacing (0.5, 1.0, 2.0), giving edges (2.0, 5.0, 12.0).
    An x/y spacing or dim swap is immediately visible through get_grid_params.
    """
    skew_grid = oegrid.OESkewGrid()
    assert skew_grid.SetDim(4, 5, 6)
    assert skew_grid.SetUnitCell(2.0, 5.0, 12.0, 90.0, 90.0, 90.0, 4, 5, 6)
    assert skew_grid.SetMid(0.0, 0.0, 0.0)
    gp = grid.get_grid_params(skew_grid)
    assert gp.x_dim == 4
    assert gp.y_dim == 5
    assert gp.z_dim == 6
    assert gp.x_spacing == pytest.approx(0.5)
    assert gp.y_spacing == pytest.approx(1.0)
    assert gp.z_spacing == pytest.approx(2.0)
    return _fill(skew_grid, value)


def test_scale_map_preserves_anisotropic_geometry() -> None:
    """scale_map must preserve per-axis dims and spacings after in-place mutation.

    This test would fail if x and y dims or spacings were transposed by the
    non-const in typemap, because the fixture has all three axes distinct.
    """
    skew_grid = _make_anisotropic_grid(2.0)
    grid.scale_map(skew_grid, 3.0)
    gp = grid.get_grid_params(skew_grid)
    assert gp.x_dim == 4
    assert gp.y_dim == 5
    assert gp.z_dim == 6
    assert gp.x_spacing == pytest.approx(0.5)
    assert gp.y_spacing == pytest.approx(1.0)
    assert gp.z_spacing == pytest.approx(2.0)
    assert skew_grid.GetValues()[0] == pytest.approx(6.0)


def test_interpolate_density_batch_rejects_short_points():
    """A points list shorter than 3 * num_points is an error, not an overread."""
    skew_grid = _make_grid()
    with pytest.raises(grid.GridError):
        grid.interpolate_density_batch(skew_grid, [], 1)
    with pytest.raises(grid.GridError):
        grid.interpolate_density_batch(skew_grid, [1.0, 2.0, 3.0, 4.0], 1)


def test_interpolate_density_periodic_batch_rejects_short_points():
    """The periodic variant applies the same points-length check."""
    skew_grid = _make_grid()
    with pytest.raises(grid.GridError):
        grid.interpolate_density_periodic_batch(skew_grid, [], 1, 9.0, 9.0, 9.0)
    with pytest.raises(grid.GridError):
        grid.interpolate_density_periodic_batch(skew_grid, [1.0, 2.0, 3.0, 4.0], 1, 9.0, 9.0, 9.0)


def test_symop_vector_elements_survive_growth() -> None:
    ops = grid.SymOpVector()
    for op in grid.parse_symops("x+1/2,y,-z\n-x,y+1/4,z"):
        ops.append(op)
    held = [*list(ops), ops[0]]
    before = [(tuple(op.R), tuple(op.t)) for op in held]

    for _ in range(2000):
        ops.append(grid.SymOp())

    assert [(tuple(op.R), tuple(op.t)) for op in held] == before
