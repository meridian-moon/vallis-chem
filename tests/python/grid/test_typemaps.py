"""OESkewGrid typemaps: wrong OpenEye types are refused, results are native grids."""

from __future__ import annotations

import pytest

from vallis.chem import grid

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")


def _make_skew_grid(value: float):
    """Build a 5x5x5 OESkewGrid at a 1.0 A node interval with every node at *value*."""
    skew_grid = oegrid.OESkewGrid()
    assert skew_grid.SetDim(5, 5, 5)
    assert skew_grid.SetUnitCell(5.0, 5.0, 5.0, 90.0, 90.0, 90.0, 5, 5, 5)
    assert skew_grid.SetMid(0.0, 0.0, 0.0)
    values = oechem.OEFloatArray(skew_grid.GetSize())
    for i in range(skew_grid.GetSize()):
        values[i] = value
    assert skew_grid.SetValues(values, skew_grid.GetSize())
    return skew_grid


def test_scalar_grid_where_skew_grid_expected_raises_type_error():
    with pytest.raises(TypeError, match="OESkewGrid"):
        grid.get_grid_params(oegrid.OEScalarGrid())


def test_molecule_where_skew_grid_expected_raises_type_error():
    with pytest.raises(TypeError, match="OESkewGrid"):
        grid.scale_map(oechem.OEGraphMol(), 2.0)


def test_combine_maps_returns_a_native_oegrid_object():
    a = _make_skew_grid(1.0)
    b = _make_skew_grid(2.0)
    out = grid.combine_maps(a, b, grid.MapOp.ADD)
    assert type(out) is oegrid.OESkewGrid
