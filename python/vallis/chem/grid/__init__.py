"""vallis.chem.grid - density grid geometry, sampling and map I/O for OpenEye grids.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_grid_ext`` extension loads.
The grid code, ported from maptitude 0.6.5, is compiled into
``libvallis_chem``; functions take and return ``openeye.oegrid.OESkewGrid``
objects.

Errors raised by the C++ code are :class:`GridError`, :class:`CellError` and
:class:`SymOpError`, all subclasses of :class:`Error`.

Example::

    from vallis.chem import grid

    params = grid.get_grid_params(skew_grid)
    value = grid.interpolate_density(skew_grid, 1.0, 2.0, 3.0)
    total = grid.combine_maps(skew_grid, other, grid.MapOp.ADD)
"""

from __future__ import annotations

from vallis.chem import _grid
from vallis.chem._grid import (
    CellError,
    Double3Array,
    Double9Array,
    DoubleVector,
    Error,
    GridError,
    GridParams,
    SymOp,
    SymOpError,
    SymOpVector,
    UnitCell,
    UnitCellParams,
    UnsignedIntVector,
    combine_maps,
    get_atom_grid_points,
    get_grid_params,
    get_unit_cell,
    grid_contains,
    interpolate_density,
    interpolate_density_batch,
    interpolate_density_periodic,
    interpolate_density_periodic_batch,
    read_map,
    same_grid_geometry,
    scale_map,
    write_map,
)

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    # Geometry and symmetry types
    "UnitCell",
    "SymOp",
    "GridParams",
    "UnitCellParams",
    "MapOp",
    "OriginSource",
    # Grid sampling
    "get_grid_params",
    "get_unit_cell",
    "grid_contains",
    "same_grid_geometry",
    "interpolate_density",
    "interpolate_density_batch",
    "interpolate_density_periodic",
    "interpolate_density_periodic_batch",
    "get_atom_grid_points",
    # Map arithmetic
    "scale_map",
    "combine_maps",
    # Map I/O
    "read_map",
    "write_map",
    # Container types
    "DoubleVector",
    "UnsignedIntVector",
    "SymOpVector",
    "Double3Array",
    "Double9Array",
    # Exceptions
    "Error",
    "GridError",
    "CellError",
    "SymOpError",
]


class MapOp:
    """Element-wise operations for :func:`combine_maps`, as in C++."""

    ADD = _grid.MapOp_ADD
    SUBTRACT = _grid.MapOp_SUBTRACT
    MIN = _grid.MapOp_MIN
    MAX = _grid.MapOp_MAX


class OriginSource:
    """Which header record places a map when both encode a nonzero origin."""

    ORIGIN_RECORD = _grid.OriginSource_ORIGIN_RECORD
    NXSTART = _grid.OriginSource_NXSTART
