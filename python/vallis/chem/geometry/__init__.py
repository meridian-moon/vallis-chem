"""vallis.chem.geometry - neighbor search over points in three dimensions.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_geometry_ext`` extension
loads.

:class:`NeighborGrid` takes a sequence of 3-sequences or an ``(n, 3)`` numpy
array of coordinates. :meth:`NeighborGrid.candidates` returns a list of point
indices in increasing order that holds every point within ``reach`` of
``center``, and may hold others, so test the exact distance. A center with a
non-finite coordinate, or a reach that is negative or not finite, returns an
empty list.

Example::

    from vallis.chem import geometry

    grid = geometry.NeighborGrid([(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)], cell_size=4.0)
    near = grid.candidates((1.0, 0.0, 0.0), reach=4.0)  # [0]
"""

from vallis.chem._geometry import NeighborGrid

__all__ = ["NeighborGrid"]
