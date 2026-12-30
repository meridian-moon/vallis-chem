"""vallis.chem.geometry - neighbor search, superposition and accessible areas.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_geometry_ext`` extension
loads.

:class:`NeighborGrid` takes a sequence of 3-sequences or an ``(n, 3)`` numpy
array of coordinates. :meth:`NeighborGrid.candidates` returns a list of point
indices in increasing order that holds every point within ``reach`` of
``center``, and may hold others, so test the exact distance. A center with a
non-finite coordinate, or a reach that is negative or not finite, returns an
empty list.

:func:`superpose_points` finds the rotation and translation that bring one set
of points closest to another, with a weight for each pair of points if given. It
returns a :class:`PointSuperposition` with the :class:`RigidTransform` as
``transform`` and the weighted ``rmsd``. :meth:`RigidTransform.apply` moves a
point and :meth:`RigidTransform.inverse` gives the transform back. ``rotation``
and ``translation`` read as lists; to change one, assign it whole. ``transform``
is a copy, so keep it in a variable before changing it. A rotation you assign is
not checked, and :meth:`RigidTransform.inverse` needs a true rotation.

:func:`solvent_accessible_areas` measures how much of each sphere a solvent
probe can touch (Shrake-Rupley), given the centers and radii of all spheres and,
if there are any, their alternate location codes. It returns a numpy array.

Example::

    from vallis.chem import geometry

    grid = geometry.NeighborGrid([(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)], cell_size=4.0)
    near = grid.candidates((1.0, 0.0, 0.0), reach=4.0)  # [0]

    mobile = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 2.0, 0.0)]
    reference = [(5.0, 0.0, 0.0), (5.0, 1.0, 0.0), (3.0, 0.0, 0.0)]
    fit = geometry.superpose_points(reference, mobile)  # fit.rmsd is 0 to rounding
    fit.transform.apply((1.0, 0.0, 0.0))  # [5.0, 1.0, 0.0] to rounding

    areas = geometry.solvent_accessible_areas([(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)], [1.7, 1.5])
    areas.round(1)  # array([85.5, 65.5])
"""

from vallis.chem._geometry import (
    NeighborGrid,
    PointSuperposition,
    RigidTransform,
    solvent_accessible_areas,
    superpose_points,
)

__all__ = [
    "NeighborGrid",
    "PointSuperposition",
    "RigidTransform",
    "solvent_accessible_areas",
    "superpose_points",
]
