geometry
========

``vallis.chem.geometry`` finds the points near a position and superposes one set
of points on another.

Finding the points near a position
----------------------------------

:class:`~vallis.chem.geometry.NeighborGrid` sorts a set of points into cubic
cells once, so that each search looks at the cells around its center only.

.. code-block:: python

   from vallis.chem import geometry

   points = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (20.0, 0.0, 0.0)]  # or an (n, 3) array
   grid = geometry.NeighborGrid(points, cell_size=4.0)
   print(grid.candidates((0.0, 0.0, 0.0), reach=4.0))  # [0, 1]

A cell size close to the distance you will search works well. The result holds
every point within ``reach`` and may hold others, so test the exact distance.

Superposing points
------------------

:func:`~vallis.chem.geometry.superpose_points` finds the rotation and translation
that bring the ``mobile`` points closest to the ``reference`` points, pair by
pair. It never reflects, and it changes neither list: the result holds the motion
and the RMSD that is left.

.. code-block:: python

   reference = [(10.0, 5.0, 0.0), (10.0, 6.0, 0.0), (8.0, 5.0, 0.0), (10.0, 5.0, 3.0)]
   mobile = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 2.0, 0.0), (0.0, 0.0, 3.5)]

   fit = geometry.superpose_points(reference, mobile)
   print(round(fit.rmsd, 3))  # 0.212

   # Leave the last pair, which does not match, out of the fit
   fit = geometry.superpose_points(reference, mobile, weights=[1, 1, 1, 0])
   print(round(fit.rmsd, 3))  # 0.0
   moved = fit.transform.apply(mobile[3])
   print([round(x, 3) for x in moved])  # [10.0, 5.0, 3.5]
   fit.transform.inverse().apply(moved)  # mobile[3] again, within rounding

Only the ratios of the weights count, and the RMSD is weighted too. For two
points, or points on a line, the turn about the line is arbitrary and can change
with the last digits of the input, so do not apply such a motion to points off
the line. ``fit.transform`` is a copy, so changing it leaves ``fit`` as it was.
Bad input, such as lists of different lengths or weights that are all 0, raises
``ValueError``.

In C++ the function is ``vallis::chem::geometry::superpose_points``, in
``vallis/chem/geometry.h``. Its ``PointSuperposition`` has the same members, the
methods are ``Apply`` and ``Inverse``, and bad input throws
``std::invalid_argument``.

API reference
-------------

.. automodule:: vallis.chem.geometry
   :members:
