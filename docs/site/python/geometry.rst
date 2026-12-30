geometry
========

``vallis.chem.geometry`` finds the points near a position, superposes one set of
points on another, and measures the solvent-accessible areas of spheres.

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

Solvent-accessible areas
------------------------

:func:`~vallis.chem.geometry.solvent_accessible_areas` gives the area of each
sphere that a solvent probe can touch (Shrake and Rupley), in square angstroms
for lengths in angstroms, as a numpy array. The probe radius, 1.4 by default, is
added to every radius, and each sphere measured carries ``point_count`` points
(960 by default); its area is the share of them that no other sphere covers.

.. code-block:: python

   areas = geometry.solvent_accessible_areas([(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)], [1.7, 1.5])
   print(areas.round(1))  # [85.5 65.5]

   # Measure the first sphere only; the second still covers it
   print(geometry.solvent_accessible_areas(
       [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)], [1.7, 1.5], targets=[0]
   ).round(1))  # [85.5]

Every sphere covers the others, and ``targets`` chooses the ones measured. Two
spheres with different ``alternate_locations`` codes never cover each other, and
one without a code takes part with every code, measured once for each code of the
spheres that overlap it and given the largest area. A sphere whose center or
radius is not finite has the area NaN. The function knows spheres only: the radii
of atoms are yours to choose, and so is what counts. Copies of an atom that lie
on one another, as in an assembly or among symmetry mates
(:func:`vallis.chem.io.expand_assembly`, :func:`vallis.chem.io.symmetry_mates`),
cover part of each other, so count such atoms once.

In C++ the function is ``vallis::chem::geometry::solvent_accessible_areas``, in
``vallis/chem/geometry/sasa.h``. It takes a list of ``SasaSphere`` (center,
radius and alternate location code), the indices of the targets and the probe
radius, and throws ``std::invalid_argument`` for bad input.

API reference
-------------

.. automodule:: vallis.chem.geometry
   :members:
