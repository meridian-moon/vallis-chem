geometry
========

``vallis.chem.geometry`` finds the points near a position.
:class:`~vallis.chem.geometry.NeighborGrid` sorts a set of points into cubic
cells once, so that each search looks at the cells around its center only.

.. code-block:: python

   from vallis.chem import geometry

   points = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (20.0, 0.0, 0.0)]  # or an (n, 3) array
   grid = geometry.NeighborGrid(points, cell_size=4.0)
   print(grid.candidates((0.0, 0.0, 0.0), reach=4.0))  # [0, 1]

A cell size close to the distance you will search works well. The result holds
every point within ``reach`` and may hold others, so test the exact distance.

API reference
-------------

.. automodule:: vallis.chem.geometry
   :members:
