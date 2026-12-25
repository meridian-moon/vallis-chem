grid
====

``vallis.chem.grid`` reads and writes CCP4 and MRC density maps and samples
them. A map is an ``openeye.oegrid.OESkewGrid`` placed at the file's origin, and
its symmetry operators travel beside it as text. Grids must be axis-aligned
(orthorhombic); a skewed one raises :class:`~vallis.chem.grid.CellError`.

Reading and writing maps
------------------------

:func:`~vallis.chem.grid.read_map` returns a
:class:`~vallis.chem.grid.MapFile`, a tuple of the grid and its symmetry
operators. :func:`~vallis.chem.grid.write_map` reads the new file back before it
replaces the target.

.. code-block:: python

   from vallis.chem import grid

   density, symops = grid.read_map("tests/data/grid/1d26_2fofc.ccp4")
   operators = grid.parse_symops(symops)  # 8 for this map
   cell = grid.get_unit_cell(density)
   print(cell.a, cell.b, cell.c)

   # combine_maps returns a new grid; scale_map changes its grid in place
   other = grid.read_map("tests/data/grid/1d26_2fofc.ccp4").grid
   grid.scale_map(other, 2.0)
   total = grid.combine_maps(density, other, grid.MapOp.ADD)
   grid.write_map("total.ccp4", total, symops)

Sampling density
----------------

Interpolation is trilinear and takes Cartesian coordinates in angstroms. A point
outside the grid's nodes gets ``default_value``:

.. code-block:: python

   params = grid.get_grid_params(density)
   x, y, z = params.x_origin + 1.0, params.y_origin + 1.0, params.z_origin + 1.0
   value = grid.interpolate_density(density, x, y, z)

   # A batch takes one flat list, [x0, y0, z0, x1, ...], and the number of points
   values = grid.interpolate_density_batch(density, [x, y, z], 1)

The periodic functions wrap the point into the unit cell whose edges you pass.
Each edge must be a whole number of node intervals, either the axis's node count
or one less.

Errors
------

:class:`~vallis.chem.grid.GridError`, :class:`~vallis.chem.grid.CellError` and
:class:`~vallis.chem.grid.SymOpError` are subclasses of
:class:`~vallis.chem.grid.Error`.

Constants
---------

.. py:currentmodule:: vallis.chem.grid

.. py:attribute:: MapOp.ADD
                  MapOp.SUBTRACT
                  MapOp.MIN
                  MapOp.MAX

   Operations of :func:`combine_maps`, applied to each pair of nodes.

.. py:attribute:: OriginSource.ORIGIN_RECORD
                  OriginSource.NXSTART

   Which header record places a map that has both (``tiebreak`` of
   :func:`read_map`).

API reference
-------------

.. automodule:: vallis.chem.grid
   :members:
