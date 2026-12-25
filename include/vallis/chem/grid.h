/**
 * @file grid.h
 * @brief Umbrella header for vallis-chem's grid module.
 *
 * Include this header to access all grid functionality: geometry and
 * interpolation helpers for OpenEye OESkewGrid maps, element-wise map
 * arithmetic, CCP4/MRC map reading and writing, unit cells and
 * crystallographic symmetry operators.
 *
 * @code
 * #include <vallis/chem/grid.h>
 *
 * vallis::chem::grid::MapFile map = vallis::chem::grid::read_map("map.ccp4");
 * vallis::chem::grid::scale_map(*map.grid, 2.0);
 * @endcode
 */

#ifndef VALLIS_GRID_H
#define VALLIS_GRID_H

// grid shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::grid
 * @brief Grid geometry, interpolation, map I/O, unit cells and symmetry operators.
 */

/**
 * @namespace vallis::chem::grid::detail
 * @brief Implementation helpers; shipped in the SDK but not stable API.
 */

#include "vallis/chem/grid/error.h"
#include "vallis/chem/grid/grid.h"
#include "vallis/chem/grid/grid_ops.h"
#include "vallis/chem/grid/map_io.h"
#include "vallis/chem/grid/symop.h"
#include "vallis/chem/grid/unit_cell.h"

#endif // VALLIS_GRID_H
