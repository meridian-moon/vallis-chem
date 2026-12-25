/**
 * @file geometry.h
 * @brief Umbrella header for vallis-chem's geometry module.
 *
 * Include this header to access all geometry functionality: neighbor search
 * over a set of points with a uniform grid.
 *
 * @code
 * #include <vallis/chem/geometry.h>
 *
 * const vallis::chem::geometry::NeighborGrid grid(points, 4.0);
 * for (const std::size_t i : grid.Candidates(center, 4.0)) {
 *     // test the exact distance to points[i]
 * }
 * @endcode
 */

#ifndef VALLIS_GEOMETRY_H
#define VALLIS_GEOMETRY_H

// geometry shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::geometry
 * @brief Neighbor search over points in three dimensions.
 */

#include "vallis/chem/geometry/neighbor_grid.h"

#endif // VALLIS_GEOMETRY_H
