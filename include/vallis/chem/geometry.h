/**
 * @file geometry.h
 * @brief Umbrella header for vallis-chem's geometry module.
 *
 * Include this header to access all geometry functionality: neighbor search
 * over a set of points with a uniform grid, and the superposition of two sets
 * of points.
 *
 * @code
 * #include <vallis/chem/geometry.h>
 *
 * const vallis::chem::geometry::NeighborGrid grid(points, 4.0);
 * for (const std::size_t i : grid.Candidates(center, 4.0)) {
 *     // test the exact distance to points[i]
 * }
 *
 * const vallis::chem::geometry::PointSuperposition fit =
 *     vallis::chem::geometry::superpose_points(reference, mobile);
 * const std::array<double, 3> moved = fit.transform.Apply(mobile[0]);
 * @endcode
 */

#ifndef VALLIS_GEOMETRY_H
#define VALLIS_GEOMETRY_H

// geometry shares libvallis_chem's version macros (VALLIS_CHEM_VERSION_*).
#include "vallis/chem/io/version.h"

/**
 * @namespace vallis::chem::geometry
 * @brief Neighbor search and superposition of points in three dimensions.
 */

#include "vallis/chem/geometry/neighbor_grid.h"
#include "vallis/chem/geometry/superpose.h"

#endif // VALLIS_GEOMETRY_H
