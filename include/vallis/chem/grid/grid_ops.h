/**
 * @file grid_ops.h
 * @brief Grid manipulation operations (scale, combine).
 */

#ifndef VALLIS_GRID_GRID_OPS_H
#define VALLIS_GRID_GRID_OPS_H

namespace OESystem {
class OESkewGrid;
}

namespace vallis::chem::grid {

/**
 * @brief Supported grid combination operations.
 */
enum class MapOp {
    ADD,      ///< Element-wise addition
    SUBTRACT, ///< Element-wise subtraction
    MIN,      ///< Element-wise minimum
    MAX       ///< Element-wise maximum
};

/**
 * @brief Scale a grid by multiplying all values by a scalar.
 *
 * Modifies the grid in place.
 *
 * @param grid Grid to scale (modified in place).
 * @param factor Scale factor.
 */
void scale_map(OESystem::OESkewGrid& grid, double factor);

/**
 * @brief Combine two grids element-wise.
 *
 * Both grids must have identical geometry (dimensions, node
 * origin, and per-axis spacing) as determined by same_grid_geometry. The
 * returned grid has the same geometry as the input grids.
 *
 * @param lhs Left-hand side grid.
 * @param rhs Right-hand side grid.
 * @param op Combination operation.
 * @return New grid with combined values. Caller owns the pointer.
 * @throws GridError If the grids have different geometry, or either grid's
 *         geometry cannot be derived. same_grid_geometry raises here where
 *         OEGridSameGeometry returned false for a grid it could not compare.
 * @throws CellError If either grid's geometry cannot be derived.
 */
OESystem::OESkewGrid* combine_maps(const OESystem::OESkewGrid& lhs, const OESystem::OESkewGrid& rhs,
                                   MapOp op);

} // namespace vallis::chem::grid

#endif // VALLIS_GRID_GRID_OPS_H
