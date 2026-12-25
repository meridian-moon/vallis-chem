#include "vallis/chem/grid/grid_ops.h"
#include "vallis/chem/grid/error.h"
#include "vallis/chem/grid/grid.h"

#include <oegrid.h>

#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

namespace vallis::chem::grid {

/// Render a grid's geometry for an error message: dimensions, centre, spacing.
static std::string DescribeGeometry(const OESystem::OESkewGrid& grid) {
    const GridParams gp = get_grid_params(grid);
    std::ostringstream out;
    out << std::setprecision(std::numeric_limits<float>::max_digits10);
    out << gp.x_dim << "x" << gp.y_dim << "x" << gp.z_dim << " centred at (" << grid.GetXMid()
        << ", " << grid.GetYMid() << ", " << grid.GetZMid() << ") spacing (" << gp.x_spacing << ", "
        << gp.y_spacing << ", " << gp.z_spacing << ")";
    return out.str();
}

void scale_map(OESystem::OESkewGrid& grid, const double factor) {
    const unsigned int size = grid.GetSize();
    float* values = grid.GetValues();
    for (unsigned int i = 0; i < size; ++i) {
        values[i] = static_cast<float>(values[i] * factor);
    }
}

OESystem::OESkewGrid* combine_maps(const OESystem::OESkewGrid& lhs, const OESystem::OESkewGrid& rhs,
                                   const MapOp op) {
    // same_grid_geometry compares dimensions, node origin, per-axis spacing and
    // the unit cell. The previous hand-rolled check ignored the origin, so grids
    // of the same shape at different positions were combined element-wise --
    // mixing densities from different points in space.
    if (!same_grid_geometry(lhs, rhs)) {
        throw GridError("Grids must have identical geometry for combination: left is " +
                        DescribeGeometry(lhs) + ", right is " + DescribeGeometry(rhs));
    }

    auto* result = new OESystem::OESkewGrid(lhs);
    const unsigned int size = result->GetSize();
    const float* lv = lhs.GetValues();
    const float* rv = rhs.GetValues();
    float* out = result->GetValues();

    for (unsigned int i = 0; i < size; ++i) {
        const float lval = lv[i];
        const float rval = rv[i];
        float combined = 0.0f;

        switch (op) {
            case MapOp::ADD:
                combined = lval + rval;
                break;
            case MapOp::SUBTRACT:
                combined = lval - rval;
                break;
            case MapOp::MIN:
                combined = std::min(lval, rval);
                break;
            case MapOp::MAX:
                combined = std::max(lval, rval);
                break;
        }

        out[i] = combined;
    }

    return result;
}

} // namespace vallis::chem::grid
