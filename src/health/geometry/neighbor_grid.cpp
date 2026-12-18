#include "vallis/chem/health/detail/neighbor_grid.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vallis::chem::health::geometry {

namespace {

// Each axis index is packed into 21 bits, offset so that negative indices fit.
constexpr std::int64_t AXIS_OFFSET = 1'048'576; // 2^20
constexpr std::uint64_t AXIS_MASK = (std::uint64_t{1} << 21U) - 1U;

bool is_finite(const std::array<double, 3>& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

} // namespace

NeighborGrid::NeighborGrid(const std::vector<std::array<double, 3>>& points, double cell_size)
    : cell_size_(cell_size) {
    if (!std::isfinite(cell_size) || cell_size <= 0.0) {
        throw std::invalid_argument("neighbor grid cell size must be finite and positive");
    }
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!is_finite(points[i])) {
            continue;
        }
        cells_[Key(CellIndex(points[i][0]), CellIndex(points[i][1]), CellIndex(points[i][2]))]
            .push_back(i);
    }
}

std::int64_t NeighborGrid::CellIndex(double coordinate) const {
    return static_cast<std::int64_t>(std::floor(coordinate / cell_size_));
}

std::uint64_t NeighborGrid::Key(std::int64_t x, std::int64_t y, std::int64_t z) {
    const auto pack = [](std::int64_t value) {
        return static_cast<std::uint64_t>(value + AXIS_OFFSET) & AXIS_MASK;
    };
    return (pack(x) << 42U) | (pack(y) << 21U) | pack(z);
}

std::vector<std::size_t> NeighborGrid::Candidates(const std::array<double, 3>& center,
                                                  double reach) const {
    std::vector<std::size_t> found;
    if (!is_finite(center) || !std::isfinite(reach) || reach < 0.0) {
        return found;
    }
    const std::int64_t x0 = CellIndex(center[0] - reach);
    const std::int64_t x1 = CellIndex(center[0] + reach);
    const std::int64_t y0 = CellIndex(center[1] - reach);
    const std::int64_t y1 = CellIndex(center[1] + reach);
    const std::int64_t z0 = CellIndex(center[2] - reach);
    const std::int64_t z1 = CellIndex(center[2] + reach);
    for (std::int64_t x = x0; x <= x1; ++x) {
        for (std::int64_t y = y0; y <= y1; ++y) {
            for (std::int64_t z = z0; z <= z1; ++z) {
                const auto cell = cells_.find(Key(x, y, z));
                if (cell != cells_.end()) {
                    found.insert(found.end(), cell->second.begin(), cell->second.end());
                }
            }
        }
    }
    std::sort(found.begin(), found.end());
    return found;
}

} // namespace vallis::chem::health::geometry
