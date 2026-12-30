#include "vallis/chem/geometry/neighbor_grid.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace vallis::chem::geometry {

namespace {

// Each axis index is packed into 21 bits, offset so that negative indices fit.
constexpr std::int64_t AXIS_OFFSET = 1'048'576; // 2^20
constexpr std::uint64_t AXIS_MASK = (std::uint64_t{1} << 21U) - 1U;

// Cell indices are clamped to this magnitude, so that the double-to-integer
// conversion is defined and the difference of two indices fits int64_t.
constexpr double CELL_LIMIT = 0x1p61;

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
    // The clamp is monotonic, and points and queries share it, so a clamped
    // query cube still covers every point the unclamped one would.
    return static_cast<std::int64_t>(
        std::clamp(std::floor(coordinate / cell_size_), -CELL_LIMIT, CELL_LIMIT));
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
    // A caller's computed distance can round down to the reach: by a few
    // epsilon relatively, or to nothing when its square underflows. The bounds
    // then step outward to cover the rounding of center +/- the widened reach.
    constexpr double INF = std::numeric_limits<double>::infinity();
    const double wide = reach * (1.0 + 8.0 * std::numeric_limits<double>::epsilon()) +
                        std::sqrt(std::numeric_limits<double>::min());
    const auto low = [&](double value) { return CellIndex(std::nextafter(value - wide, -INF)); };
    const auto high = [&](double value) { return CellIndex(std::nextafter(value + wide, INF)); };
    const std::int64_t x0 = low(center[0]);
    const std::int64_t x1 = high(center[0]);
    const std::int64_t y0 = low(center[1]);
    const std::int64_t y1 = high(center[1]);
    const std::int64_t z0 = low(center[2]);
    const std::int64_t z1 = high(center[2]);
    const auto x_span = static_cast<std::uint64_t>(x1 - x0);
    const auto y_span = static_cast<std::uint64_t>(y1 - y0);
    const auto z_span = static_cast<std::uint64_t>(z1 - z0);
    const auto append = [&found](const std::vector<std::size_t>& cell) {
        found.insert(found.end(), cell.begin(), cell.end());
    };
    // Loop over the cube only when it is no larger than the number of occupied
    // cells and narrower than the key period, so that no key is visited twice.
    // Spans below the period keep the product within uint64_t.
    const bool small_cube = x_span < AXIS_MASK && y_span < AXIS_MASK && z_span < AXIS_MASK &&
                            (x_span + 1) * (y_span + 1) * (z_span + 1) <= cells_.size();
    if (small_cube) {
        for (std::int64_t x = x0; x <= x1; ++x) {
            for (std::int64_t y = y0; y <= y1; ++y) {
                for (std::int64_t z = z0; z <= z1; ++z) {
                    const auto cell = cells_.find(Key(x, y, z));
                    if (cell != cells_.end()) {
                        append(cell->second);
                    }
                }
            }
        }
    } else {
        // Select the occupied cells whose keys the loop above would have
        // produced, comparing each axis modulo the key period.
        const std::uint64_t first = Key(x0, y0, z0);
        const auto within = [first](std::uint64_t key, unsigned int shift, std::uint64_t span) {
            return (((key >> shift) - (first >> shift)) & AXIS_MASK) <= span;
        };
        for (const auto& [key, cell] : cells_) {
            if (within(key, 42U, x_span) && within(key, 21U, y_span) && within(key, 0U, z_span)) {
                append(cell);
            }
        }
    }
    std::sort(found.begin(), found.end());
    return found;
}

} // namespace vallis::chem::geometry
