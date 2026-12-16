#ifndef VALLIS_MOLHEALTH_DETAIL_NEIGHBOR_GRID_H
#define VALLIS_MOLHEALTH_DETAIL_NEIGHBOR_GRID_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace Vallis::MolHealth::geometry {

/// \brief A uniform grid of cubic cells over a set of points, for neighbor search.
///
/// Points with a non-finite coordinate are left out. Candidates() returns
/// every point in the cells that overlap a query cube, so callers still test
/// the exact distance; the grid only limits how many points they test.
class NeighborGrid {
public:
    /// \throws std::invalid_argument if cell_size is not finite and positive.
    NeighborGrid(const std::vector<std::array<double, 3>>& points, double cell_size);

    /// \brief Indices of the points in cells overlapping the cube center +/- reach.
    ///
    /// Every point within reach of center is included; others may be too.
    /// Indices are in increasing order.
    std::vector<std::size_t> Candidates(const std::array<double, 3>& center, double reach) const;

private:
    std::int64_t CellIndex(double coordinate) const;
    static std::uint64_t Key(std::int64_t x, std::int64_t y, std::int64_t z);

    double cell_size_;
    std::unordered_map<std::uint64_t, std::vector<std::size_t>> cells_;
};

} // namespace Vallis::MolHealth::geometry

#endif // VALLIS_MOLHEALTH_DETAIL_NEIGHBOR_GRID_H
