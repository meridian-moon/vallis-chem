#ifndef VALLIS_GEOMETRY_NEIGHBOR_GRID_H
#define VALLIS_GEOMETRY_NEIGHBOR_GRID_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace vallis::chem::geometry {

/// \brief A uniform grid of cubic cells over a set of points, for neighbor search.
///
/// Points with a non-finite coordinate are left out. Candidates() returns
/// every point in the cells that overlap a query cube, so callers still test
/// the exact distance; the grid only limits how many points they test. Points
/// in cells far outside the cube can also be returned: cell keys repeat every
/// 2^21 cells on an axis, and cell indices beyond 2^61 are clamped to it.
class NeighborGrid {
public:
    /// \brief Bin points into cubic cells with edges of cell_size.
    ///
    /// \throws std::invalid_argument if cell_size is not finite and positive.
    NeighborGrid(const std::vector<std::array<double, 3>>& points, double cell_size);

    /// \brief Indices of the points in cells overlapping the cube center +/- reach.
    ///
    /// Every point within reach of center is included; others may be too. This
    /// holds for the distance as a caller computes it in double precision:
    /// sqrt(dx*dx + dy*dy + dz*dz) <= reach, or the squared distance <=
    /// reach * reach where that product is finite.
    /// Indices are in increasing order, without duplicates. A center with a
    /// non-finite coordinate, or a reach that is negative or not finite, gives
    /// no indices. The time taken does not grow with reach beyond the number
    /// of occupied cells.
    std::vector<std::size_t> Candidates(const std::array<double, 3>& center, double reach) const;

private:
    std::int64_t CellIndex(double coordinate) const;
    static std::uint64_t Key(std::int64_t x, std::int64_t y, std::int64_t z);

    double cell_size_;
    std::unordered_map<std::uint64_t, std::vector<std::size_t>> cells_;
};

} // namespace vallis::chem::geometry

#endif // VALLIS_GEOMETRY_NEIGHBOR_GRID_H
