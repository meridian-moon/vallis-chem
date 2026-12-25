#include <gtest/gtest.h>

#include "vallis/chem/geometry.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace vallis::chem::geometry::test {

namespace {

using Point = std::array<double, 3>;

// Compares one query with brute force: the result is strictly increasing and
// holds every point within reach of center.
void expect_superset(const std::vector<Point>& points, const std::vector<std::size_t>& found,
                     const Point& center, double reach) {
    EXPECT_EQ(std::adjacent_find(found.begin(), found.end(), std::greater_equal<>()), found.end())
        << "candidates are not strictly increasing";
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double distance = std::hypot(points[i][0] - center[0], points[i][1] - center[1],
                                           points[i][2] - center[2]);
        if (distance <= reach) {
            EXPECT_TRUE(std::binary_search(found.begin(), found.end(), i)) << "point " << i;
        }
    }
}

std::vector<Point> random_points(std::size_t count, double edge, unsigned int seed) {
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> coordinate(-edge / 2.0, edge / 2.0);
    std::vector<Point> points(count);
    for (auto& point : points) {
        for (auto& value : point) {
            value = coordinate(generator);
        }
    }
    return points;
}

// Either of the two ways a caller is likely to test the distance.
bool accepted(const Point& point, const Point& center, double reach) {
    const double dx = point[0] - center[0];
    const double dy = point[1] - center[1];
    const double dz = point[2] - center[2];
    const double squared = dx * dx + dy * dy + dz * dz;
    return std::sqrt(squared) <= reach || squared <= reach * reach;
}

double nudged(double value, int ulps) {
    const double toward = ulps < 0 ? -std::numeric_limits<double>::infinity()
                                   : std::numeric_limits<double>::infinity();
    for (int i = 0; i < std::abs(ulps); ++i) {
        value = std::nextafter(value, toward);
    }
    return value;
}

} // namespace

TEST(NeighborGrid, RejectsNonPositiveOrNonFiniteCellSize) {
    const std::vector<std::array<double, 3>> points{{0.0, 0.0, 0.0}};
    EXPECT_THROW(geometry::NeighborGrid(points, 0.0), std::invalid_argument);
    EXPECT_THROW(geometry::NeighborGrid(points, -1.0), std::invalid_argument);
    EXPECT_THROW(geometry::NeighborGrid(points, std::numeric_limits<double>::quiet_NaN()),
                 std::invalid_argument);
    EXPECT_THROW(geometry::NeighborGrid(points, std::numeric_limits<double>::infinity()),
                 std::invalid_argument);
}

TEST(NeighborGrid, CandidatesIncludeEveryPointWithinReachInIncreasingOrder) {
    // Points on a lattice spanning several cells, including negative coordinates.
    std::vector<std::array<double, 3>> points;
    for (int x = -4; x <= 4; ++x) {
        for (int y = -4; y <= 4; ++y) {
            points.push_back({1.3 * x, 1.3 * y, 0.7 * x - 0.4 * y});
        }
    }
    const geometry::NeighborGrid grid(points, 2.0);
    const std::array<double, 3> center{0.5, -0.8, 0.3};
    const double reach = 3.1;
    const auto found = grid.Candidates(center, reach);
    EXPECT_TRUE(std::is_sorted(found.begin(), found.end()));
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double dx = points[i][0] - center[0];
        const double dy = points[i][1] - center[1];
        const double dz = points[i][2] - center[2];
        if (std::sqrt(dx * dx + dy * dy + dz * dz) <= reach) {
            EXPECT_TRUE(std::binary_search(found.begin(), found.end(), i)) << "point " << i;
        }
    }
    // The grid limits the search: far points are not all returned.
    EXPECT_LT(found.size(), points.size());
}

TEST(NeighborGrid, PointsWithNonFiniteCoordinatesAreNeverReturned) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<std::array<double, 3>> points{
        {0.0, 0.0, 0.0}, {nan, 0.0, 0.0}, {0.0, inf, 0.0}, {0.5, 0.5, 0.5}};
    const geometry::NeighborGrid grid(points, 2.0);
    const auto found = grid.Candidates({0.0, 0.0, 0.0}, 100.0);
    EXPECT_EQ(found, (std::vector<std::size_t>{0, 3}));
}

TEST(NeighborGrid, CandidatesAreASupersetOfTrueNeighbors) {
    const auto points = random_points(1000, 30.0, 12345U);
    const NeighborGrid grid(points, 2.0);
    for (const auto& center : random_points(50, 30.0, 67890U)) {
        expect_superset(points, grid.Candidates(center, 4.0), center, 4.0);
    }
}

TEST(NeighborGrid, NonFinitePointsAreLeftOut) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const NeighborGrid grid({{0.0, 0.0, 0.0}, {0.0, 0.0, nan}}, 1.0);
    EXPECT_EQ(grid.Candidates({0.0, 0.0, 0.0}, 1.0), (std::vector<std::size_t>{0}));
    EXPECT_EQ(grid.Candidates({0.0, 0.0, 0.0}, 1e9), (std::vector<std::size_t>{0}));
}

TEST(NeighborGrid, BadCellSizeThrows) {
    const std::vector<Point> points;
    for (const double cell_size : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(),
                                   std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(NeighborGrid(points, cell_size), std::invalid_argument) << cell_size;
    }
}

TEST(NeighborGrid, NonFiniteOrNegativeQueriesReturnNothing) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const NeighborGrid grid({{0.0, 0.0, 0.0}}, 1.0);
    EXPECT_TRUE(grid.Candidates({nan, 0.0, 0.0}, 1.0).empty());
    EXPECT_TRUE(grid.Candidates({0.0, inf, 0.0}, 1.0).empty());
    EXPECT_TRUE(grid.Candidates({0.0, 0.0, 0.0}, nan).empty());
    EXPECT_TRUE(grid.Candidates({0.0, 0.0, 0.0}, inf).empty());
    EXPECT_TRUE(grid.Candidates({0.0, 0.0, 0.0}, -1.0).empty());
}

// A cube of 8e27 cells: looping over it would never finish.
TEST(NeighborGrid, HugeReachReturnsEveryPoint) {
    const auto points = random_points(100, 30.0, 1U);
    const NeighborGrid grid(points, 1.0);
    const auto found = grid.Candidates({0.0, 0.0, 0.0}, 1e9);
    EXPECT_EQ(found.size(), points.size());
    expect_superset(points, found, {0.0, 0.0, 0.0}, 1e9);
}

// The cube has more cells than are occupied but is far from spanning the keys.
TEST(NeighborGrid, ReachAboveTheOccupiedCellCountStillExcludesFarCells) {
    const std::vector<Point> points{
        {-3.0, -3.0, -3.0}, {500.0, 0.0, 0.0}, {3.0, 3.0, 3.0}, {0.0, -500.0, 0.0}};
    const NeighborGrid grid(points, 1.0);
    EXPECT_EQ(grid.Candidates({0.0, 0.0, 0.0}, 10.0), (std::vector<std::size_t>{0, 2}));
}

// The quotient of these coordinates and the cell size does not fit int64_t.
TEST(NeighborGrid, CoordinatesBeyondTheCellIndexRangeAreClamped) {
    const std::vector<Point> points{{1e300, 1e300, 1e300},
                                    {-1e300, -1e300, -1e300},
                                    {0.0, 0.0, 0.0},
                                    {1e300, 0.0, -1e300},
                                    {std::numeric_limits<double>::max(), 0.0, 0.0}};
    const NeighborGrid grid(points, 1e-3);
    for (const auto& center : points) {
        for (const double reach : {0.0, 1.0, 1e300, std::numeric_limits<double>::max()}) {
            expect_superset(points, grid.Candidates(center, reach), center, reach);
        }
    }
}

TEST(NeighborGrid, TinyCellSizeKeepsTheSuperset) {
    const auto points = random_points(200, 30.0, 2U);
    const NeighborGrid grid(points, 1e-300);
    for (const auto& center : {points[0], points[1], Point{0.0, 0.0, 0.0}}) {
        for (const double reach : {0.0, 4.0, 100.0}) {
            expect_superset(points, grid.Candidates(center, reach), center, reach);
        }
    }
}

// Packed keys repeat every 2^21 cells on an axis.
TEST(NeighborGrid, PointsWhoseKeysRepeatAreReturnedOnce) {
    constexpr double PERIOD = 2'097'152.0; // 2^21
    const std::vector<Point> points{{0.5, 0.5, 0.5},
                                    {PERIOD + 0.5, 0.5, 0.5},
                                    {0.5, -PERIOD + 0.5, 0.5},
                                    {0.5, 0.5, 3.0 * PERIOD + 0.5},
                                    {PERIOD - 0.5, 0.5, 0.5}};
    const NeighborGrid grid(points, 1.0);
    for (const auto& center : points) {
        for (const double reach : {1.0, 100.0, PERIOD - 2.0, PERIOD, 4.0 * PERIOD}) {
            expect_superset(points, grid.Candidates(center, reach), center, reach);
        }
    }
}

// The computed distance is exactly the reach, but center - reach rounds up to
// the next cell.
TEST(NeighborGrid, PointRoundedOntoTheLowerEdgeOfTheReachIsACandidate) {
    const Point point{std::nextafter(1.0, 0.0), 0.0, 0.0};
    const Point center{2.0, 0.0, 0.0};
    ASSERT_TRUE(accepted(point, center, 1.0));
    EXPECT_EQ(NeighborGrid({point}, 1.0).Candidates(center, 1.0), (std::vector<std::size_t>{0}));
}

// The same on the other side: center + reach stays in the cell below the point.
TEST(NeighborGrid, PointRoundedOntoTheUpperEdgeOfTheReachIsACandidate) {
    const Point point{1.0, 0.0, 0.0};
    const Point center{std::nextafter(1.0, 0.0) - 1.0, 0.0, 0.0};
    ASSERT_TRUE(accepted(point, center, 1.0));
    EXPECT_EQ(NeighborGrid({point}, 1.0).Candidates(center, 1.0), (std::vector<std::size_t>{0}));
}

// The squared distance underflows to zero, which a reach of 0 accepts.
TEST(NeighborGrid, PointWhoseSquaredDistanceUnderflowsIsACandidate) {
    const Point point{-1e-200, 0.0, 0.0};
    const Point center{1e-200, 0.0, 0.0};
    ASSERT_TRUE(accepted(point, center, 0.0));
    EXPECT_EQ(NeighborGrid({point}, 1.0).Candidates(center, 0.0), (std::vector<std::size_t>{0}));
}

// Points within a few ulps of both a cell boundary and the sphere surface.
TEST(NeighborGrid, PointsAtTheEdgeOfTheReachAreCandidates) {
    // A fixed seed keeps the test reproducible.
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(2468U);
    std::uniform_int_distribution<int> ulps(-4, 4);
    std::uniform_int_distribution<int> choice(0, 5);
    std::uniform_real_distribution<double> unit(-1.0, 1.0);
    std::size_t tested = 0;
    std::size_t missed = 0;
    for (const double magnitude : {1.0, 100.0, 1e6}) {
        for (const double cell_size : {0.1, 1.0, 1.7}) {
            for (int trial = 0; trial < 600; ++trial) {
                const std::array<double, 4> reaches{0.0, cell_size, 2.5 * cell_size,
                                                    1.0 + unit(generator)};
                const double reach = reaches[static_cast<std::size_t>(trial) % reaches.size()];
                // Along an axis for half of the trials, diagonal for the rest.
                Point direction{0.0, 0.0, 0.0};
                if (trial % 2 == 0) {
                    const int side = choice(generator);
                    direction[static_cast<std::size_t>(side / 2)] = side % 2 == 0 ? 1.0 : -1.0;
                } else {
                    direction = {unit(generator), unit(generator), unit(generator)};
                    const double length = std::hypot(direction[0], direction[1], direction[2]);
                    for (auto& value : direction) {
                        value /= length;
                    }
                }
                Point edge{};
                Point center{};
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    edge[axis] = std::round(magnitude * unit(generator) / cell_size) * cell_size;
                    center[axis] = nudged(edge[axis] - reach * direction[axis], ulps(generator));
                }
                std::vector<Point> points(8);
                for (auto& point : points) {
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        point[axis] = nudged(edge[axis], ulps(generator));
                    }
                }
                const auto found = NeighborGrid(points, cell_size).Candidates(center, reach);
                for (std::size_t i = 0; i < points.size(); ++i) {
                    if (accepted(points[i], center, reach)) {
                        ++tested;
                        if (!std::binary_search(found.begin(), found.end(), i)) {
                            ++missed;
                        }
                    }
                }
            }
        }
    }
    EXPECT_GT(tested, 1000U);
    EXPECT_EQ(missed, 0U) << "of " << tested << " accepted points";
}

} // namespace vallis::chem::geometry::test
