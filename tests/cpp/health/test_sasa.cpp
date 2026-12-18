#include <gtest/gtest.h>

#include "vallis/chem/health/detail/neighbor_grid.h"
#include "vallis/chem/health/detail/sasa.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace vallis::chem::health::test {

namespace {

constexpr double PI = std::numbers::pi;

using geometry::SasaSphere;

double sphere_area(double radius) { return 4.0 * PI * radius * radius; }

} // namespace

TEST(Sasa, SpiralPointsAreUnitVectorsSpreadOverBothPoles) {
    double z_sum = 0.0;
    for (std::size_t k = 0; k < geometry::SASA_POINT_COUNT; ++k) {
        const auto p = geometry::spiral_point(k, geometry::SASA_POINT_COUNT);
        EXPECT_NEAR(p[0] * p[0] + p[1] * p[1] + p[2] * p[2], 1.0, 1e-12);
        z_sum += p[2];
    }
    EXPECT_NEAR(z_sum, 0.0, 1e-9);
    const auto first = geometry::spiral_point(0, 4);
    EXPECT_DOUBLE_EQ(first[2], 0.75);
    EXPECT_DOUBLE_EQ(first[0], std::sqrt(1.0 - 0.75 * 0.75));
    EXPECT_DOUBLE_EQ(first[1], 0.0);
    const auto last = geometry::spiral_point(3, 4);
    const double last_r = std::sqrt(1.0 - 0.75 * 0.75);
    const double last_phi = 3.0 * PI * (3.0 - std::sqrt(5.0));
    EXPECT_DOUBLE_EQ(last[2], -0.75);
    EXPECT_NEAR(last[0], last_r * std::cos(last_phi), 1e-12);
    EXPECT_NEAR(last[1], last_r * std::sin(last_phi), 1e-12);
}

TEST(Sasa, CoveringIsStrict) {
    const std::array<double, 3> center{0.0, 0.0, 0.0};
    EXPECT_TRUE(geometry::sphere_covers(center, 2.0, {1.999, 0.0, 0.0}));
    EXPECT_FALSE(geometry::sphere_covers(center, 2.0, {2.0, 0.0, 0.0}));
    EXPECT_FALSE(geometry::sphere_covers(center, 2.0, {0.0, 2.5, 0.0}));
}

TEST(Sasa, IsolatedSphereIsFullyExposed) {
    const std::vector<SasaSphere> spheres{{{1.0, 2.0, 3.0}, 1.6, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    ASSERT_EQ(areas.size(), 1U);
    EXPECT_NEAR(areas[0], sphere_area(3.0), 1e-9);
}

TEST(Sasa, SphereInsideAnotherIsBuried) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 1}, 1.4);
    EXPECT_DOUBLE_EQ(areas[0], 0.0);
    EXPECT_GT(areas[1], 0.9 * sphere_area(4.4));
}

TEST(Sasa, TwoOverlappingSpheresMatchTheCapFormula) {
    // Expanded radii 3 and 3 with centers 3 apart: each loses a cap of height
    // 1.5, so each keeps 3/4 of its area. The spiral is not mirror-symmetric,
    // so the two point counts differ slightly.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 1}, 1.4);
    EXPECT_NEAR(areas[0], 0.75 * sphere_area(3.0), 0.01 * sphere_area(3.0));
    EXPECT_NEAR(areas[1], 0.75 * sphere_area(3.0), 0.01 * sphere_area(3.0));
}

TEST(Sasa, SpheresThatOnlyTouchDoNotShield) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{6.0, 0.0, 0.0}, 1.6, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    EXPECT_NEAR(areas[0], sphere_area(3.0), 1e-9);
}

TEST(Sasa, NonFiniteSpheresGiveNanAndNeverShield) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<SasaSphere> spheres{
        {{0.0, 0.0, 0.0}, 1.0, ' '}, {{nan, 0.0, 0.0}, 3.0, ' '}, {{0.0, 0.0, 0.0}, nan, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 1, 2}, 1.4);
    EXPECT_NEAR(areas[0], sphere_area(2.4), 1e-9);
    EXPECT_TRUE(std::isnan(areas[1]));
    EXPECT_TRUE(std::isnan(areas[2]));
}

TEST(Sasa, AlternateLocationsNeverShieldAcrossConformers) {
    // Target 0 is blank. Conformer A buries it; conformer B leaves it exposed.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.0, ' '},
                                          {{0.1, 0.0, 0.0}, 3.0, 'A'},
                                          {{20.0, 0.0, 0.0}, 3.0, 'B'},
                                          {{0.2, 0.0, 0.0}, 1.0, 'B'}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 3}, 1.4);
    // The blank target takes the largest area over views A and B; in view B
    // sphere 3 covers part of it.
    const auto in_b = geometry::solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.2, 0.0, 0.0}, 1.0, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[0], in_b[0], 1e-9);
    EXPECT_GT(areas[0], 0.0);
    // Target 3 (code B) is never shielded by sphere 1 (code A).
    const auto alone = geometry::solvent_accessible_areas(
        {{{0.2, 0.0, 0.0}, 1.0, ' '}, {{0.0, 0.0, 0.0}, 1.0, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[1], alone[0], 1e-9);
}

TEST(Sasa, FarCodedSpheresAddNoView) {
    // The only coded spheres are far from the target, so every view sees the
    // same blank shield and the area is the blank-only area.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '},
                                          {{3.0, 0.0, 0.0}, 1.6, ' '},
                                          {{50.0, 0.0, 0.0}, 1.6, 'A'},
                                          {{60.0, 0.0, 0.0}, 1.6, 'B'}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    const auto blank_only = geometry::solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[0], blank_only[0], 1e-9);
}

TEST(Sasa, BlankTargetIgnoresCodesOfSpheresTooFarToShield) {
    // Shield A buries the target; code B sits far beyond any overlap. A view B
    // would leave A out and expose the target, so it must not be measured.
    const std::vector<SasaSphere> spheres{
        {{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, 'A'}, {{500.0, 0.0, 0.0}, 1.6, 'B'}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    const auto in_a = geometry::solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, ' '}}, {0}, 1.4);
    EXPECT_DOUBLE_EQ(in_a[0], 0.0);
    EXPECT_NEAR(areas[0], in_a[0], 1e-9);
}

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

} // namespace vallis::chem::health::test
