#include <gtest/gtest.h>

#include "vallis/chem/geometry/detail/sasa.h"
#include "vallis/chem/geometry/sasa.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace vallis::chem::geometry::test {

namespace {

constexpr double PI = std::numbers::pi;

double sphere_area(double radius) { return 4.0 * PI * radius * radius; }

} // namespace

TEST(Sasa, SpiralPointsAreUnitVectorsSpreadOverBothPoles) {
    double z_sum = 0.0;
    for (std::size_t k = 0; k < SASA_POINT_COUNT; ++k) {
        const auto p = detail::spiral_point(k, SASA_POINT_COUNT);
        EXPECT_NEAR(p[0] * p[0] + p[1] * p[1] + p[2] * p[2], 1.0, 1e-12);
        z_sum += p[2];
    }
    EXPECT_NEAR(z_sum, 0.0, 1e-9);
    const auto first = detail::spiral_point(0, 4);
    EXPECT_DOUBLE_EQ(first[2], 0.75);
    EXPECT_DOUBLE_EQ(first[0], std::sqrt(1.0 - 0.75 * 0.75));
    EXPECT_DOUBLE_EQ(first[1], 0.0);
    const auto last = detail::spiral_point(3, 4);
    const double last_r = std::sqrt(1.0 - 0.75 * 0.75);
    const double last_phi = 3.0 * PI * (3.0 - std::sqrt(5.0));
    EXPECT_DOUBLE_EQ(last[2], -0.75);
    EXPECT_NEAR(last[0], last_r * std::cos(last_phi), 1e-12);
    EXPECT_NEAR(last[1], last_r * std::sin(last_phi), 1e-12);
}

TEST(Sasa, CoveringIsStrict) {
    const std::array<double, 3> center{0.0, 0.0, 0.0};
    EXPECT_TRUE(detail::sphere_covers(center, 2.0, {1.999, 0.0, 0.0}));
    EXPECT_FALSE(detail::sphere_covers(center, 2.0, {2.0, 0.0, 0.0}));
    EXPECT_FALSE(detail::sphere_covers(center, 2.0, {0.0, 2.5, 0.0}));
}

TEST(Sasa, IsolatedSphereIsFullyExposed) {
    const std::vector<SasaSphere> spheres{{{1.0, 2.0, 3.0}, 1.6, ' '}};
    const auto areas = solvent_accessible_areas(spheres, {0}, 1.4);
    ASSERT_EQ(areas.size(), 1U);
    EXPECT_NEAR(areas[0], sphere_area(3.0), 1e-9);
}

TEST(Sasa, SphereInsideAnotherIsBuried) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, ' '}};
    const auto areas = solvent_accessible_areas(spheres, {0, 1}, 1.4);
    EXPECT_DOUBLE_EQ(areas[0], 0.0);
    EXPECT_GT(areas[1], 0.9 * sphere_area(4.4));
}

TEST(Sasa, TwoOverlappingSpheresMatchTheCapFormula) {
    // Expanded radii 3 and 3 with centers 3 apart: each loses a cap of height
    // 1.5, so each keeps 3/4 of its area. The spiral is not mirror-symmetric,
    // so the two point counts differ slightly.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}};
    const auto areas = solvent_accessible_areas(spheres, {0, 1}, 1.4);
    EXPECT_NEAR(areas[0], 0.75 * sphere_area(3.0), 0.01 * sphere_area(3.0));
    EXPECT_NEAR(areas[1], 0.75 * sphere_area(3.0), 0.01 * sphere_area(3.0));
}

TEST(Sasa, SpheresThatOnlyTouchDoNotShield) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{6.0, 0.0, 0.0}, 1.6, ' '}};
    const auto areas = solvent_accessible_areas(spheres, {0}, 1.4);
    EXPECT_NEAR(areas[0], sphere_area(3.0), 1e-9);
}

TEST(Sasa, NonFiniteSpheresGiveNanAndNeverShield) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<SasaSphere> spheres{
        {{0.0, 0.0, 0.0}, 1.0, ' '}, {{nan, 0.0, 0.0}, 3.0, ' '}, {{0.0, 0.0, 0.0}, nan, ' '}};
    const auto areas = solvent_accessible_areas(spheres, {0, 1, 2}, 1.4);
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
    const auto areas = solvent_accessible_areas(spheres, {0, 3}, 1.4);
    // The blank target takes the largest area over views A and B; in view B
    // sphere 3 covers part of it.
    const auto in_b = solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.2, 0.0, 0.0}, 1.0, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[0], in_b[0], 1e-9);
    EXPECT_GT(areas[0], 0.0);
    // Target 3 (code B) is never shielded by sphere 1 (code A).
    const auto alone = solvent_accessible_areas(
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
    const auto areas = solvent_accessible_areas(spheres, {0}, 1.4);
    const auto blank_only = solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[0], blank_only[0], 1e-9);
}

TEST(Sasa, BlankTargetIgnoresCodesOfSpheresTooFarToShield) {
    // Shield A buries the target; code B sits far beyond any overlap. A view B
    // would leave A out and expose the target, so it must not be measured.
    const std::vector<SasaSphere> spheres{
        {{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, 'A'}, {{500.0, 0.0, 0.0}, 1.6, 'B'}};
    const auto areas = solvent_accessible_areas(spheres, {0}, 1.4);
    const auto in_a = solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, ' '}}, {0}, 1.4);
    EXPECT_DOUBLE_EQ(in_a[0], 0.0);
    EXPECT_NEAR(areas[0], in_a[0], 1e-9);
}

TEST(SolventAccessibleAreas, RefusesBadInput) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}};
    EXPECT_THROW(solvent_accessible_areas(spheres, {0, 2}, 1.4), std::invalid_argument);
    EXPECT_THROW(solvent_accessible_areas({}, {0}, 1.4), std::invalid_argument);
    EXPECT_THROW(solvent_accessible_areas(spheres, {0}, 1.4, 0), std::invalid_argument);
    constexpr double INF = std::numeric_limits<double>::infinity();
    constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();
    for (const double probe_radius : {-1.0, NOT_A_NUMBER, INF, -INF}) {
        EXPECT_THROW(solvent_accessible_areas(spheres, {0}, probe_radius), std::invalid_argument)
            << probe_radius;
        // Refused also where there is nothing to measure.
        EXPECT_THROW(solvent_accessible_areas({}, {}, probe_radius), std::invalid_argument)
            << probe_radius;
    }

    EXPECT_THROW(solvent_accessible_areas(spheres, {0}, 1.4, 1000001), std::invalid_argument);
    // Refused although the sphere is not a target; a radius that is not finite is no error.
    EXPECT_THROW(solvent_accessible_areas({spheres[0], {{9.0, 0.0, 0.0}, -3.0, ' '}}, {0}, 1.4),
                 std::invalid_argument);
    for (const double radius : {4e153, 1e200}) {
        EXPECT_THROW(solvent_accessible_areas({{{0.0, 0.0, 0.0}, radius, ' '}}, {0}, 0.0),
                     std::invalid_argument)
            << radius;
    }
    for (const double radius : {NOT_A_NUMBER, INF, -INF}) {
        const auto areas = solvent_accessible_areas({{{0.0, 0.0, 0.0}, radius, ' '}}, {0}, 1.4);
        EXPECT_TRUE(std::isnan(areas.at(0))) << radius;
    }

    const auto areas = solvent_accessible_areas(spheres, {0}, 0.0);
    ASSERT_EQ(areas.size(), 1U);
    EXPECT_NEAR(areas[0], sphere_area(1.6) * (1.0 - 0.1 / 3.2), 0.01 * sphere_area(1.6));
    EXPECT_TRUE(solvent_accessible_areas({}, {}, 1.4).empty());
}

} // namespace vallis::chem::geometry::test
