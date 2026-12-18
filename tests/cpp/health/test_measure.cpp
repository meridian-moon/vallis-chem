#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/chem/health/detail/measure.h"

#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace vallis::chem::health::test {

namespace {

using Point = std::array<double, 3>;

constexpr double DEGREES_PER_RADIAN = 180.0 / std::numbers::pi;

double angle_at(const Point& a, const Point& vertex, const Point& c) {
    const Point u{a[0] - vertex[0], a[1] - vertex[1], a[2] - vertex[2]};
    const Point v{c[0] - vertex[0], c[1] - vertex[1], c[2] - vertex[2]};
    const double dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    return std::acos(dot / (std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) *
                            std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]))) *
           DEGREES_PER_RADIAN;
}

} // namespace

TEST(Measure, PointTorsionMatchesAtomTorsion) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const auto* c9 = find_atom(mol, 9, "C");
    const auto* n10 = find_atom(mol, 10, "N");
    const auto* ca10 = find_atom(mol, 10, "CA");
    const auto* c10 = find_atom(mol, 10, "C");
    EXPECT_DOUBLE_EQ(geometry::torsion_degrees(
                         geometry::coordinates(mol, c9), geometry::coordinates(mol, n10),
                         geometry::coordinates(mol, ca10), geometry::coordinates(mol, c10)),
                     geometry::torsion_degrees(mol, c9, n10, ca10, c10));
}

TEST(Measure, PointDistance) {
    EXPECT_DOUBLE_EQ(geometry::point_distance({1.0, 2.0, 3.0}, {4.0, 6.0, 3.0}), 5.0);
}

TEST(Measure, PlacedAtomHasTheRequestedGeometry) {
    const Point a{0.3, -1.2, 0.8};
    const Point b{1.1, 0.4, -0.2};
    const Point c{2.4, 0.9, 0.5};
    for (const double torsion : {122.9, -122.6, 0.0, 180.0, 60.0}) {
        const Point d = geometry::place_atom(a, b, c, 1.536, 110.1, torsion);
        EXPECT_NEAR(geometry::point_distance(c, d), 1.536, 1e-12) << torsion;
        EXPECT_NEAR(angle_at(b, c, d), 110.1, 1e-9) << torsion;
        EXPECT_NEAR(std::fabs(geometry::torsion_degrees(a, b, c, d)), std::fabs(torsion), 1e-9)
            << torsion;
        if (std::fabs(torsion) > 1.0 && std::fabs(torsion) < 179.0) {
            EXPECT_NEAR(geometry::torsion_degrees(a, b, c, d), torsion, 1e-9) << torsion;
        }
    }
}

TEST(Measure, ChiralVolumeSign) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    const auto* center = add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
    const auto* x = add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 1, 2.0, 0.0, 0.0);
    const auto* y = add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, 0.0, 1.5, 0.0);
    const auto* z = add_atom(mol, OEChem::OEElemNo::C, "CB", "ALA", 1, 0.0, 0.0, 0.5);
    EXPECT_DOUBLE_EQ(geometry::chiral_volume(mol, center, x, y, z), 1.5);
    EXPECT_DOUBLE_EQ(geometry::chiral_volume(mol, center, x, z, y), -1.5);
}

TEST(Measure, MirroredCbetaInvertsTheChiralVolume) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const auto* n = find_atom(mol, 45, "N");
    const auto* ca = find_atom(mol, 45, "CA");
    const auto* c = find_atom(mol, 45, "C");
    OEChem::OEAtomBase* cb = find_atom(mol, 45, "CB");
    const double before = geometry::chiral_volume(mol, ca, n, c, cb);
    EXPECT_GT(before, 2.0);
    set_coords(mol, cb, mirrored_cbeta(mol, 45));
    EXPECT_NEAR(geometry::chiral_volume(mol, ca, n, c, cb), -before, 1e-3);
}

TEST(Measure, TorsionDefinedRejectsCollinearAndNonFinitePoints) {
    const std::array<double, 3> a{-0.5, 1.4, 0.0};
    const std::array<double, 3> b{0.0, 0.0, 0.0};
    const std::array<double, 3> c{1.33, 0.0, 0.0};
    const std::array<double, 3> d{1.83, 1.4, 0.0};
    EXPECT_TRUE(geometry::torsion_defined(a, b, c, d));
    // a, b, c collinear
    EXPECT_FALSE(geometry::torsion_defined({-1.0, 0.0, 0.0}, b, c, d));
    // b, c, d collinear
    EXPECT_FALSE(geometry::torsion_defined(a, b, c, {2.83, 0.0, 0.0}));
    // coincident points
    EXPECT_FALSE(geometry::torsion_defined(a, b, b, d));
    EXPECT_FALSE(geometry::torsion_defined(a, b, c, {std::nan(""), 1.4, 0.0}));
}

TEST(Measure, AngleDefinedRejectsCoincidentAndNonFinitePoints) {
    const std::array<double, 3> a{1.0, 0.0, 0.0};
    const std::array<double, 3> b{0.0, 0.0, 0.0};
    const std::array<double, 3> c{0.0, 1.0, 0.0};
    EXPECT_TRUE(geometry::angle_defined(a, b, c));
    // Collinear arms give a defined angle of 180 degrees.
    EXPECT_TRUE(geometry::angle_defined(a, b, {-1.0, 0.0, 0.0}));
    // An arm of zero length, at either end.
    EXPECT_FALSE(geometry::angle_defined(b, b, c));
    EXPECT_FALSE(geometry::angle_defined(a, b, b));
    EXPECT_FALSE(geometry::angle_defined(a, b, {std::nan(""), 1.0, 0.0}));
    EXPECT_FALSE(
        geometry::angle_defined(a, {0.0, std::numeric_limits<double>::infinity(), 0.0}, c));
}

TEST(Measure, TorsionOfPlanarTransIsPositive180) {
    // This zigzag made atan2 return -180.0 (y == -0.0, x < 0) before the result was normalized.
    OEChem::OEGraphMol mol;
    const auto* a = add_atom(mol, OEChem::OEElemNo::C, "C1", "UNK", 1, 1.0, 1.0, 0.0);
    const auto* b = add_atom(mol, OEChem::OEElemNo::C, "C2", "UNK", 1, 0.0, 0.0, 0.0);
    const auto* c = add_atom(mol, OEChem::OEElemNo::C, "C3", "UNK", 1, 1.5, 0.0, 0.0);
    const auto* d = add_atom(mol, OEChem::OEElemNo::C, "C4", "UNK", 1, 2.5, -1.0, 0.0);
    EXPECT_EQ(geometry::torsion_degrees(mol, a, b, c, d), 180.0);
}

} // namespace vallis::chem::health::test
