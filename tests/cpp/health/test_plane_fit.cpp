#include <gtest/gtest.h>

#include "geometry/plane_fit.h"

#include <array>
#include <cmath>
#include <vector>

namespace vallis::chem::health::test {

using Matrix = std::array<std::array<double, 3>, 3>;

TEST(SymmetricEigen, DiagonalMatrixGivesSortedValuesAndAxes) {
    const auto eigen =
        geometry::symmetric_eigen(Matrix{{{3.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 2.0}}});
    EXPECT_DOUBLE_EQ(eigen.values[0], 1.0);
    EXPECT_DOUBLE_EQ(eigen.values[1], 2.0);
    EXPECT_DOUBLE_EQ(eigen.values[2], 3.0);
    EXPECT_DOUBLE_EQ(std::fabs(eigen.vectors[0][1]), 1.0);
    EXPECT_DOUBLE_EQ(std::fabs(eigen.vectors[2][0]), 1.0);
}

TEST(SymmetricEigen, VectorsSatisfyTheEigenEquation) {
    const Matrix m{{{4.0, 1.0, 2.0}, {1.0, 3.0, 0.5}, {2.0, 0.5, 5.0}}};
    const auto eigen = geometry::symmetric_eigen(m);
    EXPECT_LE(eigen.values[0], eigen.values[1]);
    EXPECT_LE(eigen.values[1], eigen.values[2]);
    EXPECT_NEAR(eigen.values[0] + eigen.values[1] + eigen.values[2], 12.0, 1e-12);
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& v = eigen.vectors[i];
        EXPECT_NEAR(v[0] * v[0] + v[1] * v[1] + v[2] * v[2], 1.0, 1e-12);
        for (std::size_t row = 0; row < 3; ++row) {
            const double mv = m[row][0] * v[0] + m[row][1] * v[1] + m[row][2] * v[2];
            EXPECT_NEAR(mv, eigen.values[i] * v[row], 1e-10);
        }
    }
}

TEST(PlaneDistances, PointsInAPlaneAreAtZero) {
    const std::vector<std::array<double, 3>> points{
        {0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, {1.0, 1.0, 1.0}, {0.0, 1.0, 1.0}, {0.5, 0.3, 1.0}};
    const auto fit = geometry::plane_distances(points);
    EXPECT_NEAR(fit.max_distance, 0.0, 1e-12);
    EXPECT_NEAR(fit.rms_distance, 0.0, 1e-12);
}

TEST(PlaneDistances, OnePointAboveASquare) {
    // Four corners at z = 0 and the centre at z = h: the plane sits at
    // z = h / 5, so the centre is 4h / 5 away and each corner h / 5.
    const double h = 0.5;
    const std::vector<std::array<double, 3>> points{
        {-1.0, -1.0, 0.0}, {1.0, -1.0, 0.0}, {1.0, 1.0, 0.0}, {-1.0, 1.0, 0.0}, {0.0, 0.0, h}};
    const auto fit = geometry::plane_distances(points);
    EXPECT_NEAR(fit.max_distance, 0.8 * h, 1e-12);
    EXPECT_NEAR(fit.rms_distance, std::sqrt((4.0 * 0.01 + 0.16) / 5.0), 1e-12);
}

TEST(PlaneDistances, CollinearAndCoincidentPointsAreAtZero) {
    const std::vector<std::array<double, 3>> line{
        {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0}, {3.5, 3.5, 3.5}};
    EXPECT_NEAR(geometry::plane_distances(line).max_distance, 0.0, 1e-12);
    const std::vector<std::array<double, 3>> same(4, {1.0, 2.0, 3.0});
    EXPECT_EQ(geometry::plane_distances(same).max_distance, 0.0);
}

} // namespace vallis::chem::health::test
