#include <gtest/gtest.h>

#include "vallis/chem/geometry/detail/svd3.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

namespace vallis::chem::geometry::test {

namespace {

using detail::Matrix3;
using Point = std::array<double, 3>;

// u diag(s) v^T.
Matrix3 reconstruct(const detail::Svd3& svd) {
    Matrix3 m{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                m[i][j] += svd.u[i][k] * svd.s[k] * svd.v[j][k];
            }
        }
    }
    return m;
}

double max_abs_difference(const Matrix3& a, const Matrix3& b) {
    double worst = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            worst = std::max(worst, std::fabs(a[i][j] - b[i][j]));
        }
    }
    return worst;
}

// The largest deviation of x^T x from the identity.
double orthogonality_error(const Matrix3& x) {
    double worst = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                dot += x[k][i] * x[k][j];
            }
            worst = std::max(worst, std::fabs(dot - (i == j ? 1.0 : 0.0)));
        }
    }
    return worst;
}

void expect_valid_svd(const Matrix3& m) {
    const detail::Svd3 svd = detail::svd3(m);
    EXPECT_LT(max_abs_difference(reconstruct(svd), m), 1e-10);
    EXPECT_LT(orthogonality_error(svd.u), 1e-10);
    EXPECT_LT(orthogonality_error(svd.v), 1e-10);
    EXPECT_GE(svd.s[0], svd.s[1]);
    EXPECT_GE(svd.s[1], svd.s[2]);
    EXPECT_GE(svd.s[2], 0.0);
}

} // namespace

TEST(Svd3, ReconstructsRandomMatrices) {
    // A fixed seed keeps the matrices, and so any failure, reproducible.
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 engine(20261217);
    std::uniform_real_distribution<double> uniform(-3.0, 3.0);
    for (int trial = 0; trial < 20; ++trial) {
        Matrix3 m{};
        for (auto& row : m) {
            for (double& value : row) {
                value = uniform(engine);
            }
        }
        SCOPED_TRACE(trial);
        expect_valid_svd(m);
    }
}

TEST(Svd3, RankDeficientMatrix) {
    const Matrix3 zero_row{{{1.0, 2.0, 3.0}, {0.0, 0.0, 0.0}, {4.0, 5.0, 6.5}}};
    expect_valid_svd(zero_row);
    EXPECT_LT(detail::svd3(zero_row).s[2], 1e-12);

    // The covariance of points in a plane, as a least-squares plane fit forms
    // it: symmetric and of rank 2, and its smallest singular vector is the
    // plane normal.
    const Point e1{2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0};
    const Point e2{-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0};
    const Point normal{1.0 / 3.0, -2.0 / 3.0, 2.0 / 3.0};
    const std::vector<std::array<double, 2>> in_plane{
        {1.0, 2.0}, {-1.0, 0.5}, {0.3, -2.0}, {-0.3, -0.5}};
    Matrix3 covariance{};
    for (const auto& ab : in_plane) {
        Point p{};
        for (std::size_t k = 0; k < 3; ++k) {
            p[k] = ab[0] * e1[k] + ab[1] * e2[k];
        }
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                covariance[i][j] += p[i] * p[j];
            }
        }
    }
    expect_valid_svd(covariance);
    const detail::Svd3 svd = detail::svd3(covariance);
    EXPECT_LT(svd.s[2], 1e-12);
    const double along_normal =
        svd.v[0][2] * normal[0] + svd.v[1][2] * normal[1] + svd.v[2][2] * normal[2];
    EXPECT_NEAR(std::fabs(along_normal), 1.0, 1e-12);

    const Matrix3 zero{};
    expect_valid_svd(zero);
}

} // namespace vallis::chem::geometry::test
