#include "geometry/plane_fit.h"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace vallis::chem::health::geometry {

namespace {

/// Sweeps of the three off-diagonal rotations. A 3x3 matrix converges in
/// well under ten; the cap only guards against a pathological input.
constexpr int MAX_SWEEPS = 50;

} // namespace

SymmetricEigen symmetric_eigen(const std::array<std::array<double, 3>, 3>& matrix) {
    std::array<std::array<double, 3>, 3> a{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = i; j < 3; ++j) {
            a[i][j] = matrix[i][j];
            a[j][i] = matrix[i][j];
        }
    }
    std::array<std::array<double, 3>, 3> v{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    for (int sweep = 0; sweep < MAX_SWEEPS; ++sweep) {
        const double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        if (off == 0.0) {
            break;
        }
        for (std::size_t p = 0; p < 2; ++p) {
            for (std::size_t q = p + 1; q < 3; ++q) {
                if (a[p][q] == 0.0) {
                    continue;
                }
                // The rotation that zeroes a[p][q] (Numerical Recipes, section 11.1).
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) /
                                 (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < 3; ++k) {
                    const double akp = a[k][p];
                    const double akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const double apk = a[p][k];
                    const double aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const double vkp = v[k][p];
                    const double vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    std::array<std::size_t, 3> order{0, 1, 2};
    std::sort(order.begin(), order.end(),
              [&a](std::size_t x, std::size_t y) { return a[x][x] < a[y][y]; });
    SymmetricEigen result{};
    for (std::size_t i = 0; i < 3; ++i) {
        result.values[i] = a[order[i]][order[i]];
        for (std::size_t k = 0; k < 3; ++k) {
            result.vectors[i][k] = v[k][order[i]];
        }
    }
    return result;
}

PlaneDistances plane_distances(const std::vector<std::array<double, 3>>& points) {
    std::array<double, 3> centroid{0.0, 0.0, 0.0};
    for (const auto& point : points) {
        for (std::size_t k = 0; k < 3; ++k) {
            centroid[k] += point[k];
        }
    }
    for (double& component : centroid) {
        component /= static_cast<double>(points.size());
    }
    std::array<std::array<double, 3>, 3> covariance{};
    for (const auto& point : points) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = i; j < 3; ++j) {
                covariance[i][j] += (point[i] - centroid[i]) * (point[j] - centroid[j]);
            }
        }
    }
    const std::array<double, 3> normal = symmetric_eigen(covariance).vectors[0];
    PlaneDistances result;
    double sum_squares = 0.0;
    for (const auto& point : points) {
        const double distance =
            std::fabs((point[0] - centroid[0]) * normal[0] + (point[1] - centroid[1]) * normal[1] +
                      (point[2] - centroid[2]) * normal[2]);
        result.max_distance = std::max(result.max_distance, distance);
        sum_squares += distance * distance;
    }
    result.rms_distance = std::sqrt(sum_squares / static_cast<double>(points.size()));
    return result;
}

} // namespace vallis::chem::health::geometry
