#include "vallis/chem/geometry/superpose.h"

#include "vallis/chem/geometry/detail/svd3.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace vallis::chem::geometry {

namespace {

using detail::Matrix3;
using Point = std::array<double, 3>;

/// A pair of points relative to the weighted centers of their sets.
struct CenteredPair {
    Point reference;
    Point mobile;
    double weight;
};

double dot(const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Point cross(const Point& a, const Point& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Point difference(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Point rotated(const Matrix3& rotation, const Point& point) {
    return {dot(rotation[0], point), dot(rotation[1], point), dot(rotation[2], point)};
}

Point column(const Matrix3& m, std::size_t i) { return {m[0][i], m[1][i], m[2][i]}; }

bool is_finite(const Point& point) {
    return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
}

void require_finite(const std::vector<Point>& points) {
    if (!std::all_of(points.begin(), points.end(), is_finite)) {
        throw std::invalid_argument("superpose_points needs finite coordinates");
    }
}

/// The weights divided by the largest, so that neither a sum of huge weights
/// overflows nor one of tiny weights underflows.
std::vector<double> relative_weights(const std::vector<double>& weights, std::size_t size) {
    if (weights.empty()) {
        std::vector<double> equal(size, 1.0);
        return equal;
    }
    if (weights.size() != size) {
        throw std::invalid_argument("superpose_points needs one weight for each pair of points");
    }
    double largest = 0.0;
    for (const double weight : weights) {
        if (!std::isfinite(weight) || weight < 0.0) {
            throw std::invalid_argument(
                "superpose_points needs weights that are finite and not negative");
        }
        largest = std::max(largest, weight);
    }
    if (largest == 0.0) {
        throw std::invalid_argument("superpose_points needs a weight above 0");
    }
    std::vector<double> relative = weights;
    for (double& weight : relative) {
        weight /= largest;
    }
    return relative;
}

/// The weighted center of points, as an offset from origin. The differences
/// from a point of the set are exact or nearly so, where a sum of coordinates
/// far from zero would round.
Point center_offset(const std::vector<Point>& points, const std::vector<double>& weights,
                    const Point& origin) {
    Point sum{0.0, 0.0, 0.0};
    double total = 0.0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (weights[i] == 0.0) {
            continue;
        }
        const Point offset = difference(points[i], origin);
        for (std::size_t k = 0; k < 3; ++k) {
            sum[k] += weights[i] * offset[k];
        }
        total += weights[i];
    }
    return {sum[0] / total, sum[1] / total, sum[2] / total};
}

/// The proper rotation that takes the mobile points closest to the reference:
/// Kabsch's, with its last step taken from the points rather than the matrix.
Matrix3 best_rotation(const std::vector<CenteredPair>& pairs) {
    Matrix3 covariance{};
    for (const CenteredPair& pair : pairs) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                covariance[i][j] += pair.weight * pair.reference[i] * pair.mobile[j];
            }
        }
    }
    // svd3 takes singular values below an absolute limit as zero, so the
    // matrix is brought to a size of 1.
    double largest = 0.0;
    for (const auto& row : covariance) {
        for (const double value : row) {
            largest = std::max(largest, std::fabs(value));
        }
    }
    if (largest > 0.0) {
        for (auto& row : covariance) {
            for (double& value : row) {
                value /= largest;
            }
        }
    }
    const detail::Svd3 svd = detail::svd3(covariance);

    // The best rotation takes the first right singular vector to the first left
    // one. Right-handed bases around the two leave one unknown, the turn about
    // that axis, and exclude a reflection.
    const std::array<Point, 3> u{column(svd.u, 0), column(svd.u, 1),
                                 cross(column(svd.u, 0), column(svd.u, 1))};
    const std::array<Point, 3> v{column(svd.v, 0), column(svd.v, 1),
                                 cross(column(svd.v, 0), column(svd.v, 1))};

    // svd3 works on the square of the matrix, so where a few heavy points on a
    // line outweigh the rest, its other singular vectors are rounding noise. The
    // best turn has a closed form, and a sum over the points keeps what the
    // light ones say: the heavy ones lie on the axis and add almost nothing.
    double along = 0.0;
    double across = 0.0;
    for (const CenteredPair& pair : pairs) {
        const double y1 = dot(u[1], pair.reference);
        const double y2 = dot(u[2], pair.reference);
        const double x1 = dot(v[1], pair.mobile);
        const double x2 = dot(v[2], pair.mobile);
        along += pair.weight * (x1 * y1 + x2 * y2);
        across += pair.weight * (x1 * y2 - x2 * y1);
    }
    const double angle = std::atan2(across, along);
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    Matrix3 rotation{};
    for (std::size_t i = 0; i < 3; ++i) {
        const double turned1 = c * u[1][i] + s * u[2][i];
        const double turned2 = c * u[2][i] - s * u[1][i];
        for (std::size_t j = 0; j < 3; ++j) {
            rotation[i][j] = u[0][i] * v[0][j] + turned1 * v[1][j] + turned2 * v[2][j];
        }
    }
    return rotation;
}

} // namespace

Point RigidTransform::Apply(const Point& point) const {
    const Point turned = rotated(rotation, point);
    return {turned[0] + translation[0], turned[1] + translation[1], turned[2] + translation[2]};
}

RigidTransform RigidTransform::Inverse() const {
    RigidTransform inverse;
    inverse.rotation = {column(rotation, 0), column(rotation, 1), column(rotation, 2)};
    inverse.translation = rotated(inverse.rotation, difference({0.0, 0.0, 0.0}, translation));
    return inverse;
}

PointSuperposition superpose_points(const std::vector<Point>& reference,
                                    const std::vector<Point>& mobile,
                                    const std::vector<double>& weights) {
    if (reference.size() != mobile.size()) {
        throw std::invalid_argument(
            "superpose_points needs as many mobile points as reference points");
    }
    if (reference.empty()) {
        throw std::invalid_argument("superpose_points needs at least one pair of points");
    }
    require_finite(reference);
    require_finite(mobile);
    const std::vector<double> relative = relative_weights(weights, reference.size());

    // The heaviest pair is near the centers, and never one of weight 0, which
    // may lie anywhere.
    const auto heaviest = static_cast<std::size_t>(
        std::max_element(relative.begin(), relative.end()) - relative.begin());
    const Point& reference_origin = reference[heaviest];
    const Point& mobile_origin = mobile[heaviest];
    const Point reference_offset = center_offset(reference, relative, reference_origin);
    const Point mobile_offset = center_offset(mobile, relative, mobile_origin);
    std::vector<CenteredPair> pairs;
    pairs.reserve(reference.size());
    for (std::size_t i = 0; i < reference.size(); ++i) {
        if (relative[i] > 0.0) {
            pairs.push_back(
                {difference(difference(reference[i], reference_origin), reference_offset),
                 difference(difference(mobile[i], mobile_origin), mobile_offset), relative[i]});
        }
    }

    PointSuperposition result;
    result.transform.rotation = best_rotation(pairs);
    double sum = 0.0;
    double total = 0.0;
    for (const CenteredPair& pair : pairs) {
        const Point left =
            difference(pair.reference, rotated(result.transform.rotation, pair.mobile));
        sum += pair.weight * dot(left, left);
        total += pair.weight;
    }
    result.rmsd = std::sqrt(sum / total);

    Point& translation = result.transform.translation;
    const Point turned_origin = rotated(result.transform.rotation, mobile_origin);
    const Point turned_offset = rotated(result.transform.rotation, mobile_offset);
    for (std::size_t k = 0; k < 3; ++k) {
        translation[k] =
            (reference_origin[k] - turned_origin[k]) + (reference_offset[k] - turned_offset[k]);
    }
    if (!std::isfinite(result.rmsd) || !is_finite(translation)) {
        throw std::invalid_argument("superpose_points needs coordinates of a smaller magnitude");
    }
    return result;
}

} // namespace vallis::chem::geometry
