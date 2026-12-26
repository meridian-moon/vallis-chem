#include <gtest/gtest.h>

#include "vallis/chem/geometry.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace vallis::chem::geometry::test {

namespace {

using Point = std::array<double, 3>;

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

// A rotation about axis by an angle in radians (Rodrigues), then a shift.
RigidTransform transform_about(Point axis, double angle, const Point& shift) {
    const double length = std::hypot(axis[0], axis[1], axis[2]);
    for (double& value : axis) {
        value /= length;
    }
    const auto [x, y, z] = axis;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const double t = 1.0 - c;
    return {{{{t * x * x + c, t * x * y - s * z, t * x * z + s * y},
              {t * x * y + s * z, t * y * y + c, t * y * z - s * x},
              {t * x * z - s * y, t * y * z + s * x, t * z * z + c}}},
            shift};
}

std::vector<Point> moved(const std::vector<Point>& points, const RigidTransform& transform) {
    std::vector<Point> out;
    out.reserve(points.size());
    for (const Point& point : points) {
        out.push_back(transform.Apply(point));
    }
    return out;
}

double distance(const Point& a, const Point& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

// The largest distance between a reference point and its moved partner.
double worst_distance(const std::vector<Point>& reference, const std::vector<Point>& mobile,
                      const RigidTransform& transform) {
    double worst = 0.0;
    for (std::size_t i = 0; i < reference.size(); ++i) {
        worst = std::max(worst, distance(reference[i], transform.Apply(mobile[i])));
    }
    return worst;
}

// Orthonormal rows and determinant +1.
void expect_proper_rotation(const RigidTransform& transform) {
    const auto& r = transform.rotation;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const double dot = r[i][0] * r[j][0] + r[i][1] * r[j][1] + r[i][2] * r[j][2];
            EXPECT_NEAR(dot, i == j ? 1.0 : 0.0, 1e-12);
        }
    }
    const double determinant = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) -
                               r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0]) +
                               r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
    EXPECT_NEAR(determinant, 1.0, 1e-12);
}

// Four points with no symmetry, of about the given size.
std::vector<Point> tetrahedron(double size) {
    return {{0.0, 0.0, 0.0}, {size, 0.0, 0.0}, {0.0, 2.0 * size, 0.0}, {0.0, 0.0, 3.0 * size}};
}

void expect_same_rotation(const RigidTransform& transform, const RigidTransform& expected) {
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            EXPECT_NEAR(transform.rotation[i][j], expected.rotation[i][j], 1e-12);
        }
    }
}

} // namespace

TEST(SuperposePoints, RecoversAKnownTransform) {
    const auto mobile = random_points(20, 30.0, 11U);
    const auto known = transform_about({1.0, -2.0, 0.5}, 2.1, {4.0, -7.0, 12.5});
    const auto reference = moved(mobile, known);
    const PointSuperposition fit = superpose_points(reference, mobile);
    EXPECT_LT(fit.rmsd, 1e-9);
    EXPECT_LT(worst_distance(reference, mobile, fit.transform), 1e-9);
    expect_proper_rotation(fit.transform);
    for (std::size_t i = 0; i < 3; ++i) {
        EXPECT_NEAR(fit.transform.translation[i], known.translation[i], 1e-9);
        for (std::size_t j = 0; j < 3; ++j) {
            EXPECT_NEAR(fit.transform.rotation[i][j], known.rotation[i][j], 1e-9);
        }
    }
}

TEST(SuperposePoints, NeverReflects) {
    // Unequal edges, so that no rotation maps the tetrahedron onto its mirror image.
    const std::vector<Point> reference{
        {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 3.0}};
    std::vector<Point> mirrored = reference;
    for (Point& point : mirrored) {
        point[0] = -point[0];
    }
    const PointSuperposition fit = superpose_points(reference, mirrored);
    expect_proper_rotation(fit.transform);
    EXPECT_GT(fit.rmsd, 0.1);

    // Mirrored through a plane: a flat set has a proper rotation that fits.
    const std::vector<Point> flat{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 2.0, 0.0}};
    const std::vector<Point> flat_mirrored{{0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 2.0, 0.0}};
    const PointSuperposition flat_fit = superpose_points(flat, flat_mirrored);
    expect_proper_rotation(flat_fit.transform);
    EXPECT_LT(flat_fit.rmsd, 1e-9);
}

TEST(SuperposePoints, NoNearbyRotationFitsBetter) {
    const auto reference = random_points(12, 10.0, 21U);
    const auto mobile = random_points(12, 10.0, 22U);
    std::vector<double> weights;
    weights.reserve(reference.size());
    for (std::size_t i = 0; i < reference.size(); ++i) {
        weights.push_back(0.5 + static_cast<double>(i));
    }
    const auto weighted_rmsd = [&](const RigidTransform& transform) {
        double sum = 0.0;
        double total = 0.0;
        for (std::size_t i = 0; i < reference.size(); ++i) {
            const double d = distance(reference[i], transform.Apply(mobile[i]));
            sum += weights[i] * d * d;
            total += weights[i];
        }
        return std::sqrt(sum / total);
    };
    const PointSuperposition fit = superpose_points(reference, mobile, weights);
    EXPECT_NEAR(fit.rmsd, weighted_rmsd(fit.transform), 1e-12);
    for (const Point& axis : random_points(50, 2.0, 23U)) {
        for (const double angle : {1e-3, 0.1, 1.0, 3.0}) {
            const auto turn = transform_about(axis, angle, {0.0, 0.0, 0.0});
            RigidTransform other = fit.transform;
            for (std::size_t i = 0; i < 3; ++i) {
                Point column{};
                for (std::size_t k = 0; k < 3; ++k) {
                    column[k] = fit.transform.rotation[k][i];
                }
                column = turn.Apply(column);
                for (std::size_t k = 0; k < 3; ++k) {
                    other.rotation[k][i] = column[k];
                }
            }
            other.translation = turn.Apply(fit.transform.translation);
            // Keep the weighted centers together, so that only the rotation differs.
            Point offset{};
            double total = 0.0;
            for (std::size_t i = 0; i < reference.size(); ++i) {
                const Point image = other.Apply(mobile[i]);
                total += weights[i];
                for (std::size_t k = 0; k < 3; ++k) {
                    offset[k] += weights[i] * (reference[i][k] - image[k]);
                }
            }
            for (std::size_t k = 0; k < 3; ++k) {
                other.translation[k] += offset[k] / total;
            }
            EXPECT_GT(weighted_rmsd(other), fit.rmsd);
        }
    }
}

TEST(SuperposePoints, WeightsChooseWhatFits) {
    const auto mobile = random_points(20, 20.0, 31U);
    const auto first = transform_about({0.3, 1.0, -1.0}, 0.8, {1.0, 2.0, 3.0});
    const auto second = transform_about({1.0, 0.0, 1.0}, 2.5, {30.0, -20.0, 10.0});
    std::vector<Point> reference;
    std::vector<double> weights;
    for (std::size_t i = 0; i < mobile.size(); ++i) {
        reference.push_back((i < 10 ? first : second).Apply(mobile[i]));
        weights.push_back(i < 10 ? 1.0 : 0.0);
    }
    const PointSuperposition fit = superpose_points(reference, mobile, weights);
    EXPECT_LT(fit.rmsd, 1e-9);
    for (std::size_t i = 0; i < mobile.size(); ++i) {
        const double d = distance(reference[i], fit.transform.Apply(mobile[i]));
        if (i < 10) {
            EXPECT_LT(d, 1e-9);
        } else {
            EXPECT_GT(d, 1.0);
        }
    }
}

TEST(SuperposePoints, FewOrCollinearPoints) {
    const auto known = transform_about({1.0, 2.0, 3.0}, 1.3, {-5.0, 6.0, 7.0});
    const std::vector<std::vector<Point>> sets{
        {{3.0, 4.0, 5.0}},
        {{3.0, 4.0, 5.0}, {-1.0, 0.5, 2.0}},
        {{1.0, 1.0, 1.0}, {2.0, 3.0, 0.0}, {3.0, 5.0, -1.0}, {5.0, 9.0, -3.0}, {-1.0, -3.0, 3.0}},
        {{3.0, 4.0, 5.0}, {3.0, 4.0, 5.0}, {3.0, 4.0, 5.0}}};
    for (const auto& mobile : sets) {
        SCOPED_TRACE(mobile.size());
        const auto reference = moved(mobile, known);
        const PointSuperposition fit = superpose_points(reference, mobile);
        EXPECT_LT(fit.rmsd, 1e-9);
        EXPECT_LT(worst_distance(reference, mobile, fit.transform), 1e-9);
        expect_proper_rotation(fit.transform);
        const PointSuperposition again = superpose_points(reference, mobile);
        EXPECT_EQ(fit.transform.rotation, again.transform.rotation);
        EXPECT_EQ(fit.transform.translation, again.transform.translation);
        EXPECT_EQ(fit.rmsd, again.rmsd);
    }
    // One point says nothing about the rotation, so there is none.
    const PointSuperposition one = superpose_points({{1.0, 2.0, 3.0}}, {{4.0, 4.0, 4.0}});
    EXPECT_EQ(one.transform.rotation, RigidTransform{}.rotation);
    EXPECT_EQ(one.transform.translation, (Point{-3.0, -2.0, -1.0}));
}

TEST(SuperposePoints, InverseUndoes) {
    const auto transform = transform_about({-1.0, 0.2, 0.7}, 1.9, {3.0, -4.0, 8.0});
    const RigidTransform inverse = transform.Inverse();
    for (const Point& point : random_points(20, 30.0, 41U)) {
        const Point back = inverse.Apply(transform.Apply(point));
        for (std::size_t k = 0; k < 3; ++k) {
            EXPECT_NEAR(back[k], point[k], 1e-12);
        }
    }
}

TEST(SuperposePoints, FarCoordinatesAndUnevenWeights) {
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(51U);
    std::uniform_real_distribution<double> exponent(-6.0, 6.0);
    for (unsigned int trial = 0; trial < 50; ++trial) {
        SCOPED_TRACE(trial);
        auto mobile = random_points(20, 30.0, 100U + trial);
        std::vector<double> weights;
        for (Point& point : mobile) {
            point = {point[0] + 1e4, point[1] - 1.2e4, point[2] + 0.9e4};
            weights.push_back(std::pow(10.0, exponent(generator)));
        }
        const auto known = transform_about({1.0, 1.0, -0.4}, 0.1 * trial, {9e3, 8e3, -1.1e4});
        const auto reference = moved(mobile, known);
        const PointSuperposition fit = superpose_points(reference, mobile, weights);
        EXPECT_LT(fit.rmsd, 1e-9);
        EXPECT_LT(worst_distance(reference, mobile, fit.transform), 1e-9);
        expect_proper_rotation(fit.transform);
    }
}

// The heavy points fix only an axis; the light ones must still settle the turn
// about it, although they add nothing to the covariance that a double can hold
// after it is squared.
TEST(SuperposePoints, LightPointsSettleTheTurnAboutTwoHeavyOnes) {
    const auto mobile = random_points(10, 30.0, 61U);
    std::vector<double> weights(mobile.size(), 1e-6);
    weights[3] = 1e6;
    weights[7] = 1e6;
    const auto known = transform_about({0.2, -1.0, 0.4}, 2.7, {10.0, 20.0, 30.0});
    const auto reference = moved(mobile, known);
    const PointSuperposition fit = superpose_points(reference, mobile, weights);
    EXPECT_LT(worst_distance(reference, mobile, fit.transform), 1e-9);
}

TEST(SuperposePoints, OnlyTheRatiosOfTheWeightsCount) {
    const auto reference = random_points(10, 30.0, 71U);
    const auto mobile = random_points(10, 30.0, 72U);
    const PointSuperposition plain = superpose_points(reference, mobile);
    for (const double weight : {1e-320, 1e-200, 1e-6, 1.0, 1e6, 1e300}) {
        SCOPED_TRACE(weight);
        const PointSuperposition fit =
            superpose_points(reference, mobile, std::vector<double>(10, weight));
        EXPECT_EQ(fit.transform.rotation, plain.transform.rotation);
        EXPECT_EQ(fit.transform.translation, plain.transform.translation);
        EXPECT_EQ(fit.rmsd, plain.rmsd);
    }
}

TEST(SuperposePoints, APointOfWeightZeroHasNoInfluence) {
    const auto mobile = random_points(8, 30.0, 81U);
    const auto reference = random_points(8, 30.0, 82U);
    const PointSuperposition without = superpose_points(reference, mobile);
    auto far_mobile = mobile;
    auto far_reference = reference;
    far_mobile.insert(far_mobile.begin(), Point{1e300, -1e300, 1e300});
    far_reference.insert(far_reference.begin(), Point{-1e300, 1e300, 1e300});
    std::vector<double> weights(9, 1.0);
    weights[0] = 0.0;
    const PointSuperposition with = superpose_points(far_reference, far_mobile, weights);
    EXPECT_EQ(with.transform.rotation, without.transform.rotation);
    EXPECT_EQ(with.transform.translation, without.transform.translation);
    EXPECT_EQ(with.rmsd, without.rmsd);
}

TEST(SuperposePoints, RefusesBadInput) {
    constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();
    constexpr double INFINITE = std::numeric_limits<double>::infinity();
    const std::vector<Point> two{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
    EXPECT_THROW(superpose_points({}, {}), std::invalid_argument);
    EXPECT_THROW(superpose_points(two, {{0.0, 0.0, 0.0}}), std::invalid_argument);
    for (const double bad : {NOT_A_NUMBER, INFINITE, -INFINITE}) {
        const std::vector<Point> points{{0.0, 0.0, 0.0}, {1.0, bad, 0.0}};
        EXPECT_THROW(superpose_points(points, two), std::invalid_argument);
        EXPECT_THROW(superpose_points(two, points), std::invalid_argument);
        // A weight of 0 does not excuse a bad coordinate.
        EXPECT_THROW(superpose_points(two, points, {1.0, 0.0}), std::invalid_argument);
        EXPECT_THROW(superpose_points(two, two, {1.0, bad}), std::invalid_argument);
    }
    EXPECT_THROW(superpose_points(two, two, {1.0, -1.0}), std::invalid_argument);
    EXPECT_THROW(superpose_points(two, two, {0.0, 0.0}), std::invalid_argument);
    EXPECT_THROW(superpose_points(two, two, {1.0}), std::invalid_argument);
    EXPECT_THROW(superpose_points(two, two, {1.0, 1.0, 1.0}), std::invalid_argument);
}

// The squares of these sizes are 0 or infinite in a double.
TEST(SuperposePoints, PointsOfAnySize) {
    const auto known = transform_about({1.0, -2.0, 0.5}, 2.1, {0.0, 0.0, 0.0});
    const auto mirrored_rmsd = [](double size) {
        const auto reference = tetrahedron(size);
        auto mirrored = reference;
        mirrored[1][0] = -size;
        return superpose_points(reference, mirrored).rmsd;
    };
    for (const double size : {1e-300, 1e-200, 1e-162, 1e-150, 1.0, 1e150, 1e200, 1e300}) {
        SCOPED_TRACE(size);
        const auto mobile = tetrahedron(size);
        const auto reference = moved(mobile, known);
        const PointSuperposition fit = superpose_points(reference, mobile);
        expect_same_rotation(fit.transform, known);
        EXPECT_LT(fit.rmsd, 1e-12 * size);
        EXPECT_LT(worst_distance(reference, mobile, fit.transform), 1e-12 * size);
        // What cannot fit is as far off as the size says.
        EXPECT_NEAR(mirrored_rmsd(size) / size, mirrored_rmsd(1.0), 1e-12);
    }
}

TEST(SuperposePoints, SetsOfVeryDifferentSizes) {
    const auto known = transform_about({0.3, 1.0, -1.0}, 0.8, {0.0, 0.0, 0.0});
    // The root mean square distance of tetrahedron(1.0) from its center.
    const double radius = std::sqrt(2.625);
    for (const double size : {1e-200, 1e-162, 1.0, 1e200}) {
        for (const double other : {1e-300, 1e-162, 1e160, 1e300}) {
            if (size == other) {
                continue;
            }
            SCOPED_TRACE(testing::Message() << size << " and " << other);
            const PointSuperposition fit =
                superpose_points(moved(tetrahedron(size), known), tetrahedron(other));
            expect_same_rotation(fit.transform, known);
            // The smaller set is a point beside the larger one.
            const double larger = std::max(size, other);
            EXPECT_NEAR(fit.rmsd / larger, radius, 1e-12);
        }
    }
    // Points in one place leave the size of the other set.
    const std::vector<Point> same(4, Point{0.0, 0.0, 0.0});
    EXPECT_NEAR(superpose_points(tetrahedron(1e-200), same).rmsd / 1e-200, radius, 1e-12);
    EXPECT_NEAR(superpose_points(same, tetrahedron(1e-200)).rmsd / 1e-200, radius, 1e-12);
}

// Neither the smallest numbers a double can hold nor weights as far apart as
// they can be may cost the rotation.
TEST(SuperposePoints, SmallestCoordinatesAndWeights) {
    // A quarter turn about z moves these points without rounding.
    const RigidTransform known{{{{0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}}},
                               {0.0, 0.0, 0.0}};
    constexpr double SMALLEST = std::numeric_limits<double>::denorm_min();
    for (const double size : {SMALLEST, 1.0, 1e300}) {
        for (const double light : {1.0, 1e-10, 1e-200, SMALLEST}) {
            SCOPED_TRACE(testing::Message() << size << " with weight " << light);
            const auto mobile = tetrahedron(size);
            const auto reference = moved(mobile, known);
            const PointSuperposition fit =
                superpose_points(reference, mobile, {1.0, light, light, light});
            expect_same_rotation(fit.transform, known);
            EXPECT_LE(fit.rmsd, 1e-12 * size);
        }
    }
}

// A point too light to count must not make the others vanish beside it, however
// far away it is.
TEST(SuperposePoints, AFarPointOfTinyWeight) {
    const auto known = transform_about({1.0, 2.0, 3.0}, 1.3, {0.0, 0.0, 0.0});
    auto mobile = tetrahedron(1.0);
    auto reference = moved(mobile, known);
    // These two do not fit the rest, but add only 1e-13 to the covariance.
    mobile.push_back({1e155, 0.0, 0.0});
    reference.push_back({0.0, 1e155, 0.0});
    const PointSuperposition fit =
        superpose_points(reference, mobile, {1.0, 1.0, 1.0, 1.0, 1e-323});
    expect_same_rotation(fit.transform, known);
}

// Finite coordinates whose differences are not.
TEST(SuperposePoints, RefusesCoordinatesItCannotCompute) {
    const std::vector<Point> huge{{1.5e308, 0.0, 0.0}, {-1.5e308, 0.0, 0.0}, {0.0, 1.5e308, 0.0}};
    EXPECT_THROW(superpose_points(huge, huge), std::invalid_argument);
}

} // namespace vallis::chem::geometry::test
