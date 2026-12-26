#include "vallis/chem/geometry/detail/svd3.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace vallis::chem::geometry::detail {

namespace {

using Point = std::array<double, 3>;

/// Sweeps of the three off-diagonal rotations. A 3x3 matrix converges in
/// well under ten; the cap only guards against a pathological input.
constexpr int MAX_SWEEPS = 50;

/// Singular values at or below this are taken as zero, and their left
/// singular vectors completed rather than computed from m v_i.
constexpr double ZERO_SINGULAR_VALUE = 1e-12;

double dot(const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Point cross(const Point& a, const Point& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Point times(const Matrix3& m, const Point& x) { return {dot(m[0], x), dot(m[1], x), dot(m[2], x)}; }

Point scaled(const Point& x, double factor) {
    return {x[0] * factor, x[1] * factor, x[2] * factor};
}

/// \brief The six distinct entries of a symmetric 3x3 matrix.
///
/// Rotating named scalars instead of indexing a Matrix3 keeps the Jacobi
/// iteration cheap in unoptimized builds, where vallis-bio's best_fit runs it
/// for every one of up to 9! ligand assignments.
struct Symmetric3 {
    double a00;
    double a11;
    double a22;
    double a01;
    double a02;
    double a12;
};

/// Zero apq by one Jacobi rotation in the (p, q) plane (Numerical Recipes,
/// section 11.1). arp and arq are the entries pairing p and q with the third
/// index; vp and vq are eigenvector columns p and q, rotated alongside.
void rotate(double& app, double& aqq, double& apq, double& arp, double& arq, Point& vp, Point& vq) {
    if (apq == 0.0) {
        return;
    }
    const double theta = (aqq - app) / (2.0 * apq);
    const double t =
        (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
    const double c = 1.0 / std::sqrt(t * t + 1.0);
    const double s = t * c;
    app -= t * apq;
    aqq += t * apq;
    apq = 0.0;
    const double rp = arp;
    const double rq = arq;
    arp = c * rp - s * rq;
    arq = s * rp + c * rq;
    auto& [p0, p1, p2] = vp;
    auto& [q0, q1, q2] = vq;
    const double old_p0 = p0;
    const double old_p1 = p1;
    const double old_p2 = p2;
    p0 = c * old_p0 - s * q0;
    p1 = c * old_p1 - s * q1;
    p2 = c * old_p2 - s * q2;
    q0 = s * old_p0 + c * q0;
    q1 = s * old_p1 + c * q1;
    q2 = s * old_p2 + c * q2;
}

/// Diagonalize a by cyclic Jacobi sweeps; v[i] becomes the eigenvector of
/// the eigenvalue left in diagonal entry i.
void jacobi(Symmetric3& a, std::array<Point, 3>& v) {
    constexpr double EPSILON = std::numeric_limits<double>::epsilon();
    for (int sweep = 0; sweep < MAX_SWEEPS; ++sweep) {
        const double off = a.a01 * a.a01 + a.a02 * a.a02 + a.a12 * a.a12;
        const double diagonal = a.a00 * a.a00 + a.a11 * a.a11 + a.a22 * a.a22;
        // Off-diagonal entries below rounding of the diagonal no longer move
        // the eigenvalues or vectors; stopping there spares the sweeps that
        // would only push them toward underflow.
        if (off <= EPSILON * EPSILON * diagonal) {
            break;
        }
        rotate(a.a00, a.a11, a.a01, a.a02, a.a12, v[0], v[1]);
        rotate(a.a00, a.a22, a.a02, a.a01, a.a12, v[0], v[2]);
        rotate(a.a11, a.a22, a.a12, a.a01, a.a02, v[1], v[2]);
    }
}

/// A unit vector orthogonal to the unit vector u: the coordinate axis least
/// aligned with u, with its component along u removed.
Point orthogonal_unit(const Point& u) {
    std::size_t axis = 0;
    for (std::size_t k = 1; k < 3; ++k) {
        if (std::fabs(u[k]) < std::fabs(u[axis])) {
            axis = k;
        }
    }
    Point e{0.0, 0.0, 0.0};
    e[axis] = 1.0;
    const double along = dot(e, u);
    const Point g{e[0] - along * u[0], e[1] - along * u[1], e[2] - along * u[2]};
    return scaled(g, 1.0 / std::sqrt(dot(g, g)));
}

} // namespace

Svd3 svd3(const Matrix3& m) {
    // Named elements, as in Symmetric3, spare unoptimized builds a call per
    // operator[] in forming m^T m.
    const auto& [m0, m1, m2] = m;
    const auto& [m00, m01, m02] = m0;
    const auto& [m10, m11, m12] = m1;
    const auto& [m20, m21, m22] = m2;
    Symmetric3 mtm{m00 * m00 + m10 * m10 + m20 * m20, m01 * m01 + m11 * m11 + m21 * m21,
                   m02 * m02 + m12 * m12 + m22 * m22, m00 * m01 + m10 * m11 + m20 * m21,
                   m00 * m02 + m10 * m12 + m20 * m22, m01 * m02 + m11 * m12 + m21 * m22};
    std::array<Point, 3> v{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    jacobi(mtm, v);
    std::array<double, 3> eigenvalues{mtm.a00, mtm.a11, mtm.a22};
    // Three compare-exchanges sort three values; std::sort costs far more in
    // an unoptimized build.
    const auto order_eigenpair = [&eigenvalues, &v](std::size_t i, std::size_t j) {
        if (eigenvalues[i] < eigenvalues[j]) {
            std::swap(eigenvalues[i], eigenvalues[j]);
            std::swap(v[i], v[j]);
        }
    };
    order_eigenpair(0, 1);
    order_eigenpair(1, 2);
    order_eigenpair(0, 1);
    std::array<Point, 3> u{};
    std::array<double, 3> s{};

    const Point w0 = times(m, v[0]);
    s[0] = std::sqrt(dot(w0, w0));
    if (s[0] > ZERO_SINGULAR_VALUE) {
        u[0] = scaled(w0, 1.0 / s[0]);
    } else {
        s[0] = 0.0;
        u[0] = {1.0, 0.0, 0.0};
    }

    const Point w1 = times(m, v[1]);
    const double w1_along_u0 = dot(w1, u[0]);
    const Point g1{w1[0] - w1_along_u0 * u[0][0], w1[1] - w1_along_u0 * u[0][1],
                   w1[2] - w1_along_u0 * u[0][2]};
    s[1] = std::sqrt(dot(g1, g1));
    if (s[1] > ZERO_SINGULAR_VALUE) {
        u[1] = scaled(g1, 1.0 / s[1]);
    } else {
        s[1] = 0.0;
        u[1] = orthogonal_unit(u[0]);
    }

    // The cross product is orthogonal to u0 and u1 by construction, so only
    // its sign is taken from m v2.
    u[2] = cross(u[0], u[1]);
    s[2] = dot(u[2], times(m, v[2]));
    if (std::fabs(s[2]) <= ZERO_SINGULAR_VALUE) {
        s[2] = 0.0;
    } else if (s[2] < 0.0) {
        u[2] = scaled(u[2], -1.0);
        s[2] = -s[2];
    }

    // The values above come from m v_i rather than the eigenvalues, so
    // singular values that tie may come out in the wrong order by rounding.
    // Swapping u, v, and s columns together keeps a valid decomposition.
    const auto order_singular = [&s, &u, &v](std::size_t i, std::size_t j) {
        if (s[i] < s[j]) {
            std::swap(s[i], s[j]);
            std::swap(u[i], u[j]);
            std::swap(v[i], v[j]);
        }
    };
    order_singular(0, 1);
    order_singular(1, 2);
    order_singular(0, 1);

    Svd3 result{};
    result.s = s;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t k = 0; k < 3; ++k) {
            result.u[k][i] = u[i][k];
            result.v[k][i] = v[i][k];
        }
    }
    return result;
}

} // namespace vallis::chem::geometry::detail
