#include "vallis/chem/health/detail/measure.h"

#include <cmath>
#include <numbers>

namespace vallis::chem::health::geometry {

namespace {

using Vec3 = std::array<double, 3>;

constexpr double PI = std::numbers::pi;
constexpr double RADIANS_TO_DEGREES = 180.0 / PI;

Vec3 subtract(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }

} // namespace

std::array<double, 3> coordinates(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* atom) {
    Vec3 xyz{0.0, 0.0, 0.0};
    mol.GetCoords(atom, xyz.data());
    return xyz;
}

double distance(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                const OEChem::OEAtomBase* b) {
    return norm(subtract(coordinates(mol, a), coordinates(mol, b)));
}

double angle_degrees(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                     const OEChem::OEAtomBase* b, const OEChem::OEAtomBase* c) {
    const Vec3 vertex = coordinates(mol, b);
    const Vec3 u = subtract(coordinates(mol, a), vertex);
    const Vec3 v = subtract(coordinates(mol, c), vertex);
    // atan2 of |u x v| and u.v is accurate near 0 and 180 degrees, unlike acos.
    return std::atan2(norm(cross(u, v)), dot(u, v)) * RADIANS_TO_DEGREES;
}

bool angle_defined(const Vec3& a, const Vec3& b, const Vec3& c) {
    for (const Vec3* point : {&a, &b, &c}) {
        for (const double value : *point) {
            if (!std::isfinite(value)) {
                return false;
            }
        }
    }
    // The shortest real bond is about 0.8 A, so 1e-6 only rejects coincident points.
    constexpr double MIN_ARM_LENGTH = 1e-6;
    return norm(subtract(a, b)) >= MIN_ARM_LENGTH && norm(subtract(c, b)) >= MIN_ARM_LENGTH;
}

double torsion_degrees(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                       const OEChem::OEAtomBase* b, const OEChem::OEAtomBase* c,
                       const OEChem::OEAtomBase* d) {
    return torsion_degrees(coordinates(mol, a), coordinates(mol, b), coordinates(mol, c),
                           coordinates(mol, d));
}

double torsion_degrees(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    const Vec3 b1 = subtract(b, a);
    const Vec3 b2 = subtract(c, b);
    const Vec3 b3 = subtract(d, c);
    const double y = norm(b2) * dot(b1, cross(b2, b3));
    const double x = dot(cross(b1, b2), cross(b2, b3));
    const double degrees = std::atan2(y, x) * RADIANS_TO_DEGREES;
    // atan2 returns -pi for y == -0.0 and x < 0 (planar trans); the range is (-180, 180].
    return degrees <= -180.0 ? 180.0 : degrees;
}

bool torsion_defined(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    for (const Vec3* point : {&a, &b, &c, &d}) {
        for (const double value : *point) {
            if (!std::isfinite(value)) {
                return false;
            }
        }
    }
    // Each plane's normal is a parallelogram area in A^2; a real peptide's is
    // about 1.8, so 1e-6 only rejects collinear or coincident points.
    constexpr double MIN_PLANE_AREA = 1e-6;
    const Vec3 b1 = subtract(b, a);
    const Vec3 b2 = subtract(c, b);
    const Vec3 b3 = subtract(d, c);
    return norm(cross(b1, b2)) > MIN_PLANE_AREA && norm(cross(b2, b3)) > MIN_PLANE_AREA;
}

double point_distance(const Vec3& a, const Vec3& b) { return norm(subtract(a, b)); }

Vec3 place_atom(const Vec3& a, const Vec3& b, const Vec3& c, double bond, double angle,
                double torsion) {
    const Vec3 bc = subtract(c, b);
    const double bc_length = norm(bc);
    const Vec3 u{bc[0] / bc_length, bc[1] / bc_length, bc[2] / bc_length};
    const Vec3 normal = cross(subtract(b, a), u);
    const double normal_length = norm(normal);
    const Vec3 n{normal[0] / normal_length, normal[1] / normal_length, normal[2] / normal_length};
    const Vec3 m = cross(n, u);
    const double theta = angle / RADIANS_TO_DEGREES;
    const double phi = torsion / RADIANS_TO_DEGREES;
    const double along = -std::cos(theta);
    const double across_m = std::sin(theta) * std::cos(phi);
    const double across_n = std::sin(theta) * std::sin(phi);
    Vec3 d{};
    for (std::size_t k = 0; k < 3; ++k) {
        d[k] = c[k] + bond * (along * u[k] + across_m * m[k] + across_n * n[k]);
    }
    return d;
}

double chiral_volume(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* center,
                     const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b,
                     const OEChem::OEAtomBase* c) {
    const Vec3 origin = coordinates(mol, center);
    return dot(subtract(coordinates(mol, a), origin),
               cross(subtract(coordinates(mol, b), origin), subtract(coordinates(mol, c), origin)));
}

} // namespace vallis::chem::health::geometry
