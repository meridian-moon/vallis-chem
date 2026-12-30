#ifndef VALLIS_GEOMETRY_DETAIL_SASA_H
#define VALLIS_GEOMETRY_DETAIL_SASA_H

#include <array>
#include <cstddef>

namespace vallis::chem::geometry::detail {

/// \brief Point k (0 <= k < n) of the golden-section spiral on the unit sphere.
///
/// z = 1 - (2k + 1)/n, r = sqrt(1 - z^2), phi = k * pi * (3 - sqrt(5)), and the
/// point is (r cos phi, r sin phi, z).
std::array<double, 3> spiral_point(std::size_t k, std::size_t n);

/// \brief Whether a sphere covers a point: strictly closer than the radius.
///
/// A point exactly on the sphere's surface is not covered.
bool sphere_covers(const std::array<double, 3>& center, double radius,
                   const std::array<double, 3>& point);

} // namespace vallis::chem::geometry::detail

#endif // VALLIS_GEOMETRY_DETAIL_SASA_H
