#ifndef VALLIS_GEOMETRY_SASA_H
#define VALLIS_GEOMETRY_SASA_H

#include <array>
#include <cstddef>
#include <vector>

namespace vallis::chem::geometry {

/// \brief Test points per sphere in solvent_accessible_areas.
constexpr std::size_t SASA_POINT_COUNT = 960;

/// \brief One atom's sphere for a solvent-accessible surface calculation.
struct SasaSphere {
    std::array<double, 3> center{0.0, 0.0, 0.0};
    double radius = 0.0;           ///< Atomic radius in angstroms, without the probe.
    char alternate_location = ' '; ///< Blank (' ' or '\0') or one conformer code.
};

/// \brief Shrake-Rupley solvent-accessible areas of selected spheres, in square angstroms.
///
/// Each target's sphere, of radius plus probe_radius, carries point_count
/// spiral points. A point is exposed when no other sphere's expanded sphere
/// covers it, and the area is the exposed fraction times the expanded
/// sphere's area. A sphere never shields itself, and spheres with non-finite
/// centers or radii never shield.
///
/// Alternate locations: two spheres can shield each other only when either
/// code is blank or both codes are equal. A target with a non-blank code c is
/// measured once, against blank spheres and spheres of code c. A blank target
/// is measured once per non-blank code found among the spheres that can
/// shield it (those whose expanded spheres overlap its own), each time against
/// blank spheres and spheres of that code, and its area is the largest of
/// those; a code on a sphere too far away to shield it adds no view. With no
/// such code it is measured once against the blank spheres. So no measurement
/// mixes conformer A with conformer B.
///
/// \returns One area per entry of targets, in the same order; NaN for a
///          target whose center or radius is not finite.
/// \throws std::invalid_argument if a target is not the index of a sphere,
///     point_count is 0 or above 1,000,000, probe_radius is negative or not
///     finite, or a radius is negative or too large to compute with.
std::vector<double> solvent_accessible_areas(const std::vector<SasaSphere>& spheres,
                                             const std::vector<std::size_t>& targets,
                                             double probe_radius,
                                             std::size_t point_count = SASA_POINT_COUNT);

} // namespace vallis::chem::geometry

#endif // VALLIS_GEOMETRY_SASA_H
