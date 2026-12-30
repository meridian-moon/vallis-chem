#include "vallis/chem/geometry/sasa.h"

#include "vallis/chem/geometry/detail/sasa.h"
#include "vallis/chem/geometry/neighbor_grid.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string>

namespace vallis::chem::geometry {

namespace {

constexpr double PI = std::numbers::pi;

// Far more than any area needs; a larger count is a mistake that would only exhaust memory.
constexpr std::size_t MAX_POINT_COUNT = 1000000;

bool is_blank(char code) { return code == ' ' || code == '\0'; }

bool usable(const SasaSphere& sphere) {
    return std::isfinite(sphere.center[0]) && std::isfinite(sphere.center[1]) &&
           std::isfinite(sphere.center[2]) && std::isfinite(sphere.radius);
}

// Exposed area of one target against one set of shielding spheres.
double exposed_area(const SasaSphere& target, double expanded,
                    const std::vector<SasaSphere>& spheres, const std::vector<std::size_t>& shields,
                    double probe_radius, const std::vector<std::array<double, 3>>& unit_points) {
    std::size_t exposed = 0;
    // The shield that covered the previous point usually covers the next one
    // too, since consecutive spiral points are close; testing it first skips
    // most of the list.
    std::size_t last = std::numeric_limits<std::size_t>::max();
    for (const std::array<double, 3>& unit : unit_points) {
        const std::array<double, 3> point{target.center[0] + expanded * unit[0],
                                          target.center[1] + expanded * unit[1],
                                          target.center[2] + expanded * unit[2]};
        bool covered = false;
        if (last != std::numeric_limits<std::size_t>::max()) {
            const SasaSphere& shield = spheres[last];
            covered = detail::sphere_covers(shield.center, shield.radius + probe_radius, point);
        }
        if (!covered) {
            for (const std::size_t j : shields) {
                const SasaSphere& shield = spheres[j];
                if (detail::sphere_covers(shield.center, shield.radius + probe_radius, point)) {
                    covered = true;
                    last = j;
                    break;
                }
            }
        }
        if (!covered) {
            ++exposed;
            last = std::numeric_limits<std::size_t>::max();
        }
    }
    return static_cast<double>(exposed) / static_cast<double>(unit_points.size()) * 4.0 * PI *
           expanded * expanded;
}

} // namespace

namespace detail {

std::array<double, 3> spiral_point(std::size_t k, std::size_t n) {
    const double z = 1.0 - (2.0 * static_cast<double>(k) + 1.0) / static_cast<double>(n);
    const double r = std::sqrt(1.0 - z * z);
    const double phi = static_cast<double>(k) * PI * (3.0 - std::sqrt(5.0));
    return {r * std::cos(phi), r * std::sin(phi), z};
}

bool sphere_covers(const std::array<double, 3>& center, double radius,
                   const std::array<double, 3>& point) {
    const double dx = point[0] - center[0];
    const double dy = point[1] - center[1];
    const double dz = point[2] - center[2];
    return dx * dx + dy * dy + dz * dz < radius * radius;
}

} // namespace detail

std::vector<double> solvent_accessible_areas(const std::vector<SasaSphere>& spheres,
                                             const std::vector<std::size_t>& targets,
                                             double probe_radius, std::size_t point_count) {
    if (!std::isfinite(probe_radius) || probe_radius < 0.0) {
        throw std::invalid_argument(
            "solvent_accessible_areas needs a finite probe radius that is not negative");
    }
    if (point_count == 0 || point_count > MAX_POINT_COUNT) {
        throw std::invalid_argument("solvent_accessible_areas needs 1 to " +
                                    std::to_string(MAX_POINT_COUNT) + " points per sphere");
    }
    for (std::size_t i = 0; i < spheres.size(); ++i) {
        // Its square would give a plausible area.
        if (std::isfinite(spheres[i].radius) && spheres[i].radius < 0.0) {
            throw std::invalid_argument(
                "solvent_accessible_areas got a negative radius for sphere " + std::to_string(i));
        }
    }
    for (const std::size_t target : targets) {
        if (target >= spheres.size()) {
            throw std::invalid_argument("solvent_accessible_areas has no sphere for target " +
                                        std::to_string(target));
        }
    }

    std::vector<double> areas(targets.size(), std::numeric_limits<double>::quiet_NaN());

    std::vector<std::array<double, 3>> unit_points(point_count);
    for (std::size_t k = 0; k < point_count; ++k) {
        unit_points[k] = detail::spiral_point(k, point_count);
    }

    // Centers of spheres that can shield.
    std::vector<std::array<double, 3>> centers(spheres.size());
    double max_expanded = 0.0;
    for (std::size_t i = 0; i < spheres.size(); ++i) {
        if (!usable(spheres[i])) {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            centers[i] = {nan, nan, nan};
            continue;
        }
        centers[i] = spheres[i].center;
        max_expanded = std::max(max_expanded, spheres[i].radius + probe_radius);
    }
    if (max_expanded <= 0.0) {
        max_expanded = 1.0;
    }
    if (!std::isfinite(4.0 * PI * max_expanded * max_expanded)) {
        throw std::invalid_argument(
            "solvent_accessible_areas got a radius that is too large to compute with");
    }
    // Two expanded spheres overlap only when their centers are closer than
    // the sum of their radii, at most the largest expanded diameter.
    const NeighborGrid grid(centers, 2.0 * max_expanded);

    for (std::size_t t = 0; t < targets.size(); ++t) {
        const std::size_t i = targets[t];
        const SasaSphere& target = spheres[i];
        if (!usable(target)) {
            continue;
        }
        const double expanded = target.radius + probe_radius;
        std::vector<std::size_t> nearby;
        // Views come from the codes of spheres that can shield this target, so a
        // code on a distant atom cannot hide nearby conformers from the target.
        std::set<char> codes;
        for (const std::size_t j : grid.Candidates(target.center, expanded + max_expanded)) {
            if (j == i) {
                continue;
            }
            const double reach = expanded + spheres[j].radius + probe_radius;
            const double dx = spheres[j].center[0] - target.center[0];
            const double dy = spheres[j].center[1] - target.center[1];
            const double dz = spheres[j].center[2] - target.center[2];
            if (dx * dx + dy * dy + dz * dz >= reach * reach) {
                continue;
            }
            nearby.push_back(j);
            if (!is_blank(spheres[j].alternate_location)) {
                codes.insert(spheres[j].alternate_location);
            }
        }

        const auto shields_in_view = [&](char view) {
            std::vector<std::size_t> shields;
            for (const std::size_t j : nearby) {
                const char code = spheres[j].alternate_location;
                if (is_blank(code) || code == view) {
                    shields.push_back(j);
                }
            }
            return shields;
        };

        if (!is_blank(target.alternate_location)) {
            areas[t] =
                exposed_area(target, expanded, spheres, shields_in_view(target.alternate_location),
                             probe_radius, unit_points);
        } else if (codes.empty()) {
            // Every view sees the same blank shields, so one measurement serves.
            areas[t] = exposed_area(target, expanded, spheres, shields_in_view(' '), probe_radius,
                                    unit_points);
        } else {
            double largest = 0.0;
            for (const char view : codes) {
                largest =
                    std::max(largest, exposed_area(target, expanded, spheres, shields_in_view(view),
                                                   probe_radius, unit_points));
            }
            areas[t] = largest;
        }
    }
    return areas;
}

} // namespace vallis::chem::geometry
