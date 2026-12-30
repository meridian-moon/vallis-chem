#ifndef VALLIS_GEOMETRY_SUPERPOSE_H
#define VALLIS_GEOMETRY_SUPERPOSE_H

#include <array>
#include <vector>

namespace vallis::chem::geometry {

/// \brief A rotation about the origin followed by a translation; the identity by default.
struct RigidTransform {
    /// Orthogonal with determinant +1, indexed [row][column].
    std::array<std::array<double, 3>, 3> rotation = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    std::array<double, 3> translation = {0, 0, 0};

    /// \brief The moved point, rotation * point + translation.
    std::array<double, 3> Apply(const std::array<double, 3>& point) const;

    /// \brief The transform that undoes this one.
    ///
    /// It is computed from the transpose, so it is wrong when rotation is not
    /// a rotation.
    RigidTransform Inverse() const;
};

/// \brief The result of superpose_points.
struct PointSuperposition {
    /// Moves the mobile points onto the reference.
    RigidTransform transform;
    /// The weighted root mean square distance that is left after the move.
    double rmsd = 0.0;
};

/// \brief The rigid motion that brings mobile closest to reference, point by point (Kabsch).
///
/// It minimizes the weighted sum of the squared distances between reference[i]
/// and the moved mobile[i], and never reflects. Only the ratios of the weights
/// count. A point of weight 0 has no influence.
///
/// One point, two points and points on a line are superposed too. They leave a
/// rotation free, and the one returned is the same for the same input; for one
/// point it is none at all. For the others it is arbitrary, also where the lists
/// are equal, and can change with the last digits of the input.
///
/// \param weights One weight for each pair of points; empty for all 1.
/// \throws std::invalid_argument if there are no points, the lists differ in
///     length, a coordinate or a weight is not finite, a weight is negative, all
///     weights are 0, or the coordinates are so near the largest double that a
///     difference between them or the result is not finite.
PointSuperposition superpose_points(const std::vector<std::array<double, 3>>& reference,
                                    const std::vector<std::array<double, 3>>& mobile,
                                    const std::vector<double>& weights = {});

} // namespace vallis::chem::geometry

#endif // VALLIS_GEOMETRY_SUPERPOSE_H
