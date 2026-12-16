#ifndef VALLIS_MOLHEALTH_SRC_GEOMETRY_PLANE_FIT_H
#define VALLIS_MOLHEALTH_SRC_GEOMETRY_PLANE_FIT_H

#include <array>
#include <vector>

namespace Vallis::MolHealth::geometry {

/// \brief Eigenvalues of a symmetric 3x3 matrix, ascending, with unit eigenvectors.
struct SymmetricEigen {
    std::array<double, 3> values;
    std::array<std::array<double, 3>, 3> vectors; ///< vectors[i] belongs to values[i].
};

/// \brief Diagonalize a symmetric 3x3 matrix with cyclic Jacobi rotations.
///
/// Self-contained so that no linear-algebra dependency is added and the
/// result depends only on the input. Only the upper triangle is read.
SymmetricEigen symmetric_eigen(const std::array<std::array<double, 3>, 3>& matrix);

/// \brief Distances of points from their least-squares plane.
struct PlaneDistances {
    double max_distance = 0.0;
    double rms_distance = 0.0;
};

/// \brief Fit the least-squares plane through points and measure their distances from it.
///
/// The plane passes through the centroid, normal to the eigenvector of the
/// smallest eigenvalue of the points' covariance matrix. Collinear or
/// coincident points lie in that plane, so every distance is 0. Points must
/// be finite and there must be at least one.
PlaneDistances plane_distances(const std::vector<std::array<double, 3>>& points);

} // namespace Vallis::MolHealth::geometry

#endif // VALLIS_MOLHEALTH_SRC_GEOMETRY_PLANE_FIT_H
