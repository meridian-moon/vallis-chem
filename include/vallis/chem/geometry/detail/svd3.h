#ifndef VALLIS_GEOMETRY_DETAIL_SVD3_H
#define VALLIS_GEOMETRY_DETAIL_SVD3_H

#include <array>

namespace vallis::chem::geometry::detail {

/// \brief A 3x3 matrix, indexed [row][column].
using Matrix3 = std::array<std::array<double, 3>, 3>;

/// \brief The singular value decomposition m = u * diag(s) * v^T of a 3x3 matrix.
///
/// The singular values are descending and non-negative; u and v are
/// orthogonal, with the singular vectors as their columns.
struct Svd3 {
    Matrix3 u;
    std::array<double, 3> s;
    Matrix3 v;
};

/// \brief The singular value decomposition of a 3x3 matrix.
///
/// The columns of v are the eigenvectors of m^T m from cyclic Jacobi, in
/// descending order of eigenvalue. Column i of u is m v_i made orthogonal to
/// the earlier columns (Gram-Schmidt, and a cross product for the last) and
/// normalized, and s_i is its length before normalizing. That equals
/// m v_i / s_i up to rounding, but stays orthonormal when s_i is tiny, and
/// s_i computed from m v_i keeps m = u diag(s) v^T to rounding where the
/// square root of a small eigenvalue would not. Where s_i is at most 1e-12
/// (rank-deficient m, such as the covariance of planar points) s_i is 0 and
/// u is completed to a right-handed orthonormal basis.
Svd3 svd3(const Matrix3& m);

} // namespace vallis::chem::geometry::detail

#endif // VALLIS_GEOMETRY_DETAIL_SVD3_H
