// Kallisto atom/bond descriptor algorithms ported from kallisto (Apache 2.0).
// AstraZeneca; Caldeweyher, Meli, Pracht.
// See THIRD_PARTY_NOTICES for license details.

#include "vallis/chem/descriptor/kallisto.h"
#include "build_pipeline.h"
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/detail/build.h"
#include "vallis/chem/descriptor/detail/kallisto_data.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/record_producer.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace vallis::chem::descriptor {

namespace {

/// Append a chunk's segments to \p batch one molecule at a time. Append keeps its own
/// strong guarantee, and an exception here ends the build and discards the batch, so no
/// caller sees a chunk half appended.
template <class Row, class SegmentBatch>
std::function<void(std::vector<Row>&&, const chem::detail::IdentityColumns&)> append_segments(
    SegmentBatch& batch) {
    return [&batch](std::vector<Row>&& rows, const chem::detail::IdentityColumns& identity) {
        for (std::size_t row = 0; row < rows.size(); ++row) {
            batch.Append(rows[row], identity.Title(row), identity.record_indices[row]);
        }
    };
}

// Not M_PI: it is a POSIX extension that MSVC only exposes when
// _USE_MATH_DEFINES is defined ahead of every <cmath> inclusion, transitive
// ones included.
constexpr double PI = std::numbers::pi;

/// Compute Sterimol L/B1/B5 from precomputed coords and vdW radii.
///
/// :param coords: Atomic coordinates in Bohr (N x 3).
/// :param vdw: van der Waals radii in Bohr (N).
/// :param origin: Origin atom positional index.
/// :param partner: Partner atom positional index.
/// :returns: Sterimol L/B1/B5 in Bohr.
///
/// Transcribes kallisto.sterics.getClassicalSterimol exactly:
/// - Shift coords so origin is at (0,0,0)
/// - Construct quaternion q to align origin->partner with x-axis
/// - Rotate all coords by q (scipy Rotation.from_quat convention)
/// - L = max(projection along x + vdW)
/// - B1/B5 = min/max of 360-slice y-z scan (each slice: max over atoms)
Sterimol sterimol_from_geometry(const std::vector<std::array<double, 3>>& coords,
                                const std::vector<double>& vdw, std::size_t origin,
                                std::size_t partner) {
    const std::size_t nat = coords.size();

    // Shift coords to origin (make a copy)
    std::vector<std::array<double, 3>> shifted_coords(nat);
    const auto& origin_pos = coords[origin];
    for (std::size_t i = 0; i < nat; ++i) {
        shifted_coords[i][0] = coords[i][0] - origin_pos[0];
        shifted_coords[i][1] = coords[i][1] - origin_pos[1];
        shifted_coords[i][2] = coords[i][2] - origin_pos[2];
    }

    // Extract vector origin -> partner and normalize
    auto& partner_pos = shifted_coords[partner];
    const double vec_x = partner_pos[0];
    const double vec_y = partner_pos[1];
    const double vec_z = partner_pos[2];
    const double norm_vec = std::sqrt(vec_x * vec_x + vec_y * vec_y + vec_z * vec_z);
    const double unit_vec_x = vec_x / norm_vec;
    const double unit_vec_y = vec_y / norm_vec;
    const double unit_vec_z = vec_z / norm_vec;

    // Align vector with x-axis using quaternion
    // xaxis = [1, 0, 0], dot = unit_vec · xaxis + 1 = unit_vec_x + 1
    const double dot = unit_vec_x + 1.0;
    constexpr double epsilon = 1e-6;

    double w_x, w_y, w_z;
    if (dot < epsilon) {
        // Antiparallel case: cross with zaxis or xaxis
        // zaxis = [0, 0, 1], w = unit_vec × zaxis
        w_x = unit_vec_y;
        w_y = -unit_vec_x;
        w_z = 0.0;
        const double norm_w = std::sqrt(w_x * w_x + w_y * w_y);
        if (norm_w < epsilon) {
            // Cross with xaxis instead
            w_x = 0.0;
            w_y = unit_vec_z;
            w_z = -unit_vec_y;
        }
    } else {
        // w = unit_vec × xaxis
        w_x = 0.0;
        w_y = unit_vec_z;
        w_z = -unit_vec_y;
    }

    // Quaternion q = [w_x, w_y, w_z, dot] (scipy [x, y, z, w] order)
    // Normalize q
    const double norm_q = std::sqrt(w_x * w_x + w_y * w_y + w_z * w_z + dot * dot);
    const double q_x = w_x / norm_q;
    const double q_y = w_y / norm_q;
    const double q_z = w_z / norm_q;
    const double q_w = dot / norm_q;

    // Rotation matrix from quaternion (scipy convention: R applied as R @ point)
    // For normalized q = (x, y, z, w):
    // R = [[1-2(y²+z²),  2(xy-zw),   2(xz+yw)],
    //      [2(xy+zw),   1-2(x²+z²),  2(yz-xw)],
    //      [2(xz-yw),   2(yz+xw),   1-2(x²+y²)]]
    const double xx = q_x * q_x;
    const double yy = q_y * q_y;
    const double zz = q_z * q_z;
    const double xy = q_x * q_y;
    const double xz = q_x * q_z;
    const double yz = q_y * q_z;
    const double xw = q_x * q_w;
    const double yw = q_y * q_w;
    const double zw = q_z * q_w;

    const double r00 = 1.0 - 2.0 * (yy + zz);
    const double r01 = 2.0 * (xy - zw);
    const double r02 = 2.0 * (xz + yw);
    const double r10 = 2.0 * (xy + zw);
    const double r11 = 1.0 - 2.0 * (xx + zz);
    const double r12 = 2.0 * (yz - xw);
    const double r20 = 2.0 * (xz - yw);
    const double r21 = 2.0 * (yz + xw);
    const double r22 = 1.0 - 2.0 * (xx + yy);

    // Rotate all coords by R
    std::vector<std::array<double, 3>> rotated_coords(nat);
    for (std::size_t i = 0; i < nat; ++i) {
        const auto& c = shifted_coords[i];
        rotated_coords[i][0] = r00 * c[0] + r01 * c[1] + r02 * c[2];
        rotated_coords[i][1] = r10 * c[0] + r11 * c[1] + r12 * c[2];
        rotated_coords[i][2] = r20 * c[0] + r21 * c[1] + r22 * c[2];
    }

    // Compute unit vector along rotated partner (should be close to [1,0,0])
    const auto& rotated_partner = rotated_coords[partner];
    const double rp_norm = std::sqrt(rotated_partner[0] * rotated_partner[0] +
                                     rotated_partner[1] * rotated_partner[1] +
                                     rotated_partner[2] * rotated_partner[2]);
    const double unit_x = rotated_partner[0] / rp_norm;
    const double unit_y = rotated_partner[1] / rp_norm;
    const double unit_z = rotated_partner[2] / rp_norm;

    // L: max projection along unit vector + vdW
    double lval = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < nat; ++i) {
        const auto& c = rotated_coords[i];
        const double proj = unit_x * c[0] + unit_y * c[1] + unit_z * c[2];
        const double projected = proj + vdw[i];
        if (projected > lval) {
            lval = projected;
        }
    }

    // B1/B5: 360-slice y-z scan
    constexpr int slices = 360;
    constexpr double step = 2.0 * PI / 359.0; // linspace(0, 2π, 360) has 360 points, step = 2π/359

    double bmin_val = std::numeric_limits<double>::infinity();
    double bmax_val = -std::numeric_limits<double>::infinity();

    for (int s = 0; s < slices; ++s) {
        const double theta = s * step;
        const double vec_y = std::cos(theta);
        const double vec_z = std::sin(theta);

        // Per-slice max over all atoms
        double max_proj = -std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < nat; ++i) {
            const auto& c = rotated_coords[i];
            const double proj = vec_y * c[1] + vec_z * c[2];
            const double projected = proj + vdw[i];
            if (projected > max_proj) {
                max_proj = projected;
            }
        }

        if (max_proj < bmin_val) {
            bmin_val = max_proj;
        }
        if (max_proj > bmax_val) {
            bmax_val = max_proj;
        }
    }

    return Sterimol{lval, bmin_val, bmax_val};
}

/// Charge scaling function for polarizabilities (from kallisto.utils.alpha.zeta).
double zeta(double a, double c, double qref, double q) {
    if (q <= 0.0) {
        return std::exp(a);
    } else {
        return std::exp(a * (1.0 - std::exp(c * (1.0 - qref / q))));
    }
}

/// Gaussian weighting factor for reference systems (from kallisto.utils.alpha.cngw).
double cngw(double wf, double cn, double cnref) {
    return std::exp(-wf * (cn - cnref) * (cn - cnref));
}

/// Compute van der Waals radii from precomputed polarizabilities.
///
/// :param atomic_numbers: Atomic numbers for each atom.
/// :param aw: Atomic polarizabilities (Bohr^3).
/// :param vdwtype: van der Waals radius type ("rahm" or "truhlar").
/// :returns: Per-atom van der Waals radii in Bohr.
///
/// Returns empty if aw is empty, vdwtype is invalid, or any result is non-finite.
std::vector<double> van_der_waals_radii_from_polarizabilities(
    const std::vector<int>& atomic_numbers, const std::vector<double>& aw,
    const std::string& vdwtype) {
    if (aw.empty()) {
        return std::vector<double>{};
    }

    if (vdwtype != "rahm" && vdwtype != "truhlar") {
        throw std::invalid_argument(
            "van_der_waals_radii_from_polarizabilities: vdwtype must be 'rahm' or 'truhlar', got "
            "'" +
            vdwtype + "'");
    }

    const std::size_t nat = atomic_numbers.size();

    constexpr double scale = 1.0; // Bohr units for descriptors
    constexpr double theta_a = 2.54;
    constexpr double osev = 1.0 / 7.0; // 1/7 power

    std::vector<double> vdw(nat);

    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const double theta_b = (vdwtype == "rahm") ? detail::VDW_RAHM[zi] : detail::VDW_TRUHLAR[zi];

        vdw[i] = scale * theta_b * theta_a * std::pow(aw[i], osev);

        if (!std::isfinite(vdw[i])) {
            return std::vector<double>{};
        }
    }

    return vdw;
}

} // namespace

std::vector<double> detail::coordination_numbers(const KallistoGeometryContext& ctx,
                                                 const std::string& cntype) {
    // Return empty for ineligible contexts (2D, Z>86, coord-failure)
    if (!ctx.Eligible()) {
        return std::vector<double>{};
    }

    const auto& atomic_numbers = ctx.AtomicNumbers();
    const auto& coords = ctx.CoordsBohr();
    const std::size_t nat = atomic_numbers.size();

    std::vector<double> cns(nat, 0.0);

    constexpr double threshold = 800.0; // Bohr² squared-distance cutoff

    if (cntype == "exp") {
        constexpr double k1 = 16.0;
        for (std::size_t i = 0; i < nat; ++i) {
            const int zi = atomic_numbers[i];
            const int ia = zi - 1; // Convert to 0-based index
            const auto& ci = coords[i];

            for (std::size_t j = 0; j < nat; ++j) {
                if (i == j) continue;

                const auto& cj = coords[j];
                const double dx = cj[0] - ci[0];
                const double dy = cj[1] - ci[1];
                const double dz = cj[2] - ci[2];
                const double r_squared = dx * dx + dy * dy + dz * dz;

                if (r_squared > threshold) continue;

                const int zj = atomic_numbers[j];
                const int ja = zj - 1;
                const double r = std::sqrt(r_squared);
                const double rco = detail::COVALENT_RADIUS[ia] + detail::COVALENT_RADIUS[ja];
                const double rr = rco / r;
                const double k = -k1 * (rr - 1.0);
                const double damp = 1.0 / (1.0 + std::exp(k));
                cns[i] += damp;
            }
        }
    } else if (cntype == "erf") {
        constexpr double kn = 7.50;
        for (std::size_t i = 0; i < nat; ++i) {
            const int zi = atomic_numbers[i];
            const int ia = zi - 1;
            const auto& ci = coords[i];

            for (std::size_t j = 0; j < nat; ++j) {
                if (i == j) continue;

                const int zj = atomic_numbers[j];
                const int ja = zj - 1;
                const auto& cj = coords[j];
                const double dx = cj[0] - ci[0];
                const double dy = cj[1] - ci[1];
                const double dz = cj[2] - ci[2];
                const double r_squared = dx * dx + dy * dy + dz * dz;

                if (r_squared > threshold) continue;

                const double r = std::sqrt(r_squared);
                const double rco = detail::COVALENT_RADIUS[ia] + detail::COVALENT_RADIUS[ja];
                const double damp = 0.5 * (1.0 + std::erf(-kn * (r - rco) / rco));
                cns[i] += damp;
            }
        }
    } else if (cntype == "cov") {
        // Fitted to match Wiberg bond orders of diatomic molecules
        constexpr double k4 = 4.10451;
        constexpr double k5 = 19.08857;
        constexpr double k6 = 2.0 * 11.28174 * 11.28174;
        constexpr double kn = 7.50;

        for (std::size_t i = 0; i < nat; ++i) {
            const int zi = atomic_numbers[i];
            const int ia = zi - 1;
            const auto& ci = coords[i];

            for (std::size_t j = 0; j < nat; ++j) {
                if (i == j) continue;

                const int zj = atomic_numbers[j];
                const int ja = zj - 1;
                const auto& cj = coords[j];
                const double dx = cj[0] - ci[0];
                const double dy = cj[1] - ci[1];
                const double dz = cj[2] - ci[2];
                const double r_squared = dx * dx + dy * dy + dz * dz;

                if (r_squared > threshold) continue;

                const double r = std::sqrt(r_squared);
                const double rco = detail::COVALENT_RADIUS[ia] + detail::COVALENT_RADIUS[ja];
                const double eni = detail::PAULING_EN[ia];
                const double enj = detail::PAULING_EN[ja];
                const double en_diff = std::abs(eni - enj);
                const double den = k4 * std::exp(-((en_diff + k5) * (en_diff + k5)) / k6);
                const double damp = den * 0.5 * (1.0 + std::erf(-kn * (r - rco) / rco));
                cns[i] += damp;
            }
        }
    } else {
        throw std::invalid_argument("Unknown cntype: " + cntype + " (expected erf, cov, or exp)");
    }

    return cns;
}

std::vector<double> detail::proximity_shells(const KallistoGeometryContext& ctx,
                                             std::pair<int, int> size) {
    // Return empty for ineligible contexts (2D, Z>86, coord-failure)
    if (!ctx.Eligible()) {
        return std::vector<double>{};
    }

    const auto& atomic_numbers = ctx.AtomicNumbers();
    const auto& coords = ctx.CoordsBohr();
    const std::size_t nat = atomic_numbers.size();

    std::vector<double> prox1(nat, 0.0);
    std::vector<double> prox2(nat, 0.0);

    // Fitted to match Wiberg bond orders of diatomic molecules
    constexpr double k4 = 4.10451;
    constexpr double k5 = 19.08857;
    constexpr double k6 = 2.0 * 11.28174 * 11.28174;
    constexpr double kn = 7.50;
    constexpr double threshold = 800.0; // Bohr² squared-distance cutoff

    const int scale1 = size.first;
    const int scale2 = size.second;

    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;
        const auto& ci = coords[i];

        for (std::size_t j = 0; j < nat; ++j) {
            if (i == j) continue;

            const int zj = atomic_numbers[j];
            const int ja = zj - 1;
            const auto& cj = coords[j];
            const double dx = cj[0] - ci[0];
            const double dy = cj[1] - ci[1];
            const double dz = cj[2] - ci[2];
            const double r_squared = dx * dx + dy * dy + dz * dz;

            if (r_squared > threshold) continue;

            const double r = std::sqrt(r_squared);
            const double eni = detail::PAULING_EN[ia];
            const double enj = detail::PAULING_EN[ja];
            const double en_diff = std::abs(eni - enj);
            const double den = k4 * std::exp(-((en_diff + k5) * (en_diff + k5)) / k6);

            // Smaller border (shell 1)
            {
                const double rco =
                    scale1 * (detail::COVALENT_RADIUS[ia] + detail::COVALENT_RADIUS[ja]);
                const double damp = den * 0.5 * (1.0 + std::erf(-kn * (r - rco) / rco));
                prox1[i] += damp;
            }

            // Larger border (shell 2)
            {
                const double rco =
                    scale2 * (detail::COVALENT_RADIUS[ia] + detail::COVALENT_RADIUS[ja]);
                const double damp = den * 0.5 * (1.0 + std::erf(-kn * (r - rco) / rco));
                prox2[i] += damp;
            }
        }
    }

    // Return the difference (shell 2 - shell 1)
    std::vector<double> result(nat);
    for (std::size_t i = 0; i < nat; ++i) {
        result[i] = prox2[i] - prox1[i];
    }
    return result;
}

std::vector<double> detail::eeq_charges(const KallistoGeometryContext& ctx) {
    // Return empty for ineligible contexts
    if (!ctx.Eligible()) {
        return std::vector<double>{};
    }

    const auto& atomic_numbers = ctx.AtomicNumbers();
    const auto& coords = ctx.CoordsBohr();
    const auto& covcn = ctx.CovalentCoordinationNumbers();
    const std::size_t nat = atomic_numbers.size();

    // Lagrange space is +1 in dimensionality
    const std::size_t m = nat + 1;

    // Build parameter arrays
    const double sqrt2pi = std::sqrt(2.0 / PI);
    std::vector<double> alpha(nat);
    std::vector<double> gam(nat);
    std::vector<double> xi(nat);
    std::vector<double> kappa(nat);

    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;                                // 0-based index
        alpha[i] = detail::EEQ_ALP[ia] * detail::EEQ_ALP[ia]; // Square it
        gam[i] = detail::EEQ_GAMM[ia];
        xi[i] = detail::EEQ_EN[ia];
        kappa[i] = detail::EEQ_CNFAK[ia];
    }

    // Build A matrix (row-major)
    std::vector<double> A(m * m, 0.0);

    for (std::size_t i = 0; i < nat; ++i) {
        const auto& ci = coords[i];

        // Diagonal: A[i][i] = gam[i] + sqrt2pi / sqrt(alpha[i])
        A[i * m + i] = gam[i] + sqrt2pi / std::sqrt(alpha[i]);

        for (std::size_t j = 0; j < nat; ++j) {
            if (i == j) continue;

            const auto& cj = coords[j];
            const double dx = cj[0] - ci[0];
            const double dy = cj[1] - ci[1];
            const double dz = cj[2] - ci[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

            // gamij = 1 / sqrt(alpha_i + alpha_j)
            const double gamij = 1.0 / std::sqrt(alpha[i] + alpha[j]);

            // Off-diagonal: A[i][j] = erf(gamij * r) / r
            const double val = std::erf(gamij * r) / r;
            A[i * m + j] = val;
        }
    }

    // Lagrange augmentation: last row and column all 1, corner 0
    for (std::size_t i = 0; i < nat; ++i) {
        A[i * m + nat] = 1.0; // Column nat
        A[nat * m + i] = 1.0; // Row nat
    }
    A[nat * m + nat] = 0.0; // Corner

    // Build X vector
    std::vector<double> X(m, 0.0);
    for (std::size_t i = 0; i < nat; ++i) {
        X[i] = -xi[i] + kappa[i] * std::sqrt(covcn[i]);
    }
    X[nat] = static_cast<double>(ctx.Charge());

    // Solve A q = X
    auto solution = detail::solve_dense_linear(A, X, m);

    // If singular, return empty (degenerate case)
    if (!solution.has_value()) {
        return std::vector<double>{};
    }

    // Drop the Lagrange multiplier (last element)
    std::vector<double> qs = solution.value();
    qs.resize(nat);

    // Guard against non-finite charges (degenerate geometry → NaN/inf in solution)
    // For example: two atoms at identical coordinates → r=0 → erf(0)/0 = NaN
    for (const double charge : qs) {
        if (!std::isfinite(charge)) {
            return std::vector<double>{};
        }
    }

    return qs;
}

std::vector<double> detail::polarizabilities(const KallistoGeometryContext& ctx) {
    // Return empty for ineligible contexts
    if (!ctx.Eligible()) {
        return std::vector<double>{};
    }

    const auto& atomic_numbers = ctx.AtomicNumbers();
    const auto& covcn = ctx.CovalentCoordinationNumbers();
    const auto& qs = ctx.EeqCharges();
    const std::size_t nat = atomic_numbers.size();

    // Guard: EEQ charges must be available and match atom count
    if (qs.size() != nat || covcn.size() != nat) {
        return std::vector<double>{};
    }

    // Parameters
    constexpr double g_a = 3.0;
    constexpr double g_c = 2.0;
    constexpr double wf = 6.0;

    // Get dimensionality (sum of refn over all atoms)
    std::size_t ndim = 0;
    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;
        ndim += detail::D4_REFN[ia];
    }

    // Index table itbl[7][nat]: maps (reference index, atom index) -> flat index
    std::vector<std::vector<int>> itbl(7, std::vector<int>(nat, 0));
    int k = 0;
    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;
        for (int ii = 0; ii < detail::D4_REFN[ia]; ++ii) {
            itbl[ii][i] = k;
            k++;
        }
    }

    // Setup ncount[7][86] and charge-scaled polarizabilities alphar[23][7][86]
    std::vector<std::vector<int>> ncount(7, std::vector<int>(86, 0));
    std::vector<double> alpha(23, 0.0);
    std::vector<std::vector<std::vector<double>>> alphar(
        23, std::vector<std::vector<double>>(7, std::vector<double>(86, 0.0)));

    for (std::size_t i = 0; i < nat; ++i) {
        std::vector<int> cncount(18, 0);
        cncount[0] = 1;
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;

        for (int j = 0; j < detail::D4_REFN[ia]; ++j) {
            // refis = refsys[j][ia] - 1 (converts from 1-based to 0-based index)
            const int refis = detail::D4_REFSYS[j][ia] - 1;
            const auto refiz = static_cast<double>(detail::D4_ZEFF[refis]);

            // Compute alpha[jj] for this reference system
            for (int jj = 0; jj < 23; ++jj) {
                alpha[jj] =
                    detail::D4_SSCALE[refis] * detail::D4_SECIW[jj][refis] *
                    zeta(g_a, g_c * detail::D4_GAM[refis], refiz, detail::D4_REFH[j][ia] + refiz);
            }

            // Update cncount
            const int icn = static_cast<int>(std::rint(detail::D4_REFCN[j][ia]));
            cncount[icn] += 1;

            // Compute alphar[jj][j][ia]
            for (int jj = 0; jj < 23; ++jj) {
                alphar[jj][j][ia] =
                    std::max(detail::D4_ASCALE[j][ia] * (detail::D4_ALPHAIW[jj][j][ia] -
                                                         detail::D4_HCOUNT[j][ia] * alpha[jj]),
                             0.0);
            }
        }

        // Compute ncount[j][ia]
        for (int j = 0; j < detail::D4_REFN[ia]; ++j) {
            const int icn = cncount[static_cast<int>(std::rint(detail::D4_REFCN[j][ia]))];
            ncount[j][ia] = icn * (icn + 1) / 2;
        }
    }

    // Weights gw[ndim]
    std::vector<double> gw(ndim, 0.0);
    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;
        double norm = 0.0;

        // Compute normalization factor
        for (int ii = 0; ii < detail::D4_REFN[ia]; ++ii) {
            for (int iii = 0; iii < ncount[ii][ia]; ++iii) {
                const double twf = (iii + 1) * wf;
                norm += cngw(twf, covcn[i], detail::D4_REFCN[ii][ia]);
            }
        }
        norm = 1.0 / norm;

        // Compute weights
        for (int ii = 0; ii < detail::D4_REFN[ia]; ++ii) {
            k = itbl[ii][i];
            for (int iii = 0; iii < ncount[ii][ia]; ++iii) {
                const double twf = (iii + 1) * wf;
                gw[k] += cngw(twf, covcn[i], detail::D4_REFCN[ii][ia]) * norm;
            }
        }
    }

    // Polarizabilities
    std::vector<double> zetvec(ndim, 0.0);
    std::vector<std::vector<double>> aw(23, std::vector<double>(nat, 0.0));

    for (std::size_t i = 0; i < nat; ++i) {
        const int zi = atomic_numbers[i];
        const int ia = zi - 1;
        const auto iz = static_cast<double>(detail::D4_ZEFF[ia]);

        for (int ii = 0; ii < detail::D4_REFN[ia]; ++ii) {
            k = itbl[ii][i];
            zetvec[k] = gw[k] * zeta(g_a, g_c * detail::D4_GAM[ia], detail::D4_REFX[ii][ia] + iz,
                                     qs[i] + iz);
            for (int iii = 0; iii < 23; ++iii) {
                aw[iii][i] += zetvec[k] * alphar[iii][ii][ia];
            }
        }
    }

    // Extract static polarizability aw[0] and check finiteness
    std::vector<double> result(nat);
    for (std::size_t i = 0; i < nat; ++i) {
        result[i] = aw[0][i];
        if (!std::isfinite(result[i])) {
            return std::vector<double>{};
        }
    }

    return result;
}

std::vector<double> detail::van_der_waals_radii(const KallistoGeometryContext& ctx,
                                                const std::string& vdwtype) {
    if (!ctx.Eligible()) {
        return std::vector<double>{};
    }

    auto aw = detail::polarizabilities(ctx);
    if (aw.empty()) {
        return std::vector<double>{};
    }

    return van_der_waals_radii_from_polarizabilities(ctx.AtomicNumbers(), aw, vdwtype);
}

std::shared_ptr<const descriptor::Schema> kallisto_atom_schema() {
    static const std::shared_ptr<const descriptor::Schema> schema = [] {
        // Table of {name, units, description} for kallisto atom descriptors
        struct ColumnDef {
            const char* name;
            const char* units;
            const char* description;
        };

        static constexpr std::array<ColumnDef, 8> kColumns{{
            {"cn_erf", "", "Error-function coordination number"},
            {"cn_cov", "", "Covalent coordination number (electronegativity-weighted)"},
            {"cn_exp", "", "Exponential coordination number"},
            {"prox", "", "Proximity shell difference (scale 2-3)"},
            {"eeq", "e", "EEQ atomic partial charge (electronegativity equilibration)"},
            {"alp", "Bohr^3", "Atomic polarizability (charge-dependent, D4 method)"},
            {"vdw_rahm", "Bohr", "van der Waals radius (Rahm parameters)"},
            {"vdw_truhlar", "Bohr", "van der Waals radius (Truhlar parameters)"},
        }};

        std::vector<descriptor::Definition> definitions;
        definitions.reserve(kColumns.size());

        for (const auto& col : kColumns) {
            descriptor::Definition def;
            def.name = col.name;
            def.value_kind = ValueKind::FLOAT;
            def.group = "kallisto";
            def.source_name = "kallisto";
            def.source_type = "geometric";
            def.source_version = "kallisto-1.0.10";
            def.units = col.units;
            def.description = col.description;
            def.prerequisites = PREREQUISITE_COORDINATES_3D;
            definitions.push_back(std::move(def));
        }

        return std::make_shared<const descriptor::Schema>(std::move(definitions));
    }();
    return schema;
}

AtomRow kallisto_atoms(const OEChem::OEMolBase& mol, std::optional<int> charge) {
    auto schema = kallisto_atom_schema();

    // Build geometry context
    KallistoGeometryContext ctx(mol, charge);

    // Ineligible -> empty set
    if (!ctx.Eligible()) {
        return AtomRow::Empty(schema);
    }

    const std::size_t atom_count = ctx.AtomCount();

    // Compute all eight columns.
    // Compute polarizabilities ONCE and reuse for alp, vdw_rahm, and vdw_truhlar
    // to avoid 3× recomputation of the expensive D4 kernel.
    auto cn_erf_vals = detail::coordination_numbers(ctx, "erf");
    auto cn_cov_vals = detail::coordination_numbers(ctx, "cov");
    auto cn_exp_vals = detail::coordination_numbers(ctx, "exp");
    auto prox_vals = detail::proximity_shells(ctx, {2, 3});
    auto eeq_vals = ctx.EeqCharges();
    auto alp_vals = detail::polarizabilities(ctx);
    auto vdw_rahm_vals =
        van_der_waals_radii_from_polarizabilities(ctx.AtomicNumbers(), alp_vals, "rahm");
    auto vdw_truhlar_vals =
        van_der_waals_radii_from_polarizabilities(ctx.AtomicNumbers(), alp_vals, "truhlar");

    // Build columns as [column][atom] of std::optional<double>
    // Column order MUST match schema: cn_erf, cn_cov, cn_exp, prox, eeq, alp, vdw_rahm, vdw_truhlar
    std::vector<std::vector<std::optional<double>>> columns(8);
    columns[0].reserve(atom_count);
    columns[1].reserve(atom_count);
    columns[2].reserve(atom_count);
    columns[3].reserve(atom_count);
    columns[4].reserve(atom_count);
    columns[5].reserve(atom_count);
    columns[6].reserve(atom_count);
    columns[7].reserve(atom_count);

    // Guard against singular solves: kernel functions (like detail::eeq_charges) return
    // an empty vector on degenerate cases. If a kernel result size doesn't match
    // atom_count, emit that column as all-missing instead of indexing out-of-bounds.
    const bool cn_erf_ok = cn_erf_vals.size() == atom_count;
    const bool cn_cov_ok = cn_cov_vals.size() == atom_count;
    const bool cn_exp_ok = cn_exp_vals.size() == atom_count;
    const bool prox_ok = prox_vals.size() == atom_count;
    const bool eeq_ok = eeq_vals.size() == atom_count;
    const bool alp_ok = alp_vals.size() == atom_count;
    const bool vdw_rahm_ok = vdw_rahm_vals.size() == atom_count;
    const bool vdw_truhlar_ok = vdw_truhlar_vals.size() == atom_count;

    for (std::size_t i = 0; i < atom_count; ++i) {
        columns[0].push_back(cn_erf_ok ? std::optional<double>(cn_erf_vals[i]) : std::nullopt);
        columns[1].push_back(cn_cov_ok ? std::optional<double>(cn_cov_vals[i]) : std::nullopt);
        columns[2].push_back(cn_exp_ok ? std::optional<double>(cn_exp_vals[i]) : std::nullopt);
        columns[3].push_back(prox_ok ? std::optional<double>(prox_vals[i]) : std::nullopt);
        columns[4].push_back(eeq_ok ? std::optional<double>(eeq_vals[i]) : std::nullopt);
        columns[5].push_back(alp_ok ? std::optional<double>(alp_vals[i]) : std::nullopt);
        columns[6].push_back(vdw_rahm_ok ? std::optional<double>(vdw_rahm_vals[i]) : std::nullopt);
        columns[7].push_back(vdw_truhlar_ok ? std::optional<double>(vdw_truhlar_vals[i])
                                            : std::nullopt);
    }

    // Get OpenEye atom indices from context (guaranteed aligned with geometry)
    std::vector<std::uint32_t> atom_indices = ctx.AtomIndices();

    return {schema, std::move(atom_indices), std::move(columns)};
}

KallistoAtomSource::KallistoAtomSource(std::optional<int> charge) : charge_(charge) {}

std::shared_ptr<const descriptor::Schema> KallistoAtomSource::Schema() const {
    return kallisto_atom_schema();
}

AtomRow KallistoAtomSource::Compute(const OEChem::OEMolBase& mol) const {
    return kallisto_atoms(mol, charge_);
}

AtomBatch KallistoAtomSource::CalculateBatch(
    const std::vector<const OEChem::OEMolBase*>& mols) const {
    // Reject null molecules up front, with this overload's own message: the reader
    // thread dereferences each pointer.
    for (const auto* mol : mols) {
        if (mol == nullptr) {
            throw std::invalid_argument(
                "KallistoAtomDescriptorSource::CalculateBatch molecule pointers must not be null.");
        }
    }
    auto batch = AtomBatch::Empty(Schema());
    chem::detail::run_pipeline<AtomRow>(
        mols, [this](const OEChem::OEMolBase& mol) { return Compute(mol); },
        append_segments<AtomRow>(batch), chem::detail::molecule_list_options(mols.size()), {},
        "descriptor");
    return batch;
}

AtomBatch KallistoAtomSource::CalculateBatch(io::Reader&& reader,
                                             const BuildOptions& options) const {
    chem::detail::ReaderProducer producer(reader);
    return detail::kallisto_atoms_from_producer(*this, producer, options, {});
}

AtomBatch kallisto_atom_batch(const OEChem::OEMolBase& mol, std::optional<int> charge) {
    auto set = kallisto_atoms(mol, charge);
    auto batch = AtomBatch::Empty(kallisto_atom_schema());
    batch.Append(set, mol.GetTitle(), 0);
    return batch;
}

std::optional<Sterimol> kallisto_sterimol(const OEChem::OEMolBase& mol, std::size_t origin,
                                          std::size_t partner) {
    // Build charge-0 geometry context
    KallistoGeometryContext ctx(mol, 0);
    if (!ctx.Eligible()) {
        return std::nullopt;
    }

    const std::size_t nat = ctx.AtomicNumbers().size();

    // Validate indices and guard against origin == partner (division by zero)
    if (origin >= nat || partner >= nat || origin == partner) {
        return std::nullopt;
    }

    // Compute charge-0 rahm vdW radii
    auto vdw = detail::van_der_waals_radii(ctx, "rahm");
    if (vdw.empty()) {
        return std::nullopt;
    }

    // Call kernel
    return sterimol_from_geometry(ctx.CoordsBohr(), vdw, origin, partner);
}

std::shared_ptr<const descriptor::Schema> kallisto_bond_schema() {
    static auto schema = []() {
        struct ColumnDef {
            const char* name;
            const char* description;
        };

        static constexpr std::array<ColumnDef, 3> kColumns{{
            {"sterimol_L", "Sterimol L: maximum projection along bond axis + vdW"},
            {"sterimol_B1", "Sterimol B1: minimum perpendicular radius"},
            {"sterimol_B5", "Sterimol B5: maximum perpendicular radius"},
        }};

        std::vector<descriptor::Definition> definitions;
        definitions.reserve(kColumns.size());

        for (const auto& col : kColumns) {
            descriptor::Definition def;
            def.name = col.name;
            def.value_kind = ValueKind::FLOAT;
            def.group = "kallisto";
            def.source_name = "kallisto";
            def.source_type = "geometric";
            def.source_version = "kallisto-1.0.10";
            def.units = "Bohr";
            def.description = col.description;
            def.prerequisites = PREREQUISITE_COORDINATES_3D;
            definitions.push_back(std::move(def));
        }

        return std::make_shared<const descriptor::Schema>(std::move(definitions));
    }();
    return schema;
}

BondRow kallisto_bonds(const OEChem::OEMolBase& mol) {
    auto schema = kallisto_bond_schema();

    // Build ONE charge-0 geometry context (once-per-molecule, not per-bond).
    // The context precomputes coords and EEQ charges; polarizabilities (via the
    // detail::van_der_waals_radii call below) are also computed once, and only the
    // Sterimol kernel (sterimol_from_geometry) is invoked per bond.
    KallistoGeometryContext ctx(mol, 0);
    if (!ctx.Eligible()) {
        return BondRow::Empty(schema);
    }

    // Compute ONE charge-0 rahm vdW vector (once-per-molecule, not per-bond)
    auto vdw = detail::van_der_waals_radii(ctx, "rahm");
    if (vdw.empty()) {
        return BondRow::Empty(schema);
    }

    const auto& coords = ctx.CoordsBohr();
    const auto& atom_indices = ctx.AtomIndices();

    // Enumerate acyclic directed bonds.
    // We make a local copy of mol for ring perception (OEFindRingAtomsAndBonds
    // mutates the molecule by setting IsInRing() flags). The OEGraphMol copy
    // constructor preserves atom ITERATION ORDER but renumbers atom GetIdx to
    // contiguous 0..N-1 (even if the original molecule has non-contiguous IDs
    // after DeleteAtom). The KallistoGeometryContext was built by iterating the
    // original mol.GetAtoms() in order, so context array position i corresponds
    // to the SAME atom as mol_copy position i. Because mol_copy is contiguous,
    // copy GetIdx() == copy position == context array position. Therefore:
    // - bond.GetBgn().GetIdx() and bond.GetEnd().GetIdx() (from the copy) are
    //   directly the POSITIONAL indices for coords[i] and vdw[i].
    // - To recover the ORIGINAL atom GetIdx for the row_id, we map position i
    //   to the original via ctx.AtomIndices()[i].
    OEChem::OEGraphMol mol_copy(mol);
    OEChem::OEFindRingAtomsAndBonds(mol_copy);

    // Sanity check: copy is contiguous and matches context size
    const std::size_t nat = mol_copy.NumAtoms();
    if (nat != atom_indices.size()) {
        // Degenerate case: mol_copy atom count doesn't match context (should not happen)
        return BondRow::Empty(schema);
    }

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints;
    std::vector<std::vector<std::optional<double>>> columns(3);

    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol_copy.GetBonds(); bond; ++bond) {
        if (bond->IsInRing()) {
            continue; // Skip ring bonds
        }

        // Emit both directions.
        // Copy atom GetIdx is the POSITIONAL index (== context array position).
        const std::uint32_t pos_a = bond->GetBgn()->GetIdx();
        const std::uint32_t pos_b = bond->GetEnd()->GetIdx();

        // Bounds check (defensive: should never fire for a valid copy)
        if (pos_a >= nat || pos_b >= nat) {
            continue;
        }

        // Recover the ORIGINAL atom GetIdx for the row_id (origin, partner)
        const std::uint32_t origin_a = atom_indices[pos_a];
        const std::uint32_t origin_b = atom_indices[pos_b];

        // Direction A -> B
        {
            auto s = sterimol_from_geometry(coords, vdw, pos_a, pos_b);
            bond_endpoints.emplace_back(origin_a, origin_b);
            // Guard against non-finite Sterimol values (e.g., degenerate case of
            // two bonded atoms at identical coordinates). Emit missing rather than NaN.
            if (std::isfinite(s.l) && std::isfinite(s.b1) && std::isfinite(s.b5)) {
                columns[0].emplace_back(s.l);
                columns[1].emplace_back(s.b1);
                columns[2].emplace_back(s.b5);
            } else {
                columns[0].emplace_back(std::nullopt);
                columns[1].emplace_back(std::nullopt);
                columns[2].emplace_back(std::nullopt);
            }
        }

        // Direction B -> A
        {
            auto s = sterimol_from_geometry(coords, vdw, pos_b, pos_a);
            bond_endpoints.emplace_back(origin_b, origin_a);
            // Guard against non-finite Sterimol values (e.g., degenerate case of
            // two bonded atoms at identical coordinates). Emit missing rather than NaN.
            if (std::isfinite(s.l) && std::isfinite(s.b1) && std::isfinite(s.b5)) {
                columns[0].emplace_back(s.l);
                columns[1].emplace_back(s.b1);
                columns[2].emplace_back(s.b5);
            } else {
                columns[0].emplace_back(std::nullopt);
                columns[1].emplace_back(std::nullopt);
                columns[2].emplace_back(std::nullopt);
            }
        }
    }

    return {schema, std::move(bond_endpoints), std::move(columns)};
}

std::shared_ptr<const descriptor::Schema> KallistoBondSource::Schema() const {
    return kallisto_bond_schema();
}

BondRow KallistoBondSource::Compute(const OEChem::OEMolBase& mol) const {
    return kallisto_bonds(mol);
}

BondBatch KallistoBondSource::CalculateBatch(
    const std::vector<const OEChem::OEMolBase*>& mols) const {
    // Reject null molecules up front, with this overload's own message: the reader
    // thread dereferences each pointer.
    for (const auto* mol : mols) {
        if (mol == nullptr) {
            throw std::invalid_argument(
                "KallistoBondDescriptorSource::CalculateBatch molecule pointers must not be null.");
        }
    }
    auto batch = BondBatch::Empty(Schema());
    chem::detail::run_pipeline<BondRow>(
        mols, [this](const OEChem::OEMolBase& mol) { return Compute(mol); },
        append_segments<BondRow>(batch), chem::detail::molecule_list_options(mols.size()), {},
        "descriptor");
    return batch;
}

BondBatch KallistoBondSource::CalculateBatch(io::Reader&& reader,
                                             const BuildOptions& options) const {
    chem::detail::ReaderProducer producer(reader);
    return detail::kallisto_bonds_from_producer(*this, producer, options, {});
}

BondBatch kallisto_bond_batch(const std::vector<const OEChem::OEMolBase*>& mols) {
    return KallistoBondSource().CalculateBatch(mols);
}

namespace detail {

AtomBatch kallisto_atoms_from_producer(const KallistoAtomSource& source,
                                       chem::detail::RecordProducer& producer,
                                       const BuildOptions& options,
                                       const chem::detail::Checkpoint& checkpoint) {
    auto batch = AtomBatch::Empty(source.Schema());
    chem::detail::run_pipeline<AtomRow>(
        producer, [&source](const OEChem::OEMolBase& mol) { return source.Compute(mol); },
        append_segments<AtomRow>(batch), options, checkpoint, "descriptor");
    return batch;
}

BondBatch kallisto_bonds_from_producer(const KallistoBondSource& source,
                                       chem::detail::RecordProducer& producer,
                                       const BuildOptions& options,
                                       const chem::detail::Checkpoint& checkpoint) {
    auto batch = BondBatch::Empty(source.Schema());
    chem::detail::run_pipeline<BondRow>(
        producer, [&source](const OEChem::OEMolBase& mol) { return source.Compute(mol); },
        append_segments<BondRow>(batch), options, checkpoint, "descriptor");
    return batch;
}

} // namespace detail

} // namespace vallis::chem::descriptor
