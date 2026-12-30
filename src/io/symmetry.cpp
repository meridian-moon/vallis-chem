/// \file symmetry.cpp
/// \brief crystal_symmetry, symmetry_images and symmetry_mates: the images of atoms in the
/// crystal of a molecule's header, and the copies of chains they call for.

#include "vallis/chem/io/symmetry.h"

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "chain_copies.h"
#include "space_group.h"
#include "vallis/chem/grid/error.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

namespace vallis::chem::io {

namespace {

namespace st = structure;
using Point = std::array<double, 3>;
using Matrix = std::array<double, 9>; ///< 3x3, row-major

// --- arithmetic
// ------------------------------------------------------------------------------------

Point times(const Matrix& m, const Point& p) {
    return {m[0] * p[0] + m[1] * p[1] + m[2] * p[2], m[3] * p[0] + m[4] * p[1] + m[5] * p[2],
            m[6] * p[0] + m[7] * p[1] + m[8] * p[2]};
}

Matrix times(const Matrix& a, const Matrix& b) {
    Matrix out{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) out[i * 3 + j] += a[i * 3 + k] * b[k * 3 + j];
        }
    }
    return out;
}

Point plus(const Point& a, const Point& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
Point minus(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

double squared_distance(const Point& a, const Point& b) {
    const Point d = minus(a, b);
    return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
}

double determinant(const Matrix& m) {
    return m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) +
           m[2] * (m[3] * m[7] - m[4] * m[6]);
}

/// The inverse of \p m, by cofactors; nothing when it is singular or not finite.
std::optional<Matrix> inverse(const Matrix& m) {
    const double det = determinant(m);
    if (!std::isfinite(det) || det == 0.0) return std::nullopt;
    const Matrix out = {(m[4] * m[8] - m[5] * m[7]) / det, (m[2] * m[7] - m[1] * m[8]) / det,
                        (m[1] * m[5] - m[2] * m[4]) / det, (m[5] * m[6] - m[3] * m[8]) / det,
                        (m[0] * m[8] - m[2] * m[6]) / det, (m[2] * m[3] - m[0] * m[5]) / det,
                        (m[3] * m[7] - m[4] * m[6]) / det, (m[1] * m[6] - m[0] * m[7]) / det,
                        (m[0] * m[4] - m[1] * m[3]) / det};
    if (!std::all_of(out.begin(), out.end(), [](double v) { return std::isfinite(v); }))
        return std::nullopt;
    return out;
}

bool finite(const Point& p) {
    return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
}

// --- the crystal
// -----------------------------------------------------------------------------------

/// A crystal and the inverse of its frame.
struct Crystal {
    CrystalSymmetry symmetry;
    Matrix to_cartesian{};

    Point Fractional(const Point& x) const {
        return plus(times(symmetry.to_fractional, x), symmetry.origin);
    }
    Point Cartesian(const Point& f) const { return times(to_cartesian, minus(f, symmetry.origin)); }
};

std::string trimmed(const std::string& text) {
    const std::size_t first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

/// gemmi's rule (UnitCell::set_matrices_from_fract): SCALE gives the frame only where it differs
/// from that of the cell beyond what files round away.
bool agrees_with_cell(const st::Transform& scale, const Matrix& cell) {
    constexpr double MATRIX_LIMIT = 1e-4;
    constexpr double ORIGIN_LIMIT = 1e-6;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            if (!(std::fabs(scale.m[i][j] - cell[i * 3 + j]) <= MATRIX_LIMIT)) return false;
        }
        if (!(std::fabs(scale.t[i]) <= ORIGIN_LIMIT)) return false;
    }
    return true;
}

/// The crystal of the header of \p mol; \p function names a refusal.
std::optional<Crystal> read_crystal(const OEChem::OEMolBase& mol, const std::string& function) {
    OEChem::OEGraphMol single;
    take_snapshot(mol, single);
    const st::Structure s = st::from_oemol(single);
    const st::Crystal& c = s.crystal;
    if (!c.has_cell) return std::nullopt;
    const auto unit = [](double v) { return std::fabs(v - 1.0) < 1e-6; };
    if (unit(c.a) && unit(c.b) && unit(c.c)) return std::nullopt;

    Crystal out;
    try {
        out.symmetry.cell = grid::UnitCell(c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
    } catch (const grid::CellError& e) {
        throw std::invalid_argument(function + ": the cell of the molecule is not one that a " +
                                    "lattice can have: " + e.what());
    }
    out.symmetry.space_group = trimmed(c.space_group);
    const std::optional<std::vector<IntegerOperation>> operations =
        space_group_operations(out.symmetry.space_group, c.alpha, c.gamma);
    if (!operations) {
        throw std::invalid_argument(function + ": the space group '" + out.symmetry.space_group +
                                    "' is not known");
    }
    constexpr auto DEN = static_cast<double>(SYMMETRY_DENOMINATOR);
    for (const IntegerOperation& op : *operations) {
        grid::SymOp symop;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) symop.R[i * 3 + j] = op.rotation[i][j] / DEN;
            symop.t[i] = op.translation[i] / DEN;
        }
        out.symmetry.operations.push_back(symop);
    }

    const Matrix cell = out.symmetry.cell.DeorthogonalizationMatrix();
    out.symmetry.to_fractional = cell;
    out.symmetry.origin = {0, 0, 0};
    out.to_cartesian = out.symmetry.cell.OrthogonalizationMatrix();
    if (c.has_scale && !agrees_with_cell(c.scale, cell)) {
        Matrix scale{};
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) scale[i * 3 + j] = c.scale.m[i][j];
        }
        const Point origin = {c.scale.t[0], c.scale.t[1], c.scale.t[2]};
        const std::optional<Matrix> back = inverse(scale);
        if (back && finite(origin)) {
            out.symmetry.to_fractional = scale;
            out.symmetry.origin = origin;
            out.to_cartesian = *back;
        }
    }
    return out;
}

Crystal require_crystal(const OEChem::OEMolBase& mol, const std::string& function) {
    std::optional<Crystal> crystal = read_crystal(mol, function);
    if (!crystal) {
        throw std::invalid_argument(function +
                                    ": the molecule has no crystal cell (no CRYST1 or _cell, or "
                                    "the cell of 1 angstrom of a structure without a crystal)");
    }
    return std::move(*crystal);
}

// --- images
// ----------------------------------------------------------------------------------------

using Shift = std::array<long long, 3>;

bool is_identity(const grid::SymOp& op) {
    return op.R == Matrix{1, 0, 0, 0, 1, 0, 0, 0, 1} && op.t == Point{0, 0, 0};
}

/// The image of the fractional coordinates \p f.
Point apply(const grid::SymOp& op, const Shift& shift, const Point& f) {
    const Point r = times(op.R, f);
    return {r[0] + op.t[0] + static_cast<double>(shift[0]),
            r[1] + op.t[1] + static_cast<double>(shift[1]),
            r[2] + op.t[2] + static_cast<double>(shift[2])};
}

/// The box of the images of the fractional box [\p low, \p high] under the rotation and
/// translation of \p op, without a translation of the cell.
std::pair<Point, Point> image_box(const grid::SymOp& op, const Point& low, const Point& high) {
    Point image_low{};
    Point image_high{};
    for (std::size_t i = 0; i < 3; ++i) {
        image_low[i] = image_high[i] = op.t[i];
        for (std::size_t j = 0; j < 3; ++j) {
            const double r = op.R[i * 3 + j];
            image_low[i] += r * (r > 0 ? low[j] : high[j]);
            image_high[i] += r * (r > 0 ? high[j] : low[j]);
        }
    }
    return {image_low, image_high};
}

/// The most operations with translations of the cell that a search may visit, and the most
/// copies of chains that symmetry_mates may make; symmetry.h gives the reasons.
constexpr double SEARCH_LIMIT = 100000;
constexpr std::size_t COPY_LIMIT = 10000;

/// "(cell a b c, distance d)", for a refusal.
std::string cell_and_distance(const Crystal& crystal, double distance) {
    const grid::UnitCell& cell = crystal.symmetry.cell;
    std::ostringstream out;
    out << "(cell " << cell.a << ' ' << cell.b << ' ' << cell.c << ", distance " << distance << ")";
    return out.str();
}

/// Refuses a search that would visit more than SEARCH_LIMIT operations with translations.
///
/// For each operation the translations the search visits, for any center, lie in the box that
/// the fractional box of the centers, widened by \p extent, and the box of the images of the
/// points span; that box is counted. The count is a double, so it saturates at infinity instead
/// of overflowing, and it stops at the limit.
void check_search(const Crystal& crystal, const Point& low, const Point& high,
                  const std::vector<Point>& centers, const Point& extent, double distance,
                  const std::string& function) {
    Point center_low = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    Point center_high = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    for (const Point& center : centers) {
        if (!finite(center)) continue;
        const Point c = crystal.Fractional(center);
        for (std::size_t i = 0; i < 3; ++i) {
            center_low[i] = std::min(center_low[i], c[i]);
            center_high[i] = std::max(center_high[i], c[i]);
        }
    }
    if (!(center_low[0] <= center_high[0])) return;
    double count = 0.0;
    for (const grid::SymOp& op : crystal.symmetry.operations) {
        if (!inverse(op.R)) continue;
        const auto [image_low, image_high] = image_box(op, low, high);
        double pairs = 1.0;
        for (std::size_t i = 0; i < 3; ++i) {
            const double from = std::ceil(center_low[i] - extent[i] - image_high[i]);
            const double to = std::floor(center_high[i] + extent[i] - image_low[i]);
            pairs *= std::max(0.0, to - from + 1.0);
        }
        count += pairs;
        if (!(count <= SEARCH_LIMIT)) {
            std::ostringstream limit;
            limit << SEARCH_LIMIT;
            throw std::invalid_argument(
                function + ": the search would visit more than " + limit.str() +
                " operations and translations of the cell " + cell_and_distance(crystal, distance) +
                "; the cell is too small for the distance and the extent of the atoms and the "
                "centers");
        }
    }
}

/// An upper bound on the spectral norm of \p m: the square root of the largest absolute row sum
/// of m^T m, which bounds its largest eigenvalue (Gershgorin).
double norm_bound(const Matrix& m) {
    double largest = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        double row = 0.0;
        for (std::size_t j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (std::size_t k = 0; k < 3; ++k) dot += m[k * 3 + i] * m[k * 3 + j];
            row += std::fabs(dot);
        }
        largest = std::max(largest, row);
    }
    return std::sqrt(largest);
}

/// The centers on a grid of cubic cells, for the question whether one lies within a distance of
/// a place. geometry::NeighborGrid lists and sorts every candidate; this stops at the first
/// center within the distance, which is what the search asks for each block and atom.
///
/// The cells are counted from the low corner of the centers' box, and a query keeps to the cells
/// of that box, so that indices stay small wherever the molecule lies. A query whose cube holds
/// more cells than are occupied passes over the occupied cells instead.
class CenterGrid {
public:
    CenterGrid(const std::vector<Point>& centers, double cell) : centers_(centers), cell_(cell) {
        Point high = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
        origin_ = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
        for (const Point& c : centers) {
            if (!finite(c)) continue;
            for (std::size_t i = 0; i < 3; ++i) {
                origin_[i] = std::min(origin_[i], c[i]);
                high[i] = std::max(high[i], c[i]);
            }
        }
        if (!(origin_[0] <= high[0])) return;
        for (std::size_t i = 0; i < 3; ++i) last_[i] = Index(high[i], i);
        for (std::size_t c = 0; c < centers.size(); ++c) {
            if (!finite(centers[c])) continue;
            const Cell index = {Index(centers[c][0], 0), Index(centers[c][1], 1),
                                Index(centers[c][2], 2)};
            auto [it, added] = cells_.try_emplace(index, occupied_.size());
            if (added) occupied_.push_back({index, {}});
            occupied_[it->second].members.push_back(c);
        }
    }

    /// Whether a center c has squared_distance(place, c) <= squared, where squared is at most
    /// reach * reach.
    bool Any(const Point& place, double reach, double squared) const {
        if (occupied_.empty() || !finite(place)) return false;
        // Room for the rounding of place - reach and of the cell indices.
        const double size =
            std::max({std::fabs(place[0]), std::fabs(place[1]), std::fabs(place[2]),
                      std::fabs(origin_[0]), std::fabs(origin_[1]), std::fabs(origin_[2])});
        const double wide = reach * (1.0 + 1e-9) + 1e-9 * (1.0 + size);
        Cell low{};
        Cell high{};
        double count = 1.0;
        for (std::size_t i = 0; i < 3; ++i) {
            low[i] = std::max<long long>(0, Index(place[i] - wide, i));
            high[i] = std::min(last_[i], Index(place[i] + wide, i));
            if (low[i] > high[i]) return false;
            count *= static_cast<double>(high[i] - low[i] + 1);
        }
        const auto in_cell = [&](const Cell& index, const std::vector<std::size_t>& members) {
            // The cell's box lies farther than wide from the place: none of its centers counts.
            double gap = 0.0;
            for (std::size_t i = 0; i < 3; ++i) {
                const double from = origin_[i] + static_cast<double>(index[i]) * cell_;
                const double to = from + cell_;
                const double d = std::max({0.0, from - place[i], place[i] - to});
                gap += d * d;
            }
            if (gap > wide * wide) return false;
            return std::any_of(members.begin(), members.end(), [&](std::size_t c) {
                return squared_distance(place, centers_[c]) <= squared;
            });
        };
        if (count > static_cast<double>(occupied_.size())) {
            return std::any_of(occupied_.begin(), occupied_.end(), [&](const Occupied& o) {
                for (std::size_t i = 0; i < 3; ++i) {
                    if (o.index[i] < low[i] || o.index[i] > high[i]) return false;
                }
                return in_cell(o.index, o.members);
            });
        }
        Cell index{};
        for (index[0] = low[0]; index[0] <= high[0]; ++index[0]) {
            for (index[1] = low[1]; index[1] <= high[1]; ++index[1]) {
                for (index[2] = low[2]; index[2] <= high[2]; ++index[2]) {
                    const auto it = cells_.find(index);
                    if (it != cells_.end() && in_cell(index, occupied_[it->second].members))
                        return true;
                }
            }
        }
        return false;
    }

private:
    using Cell = std::array<long long, 3>;
    struct Occupied {
        Cell index;
        std::vector<std::size_t> members;
    };

    /// The cell of a coordinate along axis i, clamped to the centers' box (and to what a long
    /// long holds); a coordinate that is not finite has none, and a query never asks for one.
    long long Index(double x, std::size_t i) const {
        const double index = std::floor((x - origin_[i]) / cell_);
        if (!(index >= 0.0)) return -1;
        constexpr double MOST = 4.0e18;
        return index > MOST ? static_cast<long long>(MOST) : static_cast<long long>(index);
    }

    struct CellHash {
        std::size_t operator()(const Cell& c) const {
            const auto mix = [](long long v, std::uint64_t factor) {
                return static_cast<std::uint64_t>(v) * factor;
            };
            return static_cast<std::size_t>(mix(c[0], 0x9E3779B97F4A7C15ULL) ^
                                            mix(c[1], 0xC2B2AE3D27D4EB4FULL) ^
                                            mix(c[2], 0x165667B19E3779F9ULL));
        }
    };

    const std::vector<Point>& centers_;
    double cell_;
    Point origin_{};
    Cell last_{};
    std::unordered_map<Cell, std::size_t, CellHash> cells_;
    std::vector<Occupied> occupied_;
};

/// Atoms that are consecutive in the molecule, and a ball that holds them. Consecutive atoms of a
/// structure lie close together, so the ball is small and tells cheaply that none of them has an
/// image near a center.
struct Block {
    std::size_t first = 0; ///< Into the list of atoms with finite coordinates.
    std::size_t end = 0;
    Point middle{};
    Point fractional{}; ///< Of the middle.
    double radius = 0.0;
};

Block block_of(const Crystal& crystal, const std::vector<Point>& points,
               const std::vector<std::size_t>& atoms, std::size_t first, std::size_t end) {
    Block out{first, end, {}, {}, 0.0};
    Point low = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    Point high = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    for (std::size_t i = first; i < end; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            low[j] = std::min(low[j], points[atoms[i]][j]);
            high[j] = std::max(high[j], points[atoms[i]][j]);
        }
    }
    for (std::size_t j = 0; j < 3; ++j) out.middle[j] = 0.5 * (low[j] + high[j]);
    for (std::size_t i = first; i < end; ++i)
        out.radius =
            std::max(out.radius, std::sqrt(squared_distance(points[atoms[i]], out.middle)));
    out.fractional = crystal.Fractional(out.middle);
    return out;
}

/// Visits, once each, every operation with a translation of the cell that can bring an image of
/// \p points within \p distance of a center, as symmetry_images defines the images: in the order
/// of the operations, then of the translations (along a, then b, then c).
///
/// For each, \p visitor.Wants(atom) says whether an atom is to be tested, \p visitor.Found gets
/// (operation, translation, atom, position) of each tested atom whose image lies within \p distance
/// of a center, in the order of the atoms, and \p visitor.End(operation, translation) follows.
/// The translations are those of the box that check_search counts, so the work is at most that
/// count times the atoms. The centers are put on a grid once; the ball of the whole molecule, and
/// then that of each block of atoms, is tested against them first, so that only atoms whose image
/// can lie near a center are moved.
template <typename Visitor>
void search(const Crystal& crystal, const std::vector<Point>& points,
            const std::vector<Point>& centers, double distance, const std::string& function,
            Visitor& visitor) {
    const CrystalSymmetry& symmetry = crystal.symmetry;
    Point low = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    Point high = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    std::vector<std::size_t> atoms;
    std::vector<Point> fractional(points.size());
    for (std::size_t a = 0; a < points.size(); ++a) {
        if (!finite(points[a])) continue;
        atoms.push_back(a);
        fractional[a] = crystal.Fractional(points[a]);
        for (std::size_t i = 0; i < 3; ++i) {
            low[i] = std::min(low[i], fractional[a][i]);
            high[i] = std::max(high[i], fractional[a][i]);
        }
    }
    if (!(low[0] <= high[0]) || centers.empty()) return;

    const double limit = distance * distance;
    // The half widths, in fractional coordinates, of the box around a ball of radius distance.
    Point extent{};
    for (std::size_t i = 0; i < 3; ++i) {
        const Matrix& f = symmetry.to_fractional;
        const double row = std::sqrt(f[i * 3] * f[i * 3] + f[i * 3 + 1] * f[i * 3 + 1] +
                                     f[i * 3 + 2] * f[i * 3 + 2]);
        extent[i] = distance * row * (1.0 + 1e-9) + 1e-9;
    }
    constexpr double MAX_SHIFT = 1e9;
    check_search(crystal, low, high, centers, extent, distance, function);

    Point center_low = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    Point center_high = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    for (const Point& center : centers) {
        if (!finite(center)) continue;
        const Point c = crystal.Fractional(center);
        for (std::size_t i = 0; i < 3; ++i) {
            center_low[i] = std::min(center_low[i], c[i]);
            center_high[i] = std::max(center_high[i], c[i]);
        }
    }
    if (!(center_low[0] <= center_high[0])) return;
    constexpr std::size_t BLOCK_SIZE = 16;
    const Block whole = block_of(crystal, points, atoms, 0, atoms.size());
    std::vector<Block> blocks;
    std::vector<double> radii;
    for (std::size_t first = 0; first < atoms.size(); first += BLOCK_SIZE) {
        blocks.push_back(
            block_of(crystal, points, atoms, first, std::min(first + BLOCK_SIZE, atoms.size())));
        radii.push_back(blocks.back().radius);
    }
    // The grid for an atom has cells as wide as the distance; that for a block wider by the
    // diameter of a typical block, so that a query of either looks at few cells.
    std::nth_element(radii.begin(), radii.begin() + static_cast<std::ptrdiff_t>(radii.size() / 2),
                     radii.end());
    const double typical = std::isfinite(radii[radii.size() / 2]) ? radii[radii.size() / 2] : 0.0;
    const CenterGrid atom_grid(centers, std::max(distance, 1.0));
    const CenterGrid block_grid(centers, std::max(distance, 1.0) + 2.0 * typical);
    const auto any_center = [&block_grid](const Point& place, double reach) {
        return block_grid.Any(place, reach, reach * reach);
    };

    for (std::size_t k = 0; k < symmetry.operations.size(); ++k) {
        const grid::SymOp& op = symmetry.operations[k];
        if (!inverse(op.R)) continue;
        const bool identity = is_identity(op);
        // The box of the images of the points under the operation, without translation, and the
        // translations that can bring one near a center: for each center they lie between first
        // and last, as check_search counts them.
        const auto [image_low, image_high] = image_box(op, low, high);
        Shift first{};
        Shift last{};
        for (std::size_t i = 0; i < 3; ++i) {
            const double from = std::ceil(center_low[i] - extent[i] - image_high[i]);
            const double to = std::floor(center_high[i] + extent[i] - image_low[i]);
            // The range of each center lies within these four bounds.
            const double from_last = std::ceil(center_high[i] - extent[i] - image_high[i]);
            const double to_first = std::floor(center_low[i] + extent[i] - image_low[i]);
            for (const double bound : {from, to, from_last, to_first}) {
                if (!(std::fabs(bound) <= MAX_SHIFT)) {
                    throw std::invalid_argument(
                        function + ": a center lies too far from the cell of the molecule");
                }
            }
            first[i] = static_cast<long long>(from);
            last[i] = static_cast<long long>(to);
        }
        // How far the motion of the operation can move two points apart, relative to their
        // distance: 1 when the cell fits the space group.
        const double stretch =
            norm_bound(times(crystal.to_cartesian, times(op.R, symmetry.to_fractional))) *
            (1.0 + 1e-9);
        // The distance from the image of a ball's middle within which a center must lie for an
        // atom of the ball to have its image near it, with room for rounding.
        const auto reach = [&](const Block& block, const Point& image) {
            const double size = std::max({std::fabs(image[0]), std::fabs(image[1]),
                                          std::fabs(image[2]), std::fabs(block.middle[0]),
                                          std::fabs(block.middle[1]), std::fabs(block.middle[2])});
            return distance + stretch * block.radius + 1e-6 + 1e-9 * size;
        };

        Shift n{};
        for (n[0] = first[0]; n[0] <= last[0]; ++n[0]) {
            for (n[1] = first[1]; n[1] <= last[1]; ++n[1]) {
                for (n[2] = first[2]; n[2] <= last[2]; ++n[2]) {
                    if (identity && n == Shift{0, 0, 0}) continue;
                    const Point whole_image = crystal.Cartesian(apply(op, n, whole.fractional));
                    if (any_center(whole_image, reach(whole, whole_image))) {
                        for (const Block& block : blocks) {
                            // symmetry_mates wants no atom of a chain already near.
                            bool wanted = false;
                            for (std::size_t i = block.first; i < block.end && !wanted; ++i)
                                wanted = visitor.Wants(atoms[i]);
                            if (!wanted) continue;
                            const Point middle = crystal.Cartesian(apply(op, n, block.fractional));
                            if (!any_center(middle, reach(block, middle))) continue;
                            for (std::size_t i = block.first; i < block.end; ++i) {
                                const std::size_t a = atoms[i];
                                if (!visitor.Wants(a)) continue;
                                const Point image = crystal.Cartesian(apply(op, n, fractional[a]));
                                if (atom_grid.Any(image, distance, limit))
                                    visitor.Found(k, n, a, image);
                            }
                        }
                    }
                    visitor.End(k, n);
                }
            }
        }
    }
}

/// The most images symmetry_images returns; symmetry.h gives the reason.
constexpr std::size_t IMAGE_LIMIT = 1000000;

grid::SymOp shifted(const grid::SymOp& op, const Shift& shift) {
    grid::SymOp out = op;
    for (std::size_t i = 0; i < 3; ++i) out.t[i] += static_cast<double>(shift[i]);
    return out;
}

/// The atoms of \p mol, in its order, and their coordinates.
struct Atoms {
    std::vector<const OEChem::OEAtomBase*> atoms;
    std::vector<Point> positions;
};

Atoms atoms_of(const OEChem::OEMolBase& mol) {
    Atoms out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        Point p{};
        mol.GetCoords(a, p.data());
        out.atoms.push_back(a);
        out.positions.push_back(p);
    }
    return out;
}

void check_distance(double distance, const std::string& function, bool zero_allowed) {
    if (!std::isfinite(distance) || distance < 0.0 || (!zero_allowed && distance == 0.0)) {
        throw std::invalid_argument(function + ": the distance must be finite and " +
                                    (zero_allowed ? "not negative" : "positive"));
    }
}

// --- mates
// -----------------------------------------------------------------------------------------

/// The chain of an atom as from_oemol reads it.
std::string chain_of(const OEChem::OEAtomBase& atom) {
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(&atom);
    std::string chain = trimmed(residue.GetExtChainID());
    return chain.empty() ? trimmed(std::string(1, residue.GetChainID())) : chain;
}

/// The Cartesian motion of an operation with a translation.
geometry::RigidTransform motion(const Crystal& crystal, const grid::SymOp& op, const Shift& shift) {
    const Matrix m = times(crystal.to_cartesian, times(op.R, crystal.symmetry.to_fractional));
    geometry::RigidTransform out;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) out.rotation[i][j] = m[i * 3 + j];
    }
    // Where the Cartesian origin goes.
    out.translation = crystal.Cartesian(apply(op, shift, crystal.symmetry.origin));
    return out;
}

std::string triplet(const grid::SymOp& op, const Shift& shift) {
    IntegerOperation integer;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j)
            integer.rotation[i][j] =
                static_cast<int>(std::lround(op.R[i * 3 + j] * SYMMETRY_DENOMINATOR));
        integer.translation[i] = static_cast<int>(
            std::lround((op.t[i] + static_cast<double>(shift[i])) * SYMMETRY_DENOMINATOR));
    }
    return operation_triplet(integer);
}

/// The stereo of the atoms of \p chains in \p mol, as their mirror image has it. A reflection
/// keeps cis and trans, so only the tetrahedral stereo changes.
void mirror_stereo(OEChem::OEMolBase& mol, const std::set<std::string>& chains) {
    constexpr unsigned int TETRAHEDRAL = OEChem::OEAtomStereo::Tetrahedral;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (!a->HasStereoSpecified(TETRAHEDRAL) || chains.count(chain_of(*a)) == 0) continue;
        std::vector<OEChem::OEAtomBase*> around;
        for (OESystem::OEIter<OEChem::OEAtomBase> b = a->GetAtoms(); b; ++b) around.push_back(b);
        const unsigned int value = a->GetStereo(around, TETRAHEDRAL);
        if (value == OEChem::OEAtomStereo::Left) {
            a->SetStereo(around, TETRAHEDRAL, OEChem::OEAtomStereo::Right);
        } else if (value == OEChem::OEAtomStereo::Right) {
            a->SetStereo(around, TETRAHEDRAL, OEChem::OEAtomStereo::Left);
        }
    }
}

/// \p message, which names "io" first, naming \p function instead.
std::string renamed(const std::string& message, const std::string& function) {
    const std::string prefix = "io: ";
    if (message.starts_with(prefix)) return function + ": " + message.substr(prefix.size());
    return function + ": " + message;
}

} // namespace

std::optional<CrystalSymmetry> crystal_symmetry(const OEChem::OEMolBase& mol) {
    std::optional<Crystal> crystal = read_crystal(mol, "io: crystal_symmetry");
    if (!crystal) return std::nullopt;
    return std::move(crystal->symmetry);
}

std::vector<SymmetryImage> symmetry_images(const OEChem::OEMolBase& mol,
                                           const std::vector<std::array<double, 3>>& centers,
                                           double distance) {
    const std::string function = "io: symmetry_images";
    check_distance(distance, function, true);
    const Crystal crystal = require_crystal(mol, function);
    const Atoms atoms = atoms_of(mol);
    // Each image is found once, in the order of the result, and kept up to the limit.
    struct Collect {
        const Crystal& crystal;
        const Atoms& atoms;
        double distance;
        const std::string& function;
        std::vector<SymmetryImage> out;

        static bool Wants(std::size_t /*atom*/) { return true; }
        void Found(std::size_t operation, const Shift& shift, std::size_t atom,
                   const Point& image) {
            if (out.size() >= IMAGE_LIMIT) {
                throw std::invalid_argument(
                    function + ": there would be more than " + std::to_string(IMAGE_LIMIT) +
                    " images " + cell_and_distance(crystal, distance) +
                    "; the cell is too small for the distance and the extent of the atoms and the "
                    "centers");
            }
            out.push_back({atoms.atoms[atom]->GetIdx(), image,
                           shifted(crystal.symmetry.operations[operation], shift)});
        }
        static void End(std::size_t /*operation*/, const Shift& /*shift*/) {}
    };
    Collect collect{crystal, atoms, distance, function, {}};
    search(crystal, atoms.positions, centers, distance, function, collect);
    return std::move(collect.out);
}

std::vector<ChainCopy> symmetry_mates(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                                      double distance, CopyNames names) {
    const std::string function = "io: symmetry_mates";
    if (shares_atoms(mol, result)) {
        throw std::invalid_argument(function +
                                    ": the result cannot be the molecule or share its atoms");
    }
    if (names != CopyNames::NUMBERED && names != CopyNames::SHORT)
        throw std::invalid_argument(function + ": 'names' is no value of CopyNames");
    check_distance(distance, function, false);
    const Crystal crystal = require_crystal(mol, function);
    const Atoms atoms = atoms_of(mol);

    // The chains, in the order of the molecule, and the atoms of each.
    std::vector<std::string> chains;
    std::map<std::string, std::size_t> chain_index;
    std::vector<std::size_t> chain_of_atom(atoms.atoms.size());
    std::vector<std::vector<std::size_t>> members;
    for (std::size_t a = 0; a < atoms.atoms.size(); ++a) {
        const std::string chain = chain_of(*atoms.atoms[a]);
        auto it = chain_index.find(chain);
        if (it == chain_index.end()) {
            it = chain_index.emplace(chain, chains.size()).first;
            chains.push_back(chain);
            members.emplace_back();
        }
        chain_of_atom[a] = it->second;
        members[it->second].push_back(a);
    }

    std::vector<ChainApplication> applications;
    applications.push_back({"x,y,z", geometry::RigidTransform(), true, chains});
    // A chain is near as soon as one of its atoms has its image within the distance of an atom;
    // its other atoms need no test for that operation and translation. No image is kept.
    struct Decide {
        const Crystal& crystal;
        const Atoms& atoms;
        const std::vector<std::string>& chains;
        const std::vector<std::size_t>& chain_of_atom;
        const std::vector<std::vector<std::size_t>>& members;
        std::vector<ChainApplication>& applications;
        std::vector<char> decided;
        std::vector<std::size_t> hit_chains;
        std::size_t copy_count = 0;

        bool Wants(std::size_t atom) const { return decided[chain_of_atom[atom]] == 0; }
        void Found(std::size_t /*operation*/, const Shift& /*shift*/, std::size_t atom,
                   const Point& /*image*/) {
            decided[chain_of_atom[atom]] = 1;
            hit_chains.push_back(chain_of_atom[atom]);
        }
        void End(std::size_t operation, const Shift& shift) {
            if (hit_chains.empty()) return;
            constexpr double ON_ITSELF = 0.2;
            std::sort(hit_chains.begin(), hit_chains.end());
            const grid::SymOp& op = crystal.symmetry.operations[operation];
            ChainApplication application{triplet(op, shift), motion(crystal, op, shift), false, {}};
            for (const std::size_t chain : hit_chains) {
                decided[chain] = 0;
                const bool on_itself =
                    std::all_of(members[chain].begin(), members[chain].end(), [&](std::size_t a) {
                        const Point& x = atoms.positions[a];
                        if (!finite(x)) return true;
                        const Point image =
                            crystal.Cartesian(apply(op, shift, crystal.Fractional(x)));
                        return squared_distance(image, x) <= ON_ITSELF * ON_ITSELF;
                    });
                if (!on_itself) application.chains.push_back(chains[chain]);
            }
            hit_chains.clear();
            copy_count += application.chains.size();
            // Beyond the limit the copies are only counted, for the refusal.
            if (!application.chains.empty() && copy_count <= COPY_LIMIT)
                applications.push_back(std::move(application));
        }
    };
    Decide decide{crystal,
                  atoms,
                  chains,
                  chain_of_atom,
                  members,
                  applications,
                  std::vector<char>(chains.size(), 0),
                  {},
                  0};
    search(crystal, atoms.positions, atoms.positions, distance, function, decide);
    if (decide.copy_count > COPY_LIMIT) {
        throw std::invalid_argument(
            function + ": the mates would be " + std::to_string(decide.copy_count) +
            " copies of chains, more than the limit of " + std::to_string(COPY_LIMIT) + " copies " +
            cell_and_distance(crystal, distance));
    }

    std::set<std::string> mirrored;
    std::vector<ChainCopy> copies;
    try {
        copies = copy_chains(mol, result, applications, names);
    } catch (const FormatError& e) {
        throw FormatError(renamed(e.what(), function));
    } catch (const Error& e) {
        throw Error(renamed(e.what(), function));
    } catch (const std::invalid_argument& e) {
        throw std::invalid_argument(renamed(e.what(), function));
    }
    for (const ChainCopy& copy : copies) {
        const auto& r = copy.transform.rotation;
        const double det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) -
                           r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0]) +
                           r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
        if (det < 0.0) mirrored.insert(copy.chain);
    }
    if (!mirrored.empty()) mirror_stereo(result, mirrored);
    return copies;
}

} // namespace vallis::chem::io
