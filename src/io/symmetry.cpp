/// \file symmetry.cpp
/// \brief crystal_symmetry, symmetry_images and symmetry_mates: the images of atoms in the
/// crystal of a molecule's header, and the copies of chains they call for.

#include "vallis/chem/io/symmetry.h"

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "chain_copies.h"
#include "space_group.h"
#include "vallis/chem/geometry/neighbor_grid.h"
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

/// An image: an atom, by its place among the points, moved by an operation and a translation.
struct Image {
    std::size_t operation = 0;
    Shift shift{};
    std::size_t atom = 0;
    Point position{};
};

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

/// True when \p m is orthogonal within \p tolerance.
bool orthogonal(const Matrix& m, double tolerance) {
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (std::size_t k = 0; k < 3; ++k) dot += m[i * 3 + k] * m[j * 3 + k];
            if (std::fabs(dot - (i == j ? 1.0 : 0.0)) > tolerance) return false;
        }
    }
    return true;
}

/// Every image of \p points within \p distance of a center, as symmetry_images defines them,
/// sorted by operation, translation and atom.
///
/// For each operation and center, the translations come from the fractional bounding box of the
/// images of the points and the box of the ball around the center. For each translation the
/// center is taken back by the inverse of the operation, and the points near that place are those
/// whose images may lie near the center; only their images are computed. So the work grows with
/// the centers and the atoms near them, not with the molecule.
std::vector<Image> find_images(const Crystal& crystal, const std::vector<Point>& points,
                               const std::vector<Point>& centers, double distance,
                               const std::string& function) {
    std::vector<Image> out;
    const CrystalSymmetry& symmetry = crystal.symmetry;
    Point low = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    Point high = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    Point cartesian_low = low;
    Point cartesian_high = high;
    for (const Point& x : points) {
        if (!finite(x)) continue;
        const Point f = crystal.Fractional(x);
        for (std::size_t i = 0; i < 3; ++i) {
            low[i] = std::min(low[i], f[i]);
            high[i] = std::max(high[i], f[i]);
            cartesian_low[i] = std::min(cartesian_low[i], x[i]);
            cartesian_high[i] = std::max(cartesian_high[i], x[i]);
        }
    }
    if (!(low[0] <= high[0]) || centers.empty()) return out;

    const geometry::NeighborGrid grid(points, std::max(distance, 1.0));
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

    for (std::size_t k = 0; k < symmetry.operations.size(); ++k) {
        const grid::SymOp& op = symmetry.operations[k];
        const bool identity = is_identity(op);
        const std::optional<Matrix> back = inverse(op.R);
        if (!back) continue;
        // The box of the images of the points under the operation, without translation.
        const auto [image_low, image_high] = image_box(op, low, high);
        // The Cartesian motion of the operation is an isometry when the cell fits the space
        // group. Where it does not, a point near the center taken back can lie farther from it,
        // by at most the norm of the inverse motion, which the Frobenius norm bounds.
        const Matrix motion_back =
            times(crystal.to_cartesian, times(*back, symmetry.to_fractional));
        double stretch = 1.0;
        if (!orthogonal(motion_back, 1e-6)) {
            double sum = 0.0;
            for (const double v : motion_back) sum += v * v;
            stretch = std::max(1.0, std::sqrt(sum));
        }
        const double reach = distance * stretch * (1.0 + 1e-9) + 1e-6;

        for (const Point& center : centers) {
            if (!finite(center)) continue;
            const Point c = crystal.Fractional(center);
            Shift first{};
            Shift last{};
            for (std::size_t i = 0; i < 3; ++i) {
                const double from = std::ceil(c[i] - extent[i] - image_high[i]);
                const double to = std::floor(c[i] + extent[i] - image_low[i]);
                if (!(std::fabs(from) <= MAX_SHIFT && std::fabs(to) <= MAX_SHIFT)) {
                    throw std::invalid_argument(
                        function + ": a center lies too far from the cell of the molecule");
                }
                first[i] = static_cast<long long>(from);
                last[i] = static_cast<long long>(to);
            }
            Shift n{};
            for (n[0] = first[0]; n[0] <= last[0]; ++n[0]) {
                for (n[1] = first[1]; n[1] <= last[1]; ++n[1]) {
                    for (n[2] = first[2]; n[2] <= last[2]; ++n[2]) {
                        if (identity && n == Shift{0, 0, 0}) continue;
                        // The place whose image under the operation and translation is the
                        // center.
                        const Point moved = {c[0] - op.t[0] - static_cast<double>(n[0]),
                                             c[1] - op.t[1] - static_cast<double>(n[1]),
                                             c[2] - op.t[2] - static_cast<double>(n[2])};
                        const Point source = crystal.Cartesian(times(*back, moved));
                        bool outside = false;
                        for (std::size_t i = 0; i < 3 && !outside; ++i) {
                            outside = source[i] < cartesian_low[i] - reach ||
                                      source[i] > cartesian_high[i] + reach;
                        }
                        if (outside) continue;
                        for (const std::size_t a : grid.Candidates(source, reach)) {
                            const Point image =
                                crystal.Cartesian(apply(op, n, crystal.Fractional(points[a])));
                            if (squared_distance(image, center) <= limit)
                                out.push_back({k, n, a, image});
                        }
                    }
                }
            }
        }
    }
    const auto key = [](const Image& i) { return std::tie(i.operation, i.shift, i.atom); };
    std::sort(out.begin(), out.end(),
              [&key](const Image& a, const Image& b) { return key(a) < key(b); });
    out.erase(std::unique(out.begin(), out.end(),
                          [&key](const Image& a, const Image& b) { return key(a) == key(b); }),
              out.end());
    return out;
}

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
    const std::vector<Image> images =
        find_images(crystal, atoms.positions, centers, distance, function);
    std::vector<SymmetryImage> out;
    out.reserve(images.size());
    for (const Image& image : images) {
        out.push_back({atoms.atoms[image.atom]->GetIdx(), image.position,
                       shifted(crystal.symmetry.operations[image.operation], image.shift)});
    }
    return out;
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
    std::set<std::string> mirrored;
    const std::vector<Image> images =
        find_images(crystal, atoms.positions, atoms.positions, distance, function);
    constexpr double ON_ITSELF = 0.2;
    std::size_t copy_count = 0;
    for (std::size_t first = 0; first < images.size();) {
        std::size_t end = first;
        std::set<std::size_t> near;
        while (end < images.size() && images[end].operation == images[first].operation &&
               images[end].shift == images[first].shift) {
            near.insert(chain_of_atom[images[end].atom]);
            ++end;
        }
        const grid::SymOp& op = crystal.symmetry.operations[images[first].operation];
        const Shift& shift = images[first].shift;
        ChainApplication application{triplet(op, shift), motion(crystal, op, shift), false, {}};
        for (const std::size_t chain : near) {
            const bool on_itself =
                std::all_of(members[chain].begin(), members[chain].end(), [&](std::size_t a) {
                    const Point& x = atoms.positions[a];
                    if (!finite(x)) return true;
                    const Point image = crystal.Cartesian(apply(op, shift, crystal.Fractional(x)));
                    return squared_distance(image, x) <= ON_ITSELF * ON_ITSELF;
                });
            if (!on_itself) application.chains.push_back(chains[chain]);
        }
        copy_count += application.chains.size();
        if (!application.chains.empty()) applications.push_back(std::move(application));
        first = end;
    }
    if (copy_count > COPY_LIMIT) {
        throw std::invalid_argument(
            function + ": the mates would be " + std::to_string(copy_count) +
            " copies of chains, more than the limit of " + std::to_string(COPY_LIMIT) + " copies " +
            cell_and_distance(crystal, distance));
    }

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
