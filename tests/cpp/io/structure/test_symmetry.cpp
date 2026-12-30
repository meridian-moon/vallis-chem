/// \file test_symmetry.cpp
/// \brief crystal_symmetry, symmetry_images and symmetry_mates.

#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

#include "../support/fixtures.h"
#include "vallis/chem/geometry/neighbor_grid.h"
#include "vallis/chem/io/symmetry.h"

namespace {
namespace io = vallis::chem::io;
using io::test::fixture_path;
using io::test::load_molecule;

using Point = std::array<double, 3>;

// --- molecules
// -------------------------------------------------------------------------------------

/// The molecule OEChem reads from PDB text.
void read_pdb_text(const std::string& text, OEChem::OEMolBase& mol) {
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(ifs.openstring(text));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
}

std::string fixed(double value, int width, int precision) {
    std::ostringstream out;
    out.setf(std::ios::fixed);
    out.precision(precision);
    out.width(width);
    out << value;
    return out.str();
}

/// A CRYST1 record of PDB format.
std::string cryst1(const std::array<double, 6>& cell, const std::string& group) {
    std::string out = "CRYST1";
    for (std::size_t i = 0; i < 3; ++i) out += fixed(cell[i], 9, 3);
    for (std::size_t i = 3; i < 6; ++i) out += fixed(cell[i], 7, 2);
    out += ' ';
    std::string symbol = group;
    symbol.resize(11, ' ');
    out += symbol + "   1\n";
    return out;
}

/// SCALE1 to SCALE3 of a fractional matrix, row-major, and a zero vector.
std::string scale(const std::array<double, 9>& m) {
    std::string out;
    for (std::size_t i = 0; i < 3; ++i) {
        out += "SCALE" + std::to_string(i + 1) + "    ";
        for (std::size_t j = 0; j < 3; ++j) out += fixed(m[i * 3 + j], 10, 6);
        out += "     " + fixed(0.0, 10, 5) + "\n";
    }
    return out;
}

/// A HETATM record of an atom in its own residue.
std::string hetatm(int serial, const std::string& element, const std::string& residue, char chain,
                   int number, const Point& p) {
    std::string name = " " + element;
    name.resize(4, ' ');
    std::string res = residue;
    res.resize(3, ' ');
    std::ostringstream out;
    out << "HETATM";
    out.width(5);
    out << serial << ' ' << name << ' ' << res << ' ' << chain;
    out.width(4);
    out << number << "    " << fixed(p[0], 8, 3) << fixed(p[1], 8, 3) << fixed(p[2], 8, 3)
        << "  1.00 20.00          ";
    out.width(2);
    out << element << "\n";
    return out.str();
}

/// Two argon atoms of chain A, at \p first and \p second, in a P 1 cell.
std::string two_atoms(const std::array<double, 6>& cell, const std::string& extra,
                      const Point& first, const Point& second) {
    return cryst1(cell, "P 1") + extra + hetatm(1, "AR", "AR", 'A', 1, first) +
           hetatm(2, "AR", "AR", 'A', 2, second) + "END\n";
}

std::optional<Point> atom_position(const OEChem::OEMolBase& mol, const std::string& chain,
                                   int residue, const std::string& name) {
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        std::string atom_name = a->GetName();
        atom_name.erase(0, atom_name.find_first_not_of(' '));
        atom_name.erase(atom_name.find_last_not_of(' ') + 1);
        if (r.GetExtChainID() == chain && r.GetResidueNumber() == residue && atom_name == name) {
            std::array<double, 3> p{};
            mol.GetCoords(a, p.data());
            return p;
        }
    }
    return std::nullopt;
}

const OEChem::OEAtomBase* atom_of(const OEChem::OEMolBase& mol, unsigned int index) {
    return mol.GetAtom(OEChem::OEHasAtomIdx(index));
}

/// "<chain> <residue name> <residue number> <atom name>" of an atom.
std::string label(const OEChem::OEMolBase& mol, unsigned int index) {
    const OEChem::OEAtomBase* atom = atom_of(mol, index);
    const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(atom);
    const auto trim = [](std::string text) {
        text.erase(0, text.find_first_not_of(' '));
        text.erase(text.find_last_not_of(' ') + 1);
        return text;
    };
    return r.GetExtChainID() + " " + trim(r.GetName()) + " " +
           std::to_string(r.GetResidueNumber()) + " " + trim(atom->GetName());
}

double distance(const Point& a, const Point& b) {
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                     (a[2] - b[2]) * (a[2] - b[2]));
}

std::vector<Point> all_positions(const OEChem::OEMolBase& mol) {
    std::vector<Point> out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        Point p{};
        mol.GetCoords(a, p.data());
        out.push_back(p);
    }
    return out;
}

/// The images of every atom within \p d of a center, by every operation and every translation
/// from -range to range, but the identity: (atom, position rounded to 1e-3 angstroms).
std::set<std::tuple<unsigned int, long, long, long>> brute_force(const OEChem::OEMolBase& mol,
                                                                 const io::CrystalSymmetry& crystal,
                                                                 const std::vector<Point>& centers,
                                                                 double d, int range) {
    const std::array<double, 9>& f = crystal.to_fractional;
    // The inverse of f, by cofactors.
    const double det = f[0] * (f[4] * f[8] - f[5] * f[7]) - f[1] * (f[3] * f[8] - f[5] * f[6]) +
                       f[2] * (f[3] * f[7] - f[4] * f[6]);
    const std::array<double, 9> o = {
        (f[4] * f[8] - f[5] * f[7]) / det, (f[2] * f[7] - f[1] * f[8]) / det,
        (f[1] * f[5] - f[2] * f[4]) / det, (f[5] * f[6] - f[3] * f[8]) / det,
        (f[0] * f[8] - f[2] * f[6]) / det, (f[2] * f[3] - f[0] * f[5]) / det,
        (f[3] * f[7] - f[4] * f[6]) / det, (f[1] * f[6] - f[0] * f[7]) / det,
        (f[0] * f[4] - f[1] * f[3]) / det};
    std::set<std::tuple<unsigned int, long, long, long>> out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        Point x{};
        mol.GetCoords(a, x.data());
        Point u{};
        for (std::size_t i = 0; i < 3; ++i)
            u[i] = f[i * 3] * x[0] + f[i * 3 + 1] * x[1] + f[i * 3 + 2] * x[2] + crystal.origin[i];
        for (std::size_t k = 0; k < crystal.operations.size(); ++k) {
            const std::array<double, 3> g = crystal.operations[k].Apply(u[0], u[1], u[2]);
            for (int nx = -range; nx <= range; ++nx) {
                for (int ny = -range; ny <= range; ++ny) {
                    for (int nz = -range; nz <= range; ++nz) {
                        if (k == 0 && nx == 0 && ny == 0 && nz == 0) continue;
                        const Point h = {g[0] + nx - crystal.origin[0],
                                         g[1] + ny - crystal.origin[1],
                                         g[2] + nz - crystal.origin[2]};
                        Point p{};
                        for (std::size_t i = 0; i < 3; ++i)
                            p[i] = o[i * 3] * h[0] + o[i * 3 + 1] * h[1] + o[i * 3 + 2] * h[2];
                        const bool hit =
                            std::any_of(centers.begin(), centers.end(),
                                        [&](const Point& c) { return distance(p, c) <= d; });
                        if (hit) {
                            out.emplace(a->GetIdx(), std::lround(p[0] * 1000),
                                        std::lround(p[1] * 1000), std::lround(p[2] * 1000));
                        }
                    }
                }
            }
        }
    }
    return out;
}

std::set<std::tuple<unsigned int, long, long, long>> image_keys(
    const std::vector<io::SymmetryImage>& images) {
    std::set<std::tuple<unsigned int, long, long, long>> out;
    for (const io::SymmetryImage& image : images) {
        out.emplace(image.atom, std::lround(image.position[0] * 1000),
                    std::lround(image.position[1] * 1000), std::lround(image.position[2] * 1000));
    }
    return out;
}

bool is_identity(const vallis::chem::grid::SymOp& op) { return op == vallis::chem::grid::SymOp(); }

// --- crystal_symmetry
// ------------------------------------------------------------------------------

TEST(CrystalSymmetry, Insulin) {
    for (const std::string source : {"pdb", "cif"}) {
        SCOPED_TRACE(source);
        OEChem::OEGraphMol mol;
        if (source == "pdb") {
            load_molecule("4INS", mol);
        } else {
            OEChem::oemolistream ifs;
            ASSERT_TRUE(ifs.open(fixture_path("4INS.cif")));
            ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
        }
        const std::optional<io::CrystalSymmetry> crystal = io::crystal_symmetry(mol);
        ASSERT_TRUE(crystal.has_value());
        EXPECT_EQ(crystal->space_group, "H 3");
        EXPECT_DOUBLE_EQ(crystal->cell.a, 82.5);
        EXPECT_DOUBLE_EQ(crystal->cell.b, 82.5);
        EXPECT_DOUBLE_EQ(crystal->cell.c, 34.0);
        EXPECT_DOUBLE_EQ(crystal->cell.alpha, 90.0);
        EXPECT_DOUBLE_EQ(crystal->cell.beta, 90.0);
        EXPECT_DOUBLE_EQ(crystal->cell.gamma, 120.0);
        ASSERT_EQ(crystal->operations.size(), 9u);
        EXPECT_TRUE(is_identity(crystal->operations.front()));
        for (std::size_t k = 1; k < crystal->operations.size(); ++k) {
            EXPECT_FALSE(is_identity(crystal->operations[k])) << k;
            for (const double t : crystal->operations[k].t) {
                EXPECT_GE(t, 0.0);
                EXPECT_LT(t, 1.0);
            }
        }
        // SCALE agrees with the cell, so the frame is that of the cell.
        const std::array<double, 9> cell = crystal->cell.DeorthogonalizationMatrix();
        for (std::size_t i = 0; i < 9; ++i) EXPECT_EQ(crystal->to_fractional[i], cell[i]) << i;
        for (const double o : crystal->origin) EXPECT_EQ(o, 0.0);
    }
}

TEST(CrystalSymmetry, NoCrystal) {
    const Point first = {1, 2, 3};
    const Point second = {2, 3, 4};
    OEChem::OEGraphMol none;
    read_pdb_text(hetatm(1, "AR", "AR", 'A', 1, first) + "END\n", none);
    EXPECT_FALSE(io::crystal_symmetry(none).has_value());

    OEChem::OEGraphMol unit;
    read_pdb_text(two_atoms({1, 1, 1, 90, 90, 90}, "", first, second), unit);
    EXPECT_FALSE(io::crystal_symmetry(unit).has_value());

    // A molecule without any header.
    OEChem::OEGraphMol bare;
    OEChem::OESmilesToMol(bare, "CCO");
    EXPECT_FALSE(io::crystal_symmetry(bare).has_value());
}

TEST(CrystalSymmetry, UnknownGroup) {
    OEChem::OEGraphMol mol;
    read_pdb_text(cryst1({50, 60, 70, 90, 90, 90}, "Q 9") +
                      hetatm(1, "AR", "AR", 'A', 1, {1, 2, 3}) + "END\n",
                  mol);
    try {
        (void)io::crystal_symmetry(mol);
        FAIL() << "no exception";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("'Q 9'"), std::string::npos) << e.what();
        EXPECT_NE(std::string(e.what()).find("crystal_symmetry"), std::string::npos) << e.what();
    }
}

TEST(CrystalSymmetry, RhombohedralByAngles) {
    OEChem::OEGraphMol hexagonal;
    read_pdb_text(cryst1({50, 50, 70, 90, 90, 120}, "R 3") +
                      hetatm(1, "AR", "AR", 'A', 1, {1, 2, 3}) + "END\n",
                  hexagonal);
    const std::optional<io::CrystalSymmetry> h = io::crystal_symmetry(hexagonal);
    ASSERT_TRUE(h.has_value());
    EXPECT_EQ(h->operations.size(), 9u);

    OEChem::OEGraphMol rhombohedral;
    read_pdb_text(cryst1({50, 50, 50, 80, 80, 80}, "R 3") +
                      hetatm(1, "AR", "AR", 'A', 1, {1, 2, 3}) + "END\n",
                  rhombohedral);
    const std::optional<io::CrystalSymmetry> r = io::crystal_symmetry(rhombohedral);
    ASSERT_TRUE(r.has_value());
    EXPECT_EQ(r->operations.size(), 3u);
}

TEST(CrystalSymmetry, ImpossibleCell) {
    OEChem::OEGraphMol mol;
    read_pdb_text(cryst1({50, 50, 50, 150, 150, 150}, "P 1") +
                      hetatm(1, "AR", "AR", 'A', 1, {1, 2, 3}) + "END\n",
                  mol);
    EXPECT_THROW((void)io::crystal_symmetry(mol), std::invalid_argument);
}

TEST(CrystalSymmetry, FrameOfScale) {
    // A cell of 10 x 20 x 30 angstroms. Its own frame has a along x; the turned SCALE puts a along
    // y and b along -x. Two atoms 9 angstroms apart along y are 1 angstrom apart through a face of
    // the turned cell, and no image comes near in the cell's own frame.
    const std::array<double, 6> cell = {10, 20, 30, 90, 90, 90};
    const Point first = {5, 0.5, 5};
    const Point second = {5, 9.5, 5};
    const std::array<double, 9> turned = {0, 0.1, 0, -0.05, 0, 0, 0, 0, 1.0 / 30};

    OEChem::OEGraphMol mol;
    read_pdb_text(two_atoms(cell, scale(turned), first, second), mol);
    const std::optional<io::CrystalSymmetry> crystal = io::crystal_symmetry(mol);
    ASSERT_TRUE(crystal.has_value());
    for (std::size_t i = 0; i < 9; ++i) EXPECT_NEAR(crystal->to_fractional[i], turned[i], 1e-6);
    const std::vector<io::SymmetryImage> images = io::symmetry_images(mol, {second}, 1.5);
    ASSERT_EQ(images.size(), 1u);
    EXPECT_EQ(images[0].atom, 0u);
    EXPECT_NEAR(distance(images[0].position, {5, 10.5, 5}), 0.0, 1e-3);
    EXPECT_EQ(images[0].operation,
              vallis::chem::grid::SymOp({1, 0, 0, 0, 1, 0, 0, 0, 1}, {1, 0, 0}));

    // A SCALE that differs from the cell by 1e-6 only leaves the frame of the cell.
    const std::array<double, 9> rounded = {0.100001, 0, 0, 0, 0.05, 0, 0, 0, 1.0 / 30};
    OEChem::OEGraphMol near_cell;
    read_pdb_text(two_atoms(cell, scale(rounded), first, second), near_cell);
    const std::optional<io::CrystalSymmetry> own = io::crystal_symmetry(near_cell);
    ASSERT_TRUE(own.has_value());
    const std::array<double, 9> standard = own->cell.DeorthogonalizationMatrix();
    for (std::size_t i = 0; i < 9; ++i) EXPECT_EQ(own->to_fractional[i], standard[i]) << i;
    EXPECT_TRUE(io::symmetry_images(near_cell, {second}, 1.5).empty());
    EXPECT_EQ(io::symmetry_images(near_cell, {second}, 10.5).size(), 2u);
}

// --- symmetry_images
// -------------------------------------------------------------------------------

TEST(SymmetryImages, ZincOfInsulin) {
    OEChem::OEGraphMol mol;
    load_molecule("4INS", mol);
    const std::optional<Point> zinc = atom_position(mol, "B", 101, "ZN");
    ASSERT_TRUE(zinc.has_value());
    const std::vector<io::SymmetryImage> images = io::symmetry_images(mol, {*zinc}, 2.5);
    std::multimap<std::string, double> found;
    std::set<std::string> operations;
    for (const io::SymmetryImage& image : images) {
        found.emplace(label(mol, image.atom), distance(image.position, *zinc));
        operations.insert(image.operation.ToString());
    }
    // The three-fold axis runs through the zinc: the images of HIS B 10 NE2 by the two other
    // rotations (LINK 2555 and 3555), those of the water B 213 that binds it (LINK 1555, 2.19),
    // and those of the zinc itself, which lies 0.004 angstroms off the axis.
    ASSERT_EQ(found.count("B HIS 10 NE2"), 2u);
    std::vector<double> histidine;
    for (auto [it, end] = found.equal_range("B HIS 10 NE2"); it != end; ++it)
        histidine.push_back(it->second);
    std::sort(histidine.begin(), histidine.end());
    EXPECT_NEAR(histidine[0], 2.10, 0.006);
    EXPECT_NEAR(histidine[1], 2.11, 0.006);
    ASSERT_EQ(found.count("B ZN 101 ZN"), 2u);
    for (auto [it, end] = found.equal_range("B ZN 101 ZN"); it != end; ++it)
        EXPECT_LT(it->second, 0.02);
    ASSERT_EQ(found.count("B HOH 213 O"), 2u);
    for (auto [it, end] = found.equal_range("B HOH 213 O"); it != end; ++it)
        EXPECT_NEAR(it->second, 2.19, 0.01);
    EXPECT_EQ(found.size(), 6u);
    EXPECT_EQ(operations.size(), 2u);
    // Within each operation, the atoms come in the order of the molecule.
    for (std::size_t i = 1; i < images.size(); ++i) {
        if (images[i].operation == images[i - 1].operation)
            EXPECT_LT(images[i - 1].atom, images[i].atom);
    }
}

TEST(SymmetryImages, ThroughACellFace) {
    OEChem::OEGraphMol mol;
    const Point first = {0.5, 5, 5};
    const Point second = {9.5, 5, 5};
    read_pdb_text(two_atoms({10, 10, 10, 90, 90, 90}, "", first, second), mol);
    const std::vector<io::SymmetryImage> images = io::symmetry_images(mol, {first, second}, 1.5);
    ASSERT_EQ(images.size(), 2u);
    // The translation -a comes before +a.
    EXPECT_EQ(images[0].atom, 1u);
    EXPECT_NEAR(distance(images[0].position, {-0.5, 5, 5}), 0.0, 1e-9);
    EXPECT_NEAR(distance(images[0].position, first), 1.0, 1e-9);
    EXPECT_EQ(images[0].operation.t, (std::array<double, 3>{-1, 0, 0}));
    EXPECT_EQ(images[1].atom, 0u);
    EXPECT_NEAR(distance(images[1].position, second), 1.0, 1e-9);
    EXPECT_EQ(images[1].operation.t, (std::array<double, 3>{1, 0, 0}));

    // An image at exactly the distance counts; nothing is found for a center without a finite
    // coordinate.
    EXPECT_EQ(io::symmetry_images(mol, {first}, 1.0).size(), 1u);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(io::symmetry_images(mol, {{nan, 5, 5}}, 1.5).empty());
    EXPECT_TRUE(io::symmetry_images(mol, {}, 1.5).empty());
}

TEST(SymmetryImages, Refuses) {
    OEChem::OEGraphMol mol;
    read_pdb_text(two_atoms({10, 10, 10, 90, 90, 90}, "", {0.5, 5, 5}, {9.5, 5, 5}), mol);
    for (const double d : {-1.0, std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::infinity()}) {
        try {
            (void)io::symmetry_images(mol, {{0, 0, 0}}, d);
            FAIL() << d;
        } catch (const std::invalid_argument& e) {
            EXPECT_NE(std::string(e.what()).find("symmetry_images"), std::string::npos);
        }
    }
    OEChem::OEGraphMol none;
    read_pdb_text(hetatm(1, "AR", "AR", 'A', 1, {1, 2, 3}) + "END\n", none);
    try {
        (void)io::symmetry_images(none, {{0, 0, 0}}, 1.0);
        FAIL() << "no exception";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("symmetry_images"), std::string::npos);
    }
}

TEST(SymmetryImages, FarOutsideTheCell) {
    // 4INS moved by 3 a + 2 b - 4 c has the same images around its zinc, moved with it.
    OEChem::OEGraphMol mol;
    load_molecule("4INS", mol);
    const std::optional<io::CrystalSymmetry> crystal = io::crystal_symmetry(mol);
    ASSERT_TRUE(crystal.has_value());
    const std::array<double, 9> orth = crystal->cell.OrthogonalizationMatrix();
    const std::array<double, 3> lattice = {3, 2, -4};
    Point shift{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) shift[i] += orth[i * 3 + j] * lattice[j];
    }
    OEChem::OEGraphMol moved(mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = moved.GetAtoms(); a; ++a) {
        Point p{};
        moved.GetCoords(a, p.data());
        for (std::size_t i = 0; i < 3; ++i) p[i] += shift[i];
        moved.SetCoords(a, p.data());
    }
    const std::optional<Point> zinc = atom_position(mol, "B", 101, "ZN");
    ASSERT_TRUE(zinc.has_value());
    const Point moved_zinc = {(*zinc)[0] + shift[0], (*zinc)[1] + shift[1], (*zinc)[2] + shift[2]};
    for (const double d : {2.5, 8.0}) {
        SCOPED_TRACE(d);
        const std::vector<io::SymmetryImage> here = io::symmetry_images(mol, {*zinc}, d);
        const std::vector<io::SymmetryImage> there = io::symmetry_images(moved, {moved_zinc}, d);
        ASSERT_EQ(here.size(), there.size());
        // OEChem keeps coordinates in single precision, so the moved ones differ in the fifth
        // decimal.
        std::vector<std::pair<unsigned int, double>> a;
        std::vector<std::pair<unsigned int, double>> b;
        a.reserve(here.size());
        b.reserve(there.size());
        for (const io::SymmetryImage& image : here)
            a.emplace_back(image.atom, distance(image.position, *zinc));
        for (const io::SymmetryImage& image : there)
            b.emplace_back(image.atom, distance(image.position, moved_zinc));
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        for (std::size_t i = 0; i < a.size(); ++i) {
            EXPECT_EQ(a[i].first, b[i].first) << i;
            EXPECT_NEAR(a[i].second, b[i].second, 1e-3) << i;
        }
    }
}

TEST(SymmetryImages, MatchesBruteForce) {
    // Monoclinic (1CBN, P 1 21 1; 6LU7, C 1 2 1), orthorhombic (1aho via its PDB file), hexagonal
    // with centering (4INS) and a large distance on a small cell (1CBN at 20 angstroms), against
    // every operation and translation in a range wide enough for each.
    struct Case {
        std::string id;
        double distance;
        int range;
    };
    for (const Case& c : {Case{"1CBN", 5.0, 2}, Case{"1CBN", 20.0, 5}, Case{"6LU7", 6.0, 2},
                          Case{"4INS", 6.0, 2}}) {
        SCOPED_TRACE(c.id + " " + std::to_string(c.distance));
        OEChem::OEGraphMol mol;
        load_molecule(c.id, mol);
        const std::optional<io::CrystalSymmetry> crystal = io::crystal_symmetry(mol);
        ASSERT_TRUE(crystal.has_value());
        // About 20 atoms as centers keep the brute force short.
        std::vector<Point> centers;
        const std::vector<Point> positions = all_positions(mol);
        const std::size_t stride = std::max<std::size_t>(1, positions.size() / 20);
        for (std::size_t i = 0; i < positions.size(); i += stride) centers.push_back(positions[i]);
        const std::vector<io::SymmetryImage> images = io::symmetry_images(mol, centers, c.distance);
        EXPECT_FALSE(images.empty());
        EXPECT_EQ(image_keys(images), brute_force(mol, *crystal, centers, c.distance, c.range));
    }
    // An orthorhombic cell, read from the mmCIF directory's PDB file.
    OEChem::OEGraphMol aho;
    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(fixture_path("1aho.pdb.gz")));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, aho));
    const std::optional<io::CrystalSymmetry> crystal = io::crystal_symmetry(aho);
    ASSERT_TRUE(crystal.has_value());
    EXPECT_EQ(crystal->operations.size(), 4u);
    std::vector<Point> centers;
    const std::vector<Point> positions = all_positions(aho);
    for (std::size_t i = 0; i < positions.size(); i += positions.size() / 20)
        centers.push_back(positions[i]);
    const std::vector<io::SymmetryImage> images = io::symmetry_images(aho, centers, 5.0);
    EXPECT_FALSE(images.empty());
    EXPECT_EQ(image_keys(images), brute_force(aho, *crystal, centers, 5.0, 2));
}

// --- symmetry_mates
// -------------------------------------------------------------------------------

/// Chain A: three argon atoms 2 angstroms off the three-fold axis of H 3; chain Z: a zinc ion on
/// the axis.
std::string axis_text() {
    return cryst1({82.5, 82.5, 34, 90, 90, 120}, "H 3") + hetatm(1, "AR", "AR", 'A', 1, {2, 0, 5}) +
           hetatm(2, "AR", "AR", 'A', 2, {2, 0, 7}) + hetatm(3, "AR", "AR", 'A', 3, {2.5, 1, 6}) +
           hetatm(4, "ZN", "ZN", 'Z', 1, {0, 0, 6}) + "END\n";
}

TEST(SymmetryMates, ChainOnItself) {
    OEChem::OEGraphMol mol;
    read_pdb_text(axis_text(), mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::symmetry_mates(mol, result, 5.0);
    ASSERT_GE(copies.size(), 4u);
    EXPECT_EQ(copies[0].chain, "A");
    EXPECT_EQ(copies[0].operation, "x,y,z");
    EXPECT_EQ(copies[1].chain, "Z");
    EXPECT_EQ(copies[1].operation, "x,y,z");
    std::set<std::string> operations;
    for (std::size_t i = 2; i < copies.size(); ++i) {
        EXPECT_EQ(copies[i].source, "A") << copies[i].chain;
        operations.insert(copies[i].operation);
    }
    // The rotations about the axis through the zinc.
    EXPECT_TRUE(operations.count("-y,x-y,z")) << copies.size();
    EXPECT_TRUE(operations.count("-x+y,-x,z")) << copies.size();
    EXPECT_EQ(result.NumAtoms(), 4u + 3u * (copies.size() - 2));
}

TEST(SymmetryMates, Insulin) {
    OEChem::OEGraphMol mol;
    load_molecule("4INS", mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::symmetry_mates(mol, result, 5.0);
    // The input's chains first, unchanged.
    std::vector<std::string> chains;
    for (const io::ChainCopy& c : copies) {
        if (c.operation == "x,y,z") chains.push_back(c.chain);
    }
    EXPECT_EQ(chains, (std::vector<std::string>{"A", "B", "C", "D"}));
    for (std::size_t i = 0; i < chains.size(); ++i) EXPECT_EQ(copies[i].operation, "x,y,z");
    const std::vector<Point> before = all_positions(mol);
    const std::vector<Point> after = all_positions(result);
    ASSERT_GT(after.size(), before.size());
    for (std::size_t i = 0; i < before.size(); ++i) EXPECT_EQ(before[i], after[i]) << i;
    // B and D hold the zinc ions on the axis; the rotations about it copy them.
    std::set<std::string> b_operations;
    for (const io::ChainCopy& c : copies) {
        if (c.source == "B") b_operations.insert(c.operation);
    }
    EXPECT_TRUE(b_operations.count("-y,x-y,z"));
    EXPECT_TRUE(b_operations.count("-x+y,-x,z"));
    // The result has no crystal, so a second call refuses it.
    EXPECT_FALSE(io::crystal_symmetry(result).has_value());
    OEChem::OEGraphMol again;
    EXPECT_THROW((void)io::symmetry_mates(result, again, 5.0), std::invalid_argument);
}

TEST(SymmetryMates, Refuses) {
    OEChem::OEGraphMol mol;
    read_pdb_text(axis_text(), mol);
    OEChem::OEGraphMol none;
    read_pdb_text(hetatm(1, "AR", "AR", 'A', 1, {1, 2, 3}) + "END\n", none);
    OEChem::OEGraphMol unit;
    read_pdb_text(two_atoms({1, 1, 1, 90, 90, 90}, "", {1, 2, 3}, {2, 3, 4}), unit);

    OEChem::OEGraphMol result;
    OEChem::OESmilesToMol(result, "CC");
    const auto refuses = [&result](const OEChem::OEMolBase& input, double d,
                                   const std::string& why) {
        SCOPED_TRACE(why);
        try {
            (void)io::symmetry_mates(input, result, d);
            ADD_FAILURE() << "no exception";
        } catch (const std::invalid_argument& e) {
            EXPECT_NE(std::string(e.what()).find("symmetry_mates"), std::string::npos) << e.what();
        }
        EXPECT_EQ(result.NumAtoms(), 2u);
    };
    refuses(none, 5.0, "no cell");
    refuses(unit, 5.0, "unit cell");
    refuses(mol, 0.0, "zero");
    refuses(mol, -1.0, "negative");
    refuses(mol, std::numeric_limits<double>::quiet_NaN(), "nan");
    refuses(mol, std::numeric_limits<double>::infinity(), "infinite");
    EXPECT_THROW((void)io::symmetry_mates(mol, mol, 5.0), std::invalid_argument);
    EXPECT_THROW((void)io::symmetry_mates(mol, result, 5.0, static_cast<io::CopyNames>(7)),
                 std::invalid_argument);
}

TEST(SymmetryMates, MirrorImages) {
    // P -1 makes the mirror image of a chain: its transform has determinant -1 and its
    // tetrahedral stereo is turned.
    const std::string text =
        cryst1({12, 13, 14, 90, 90, 90}, "P -1") +
        "HETATM    1  C1  LIG A   1       1.000   1.000   1.000  1.00 20.00           C\n"
        "HETATM    2  F1  LIG A   1       2.000   1.200   1.300  1.00 20.00           F\n"
        "HETATM    3  CL1 LIG A   1       0.600   2.300   0.700  1.00 20.00          CL\n"
        "HETATM    4  BR1 LIG A   1       0.300   0.200   2.300  1.00 20.00          BR\n"
        "HETATM    5  I1  LIG A   1       0.800   0.300  -0.700  1.00 20.00           I\n"
        "CONECT    1    2    3    4    5\n"
        "END\n";
    OEChem::OEGraphMol mol;
    read_pdb_text(text, mol);
    OEChem::OE3DToAtomStereo(mol);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::symmetry_mates(mol, result, 4.0);
    ASSERT_EQ(copies.size(), 2u);
    EXPECT_EQ(copies[1].operation, "-x,-y,-z");
    const auto& r = copies[1].transform.rotation;
    const double det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) -
                       r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0]) +
                       r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
    EXPECT_NEAR(det, -1.0, 1e-9);
    // The stereo the copies carry is that which their coordinates have.
    OEChem::OEGraphMol perceived(result);
    OEChem::OE3DToAtomStereo(perceived);
    EXPECT_EQ(OEChem::OEMolToSmiles(result), OEChem::OEMolToSmiles(perceived));
    std::string smiles = OEChem::OEMolToSmiles(result);
    EXPECT_NE(smiles.find("@@"), std::string::npos) << smiles;
}

// --- the limit
// -------------------------------------------------------------------------------------

/// Two argon atoms 1.7 angstroms apart in a cubic P 1 cell of \p length angstroms.
std::string tiny_cell(double length) {
    return two_atoms({length, length, length, 90, 90, 90}, "", {1, 2, 3}, {2, 3, 4});
}

/// The text of the committed 4INS with the cell and group given, and without SCALE, so that the
/// frame is the cell's.
std::string insulin_in(const std::array<double, 6>& cell, const std::string& group) {
    std::ifstream in(std::string(VALLIS_IO_TEST_DATA_DIR) + "/4INS.pdb");
    std::string out;
    for (std::string line; std::getline(in, line);) {
        if (line.starts_with("SCALE")) continue;
        out += line.starts_with("CRYST1") ? cryst1(cell, group) : line + "\n";
    }
    return out;
}

/// The coordinates of every \p step-th atom of \p mol.
std::vector<Point> positions(const OEChem::OEMolBase& mol, std::size_t step) {
    std::vector<Point> out;
    std::size_t i = 0;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a, ++i) {
        if (i % step != 0) continue;
        Point p{};
        mol.GetCoords(a, p.data());
        out.push_back(p);
    }
    return out;
}

TEST(SymmetryImages, BeyondTheLimit) {
    // A 0.1 angstrom cell at 2 angstroms calls for about 130000 operations and translations,
    // more than the limit; the search refuses before it makes an image.
    OEChem::OEGraphMol mol;
    read_pdb_text(tiny_cell(0.1), mol);
    try {
        (void)io::symmetry_images(mol, {{1, 2, 3}}, 2.0);
        FAIL() << "no exception";
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_NE(message.find("symmetry_images"), std::string::npos) << message;
        EXPECT_NE(message.find("0.1 0.1 0.1"), std::string::npos) << message;
        EXPECT_NE(message.find("distance 2"), std::string::npos) << message;
        EXPECT_NE(message.find("100000"), std::string::npos) << message;
    }
}

TEST(SymmetryImages, WithinTheLimit) {
    // Real crystals lie far below the limit: 4INS in an F 4 3 2 cell at 20 angstroms, every 20th
    // atom a center, and 1IGT at 25 angstroms, every 100th.
    OEChem::OEGraphMol cubic;
    read_pdb_text(insulin_in({70, 70, 70, 90, 90, 90}, "F 4 3 2"), cubic);
    ASSERT_EQ(io::crystal_symmetry(cubic)->operations.size(), 96u);
    EXPECT_FALSE(io::symmetry_images(cubic, positions(cubic, 20), 20.0).empty());

    OEChem::OEGraphMol antibody;
    load_molecule("1IGT", antibody);
    EXPECT_FALSE(io::symmetry_images(antibody, positions(antibody, 100), 25.0).empty());
}

TEST(SymmetryMates, BeyondTheLimit) {
    OEChem::OEGraphMol result;
    OEChem::OESmilesToMol(result, "CC");
    const auto refuses = [&result](double length, const std::string& limit) {
        SCOPED_TRACE(length);
        OEChem::OEGraphMol mol;
        read_pdb_text(tiny_cell(length), mol);
        try {
            (void)io::symmetry_mates(mol, result, 2.0);
            ADD_FAILURE() << "no exception";
        } catch (const std::invalid_argument& e) {
            const std::string message = e.what();
            EXPECT_NE(message.find("symmetry_mates"), std::string::npos) << message;
            EXPECT_NE(message.find(limit), std::string::npos) << message;
            EXPECT_NE(message.find("distance 2"), std::string::npos) << message;
        }
        EXPECT_EQ(result.NumAtoms(), 2u);
    };
    // 0.1 angstroms: about 227000 operations and translations. 0.15 angstroms: about 69000,
    // within that limit, but more than 10000 copies of the chain.
    refuses(0.1, "0.1 0.1 0.1");
    refuses(0.1, "100000");
    refuses(0.15, "0.15 0.15 0.15");
    refuses(0.15, "10000 copies");
}

TEST(SymmetryMates, WithinTheLimit) {
    // A cell of 10 angstroms at 50 angstroms: some 600 copies of a small molecule.
    std::string text = cryst1({10, 10, 10, 90, 90, 90}, "P 1");
    for (int i = 0; i < 4; ++i) {
        text += hetatm(i + 1, "C", "LIG", 'A', 1, {1.0 + 1.3 * i, 1.5, 2.0});
    }
    OEChem::OEGraphMol mol;
    read_pdb_text(text + "END\n", mol);
    OEChem::OEGraphMol result;
    EXPECT_GT(io::symmetry_mates(mol, result, 50.0).size(), 500u);
}

TEST(SymmetryImages, BeyondTheImageLimit) {
    // 64 argon atoms in a cube of 1.5 angstroms, in a P 1 cell of 1.2 angstroms, at 20 angstroms
    // around their middle: some 43000 operations and translations, within the search limit, but
    // about 1.2 million images, more than the 1000000 that symmetry_images returns at most.
    std::string text = cryst1({1.2, 1.2, 1.2, 90, 90, 90}, "P 1");
    int serial = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 4; ++k) {
                ++serial;
                text += hetatm(serial, "AR", "AR", 'A', serial, {0.5 * i, 0.5 * j, 0.5 * k});
            }
        }
    }
    OEChem::OEGraphMol mol;
    read_pdb_text(text + "END\n", mol);
    ASSERT_EQ(mol.NumAtoms(), 64u);
    try {
        (void)io::symmetry_images(mol, {{0.75, 0.75, 0.75}}, 20.0);
        FAIL() << "no exception";
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_NE(message.find("symmetry_images"), std::string::npos) << message;
        EXPECT_NE(message.find("1000000 images"), std::string::npos) << message;
        EXPECT_NE(message.find("cell 1.2 1.2 1.2"), std::string::npos) << message;
        EXPECT_NE(message.find("distance 20"), std::string::npos) << message;
    }
}

// --- many centers
// ------------------------------------------------------------------------------------

/// The peak resident memory of this process in bytes, where the platform reports it.
std::optional<double> peak_resident_bytes() {
#if defined(__APPLE__) || defined(__linux__)
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return std::nullopt;
#if defined(__APPLE__)
    return static_cast<double>(usage.ru_maxrss);
#else
    return static_cast<double>(usage.ru_maxrss) * 1024.0;
#endif
#else
    return std::nullopt;
#endif
}

/// The growth of the peak resident memory between two readings, where both were taken. It can
/// read low, never high, when an earlier test in the process peaked higher.
std::optional<double> growth(const std::optional<double>& before,
                             const std::optional<double>& after) {
    if (!before || !after) return std::nullopt;
    return *after - *before;
}

TEST(SymmetryImages, ManyCenters) {
    // Every atom of 1IGT a center at 25 angstroms: some 13000 centers, most of them near the same
    // images. The search visits each operation and translation once and stores each image once,
    // so its memory is that of the images it returns. It used to hold an image once for each
    // center near it: about 1 GB here, and 20 seconds.
    OEChem::OEGraphMol antibody;
    load_molecule("1IGT", antibody);
    const std::vector<Point> centers = all_positions(antibody);
    const std::optional<double> before = peak_resident_bytes();
    const std::vector<io::SymmetryImage> images = io::symmetry_images(antibody, centers, 25.0);
    const std::optional<double> grew = growth(before, peak_resident_bytes());
    // The images of 2742eaf, which found them per center.
    EXPECT_EQ(images.size(), 32955u);
    // P 1 has one operation: the order is that of the translation, then of the atom.
    using Key = std::tuple<double, double, double, unsigned int>;
    for (std::size_t i = 1; i < images.size(); ++i) {
        const auto key = [&images](std::size_t n) {
            const vallis::chem::grid::SymOp& op = images[n].operation;
            return Key{op.t[0], op.t[1], op.t[2], images[n].atom};
        };
        ASSERT_LT(key(i - 1), key(i)) << i;
    }
    // Each lies within the distance of a center.
    const vallis::chem::geometry::NeighborGrid grid(centers, 25.0);
    for (const io::SymmetryImage& image : images) {
        const std::vector<std::size_t> nearby = grid.Candidates(image.position, 25.0);
        ASSERT_TRUE(std::any_of(nearby.begin(), nearby.end(), [&](std::size_t c) {
            return distance(image.position, centers[c]) <= 25.0;
        })) << image.atom;
    }
    if (grew) EXPECT_LT(*grew, 200e6);
}

TEST(SymmetryMates, ManyCenters) {
    // 1IGT at 25 angstroms, every atom a center: the copies of 2742eaf, which kept an image once
    // for each atom near it (about 1 GB), in the same order.
    OEChem::OEGraphMol antibody;
    load_molecule("1IGT", antibody);
    OEChem::OEGraphMol result;
    const std::vector<io::ChainCopy> copies = io::symmetry_mates(antibody, result, 25.0);
    std::vector<std::string> got;
    got.reserve(copies.size());
    for (const io::ChainCopy& copy : copies) got.push_back(copy.source + " " + copy.operation);
    const std::vector<std::string> expected = {
        "A x,y,z",     "B x,y,z",       "C x,y,z",       "D x,y,z",       "E x,y,z",
        "F x,y,z",     "B x-1,y-1,z+1", "D x-1,y-1,z+1", "F x-1,y-1,z+1", "B x-1,y,z",
        "C x-1,y,z",   "D x-1,y,z",     "F x-1,y,z",     "B x-1,y,z+1",   "D x-1,y,z+1",
        "A x-1,y+1,z", "B x-1,y+1,z",   "D x-1,y+1,z",   "E x-1,y+1,z",   "F x-1,y+1,z",
        "D x,y-2,z+1", "A x,y-1,z",     "B x,y-1,z",     "C x,y-1,z",     "D x,y-1,z",
        "F x,y-1,z",   "B x,y-1,z+1",   "D x,y-1,z+1",   "E x,y-1,z+1",   "F x,y-1,z+1",
        "A x,y,z-1",   "B x,y,z-1",     "B x,y,z+1",     "D x,y,z+1",     "E x,y,z+1",
        "A x,y+1,z-1", "B x,y+1,z-1",   "A x,y+1,z",     "B x,y+1,z",     "D x,y+1,z",
        "E x,y+1,z",   "A x,y+2,z-1",   "C x+1,y-1,z",   "D x+1,y-1,z",   "A x+1,y,z-1",
        "B x+1,y,z-1", "C x+1,y,z-1",   "A x+1,y,z",     "B x+1,y,z",     "C x+1,y,z",
        "D x+1,y,z",   "E x+1,y,z",     "A x+1,y+1,z-1", "B x+1,y+1,z-1"};
    EXPECT_EQ(got, expected);
    EXPECT_EQ(result.NumAtoms(), 145116u);
}

} // namespace
