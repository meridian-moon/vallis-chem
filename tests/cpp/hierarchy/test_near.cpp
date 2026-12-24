#include "vallis/chem/hierarchy.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::hierarchy::test {

namespace {

using Indices = std::vector<std::size_t>;

void read_crambin(OEChem::OEMolBase& mol) {
    const std::string path = std::string(VALLIS_HIERARCHY_TEST_DATA_DIR) + "/1crn.pdb";
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

/// Add an atom of residue `number` in chain A at a point on the x axis, or anywhere.
void add_atom(OEChem::OEMolBase& mol, unsigned int element, int number, double x, double y = 0.0,
              double z = 0.0) {
    OEChem::OEAtomBase* atom = mol.NewAtom(element);
    OEChem::OEResidue residue;
    residue.SetName("GLY");
    residue.SetChainID('A');
    residue.SetResidueNumber(number);
    OEChem::OEAtomSetResidue(atom, residue);
    const std::array<double, 3> xyz{x, y, z};
    mol.SetCoords(atom, xyz.data());
}

/// The residues within the radius of the query, found by testing every pair of atoms.
Indices brute_force(const ResidueTable& table, const OEChem::OEMolBase& mol, const Indices& query,
                    double radius, const NearOptions& options) {
    std::vector<const OEChem::OEAtomBase*> atoms(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atoms[atom->GetIdx()] = atom;
    }
    const auto is_query = [&](std::size_t index) {
        return std::find(query.begin(), query.end(), index) != query.end();
    };
    Indices found;
    for (std::size_t i = 0; i < table.Residues().size(); ++i) {
        const Indices& members = table.Residues()[i].atom_indices;
        if (options.exclude_residues_of_query &&
            std::any_of(members.begin(), members.end(), is_query)) {
            continue;
        }
        const bool near = std::any_of(members.begin(), members.end(), [&](std::size_t member) {
            if (options.heavy_atoms_only && atoms[member]->GetAtomicNum() <= 1) {
                return false;
            }
            std::array<double, 3> a{};
            mol.GetCoords(atoms[member], a.data());
            return std::any_of(query.begin(), query.end(), [&](std::size_t index) {
                std::array<double, 3> b{};
                mol.GetCoords(atoms[index], b.data());
                const double dx = a[0] - b[0];
                const double dy = a[1] - b[1];
                const double dz = a[2] - b[2];
                return std::sqrt(dx * dx + dy * dy + dz * dz) <= radius;
            });
        });
        if (near) {
            found.push_back(i);
        }
    }
    return found;
}

} // namespace

TEST(ResiduesNear, MatchesBruteForce) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    ASSERT_TRUE(OEChem::OEAddExplicitHydrogens(mol));
    const ResidueTable table(mol);
    const Indices& query = table.Residues()[9].atom_indices;
    for (const bool heavy : {true, false}) {
        for (const bool exclude : {true, false}) {
            NearOptions options;
            options.heavy_atoms_only = heavy;
            options.exclude_residues_of_query = exclude;
            for (const double radius : {0.0, 1e-300, 1.4, 5.0, 12.0, 1e6}) {
                EXPECT_EQ(residues_near(table, mol, query, radius, options),
                          brute_force(table, mol, query, radius, options))
                    << "radius " << radius << " heavy " << heavy << " exclude " << exclude;
            }
        }
    }
    const Indices near = residues_near(table, mol, query, 5.0);
    EXPECT_FALSE(near.empty());
    EXPECT_LT(near.size(), 45U);
    EXPECT_EQ(residues_near(table, mol, query, std::numeric_limits<double>::max()).size(), 45U);
}

TEST(ResiduesNear, RadiusIsInclusive) {
    OEChem::OEGraphMol mol;
    add_atom(mol, OEChem::OEElemNo::C, 1, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, 2, 3.0, 4.0);
    add_atom(mol, OEChem::OEElemNo::C, 3, 0.0);
    const ResidueTable table(mol);
    EXPECT_EQ(residues_near(table, mol, {0}, 5.0), (Indices{1, 2}));
    EXPECT_EQ(residues_near(table, mol, {0}, std::nextafter(5.0, 0.0)), Indices{2});
    // Radius 0 finds the atoms at the same place.
    EXPECT_EQ(residues_near(table, mol, {0}, 0.0), Indices{2});
}

TEST(ResiduesNear, HeavyAtomsOnlyFiltersTheSearchedResidues) {
    OEChem::OEGraphMol mol;
    add_atom(mol, OEChem::OEElemNo::C, 1, 0.0);
    add_atom(mol, OEChem::OEElemNo::H, 1, 1.0);
    add_atom(mol, OEChem::OEElemNo::H, 2, 2.0);
    add_atom(mol, OEChem::OEElemNo::C, 2, 3.0);
    const ResidueTable table(mol);
    NearOptions all_atoms;
    all_atoms.heavy_atoms_only = false;
    EXPECT_TRUE(residues_near(table, mol, {0}, 2.0).empty());
    EXPECT_EQ(residues_near(table, mol, {0}, 2.0, all_atoms), Indices{1});
    // A hydrogen in the query counts whatever the option says.
    EXPECT_EQ(residues_near(table, mol, {1}, 2.0), Indices{1});
}

TEST(ResiduesNear, QueryResiduesCanBeKept) {
    OEChem::OEGraphMol mol;
    add_atom(mol, OEChem::OEElemNo::C, 1, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, 1, 1.0);
    add_atom(mol, OEChem::OEElemNo::C, 2, 1.0, 1.0);
    const ResidueTable table(mol);
    NearOptions keep;
    keep.exclude_residues_of_query = false;
    EXPECT_EQ(residues_near(table, mol, {0}, 2.0), Indices{1});
    EXPECT_EQ(residues_near(table, mol, {0}, 2.0, keep), (Indices{0, 1}));
    // Both residues hold a query atom, so both are left out.
    EXPECT_TRUE(residues_near(table, mol, {0, 2}, 2.0).empty());
}

TEST(ResiduesNear, RepeatedQueryAtomsChangeNothing) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const ResidueTable table(mol);
    EXPECT_EQ(residues_near(table, mol, {70, 3, 70, 70, 3}, 6.0),
              residues_near(table, mol, {3, 70}, 6.0));
}

TEST(ResiduesNear, BadRadiusThrows) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const ResidueTable table(mol);
    for (const double radius : {-1.0, std::nan(""), std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(residues_near(table, mol, {0}, radius), std::invalid_argument);
        // The radius is checked before the empty query returns.
        EXPECT_THROW(residues_near(table, mol, {}, radius), std::invalid_argument);
    }
    EXPECT_TRUE(residues_near(table, mol, {}, 5.0).empty());
}

TEST(ResiduesNear, AtomsTheMoleculeLacksThrow) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const ResidueTable table(mol);
    const auto message = [&](const OEChem::OEMolBase& searched, const Indices& query) {
        try {
            residues_near(table, searched, query, 5.0);
        } catch (const std::invalid_argument& error) {
            return std::string(error.what());
        }
        return std::string("no exception");
    };
    EXPECT_NE(message(mol, {0, 999}).find("query atom index 999"), std::string::npos);

    // A deleted atom leaves a gap in the indices.
    OEChem::OEGraphMol shorter(mol);
    shorter.DeleteAtom(shorter.GetAtom(OEChem::OEHasAtomIdx(5)));
    EXPECT_NE(message(shorter, {5}).find("query atom index 5"), std::string::npos);
    const std::string mismatch = message(shorter, {0});
    EXPECT_NE(mismatch.find("residue table"), std::string::npos);
    EXPECT_NE(mismatch.find("atom index 5"), std::string::npos);
}

} // namespace vallis::chem::hierarchy::test
