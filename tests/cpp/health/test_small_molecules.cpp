#include <gtest/gtest.h>

#include "ligand/small_molecules.h"
#include "test_helpers.h"
#include "vallis/chem/health/context.h"

#include <oechem.h>

#include <cstddef>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::health::test {

namespace {

std::multiset<std::string> small_molecule_names(const StructureContext& ctx) {
    std::multiset<std::string> names;
    for (std::size_t index : ligand::small_molecule_residues(ctx)) {
        names.insert(ctx.GetResidues()[index].name);
    }
    return names;
}

bool single_residue_is_small_molecule(const std::string& smiles, const std::string& name) {
    OEChem::OEGraphMol mol;
    make_residue(mol, smiles, name);
    const StructureContext ctx(mol);
    EXPECT_EQ(ctx.GetResidues().size(), 1U);
    return ligand::is_small_molecule(ctx.GetResidues().front());
}

} // namespace

TEST(SmallMolecules, FixturesSelectTheExpectedResidues) {
    const std::vector<std::pair<const char*, std::multiset<std::string>>> fixtures{
        {"1A6M.pdb", {"HEM", "OXY", "SO4", "SO4"}},
        {"1IEP.pdb", {"STI", "STI"}},
        {"6LU7.pdb", {"010", "02J", "PJE"}},
        {"1IGT.pdb",
         {"BMA", "BMA", "FUC", "FUL", "GAL", "GAL", "MAN", "MAN", "MAN", "MAN", "NAG", "NAG", "NAG",
          "NAG", "NAG", "NAG", "NAG", "NAG"}},
    };
    for (const auto& [file, names] : fixtures) {
        SCOPED_TRACE(file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, file);
        const StructureContext ctx(mol);
        EXPECT_EQ(small_molecule_names(ctx), names);
    }
}

TEST(SmallMolecules, LigandReadFromSdfIsOneSmallMolecule) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 1U);
    EXPECT_EQ(ligand::small_molecule_residues(ctx), std::vector<std::size_t>{0});
}

TEST(SmallMolecules, PolymerResiduesWaterAndSingleAtomsAreLeftOut) {
    EXPECT_FALSE(single_residue_is_small_molecule("C[Se]CCC(N)C(=O)O", "MSE"));
    EXPECT_FALSE(single_residue_is_small_molecule("Nc1ncnc2c1ncn2C1CC(O)C(COP(=O)(O)O)O1", "DA"));
    EXPECT_FALSE(single_residue_is_small_molecule("O", "HOH"));
    EXPECT_FALSE(single_residue_is_small_molecule("[Zn+2]", "ZN"));
    EXPECT_FALSE(single_residue_is_small_molecule("[Cl-]", "CL"));
    EXPECT_FALSE(single_residue_is_small_molecule("NCC(=O)O", "GLY"));
}

TEST(SmallMolecules, BuffersAndMetalCofactorsAreSmallMolecules) {
    EXPECT_TRUE(single_residue_is_small_molecule("OCC(O)CO", "GOL"));
    EXPECT_TRUE(single_residue_is_small_molecule("O=S(=O)([O-])[O-]", "SO4"));
    // The metal does not count, but the two oxygens do.
    EXPECT_TRUE(single_residue_is_small_molecule("[Zn+2].[O-][O-]", "XYZ"));
    EXPECT_FALSE(single_residue_is_small_molecule("[Zn+2].[OH-]", "XYZ"));
}

TEST(SmallMolecules, MoleculeWithoutResidueDataIsOneSmallMolecule) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "c1ccccc1C(=O)O"));
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 1U);
    EXPECT_EQ(ctx.GetResidues().front().name, "UNL");
    EXPECT_EQ(ligand::small_molecule_residues(ctx), std::vector<std::size_t>{0});
}

TEST(SmallMolecules, CrambinHasNone) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    EXPECT_TRUE(ligand::small_molecule_residues(ctx).empty());
}

} // namespace vallis::chem::health::test
