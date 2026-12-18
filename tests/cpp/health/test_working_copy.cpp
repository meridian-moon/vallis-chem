#include <gtest/gtest.h>

#include "ligand/working_copy.h"
#include "test_helpers.h"
#include "vallis/chem/health/context.h"

#include <oechem.h>

#include <array>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

namespace vallis::chem::health::test {

namespace {

/// Put atoms [first, last) of a molecule in a residue of chain A.
void set_residue(OEChem::OEMolBase& mol, unsigned int first, unsigned int last,
                 const std::string& name, int number) {
    OEChem::OEResidue residue;
    residue.SetName(name.c_str());
    residue.SetChainID('A');
    residue.SetResidueNumber(number);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atom->GetIdx() >= first && atom->GetIdx() < last) {
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
}

struct FixtureSize {
    const char* file;
    std::size_t residues;
    unsigned int copy_atoms;
};

constexpr std::array<FixtureSize, 5> FIXTURE_SIZES{{
    {"1A6M.pdb", 4, 55},
    {"1IEP.pdb", 2, 74},
    {"6LU7.pdb", 3, 47},
    {"1IGT.pdb", 18, 1170},
    {"STI_ideal.sdf", 1, 68},
}};

} // namespace

TEST(WorkingCopy, FixtureSizes) {
    for (const FixtureSize& fixture : FIXTURE_SIZES) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        EXPECT_EQ(copy.GetMolecule().NumAtoms(), fixture.copy_atoms);
        EXPECT_EQ(copy.GetSmallMoleculeResidues().size(), fixture.residues);
    }
}

TEST(WorkingCopy, SizeDoesNotGrowWithUnbondedProtein) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IEP.pdb");
    OEChem::OEGraphMol crambin;
    read_crambin(crambin);
    for (int i = 0; i < 20; ++i) {
        OEChem::OEAddMols(mol, crambin);
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 74U);
    EXPECT_EQ(copy.GetSmallMoleculeResidues().size(), 2U);
}

TEST(WorkingCopy, MapsAtomsAndBondsBothWays) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom; ++atom) {
        const OEChem::OEAtomBase* copy_atom = atom;
        const OEChem::OEAtomBase* original = copy.GetOriginalAtom(copy_atom);
        ASSERT_NE(original, nullptr);
        EXPECT_EQ(copy.GetCopyAtom(original), copy_atom);
        EXPECT_EQ(original->GetAtomicNum(), copy_atom->GetAtomicNum());
        EXPECT_EQ(original->GetFormalCharge(), copy_atom->GetFormalCharge());
        EXPECT_EQ(original->GetImplicitHCount(), copy_atom->GetImplicitHCount());
    }
    for (OESystem::OEIter<OEChem::OEBondBase> bond = copy.GetMolecule().GetBonds(); bond; ++bond) {
        const OEChem::OEBondBase* original = copy.GetOriginalBond(bond);
        ASSERT_NE(original, nullptr);
        EXPECT_EQ(original->GetOrder(), bond->GetOrder());
        const std::set<const OEChem::OEAtomBase*> ends{copy.GetCopyAtom(original->GetBgn()),
                                                       copy.GetCopyAtom(original->GetEnd())};
        const std::set<const OEChem::OEAtomBase*> copy_ends{bond->GetBgn(), bond->GetEnd()};
        EXPECT_EQ(ends, copy_ends);
    }
    EXPECT_EQ(copy.GetCopyAtom(nullptr), nullptr);
}

TEST(WorkingCopy, AromaticityIsReassignedWithTheOpenEyeModel) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "c1ccccc1C(=O)O"));
    OEChem::OEClearAromaticFlags(mol);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    unsigned int aromatic = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom; ++atom) {
        aromatic += atom->IsAromatic() ? 1U : 0U;
    }
    EXPECT_EQ(aromatic, 6U);
}

TEST(WorkingCopy, KeepsWholeRingSystemsAndRingSubstituents) {
    // Atoms 0-1 are the ligand; the 12-membered ring (atoms 2-8 and 13-17) and
    // the chain on ring atom 8 (atoms 9-12) belong to a standard residue. Ring
    // atom 8 is seven bonds from the ligand, so only ring closure brings it in,
    // and its substituent atom 9 comes in as a ring neighbour; atoms 10-12 do not.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCC1CCCCCC(CCCO)CCCCC1"));
    OEChem::OEFindRingAtomsAndBonds(mol);
    set_residue(mol, 0, 2, "LIG", 1);
    set_residue(mol, 2, mol.GetMaxAtomIdx(), "ALA", 2);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 15U);
    std::set<unsigned int> copied;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom; ++atom) {
        copied.insert(copy.GetOriginalAtom(atom)->GetIdx());
    }
    EXPECT_EQ(copied.count(8), 1U);
    EXPECT_EQ(copied.count(9), 1U);
    EXPECT_EQ(copied.count(10), 0U);
}

TEST(WorkingCopy, HydrogensOfCopiedAtomsAreCopied) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    OEChem::OEAddExplicitHydrogens(mol);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 9U);
}

TEST(WorkingCopy, MarksRepeatedAtomNamesInSmallMolecules) {
    OEChem::OEGraphMol mol;
    make_residue(mol, "CCO", "LIG");
    std::vector<OEChem::OEAtomBase*> atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atoms.push_back(atom);
    }
    atoms[0]->SetName("C1");
    atoms[1]->SetName("C1");
    atoms[2]->SetName("O1");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_FALSE(copy.IsDuplicateName(atoms[0]));
    EXPECT_TRUE(copy.IsDuplicateName(atoms[1]));
    EXPECT_FALSE(copy.IsDuplicateName(atoms[2]));
    EXPECT_TRUE(copy.IsSmallMoleculeAtom(atoms[1]));
}

TEST(WorkingCopy, LeavesDuplicateNameAtomsOutOfSmallMolecules) {
    // Atom 3 is an alternate location of atom 2, bonded to the same centre.
    OEChem::OEGraphMol mol;
    make_residue(mol, "OC(C)C", "LIG");
    std::vector<OEChem::OEAtomBase*> atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atoms.push_back(atom);
    }
    atoms[0]->SetName("O1");
    atoms[1]->SetName("C1");
    atoms[2]->SetName("C2");
    atoms[3]->SetName("C2");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_TRUE(copy.IsDuplicateName(atoms[3]));
    EXPECT_TRUE(copy.IsSmallMoleculeAtom(atoms[3]));
    EXPECT_EQ(copy.GetCopyAtom(atoms[3]), nullptr);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 3U);
    EXPECT_EQ(copy.GetMolecule().NumBonds(), 2U);
    const OEChem::OEAtomBase* centre = copy.GetCopyAtom(atoms[1]);
    ASSERT_NE(centre, nullptr);
    EXPECT_EQ(centre->GetExplicitDegree(), 2U);
}

TEST(WorkingCopy, LeavesDuplicateNameAtomsOutOfNeighbouringResidues) {
    // Atoms 0-2 are the ligand; atoms 3-7 are an ALA bonded to it. Atom 5 repeats
    // the name of atom 4 and carries atom 6, which is reachable only through it.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCOCC(CC)N"));
    set_residue(mol, 0, 3, "LIG", 1);
    set_residue(mol, 3, mol.GetMaxAtomIdx(), "ALA", 2);
    std::vector<OEChem::OEAtomBase*> atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atoms.push_back(atom);
    }
    const std::array<const char*, 5> names{"C", "CA", "CA", "CG", "N"};
    for (std::size_t i = 0; i < names.size(); ++i) {
        atoms[3 + i]->SetName(names[i]);
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_TRUE(copy.IsDuplicateName(atoms[5]));
    EXPECT_FALSE(copy.IsDuplicateName(atoms[4]));
    EXPECT_EQ(copy.GetCopyAtom(atoms[5]), nullptr);
    EXPECT_EQ(copy.GetCopyAtom(atoms[6]), nullptr);
    EXPECT_NE(copy.GetCopyAtom(atoms[4]), nullptr);
    EXPECT_NE(copy.GetCopyAtom(atoms[7]), nullptr);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 6U);
    EXPECT_EQ(copy.GetCopyAtom(atoms[4])->GetExplicitDegree(), 2U);
}

TEST(WorkingCopy, UnnamedAtomsAreNotDuplicates) {
    // SDF and SMILES input gives every atom an empty name.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_FALSE(copy.IsDuplicateName(atom)) << "atom " << atom->GetIdx();
    }
}

TEST(WorkingCopy, StructureWithoutSmallMoleculesGivesAnEmptyCopy) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 0U);
    EXPECT_TRUE(copy.GetSmallMoleculeResidues().empty());
}

} // namespace vallis::chem::health::test
