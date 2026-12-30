// tests/cpp/select/test_expansion_predicate.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <string>

#include "select_test_support.h"

using namespace vallis::chem::select;

// ============================================================================
// Expansion Predicate Tests (Task 14)
// ============================================================================

TEST(ExpansionPredicateTest, ByResBasic) {
    OEChem::OEGraphMol mol;
    // Create atoms with residue info
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);
    auto* a3 = mol.NewAtom(8);

    a1->SetName("CA");
    a2->SetName("N");
    a3->SetName("O");

    // Put a1 and a2 in residue 1, a3 in residue 2
    OEChem::OEResidue res1, res2;
    res1.SetName("ALA");
    res1.SetResidueNumber(1);
    res1.SetChainID('A');
    res2.SetName("GLY");
    res2.SetResidueNumber(2);
    res2.SetChainID('A');

    OEChem::OEAtomSetResidue(a1, res1);
    OEChem::OEAtomSetResidue(a2, res1);
    OEChem::OEAtomSetResidue(a3, res2);

    // byres name CA should select a1 AND a2 (both in residue 1)
    Select sel(mol, "byres name CA");

    EXPECT_TRUE(sel(*a1));  // CA itself
    EXPECT_TRUE(sel(*a2));  // N in same residue
    EXPECT_FALSE(sel(*a3)); // O in different residue
}

TEST(ExpansionPredicateTest, ByResMultipleMatchingAtoms) {
    OEChem::OEGraphMol mol;
    // Create atoms in 3 residues
    auto* a1 = mol.NewAtom(6); // Res 1
    auto* a2 = mol.NewAtom(7); // Res 1
    auto* a3 = mol.NewAtom(6); // Res 2 - another CA
    auto* a4 = mol.NewAtom(8); // Res 2
    auto* a5 = mol.NewAtom(7); // Res 3 - no CA

    a1->SetName("CA");
    a2->SetName("N");
    a3->SetName("CA");
    a4->SetName("O");
    a5->SetName("N");

    OEChem::OEResidue res1, res2, res3;
    res1.SetName("ALA");
    res1.SetResidueNumber(1);
    res1.SetChainID('A');
    res2.SetName("GLY");
    res2.SetResidueNumber(2);
    res2.SetChainID('A');
    res3.SetName("VAL");
    res3.SetResidueNumber(3);
    res3.SetChainID('A');

    OEChem::OEAtomSetResidue(a1, res1);
    OEChem::OEAtomSetResidue(a2, res1);
    OEChem::OEAtomSetResidue(a3, res2);
    OEChem::OEAtomSetResidue(a4, res2);
    OEChem::OEAtomSetResidue(a5, res3);

    // byres name CA should select all atoms in residues containing CA
    Select sel(mol, "byres name CA");

    EXPECT_TRUE(sel(*a1));  // CA in res 1
    EXPECT_TRUE(sel(*a2));  // N in res 1 (has CA)
    EXPECT_TRUE(sel(*a3));  // CA in res 2
    EXPECT_TRUE(sel(*a4));  // O in res 2 (has CA)
    EXPECT_FALSE(sel(*a5)); // N in res 3 (no CA)
}

TEST(ExpansionPredicateTest, ByChainBasic) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);
    auto* a3 = mol.NewAtom(8);

    a1->SetName("CA");
    a2->SetName("N");
    a3->SetName("O");

    OEChem::OEResidue resA1, resA2, resB;
    resA1.SetChainID('A');
    resA1.SetResidueNumber(1);
    resA1.SetName("ALA");
    resA2.SetChainID('A');
    resA2.SetResidueNumber(2);
    resA2.SetName("GLY");
    resB.SetChainID('B');
    resB.SetResidueNumber(1);
    resB.SetName("VAL");

    OEChem::OEAtomSetResidue(a1, resA1);
    OEChem::OEAtomSetResidue(a2, resA2); // Same chain A, different residue
    OEChem::OEAtomSetResidue(a3, resB);  // Chain B

    // bychain name CA should select a1 and a2 (both in chain A)
    Select sel(mol, "bychain name CA");

    EXPECT_TRUE(sel(*a1));  // CA in chain A
    EXPECT_TRUE(sel(*a2));  // N in chain A (same chain as CA)
    EXPECT_FALSE(sel(*a3)); // O in chain B
}

TEST(ExpansionPredicateTest, ByChainMultipleChains) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6); // Chain A - has CA
    auto* a2 = mol.NewAtom(7); // Chain A
    auto* a3 = mol.NewAtom(6); // Chain B - has CA
    auto* a4 = mol.NewAtom(8); // Chain B
    auto* a5 = mol.NewAtom(7); // Chain C - no CA

    a1->SetName("CA");
    a2->SetName("N");
    a3->SetName("CA");
    a4->SetName("O");
    a5->SetName("N");

    OEChem::OEResidue resA, resB, resC;
    resA.SetChainID('A');
    resA.SetResidueNumber(1);
    resB.SetChainID('B');
    resB.SetResidueNumber(1);
    resC.SetChainID('C');
    resC.SetResidueNumber(1);

    OEChem::OEAtomSetResidue(a1, resA);
    OEChem::OEAtomSetResidue(a2, resA);
    OEChem::OEAtomSetResidue(a3, resB);
    OEChem::OEAtomSetResidue(a4, resB);
    OEChem::OEAtomSetResidue(a5, resC);

    // bychain name CA should select atoms in chains A and B (both have CA)
    Select sel(mol, "bychain name CA");

    EXPECT_TRUE(sel(*a1));  // CA in chain A
    EXPECT_TRUE(sel(*a2));  // N in chain A
    EXPECT_TRUE(sel(*a3));  // CA in chain B
    EXPECT_TRUE(sel(*a4));  // O in chain B
    EXPECT_FALSE(sel(*a5)); // N in chain C (no CA)
}

TEST(ExpansionPredicateTest, ByResWithLogicalOp) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6); // CA in res 1
    auto* a2 = mol.NewAtom(6); // CB in res 1
    auto* a3 = mol.NewAtom(7); // N in res 1
    auto* a4 = mol.NewAtom(8); // O in res 2 (no CA or CB)

    a1->SetName("CA");
    a2->SetName("CB");
    a3->SetName("N");
    a4->SetName("O");

    OEChem::OEResidue res1, res2;
    res1.SetName("ALA");
    res1.SetResidueNumber(1);
    res1.SetChainID('A');
    res2.SetName("GLY");
    res2.SetResidueNumber(2);
    res2.SetChainID('A');

    OEChem::OEAtomSetResidue(a1, res1);
    OEChem::OEAtomSetResidue(a2, res1);
    OEChem::OEAtomSetResidue(a3, res1);
    OEChem::OEAtomSetResidue(a4, res2);

    // byres (name CA or name CB) should select all atoms in res 1
    Select sel(mol, "byres (name CA or name CB)");

    EXPECT_TRUE(sel(*a1));  // CA in res 1
    EXPECT_TRUE(sel(*a2));  // CB in res 1
    EXPECT_TRUE(sel(*a3));  // N in res 1
    EXPECT_FALSE(sel(*a4)); // O in res 2
}

TEST(ExpansionPredicateTest, ByResNothing) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);

    a1->SetName("CA");
    a2->SetName("N");

    OEChem::OEResidue res1;
    res1.SetName("ALA");
    res1.SetResidueNumber(1);
    res1.SetChainID('A');

    OEChem::OEAtomSetResidue(a1, res1);
    OEChem::OEAtomSetResidue(a2, res1);

    // byres name NONEXISTENT - should match nothing
    Select sel(mol, "byres name NONEXISTENT");

    EXPECT_FALSE(sel(*a1));
    EXPECT_FALSE(sel(*a2));
}

TEST(ExpansionPredicateTest, ByChainNothing) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);

    a1->SetName("CA");
    a2->SetName("N");

    OEChem::OEResidue resA;
    resA.SetChainID('A');
    resA.SetResidueNumber(1);

    OEChem::OEAtomSetResidue(a1, resA);
    OEChem::OEAtomSetResidue(a2, resA);

    // bychain name NONEXISTENT - should match nothing
    Select sel(mol, "bychain name NONEXISTENT");

    EXPECT_FALSE(sel(*a1));
    EXPECT_FALSE(sel(*a2));
}

TEST(ExpansionPredicateTest, ByResToCanonical) {
    Selection sele = Selection::Parse("byres name CA");
    std::string canonical = sele.ToCanonical();
    EXPECT_TRUE(canonical.find("byres") != std::string::npos);
    EXPECT_TRUE(canonical.find("name CA") != std::string::npos);
}

TEST(ExpansionPredicateTest, ByChainToCanonical) {
    Selection sele = Selection::Parse("bychain name FE");
    std::string canonical = sele.ToCanonical();
    EXPECT_TRUE(canonical.find("bychain") != std::string::npos);
    EXPECT_TRUE(canonical.find("name FE") != std::string::npos);
}

TEST(ExpansionPredicateTest, ByResWithProtein) {
    OEChem::OEGraphMol mol;
    // Create a small protein-like structure
    auto* a1 = mol.NewAtom(6); // Protein CA
    auto* a2 = mol.NewAtom(7); // Protein N
    auto* a3 = mol.NewAtom(8); // Water O

    a1->SetName("CA");
    a2->SetName("N");
    a3->SetName("O");

    OEChem::OEResidue resProtein, resWater;
    resProtein.SetName("ALA");
    resProtein.SetResidueNumber(1);
    resProtein.SetChainID('A');
    resWater.SetName("HOH");
    resWater.SetResidueNumber(100);
    resWater.SetChainID(' ');

    OEChem::OEAtomSetResidue(a1, resProtein);
    OEChem::OEAtomSetResidue(a2, resProtein);
    OEChem::OEAtomSetResidue(a3, resWater);

    // byres protein should expand protein to full residues
    Select sel(mol, "byres protein");

    EXPECT_TRUE(sel(*a1));  // Protein atom
    EXPECT_TRUE(sel(*a2));  // Protein atom in same residue
    EXPECT_FALSE(sel(*a3)); // Water - not protein
}

TEST(ExpansionPredicateTest, ByResCaseInsensitive) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);

    a1->SetName("CA");
    a2->SetName("N");

    OEChem::OEResidue res1;
    res1.SetName("ALA");
    res1.SetResidueNumber(1);
    res1.SetChainID('A');

    OEChem::OEAtomSetResidue(a1, res1);
    OEChem::OEAtomSetResidue(a2, res1);

    // Test case insensitivity of byres keyword
    Select sel_lower(mol, "byres name CA");
    Select sel_upper(mol, "BYRES name CA");
    Select sel_mixed(mol, "ByRes name CA");

    EXPECT_TRUE(sel_lower(*a1));
    EXPECT_TRUE(sel_upper(*a1));
    EXPECT_TRUE(sel_mixed(*a1));
    EXPECT_TRUE(sel_lower(*a2));
    EXPECT_TRUE(sel_upper(*a2));
    EXPECT_TRUE(sel_mixed(*a2));
}

TEST(ExpansionPredicateTest, ByChainCaseInsensitive) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);

    a1->SetName("CA");
    a2->SetName("N");

    OEChem::OEResidue resA;
    resA.SetChainID('A');
    resA.SetResidueNumber(1);

    OEChem::OEAtomSetResidue(a1, resA);
    OEChem::OEAtomSetResidue(a2, resA);

    // Test case insensitivity of bychain keyword
    Select sel_lower(mol, "bychain name CA");
    Select sel_upper(mol, "BYCHAIN name CA");
    Select sel_mixed(mol, "ByChain name CA");

    EXPECT_TRUE(sel_lower(*a1));
    EXPECT_TRUE(sel_upper(*a1));
    EXPECT_TRUE(sel_mixed(*a1));
    EXPECT_TRUE(sel_lower(*a2));
    EXPECT_TRUE(sel_upper(*a2));
    EXPECT_TRUE(sel_mixed(*a2));
}

TEST(ChainSelection, ByChainAndByResKeepLongIdsApart) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "AA", "A-2", " A"});
    EXPECT_EQ(selected_atoms(mol, "bychain (chain A-2 and name CA)"),
              (std::vector<std::string>{"A-2/N", "A-2/CA"}));
    // Every chain has a residue 1. Index 0 is atom N of chain A, and " A" is the
    // same chain once trimmed.
    const std::vector<std::string> chain_a = {"A/N", "A/CA", " A/N", " A/CA"};
    EXPECT_EQ(selected_atoms(mol, "byres index 0"), chain_a);
    EXPECT_EQ(selected_atoms(mol, "bychain index 0"), chain_a);
}

// The results of byres, bychain and the distance operators are cached by
// canonical text, so two chains in one selection must not share an entry.
TEST(ChainSelection, CachesKeepIdsApart) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "A-2", "A B"});
    EXPECT_EQ(selected_atoms(mol, "byres (chain A and name N) or byres (chain \"A B\" and name N)"),
              (std::vector<std::string>{"A/N", "A/CA", "A B/N", "A B/CA"}));
    EXPECT_EQ(selected_atoms(mol, "bychain chain A or bychain chain \"A B\""),
              (std::vector<std::string>{"A/N", "A/CA", "A B/N", "A B/CA"}));

    float x = 0.0F;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const std::array<float, 3> xyz = {x, 0.0F, 0.0F};
        mol.SetCoords(&*atom, xyz.data());
        x += 10.0F;
    }
    EXPECT_EQ(selected_atoms(mol, "chain A expand 1 or chain \"A B\" expand 1"),
              (std::vector<std::string>{"A/N", "A/CA", "A B/N", "A B/CA"}));
}
