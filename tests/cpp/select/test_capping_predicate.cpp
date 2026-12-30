// tests/cpp/select/test_capping_predicate.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include "select_test_support.h"

using namespace vallis::chem::select;

// ============================================================================
// Capping Predicate Tests
// ============================================================================

TEST(CappingPredicateTest, CappingMatchesACE) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)N");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ACE");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "capping");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(CappingPredicateTest, CappingMatchesNME) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CNC");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("NME");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "capping");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(CappingPredicateTest, CappingDoesNotMatchStandardAminoAcid) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "capping");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 0);
}

TEST(CappingPredicateTest, CapsAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)N");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ACE");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel_capping(mol, "capping");
    Select sel_caps(mol, "caps");

    int count_capping = 0, count_caps = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_capping(*atom)) count_capping++;
        if (sel_caps(*atom)) count_caps++;
    }
    EXPECT_EQ(count_capping, count_caps);
    EXPECT_GT(count_capping, 0);
}

TEST(CappingPredicateTest, ProteinAndNotCapping) {
    OEChem::OEGraphMol mol;
    auto* a1 = mol.NewAtom(6);
    auto* a2 = mol.NewAtom(7);
    auto* a3 = mol.NewAtom(6);

    OEChem::OEResidue resALA, resACE;
    resALA.SetName("ALA");
    resALA.SetResidueNumber(1);
    resACE.SetName("ACE");
    resACE.SetResidueNumber(0);

    OEChem::OEAtomSetResidue(a1, resALA);
    OEChem::OEAtomSetResidue(a2, resALA);
    OEChem::OEAtomSetResidue(a3, resACE);

    Select sel(mol, "protein and not capping");

    EXPECT_TRUE(sel(*a1));  // ALA is protein and not capping
    EXPECT_TRUE(sel(*a2));  // ALA is protein and not capping
    EXPECT_FALSE(sel(*a3)); // ACE is protein but also capping
}

TEST(CappingPredicateTest, CappingIsAlsoProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)N");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ACE");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel_protein(mol, "protein");
    Select sel_capping(mol, "capping");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(sel_protein(*atom));
        EXPECT_TRUE(sel_capping(*atom));
    }
}

TEST(CappingPredicateTest, ContainsPredicateCapping) {
    Selection sele = Selection::Parse("capping");
    EXPECT_TRUE(sele.ContainsPredicate(PredicateType::CAPPING));
    EXPECT_FALSE(sele.ContainsPredicate(PredicateType::PROTEIN));
}

TEST(CappingPredicateTest, ToCanonical) {
    Selection sele = Selection::Parse("capping");
    EXPECT_EQ(sele.ToCanonical(), "capping");

    Selection sele_caps = Selection::Parse("caps");
    EXPECT_EQ(sele_caps.ToCanonical(), "capping");
}
