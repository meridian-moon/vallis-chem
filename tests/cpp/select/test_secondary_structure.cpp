// tests/cpp/select/test_secondary_structure.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include "select_test_support.h"

using namespace vallis::chem::select;

TEST_F(SecondaryStructureTest, HelixPredicate) {
    Select sel(mol_, "helix");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 3); // First 3 atoms have helix secondary structure
}

TEST_F(SecondaryStructureTest, SheetPredicate) {
    Select sel(mol_, "sheet");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 3); // Atoms 4-6 have sheet secondary structure
}

TEST_F(SecondaryStructureTest, LoopPredicate) {
    Select sel(mol_, "loop");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // Loop is anything not helix, sheet, or turn
    int total = static_cast<int>(mol_.NumAtoms());
    EXPECT_EQ(count, total - 6); // 6 atoms are helix or sheet
}

TEST_F(SecondaryStructureTest, SecondaryStructureWithLogical) {
    Select sel(mol_, "helix or sheet");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 6); // helix (3) + sheet (3)
}
