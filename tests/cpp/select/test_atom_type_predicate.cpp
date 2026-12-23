// tests/cpp/select/test_atom_type_predicate.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include "select_test_support.h"

using namespace vallis::chem::select;

// ============================================================================
// Atom Type Predicate Tests (Task 11)
// ============================================================================

TEST(AtomTypePredicateTest, HeavyPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C"); // Methane (1 C + 4 H)
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "heavy");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 1); // Only the carbon
}

TEST(AtomTypePredicateTest, HydrogenPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "hydrogen");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 4); // 4 hydrogens
}

TEST(AtomTypePredicateTest, HydrogenAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "h"); // Short alias
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 4);
}

TEST(AtomTypePredicateTest, PolarHydrogenPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O"); // Water
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "polar_hydrogen");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 2); // Both H's bonded to O
}

TEST(AtomTypePredicateTest, PolarHydrogenAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O"); // Water
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "polarh"); // Short alias
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 2);
}

TEST(AtomTypePredicateTest, PolarHydrogensAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O"); // Water
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "polar_hydrogens");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 2);
}

TEST(AtomTypePredicateTest, NonpolarHydrogenPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C"); // Methane
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "nonpolar_hydrogen");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 4); // All 4 H's bonded to C
}

TEST(AtomTypePredicateTest, NonpolarHydrogenRequiresCarbonNeighbor) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(1);

    Select sel(mol, "nonpolar_hydrogen");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 0);
}

TEST(AtomTypePredicateTest, NonpolarHydrogenAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C"); // Methane
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "apolarh"); // Short alias
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 4);
}

TEST(AtomTypePredicateTest, NonpolarHydrogensAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C"); // Methane
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "nonpolar_hydrogens");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 4);
}

TEST(AtomTypePredicateTest, MixedPolarNonpolar) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CO"); // Methanol: CH3-OH
    OEChem::OEAddExplicitHydrogens(mol);

    Select polar(mol, "polarh");
    Select nonpolar(mol, "apolarh");

    int polar_count = 0, nonpolar_count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (polar(*atom)) polar_count++;
        if (nonpolar(*atom)) nonpolar_count++;
    }
    EXPECT_EQ(polar_count, 1);    // 1 H on O
    EXPECT_EQ(nonpolar_count, 3); // 3 H's on C
}

TEST(AtomTypePredicateTest, HeavyAndNotHydrogen) {
    // Verify heavy == not hydrogen
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    OEChem::OEAddExplicitHydrogens(mol);

    Select heavy(mol, "heavy");
    Select notH(mol, "not hydrogen");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(heavy(*atom), notH(*atom));
    }
}

TEST(AtomTypePredicateTest, PolarHydrogenNitrogen) {
    // Test hydrogen bonded to nitrogen
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "N"); // Ammonia
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "polar_hydrogen");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 3); // 3 H's bonded to N
}

TEST(AtomTypePredicateTest, PolarHydrogenSulfur) {
    // Test hydrogen bonded to sulfur (thiol)
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CS"); // Methanethiol
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "polar_hydrogen");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 1); // 1 H on S (the SH hydrogen)
}

TEST(AtomTypePredicateTest, HeavyAtomCount) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO"); // Ethanol
    OEChem::OEAddExplicitHydrogens(mol);

    Select sel(mol, "heavy");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Ethanol has 3 heavy atoms: C, C, O
    EXPECT_EQ(count, 3);
}

TEST(AtomTypePredicateTest, HydrogenAndHeavyMutuallyExclusive) {
    // Verify hydrogen and heavy are mutually exclusive
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    OEChem::OEAddExplicitHydrogens(mol);

    Select hydrogen(mol, "hydrogen");
    Select heavy(mol, "heavy");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        // An atom cannot be both hydrogen AND heavy
        EXPECT_FALSE(hydrogen(*atom) && heavy(*atom));
        // An atom must be either hydrogen OR heavy
        EXPECT_TRUE(hydrogen(*atom) || heavy(*atom));
    }
}

TEST(AtomTypePredicateTest, PolarAndNonpolarMutuallyExclusive) {
    // Verify polar and nonpolar hydrogens are mutually exclusive
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CO"); // Methanol
    OEChem::OEAddExplicitHydrogens(mol);

    Select polarh(mol, "polarh");
    Select apolarh(mol, "apolarh");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        // A hydrogen cannot be both polar AND nonpolar
        EXPECT_FALSE(polarh(*atom) && apolarh(*atom));
    }
}

TEST(AtomTypePredicateTest, CombinedWithLogicalOperators) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CO"); // Methanol
    OEChem::OEAddExplicitHydrogens(mol);

    // Select heavy atoms or polar hydrogens
    Select sel(mol, "heavy or polarh");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // 2 heavy atoms (C, O) + 1 polar hydrogen = 3
    EXPECT_EQ(count, 3);
}
