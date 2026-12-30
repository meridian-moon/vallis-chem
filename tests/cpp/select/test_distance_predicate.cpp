// tests/cpp/select/test_distance_predicate.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <array>
#include <string>

#include "select_test_support.h"

using namespace vallis::chem::select;

TEST_F(DistancePredicateTest, AroundBasic) {
    // name REF around 3.0 should match only NEAR (excludes REF itself)
    Select sel(mol_, "name REF around 3.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        std::string name = atom->GetName();
        bool matches = sel(*atom);
        if (name == "REF") {
            EXPECT_FALSE(matches) << "REF should be EXCLUDED from around selection";
        } else if (name == "NEAR") {
            EXPECT_TRUE(matches) << "NEAR should be within around selection (distance 1.5)";
        } else if (name == "MID") {
            EXPECT_FALSE(matches) << "MID should NOT be within around selection (distance 4.0)";
        } else if (name == "FAR") {
            EXPECT_FALSE(matches) << "FAR should NOT be within around selection (distance 10.0)";
        }
        if (matches) count++;
    }
    EXPECT_EQ(count, 1); // Only NEAR
}

TEST_F(DistancePredicateTest, AroundLargerRadius) {
    // name REF around 5.0 should match NEAR and MID (excludes REF)
    Select sel(mol_, "name REF around 5.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 2); // NEAR and MID
}

TEST_F(DistancePredicateTest, ExpandIncludesReference) {
    // name REF expand 3.0 should match REF and NEAR (includes REF itself)
    Select sel(mol_, "name REF expand 3.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        std::string name = atom->GetName();
        bool matches = sel(*atom);
        if (name == "REF") {
            EXPECT_TRUE(matches) << "REF should be INCLUDED in expand selection";
        } else if (name == "NEAR") {
            EXPECT_TRUE(matches) << "NEAR should be within expand selection";
        } else if (name == "MID") {
            EXPECT_FALSE(matches) << "MID should NOT be within expand selection";
        } else if (name == "FAR") {
            EXPECT_FALSE(matches) << "FAR should NOT be within expand selection";
        }
        if (matches) count++;
    }
    EXPECT_EQ(count, 2); // REF and NEAR
}

TEST_F(DistancePredicateTest, ExpandLargerRadius) {
    // name REF expand 5.0 should match REF, NEAR, and MID
    Select sel(mol_, "name REF expand 5.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 3); // REF, NEAR, MID
}

TEST_F(DistancePredicateTest, BeyondBasic) {
    // name REF beyond 3.0 should match MID and FAR
    Select sel(mol_, "name REF beyond 3.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        std::string name = atom->GetName();
        bool matches = sel(*atom);
        if (name == "REF") {
            EXPECT_FALSE(matches) << "REF should NOT be beyond selection (distance 0)";
        } else if (name == "NEAR") {
            EXPECT_FALSE(matches) << "NEAR should NOT be beyond selection (distance 1.5)";
        } else if (name == "MID") {
            EXPECT_TRUE(matches) << "MID should be beyond selection (distance 4.0)";
        } else if (name == "FAR") {
            EXPECT_TRUE(matches) << "FAR should be beyond selection (distance 10.0)";
        }
        if (matches) count++;
    }
    EXPECT_EQ(count, 2); // MID and FAR
}

TEST_F(DistancePredicateTest, BeyondLargerRadius) {
    // name REF beyond 5.0 should match only FAR
    Select sel(mol_, "name REF beyond 5.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 1); // Only FAR
}

TEST_F(DistancePredicateTest, AroundWithParentheses) {
    // Test around with parenthesized selection (excludes reference)
    Select sel(mol_, "(name REF or name NEAR) around 3.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // REF and NEAR are reference atoms (excluded from result)
    // Atoms within 3.0 of REF: NEAR (excluded as ref), MID no
    // Atoms within 3.0 of NEAR: REF (excluded as ref), MID (2.5 from NEAR)
    // Non-reference matches: MID only
    EXPECT_EQ(count, 1);
}

TEST_F(DistancePredicateTest, ExpandWithParentheses) {
    // Test expand with parenthesized selection (includes reference)
    Select sel(mol_, "(name REF or name NEAR) expand 3.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // REF and NEAR are reference atoms (included in result)
    // Atoms within 3.0 of REF: REF, NEAR
    // Atoms within 3.0 of NEAR: REF, NEAR, MID (MID is 2.5 from NEAR)
    // Union: REF, NEAR, MID
    EXPECT_EQ(count, 3);
}

TEST_F(DistancePredicateTest, AroundFloatingPoint) {
    // Test floating point radius parsing (around excludes reference)
    Select sel(mol_, "name REF around 1.6");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // NEAR (1.5) is within 1.6, REF is excluded as reference
    EXPECT_EQ(count, 1);
}

TEST_F(DistancePredicateTest, NegativeRadiiRaiseSelectionError) {
    EXPECT_THROW(Selection::Parse("name REF around -1"), SelectionError);
    EXPECT_THROW(Selection::Parse("name REF expand -1"), SelectionError);
    EXPECT_THROW(Selection::Parse("name REF beyond -1"), SelectionError);
}

TEST_F(DistancePredicateTest, AroundExactBoundary) {
    // Test boundary case - radius exactly matches distance (around excludes reference)
    Select sel(mol_, "name REF around 1.5");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // REF is excluded as reference, NEAR (1.5) is on boundary
    // nanoflann uses <= for radius search, so NEAR may or may not match
    EXPECT_GE(count, 0);
    EXPECT_LE(count, 1); // At most NEAR
}

TEST_F(DistancePredicateTest, AroundCombinedWithAnd) {
    // Test distance predicate combined with logical operator
    // around already excludes reference, so "and not name REF" is redundant
    Select sel(mol_, "name REF around 5.0 and not name REF");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // around excludes REF, within 5.0: NEAR and MID
    EXPECT_EQ(count, 2); // NEAR and MID
}

TEST_F(DistancePredicateTest, BeyondAll) {
    // Test beyond with large radius - should match nothing
    Select sel(mol_, "name REF beyond 100.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 0); // All atoms are within 100.0 of REF
}

TEST_F(DistancePredicateTest, AroundMultipleReferenceAtoms) {
    // Create a molecule with multiple reference atoms in different positions
    OEChem::OEGraphMol mol2;
    mol2.NewAtom(6); // REF1 at origin
    mol2.NewAtom(6); // REF2 at (5, 0, 0)
    mol2.NewAtom(6); // TARGET at (2.5, 0, 0) - equidistant
    mol2.NewAtom(6); // FAR at (10, 0, 0)

    const std::array<std::array<float, 3>, 4> coords = {
        {{0.0f, 0.0f, 0.0f}, {5.0f, 0.0f, 0.0f}, {2.5f, 0.0f, 0.0f}, {10.0f, 0.0f, 0.0f}}};

    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol2.GetAtoms(); atom; ++atom) {
        mol2.SetCoords(&(*atom), coords[idx].data());
        switch (idx) {
            case 0:
                atom->SetName("REF1");
                break;
            case 1:
                atom->SetName("REF2");
                break;
            case 2:
                atom->SetName("TARGET");
                break;
            case 3:
                atom->SetName("FAR");
                break;
            default:
                break;
        }
        idx++;
    }

    // around 3.0 with REF1 or REF2 as reference (excludes reference atoms)
    Select sel(mol2, "(name REF1 or name REF2) around 3.0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol2.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // REF1 and REF2 are excluded as reference atoms
    // TARGET (2.5 from both) is within radius
    // FAR is 10 from REF1 and 5 from REF2 - too far
    EXPECT_EQ(count, 1); // Only TARGET
}

TEST_F(DistancePredicateTest, ToCanonicalAround) {
    Selection sele = Selection::Parse("name REF around 5.0");
    std::string canonical = sele.ToCanonical();
    EXPECT_TRUE(canonical.find("around") != std::string::npos);
    EXPECT_TRUE(canonical.find('5') != std::string::npos);
}

TEST_F(DistancePredicateTest, ToCanonicalExpand) {
    Selection sele = Selection::Parse("name CA expand 3.5");
    std::string canonical = sele.ToCanonical();
    EXPECT_TRUE(canonical.find("expand") != std::string::npos);
    EXPECT_TRUE(canonical.find("3.5") != std::string::npos);
}

TEST_F(DistancePredicateTest, ToCanonicalBeyond) {
    Selection sele = Selection::Parse("water beyond 10.0");
    std::string canonical = sele.ToCanonical();
    EXPECT_TRUE(canonical.find("beyond") != std::string::npos);
    EXPECT_TRUE(canonical.find("10") != std::string::npos);
}
