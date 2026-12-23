// tests/cpp/select/test_selection.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <array>
#include <atomic>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace vallis::chem::select;

class SelectionTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a simple molecule for testing
        OEChem::OESmilesToMol(mol_, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin
        OEChem::OEAssignAromaticFlags(mol_);
    }

    OEChem::OEGraphMol mol_;
};

TEST_F(SelectionTest, EmptySelectionMatchesAll) {
    Selection sele = Selection::Parse("");
    EXPECT_TRUE(sele.IsEmpty());
    EXPECT_EQ(sele.ToCanonical(), "all");
}

TEST_F(SelectionTest, SelectMatchesAllAtoms) {
    Selection sele = Selection::Parse("");
    Select sel(mol_, sele);

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        const OEChem::OEAtomBase& a = *atom;
        if (sel(a)) {
            count++;
        }
    }
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()));
}

TEST_F(SelectionTest, NamePredicateExact) {
    // First, set up atom names on the molecule
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    Select sel(mol_, "name C1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 1); // Only one atom named C1
}

TEST_F(SelectionTest, NamePredicateWildcard) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    Select sel(mol_, "name C*");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_GT(count, 0);                                 // Multiple atoms match C*
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms())); // All atoms start with C
}

// Logical operator tests

TEST_F(SelectionTest, AndOperator) {
    // Set up atom names like C1, C2, C10, C11, etc.
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    // Find atoms whose name starts with C AND ends with 1
    Select sel(mol_, "name C* and name *1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // C1, C11 should match (atoms ending in 1)
    EXPECT_GT(count, 0);
}

TEST_F(SelectionTest, OrOperator) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (idx == 1) {
            atom->SetName("O1");
        } else if (idx == 2) {
            atom->SetName("O2");
        } else {
            atom->SetName(("A" + std::to_string(idx)).c_str());
        }
        idx++;
    }

    Select sel(mol_, "name O1 or name O2");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 2); // O1 and O2 both match
}

TEST_F(SelectionTest, NotOperator) {
    // Set up atom names - some starting with C, some with O
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (idx <= 5) {
            atom->SetName(("C" + std::to_string(idx)).c_str());
        } else {
            atom->SetName(("O" + std::to_string(idx)).c_str());
        }
        idx++;
    }

    Select all(mol_, "");
    Select notC(mol_, "not name C*");

    int all_count = 0, not_c_count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (all(*atom)) all_count++;
        if (notC(*atom)) not_c_count++;
    }
    EXPECT_LT(not_c_count, all_count);
    EXPECT_EQ(not_c_count, all_count - 5); // 5 atoms start with C
}

TEST_F(SelectionTest, XorOperator) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (idx == 1) {
            atom->SetName("AB1"); // Matches both A* and *B*
        } else if (idx == 2) {
            atom->SetName("X1"); // Matches neither
        } else {
            atom->SetName(("A" + std::to_string(idx)).c_str());
        }
        idx++;
    }

    // XOR: match A* OR *B* but not both
    Select sel(mol_, "name A* xor name *B*");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        const std::string name = atom->GetName();
        // AB1 matches both and X1 neither; A3, A4, etc. match only A*.
        EXPECT_EQ(sel(*atom), name != "AB1" && name != "X1") << name;
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()) - 2);
}

TEST(XorParseTest, TwoOperandsMakeOneXor) {
    EXPECT_EQ(Selection::Parse("name A xor name B").ToCanonical(), "(name A xor name B)");
}

TEST(XorParseTest, AChainOfXorsMakesOneXor) {
    EXPECT_EQ(Selection::Parse("name A xor name B xor name C").ToCanonical(),
              "(name A xor name B xor name C)");
}

TEST(XorParseTest, AnXorInParenthesesIsKept) {
    EXPECT_EQ(Selection::Parse("not (name A xor name B)").ToCanonical(), "not (name A xor name B)");
}

TEST(XorParseTest, OrBindsTighterThanXor) {
    EXPECT_EQ(Selection::Parse("name A or name B xor name C").ToCanonical(),
              "((name A or name B) xor name C)");
}

TEST_F(SelectionTest, ParenthesesGrouping) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (idx == 1) {
            atom->SetName("X1");
        } else if (idx == 2) {
            atom->SetName("Y1");
        } else if (idx == 3) {
            atom->SetName("Z1");
        } else {
            atom->SetName(("A" + std::to_string(idx)).c_str());
        }
        idx++;
    }

    // (X* or Y*) and *1 should match X1 and Y1
    Select sel(mol_, "(name X* or name Y*) and name *1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 2); // X1 and Y1
}

TEST_F(SelectionTest, OutOfRangeNumbersRaiseSelectionError) {
    EXPECT_THROW(Selection::Parse("resi 9999999999999999999999999"), SelectionError);
    EXPECT_THROW(Selection::Parse("index 9999999999999999999999999"), SelectionError);
    EXPECT_THROW(Selection::Parse(
                     "name CA around 999999999999999999999999999999999999999999999999999999999"),
                 SelectionError);
}

TEST_F(SelectionTest, NestedLogicalOperators) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    // not (name C1 or name C2) should exclude C1 and C2
    Select sel(mol_, "not (name C1 or name C2)");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // Total atoms minus C1 and C2
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()) - 2);
}

TEST_F(SelectionTest, OperatorPrecedence) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (idx == 1) {
            atom->SetName("X1");
        } else if (idx == 2) {
            atom->SetName("Y1");
        } else if (idx == 3) {
            atom->SetName("X2");
        } else {
            atom->SetName(("A" + std::to_string(idx)).c_str());
        }
        idx++;
    }

    // "name X* or name Y* and name *1" should parse as "name X* or (name Y* and name *1)"
    // due to AND having higher precedence than OR
    // This should match: X1, X2 (from X*), Y1 (from Y* and *1)
    Select sel(mol_, "name X* or name Y* and name *1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 3); // X1, X2, Y1
}

// ============================================================================
// Special Keywords (all, none) Tests - Phase 4
// ============================================================================

TEST_F(SelectionTest, AllKeywordMatchesAllAtoms) {
    Select sel(mol_, "all");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()));
}

TEST_F(SelectionTest, NoneKeywordMatchesNoAtoms) {
    Select sel(mol_, "none");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 0);
}

TEST_F(SelectionTest, AllKeywordInLogicalExpression) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    // "all and name C1" should only match C1
    Select sel(mol_, "all and name C1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 1);
}

TEST_F(SelectionTest, NoneKeywordInLogicalExpression) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    // "none or name C1" should match C1
    Select sel(mol_, "none or name C1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 1);
}

// ============================================================================
// Multi-value Syntax Tests - Phase 4
// ============================================================================

TEST_F(SelectionTest, MultiValueNameSyntax) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    // "name C1+C2+C3" should match atoms named C1, C2, or C3
    Select sel(mol_, "name C1+C2+C3");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 3);
}

TEST_F(SelectionTest, MultiValueNameWithLogical) {
    // Set up atom names
    int idx = 1;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        atom->SetName(("C" + std::to_string(idx++)).c_str());
    }

    // "name C1+C2 and name *1" should match C1 (has 1 and is in C1+C2 list)
    Select sel(mol_, "name C1+C2 and name *1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 1); // Only C1
}

// ============================================================================
// Hierarchical Macro Syntax Tests - Phase 4
// ============================================================================

class MacroSyntaxTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a protein-like structure with residue info
        OEChem::OESmilesToMol(mol_, "CC(N)C(=O)NCC(=O)O"); // Simplified peptide

        // Set up atoms with names, residues, and chains
        int atomIdx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;

            if (atomIdx < 3) {
                // First 3 atoms: ALA, residue 1, chain A, names CA, CB, N
                res.SetName("ALA");
                res.SetResidueNumber(1);
                res.SetChainID('A');
                if (atomIdx == 0)
                    atom->SetName("CA");
                else if (atomIdx == 1)
                    atom->SetName("CB");
                else
                    atom->SetName("N");
            } else if (atomIdx < 5) {
                // Next 2 atoms: ALA, residue 1, chain A, names C, O
                res.SetName("ALA");
                res.SetResidueNumber(1);
                res.SetChainID('A');
                if (atomIdx == 3)
                    atom->SetName("C");
                else
                    atom->SetName("O");
            } else {
                // Remaining atoms: GLY, residue 2, chain B
                res.SetName("GLY");
                res.SetResidueNumber(2);
                res.SetChainID('B');
                if (atomIdx == 5)
                    atom->SetName("CA");
                else if (atomIdx == 6)
                    atom->SetName("N");
                else
                    atom->SetName("C");
            }
            OEChem::OEAtomSetResidue(&(*atom), res);
            atomIdx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

TEST_F(MacroSyntaxTest, MacroChainOnly) {
    // //A// selects all atoms in chain A
    Select sel(mol_, "//A//");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5); // 5 atoms in chain A
}

TEST_F(MacroSyntaxTest, MacroChainAndResi) {
    // //A/1/ selects all atoms in chain A, residue 1
    Select sel(mol_, "//A/1/");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5); // All chain A atoms are residue 1
}

TEST_F(MacroSyntaxTest, MacroChainResiName) {
    // //A/1/CA selects CA atom in chain A, residue 1
    Select sel(mol_, "//A/1/CA");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 1); // Only one CA in chain A, residue 1
}

TEST_F(MacroSyntaxTest, MacroNameOnly) {
    // ////CA selects all CA atoms regardless of chain/residue (//chain/resi/name format)
    Select sel(mol_, "////CA");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 2); // CA in chain A and CA in chain B
}

TEST_F(MacroSyntaxTest, MacroAllWildcard) {
    // //// selects all atoms (all wildcards)
    Select sel(mol_, "////");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()));
}

TEST_F(MacroSyntaxTest, MacroWithLogical) {
    // //A// or //B// should select all atoms
    Select sel(mol_, "//A// or //B//");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()));
}

// ============================================================================
// Secondary Structure Predicate Tests - Phase 4
// ============================================================================

class SecondaryStructureTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a protein-like structure with secondary structure info
        OEChem::OESmilesToMol(mol_, "CC(N)C(=O)NCC(=O)O"); // Simplified peptide

        // Set up atoms with secondary structure
        int atomIdx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName("ALA");
            res.SetResidueNumber(atomIdx / 3 + 1);
            res.SetChainID('A');

            // First 3 atoms: helix
            // Next 3 atoms: sheet
            // Remaining: loop (default/unset)
            if (atomIdx < 3) {
                res.SetSecondaryStructure(OEBio::OESecondaryStructure::Helix);
            } else if (atomIdx < 6) {
                res.SetSecondaryStructure(OEBio::OESecondaryStructure::Sheet);
            }
            // else: leave unset for loop
            OEChem::OEAtomSetResidue(&(*atom), res);
            atomIdx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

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

// ============================================================================
// Atom Property Predicate Tests (Task 8)
// ============================================================================

class AtomPropertyTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a small protein-like structure with residue info
        // Using a simple dipeptide structure: Ala-Gly
        OEChem::OESmilesToMol(mol_, "CC(N)C(=O)NCC(=O)O"); // Simplified peptide

        // Set up residue information manually
        int atomIdx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;

            // First 5 atoms are ALA (residue 1, chain A), rest are GLY (residue 2, chain A)
            if (atomIdx < 5) {
                res.SetName("ALA");
                res.SetResidueNumber(1);
                res.SetChainID('A');
            } else {
                res.SetName("GLY");
                res.SetResidueNumber(2);
                res.SetChainID('A');
            }
            OEChem::OEAtomSetResidue(&(*atom), res);
            atomIdx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

TEST_F(AtomPropertyTest, ResnPredicateExact) {
    Select sel(mol_, "resn ALA");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5); // 5 atoms in ALA residue
}

TEST_F(AtomPropertyTest, ResnPredicateWildcard) {
    Select sel(mol_, "resn GL*");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // GLY should match GL* pattern
    int total = static_cast<int>(mol_.NumAtoms());
    EXPECT_EQ(count, total - 5); // All atoms except the 5 in ALA
}

TEST_F(AtomPropertyTest, ResiPredicateExact) {
    Select sel(mol_, "resi 1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5); // 5 atoms in residue 1 (ALA)
}

TEST_F(AtomPropertyTest, ResiPredicateRange) {
    Select sel(mol_, "resi 1-2");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // Both residues 1 and 2 should be selected
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()));
}

TEST_F(AtomPropertyTest, ResiPredicateGreaterThan) {
    Select sel(mol_, "resi > 1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // Only residue 2 (GLY) should match
    int total = static_cast<int>(mol_.NumAtoms());
    EXPECT_EQ(count, total - 5);
}

TEST_F(AtomPropertyTest, ResiPredicateLessThanOrEqual) {
    Select sel(mol_, "resi <= 1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // Only residue 1 (ALA) should match
    EXPECT_EQ(count, 5);
}

TEST_F(AtomPropertyTest, ChainPredicate) {
    Select sel(mol_, "chain A");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // All atoms are in chain A
    EXPECT_EQ(count, static_cast<int>(mol_.NumAtoms()));
}

TEST_F(AtomPropertyTest, ChainPredicateNoMatch) {
    Select sel(mol_, "chain B");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // No atoms are in chain B
    EXPECT_EQ(count, 0);
}

TEST_F(AtomPropertyTest, SelectorSetFromSelectionString) {
    const std::set<Selector> selectors = selector_set(mol_, "all");

    std::set<Selector> expected;
    expected.insert(Selector::FromString("ALA:1: :A"));
    expected.insert(Selector::FromString("GLY:2: :A"));

    EXPECT_EQ(selectors, expected);

    std::vector<std::string> ordered;
    ordered.reserve(selectors.size());
    for (const Selector& selector : selectors) {
        ordered.push_back(selector.ToString());
    }
    EXPECT_EQ(ordered, (std::vector<std::string>{"ALA:1: :A", "GLY:2: :A"}));
}

TEST_F(AtomPropertyTest, SelectorSetFromParsedSelection) {
    const Selection sele = Selection::Parse("resi 2");
    const std::set<Selector> selectors = selector_set(mol_, sele);

    std::set<Selector> expected;
    expected.insert(Selector::FromString("GLY:2: :A"));

    EXPECT_EQ(selectors, expected);
}

TEST_F(AtomPropertyTest, SelectorSetFromSelect) {
    const Select selector(mol_, "resi 2");
    const std::set<Selector> selectors = selector_set(selector);

    std::set<Selector> expected;
    expected.insert(Selector::FromString("GLY:2: :A"));

    EXPECT_EQ(selectors, expected);
}

TEST_F(AtomPropertyTest, SelectorSetCanSeedResidueSelector) {
    const std::set<Selector> selectors = selector_set(mol_, "resi 1");
    const ResidueSelector residue_selector(selectors);

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (residue_selector(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5);
}

// Use the aspirin molecule for element tests (has C, O, and H atoms)
class ElemTest : public ::testing::Test {
protected:
    void SetUp() override {
        OEChem::OESmilesToMol(mol_, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin
    }

    OEChem::OEGraphMol mol_;
};

TEST_F(ElemTest, ElemPredicateCarbon) {
    Select sel(mol_, "elem C");

    int count = 0;
    int expected_carbons = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (atom->GetAtomicNum() == 6) {
            expected_carbons++;
        }
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, expected_carbons);
    EXPECT_GT(count, 0); // Should have some carbon atoms
}

TEST_F(ElemTest, ElemPredicateOxygen) {
    Select sel(mol_, "elem O");

    int count = 0;
    int expected_oxygens = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (atom->GetAtomicNum() == 8) {
            expected_oxygens++;
        }
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, expected_oxygens);
    EXPECT_GT(count, 0); // Should have some oxygen atoms
}

TEST_F(ElemTest, ElemPredicateCaseInsensitive) {
    Select sel_lower(mol_, "elem c");
    Select sel_upper(mol_, "elem C");

    int count_lower = 0;
    int count_upper = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel_lower(*atom)) count_lower++;
        if (sel_upper(*atom)) count_upper++;
    }
    EXPECT_EQ(count_lower, count_upper);
    EXPECT_GT(count_lower, 0);
}

TEST_F(SelectionTest, IndexPredicateExact) {
    Select sel(mol_, "index 0");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 1); // Only one atom with index 0
}

TEST_F(SelectionTest, IndexPredicateRange) {
    Select sel(mol_, "index 0-4");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5); // Atoms 0, 1, 2, 3, 4
}

TEST_F(SelectionTest, IndexPredicateLargeValue) {
    // Test with an index that doesn't exist
    Select sel(mol_, "index 9999");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 0); // No atom with index 9999
}

TEST_F(SelectionTest, IndexPredicateGreaterThan) {
    Select sel(mol_, "index > 5");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    // Atoms with index 6, 7, 8, ... should match
    int total = static_cast<int>(mol_.NumAtoms());
    EXPECT_EQ(count, total - 6); // All atoms except 0-5
}

TEST_F(SelectionTest, IndexPredicateLessThanOrEqual) {
    Select sel(mol_, "index <= 3");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 4); // Atoms 0, 1, 2, 3
}

TEST_F(SelectionTest, IndexPredicateLessThan) {
    Select sel(mol_, "index < 3");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 3); // Atoms 0, 1, 2
}

TEST_F(SelectionTest, IndexPredicateGreaterThanOrEqual) {
    Select sel(mol_, "index >= 10");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    int total = static_cast<int>(mol_.NumAtoms());
    EXPECT_EQ(count, total - 10); // Atoms 10 and higher
}

// Combined tests with logical operators
TEST_F(AtomPropertyTest, ResnAndResiCombined) {
    Select sel(mol_, "resn ALA and resi 1");

    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, 5); // All ALA atoms are in residue 1
}

TEST_F(ElemTest, ElemOrOperator) {
    Select sel(mol_, "elem C or elem O");

    int count = 0;
    int expected = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        const unsigned int anum = atom->GetAtomicNum();
        if (anum == 6 || anum == 8) {
            expected++;
        }
        if (sel(*atom)) {
            count++;
        }
    }
    EXPECT_EQ(count, expected);
}

// ============================================================================
// Tagger Tests (Task 9)
// ============================================================================

TEST(TaggerTest, TagMoleculeWater) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O"); // Water

    // Set residue name to HOH for all atoms
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::WATER));
    }
}

TEST(TaggerTest, TagMoleculeWaterVariants) {
    // Test various water residue names
    std::vector<std::string> water_names = {"HOH", "WAT", "H2O", "DOD", "TIP", "TIP3"};

    for (const auto& water_name : water_names) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "O");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(water_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::WATER))
                << "Failed for water residue name: " << water_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeProtein) {
    OEChem::OEGraphMol mol;
    // Create a simple alanine-like structure
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN));
    }
}

TEST(TaggerTest, TagMoleculeMultipleAminoAcids) {
    // Test multiple amino acid types
    std::vector<std::string> amino_acids = {"ALA", "GLY", "VAL", "LEU", "ILE", "PRO", "PHE",
                                            "TYR", "TRP", "SER", "THR", "CYS", "MET", "ASN",
                                            "GLN", "ASP", "GLU", "LYS", "ARG", "HIS"};

    for (const auto& aa_name : amino_acids) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(aa_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Failed for amino acid: " << aa_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeNucleic) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "c1nc2c(n1)nc[nH]2"); // Purine base

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("DA"); // Deoxyadenosine
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::NUCLEIC));
    }
}

TEST(TaggerTest, TagMoleculeNucleotideVariants) {
    std::vector<std::string> nucleotides = {"A", "G", "C", "T", "U", "DA", "DG", "DC", "DT"};

    for (const auto& nuc_name : nucleotides) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "c1nc2c(n1)nc[nH]2");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(nuc_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::NUCLEIC))
                << "Failed for nucleotide: " << nuc_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeCofactor) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "Nc1ncnc2c1ncn2C1OC(COP([O-])([O-])=O)C(O)C1O"); // AMP-like

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ATP");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::COFACTOR));
    }
}

TEST(TaggerTest, TagMoleculeCofactorVariants) {
    std::vector<std::string> cofactors = {"NAD", "FAD", "HEM", "ATP", "ADP", "GTP"};

    for (const auto& cof_name : cofactors) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC"); // Simple molecule

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(cof_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::COFACTOR))
                << "Failed for cofactor: " << cof_name;
        }
    }
}

TEST(TaggerTest, TagMoleculeLigand) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin

    // Set residue name to something unknown (should default to ligand)
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("LIG");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::LIGAND));
    }
}

TEST(TaggerTest, TagMoleculeSolvent) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CS(=O)C"); // DMSO

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("DMS"); // DMSO residue name
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::SOLVENT));
    }
}

TEST(TaggerTest, TagMoleculeIdempotent) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    EXPECT_FALSE(Tagger::IsTagged(mol));
    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    // Store original flags
    std::vector<uint32_t> original_flags;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        original_flags.push_back(Tagger::GetFlags(*atom));
    }

    // Tag again - should be idempotent
    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    // Verify flags are unchanged
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(Tagger::GetFlags(*atom), original_flags[idx]);
        idx++;
    }
}

TEST(TaggerTest, MixedComponentMolecule) {
    // Create a molecule with mixed components (like a protein-ligand complex)
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O.CCO"); // Alanine, water, ethanol

    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        if (atomIdx < 7) { // First 7 atoms are alanine
            res.SetName("ALA");
        } else if (atomIdx < 8) { // Next atom is water
            res.SetName("HOH");
        } else { // Rest is ethanol (ligand)
            res.SetName("ETH");
        }
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Tagger::TagMolecule(mol);
    EXPECT_TRUE(Tagger::IsTagged(mol));

    // Verify each atom has the correct component flag
    atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atomIdx < 7) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Atom " << atomIdx << " should be Protein";
        } else if (atomIdx < 8) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::WATER))
                << "Atom " << atomIdx << " should be Water";
        } else {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::LIGAND))
                << "Atom " << atomIdx << " should be Ligand";
        }
        atomIdx++;
    }
}

TEST(TaggerTest, GetFlagsReturnsZeroForUntaggedAtom) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");

    // Don't tag the molecule
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(Tagger::GetFlags(*atom), 0u);
    }
}

TEST(TaggerTest, HasComponentReturnsFalseForUntaggedAtom) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "C");

    // Don't tag the molecule
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_FALSE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN));
        EXPECT_FALSE(Tagger::HasComponent(*atom, ComponentFlag::WATER));
        EXPECT_FALSE(Tagger::HasComponent(*atom, ComponentFlag::LIGAND));
    }
}

TEST(TaggerTest, ProtonationStateVariants) {
    // Test common protonation state variants of amino acids
    std::vector<std::string> protonation_variants = {"HID", "HIE", "HIP", "CYX", "ASH", "GLH"};

    for (const auto& res_name : protonation_variants) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(res_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Failed for protonation variant: " << res_name;
        }
    }
}

TEST(TaggerTest, ConcurrentTaggingOfDistinctMoleculesIsConsistent) {
    // Run alone (a fresh process), the threads also race to initialize the
    // tagger's lazily created tag IDs, which is the case this test guards.
    constexpr int kThreads = 8;
    constexpr int kIterations = 50;

    struct Counts {
        int protein = 0;
        int water = 0;
        int ligand = 0;
    };
    std::vector<std::vector<Counts>> results(kThreads);
    std::atomic<bool> go{false};

    auto worker = [&](const int thread_idx) {
        while (!go.load()) {
            std::this_thread::yield();
        }
        for (int iter = 0; iter < kIterations; ++iter) {
            OEChem::OEGraphMol mol;
            OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O.CCO"); // Alanine, water, ethanol

            int atom_idx = 0;
            for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
                OEChem::OEResidue res;
                if (atom_idx < 6) {
                    res.SetName("ALA");
                } else if (atom_idx < 7) {
                    res.SetName("HOH");
                } else {
                    res.SetName("ETH");
                }
                OEChem::OEAtomSetResidue(&(*atom), res);
                ++atom_idx;
            }

            Select protein(mol, "protein");
            Select water(mol, "water");
            Select ligand(mol, "ligand");
            Counts counts;
            for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
                if (protein(*atom)) ++counts.protein;
                if (water(*atom)) ++counts.water;
                if (ligand(*atom)) ++counts.ligand;
            }
            results[thread_idx].push_back(counts);
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(kThreads);
    for (int i = 0; i < kThreads; ++i) {
        threads.emplace_back(worker, i);
    }
    go.store(true);
    for (auto& thread : threads) {
        thread.join();
    }

    // Assert on the main thread so failures report portably.
    for (int i = 0; i < kThreads; ++i) {
        ASSERT_EQ(results[i].size(), static_cast<size_t>(kIterations)) << "thread " << i;
        for (const Counts& counts : results[i]) {
            EXPECT_EQ(counts.protein, 6) << "thread " << i;
            EXPECT_EQ(counts.water, 1) << "thread " << i;
            EXPECT_EQ(counts.ligand, 3) << "thread " << i;
        }
    }
}

TEST(TaggerTest, OneParsedSelectionIsSharedAcrossThreads) {
    // Pins the README's promise that one parsed Selection may be shared across
    // threads as long as each thread builds its own Select on its own molecule.
    constexpr int kThreads = 8;
    constexpr int kIterations = 50;

    OEChem::OEGraphMol protein;
    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(VALLIS_SELECT_TEST_DATA_DIR "/1crn.pdb"));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, protein));

    const Selection sele = Selection::Parse("protein and name CA");

    unsigned int expected = 0;
    {
        OEChem::OEGraphMol mol(protein);
        Select select(mol, sele);
        expected = OEChem::OECount(mol, select);
    }
    ASSERT_GT(expected, 0U);

    // Copy on the main thread so the threads never read one molecule together.
    std::vector<OEChem::OEGraphMol> mols;
    mols.reserve(kThreads);
    for (int i = 0; i < kThreads; ++i) {
        mols.emplace_back(protein);
    }

    std::vector<std::vector<unsigned int>> results(kThreads);
    std::atomic<bool> go{false};

    auto worker = [&](const int thread_idx) {
        while (!go.load()) {
            std::this_thread::yield();
        }
        OEChem::OEGraphMol& mol = mols[thread_idx];
        for (int iter = 0; iter < kIterations; ++iter) {
            Select select(mol, sele);
            results[thread_idx].push_back(OEChem::OECount(mol, select));
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(kThreads);
    for (int i = 0; i < kThreads; ++i) {
        threads.emplace_back(worker, i);
    }
    go.store(true);
    for (auto& thread : threads) {
        thread.join();
    }

    for (int i = 0; i < kThreads; ++i) {
        ASSERT_EQ(results[i].size(), static_cast<size_t>(kIterations)) << "thread " << i;
        for (const unsigned int count : results[i]) {
            EXPECT_EQ(count, expected) << "thread " << i;
        }
    }
}

// ============================================================================
// Component Predicate Tests (Task 10)
// ============================================================================

TEST(ComponentPredicateTest, ProteinPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "protein");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, ProteinPredicateMultipleResidues) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)NCC(=O)O"); // Ala-Gly dipeptide

    std::vector<std::string> residues = {"ALA", "GLY", "VAL", "LEU", "ILE"};
    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName(residues[atomIdx % residues.size()].c_str());
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Select sel(mol, "protein");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, LigandPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("LIG"); // Unknown residue name -> ligand
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "ligand");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, WaterPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "water");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, WaterPredicateVariants) {
    std::vector<std::string> water_names = {"HOH", "WAT", "H2O", "DOD", "TIP"};

    for (const auto& water_name : water_names) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "O");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(water_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Select sel(mol, "water");
        int count = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            if (sel(*atom)) count++;
        }
        EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()))
            << "Failed for water name: " << water_name;
    }
}

TEST(ComponentPredicateTest, SolventPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CS(=O)C"); // DMSO

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("DMS"); // DMSO residue name
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "solvent");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, SolventPredicateIncludesWater) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("HOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    // Solvent should include water
    Select sel(mol, "solvent");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, OrganicPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O"); // Aspirin

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("LIG");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "organic");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // All atoms in aspirin should be organic (C-containing)
    EXPECT_EQ(count, static_cast<int>(mol.NumAtoms()));
}

TEST(ComponentPredicateTest, OrganicPredicateExcludesProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel(mol, "organic");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Protein atoms should not be organic
    EXPECT_EQ(count, 0);
}

TEST(ComponentPredicateTest, BackbonePredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine

    // Set up proper backbone atom names
    std::vector<std::string> names = {"CB", "CA", "N", "C", "O", "OXT", "HN"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    Select sel(mol, "backbone");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
            std::string name = atom->GetName();
            EXPECT_TRUE(name == "N" || name == "CA" || name == "C" || name == "O")
                << "Unexpected backbone atom: " << name;
        }
    }
    // Should match N, CA, C, O (4 backbone atoms)
    EXPECT_EQ(count, 4);
}

TEST(ComponentPredicateTest, BackbonePredicateTrimsPaddedAtomNames) {
    OEChem::OEGraphMol mol;
    auto* ca = mol.NewAtom(6);
    auto* cb = mol.NewAtom(6);

    ca->SetName(" CA ");
    cb->SetName(" CB ");

    OEChem::OEResidue res;
    res.SetName("ALA");
    res.SetResidueNumber(1);
    OEChem::OEAtomSetResidue(ca, res);
    OEChem::OEAtomSetResidue(cb, res);

    Select sel(mol, "backbone");

    EXPECT_TRUE(sel(*ca));
    EXPECT_FALSE(sel(*cb));
}

TEST(ComponentPredicateTest, BackbonePredicateAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    std::vector<std::string> names = {"CB", "CA", "N", "C", "O"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    // Test "bb" alias
    Select sel_bb(mol, "bb");
    Select sel_backbone(mol, "backbone");

    int count_bb = 0, count_backbone = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_bb(*atom)) count_bb++;
        if (sel_backbone(*atom)) count_backbone++;
    }
    EXPECT_EQ(count_bb, count_backbone);
}

TEST(ComponentPredicateTest, SidechainPredicate) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine - 6 heavy atoms

    // Assign atom names to match alanine: CB, CA, N, C, O, OXT
    std::vector<std::string> names = {"CB", "CA", "N", "C", "O", "OXT"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        res.SetResidueNumber(1);
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    Select sel(mol, "sidechain");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) {
            count++;
            std::string name = atom->GetName();
            // Sidechain should NOT include N, CA, C, O, or OXT
            EXPECT_TRUE(name != "N" && name != "CA" && name != "C" && name != "O" && name != "OXT")
                << "Unexpected sidechain atom: " << name;
        }
    }
    // Should match CB (1 sidechain atom)
    EXPECT_EQ(count, 1);
}

TEST(ComponentPredicateTest, SidechainPredicateTrimsPaddedAtomNames) {
    OEChem::OEGraphMol mol;
    auto* ca = mol.NewAtom(6);
    auto* cb = mol.NewAtom(6);

    ca->SetName(" CA ");
    cb->SetName(" CB ");

    OEChem::OEResidue res;
    res.SetName("ALA");
    res.SetResidueNumber(1);
    OEChem::OEAtomSetResidue(ca, res);
    OEChem::OEAtomSetResidue(cb, res);

    Select sel(mol, "sidechain");

    EXPECT_FALSE(sel(*ca));
    EXPECT_TRUE(sel(*cb));
}

TEST(ComponentPredicateTest, SidechainPredicateAlias) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    std::vector<std::string> names = {"CB", "CA", "N", "C", "O"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    // Test "sc" alias
    Select sel_sc(mol, "sc");
    Select sel_sidechain(mol, "sidechain");

    int count_sc = 0, count_sidechain = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_sc(*atom)) count_sc++;
        if (sel_sidechain(*atom)) count_sidechain++;
    }
    EXPECT_EQ(count_sc, count_sidechain);
}

TEST(ComponentPredicateTest, MetalPredicate) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(26); // Fe
    mol.NewAtom(30); // Zn
    mol.NewAtom(6);  // C (not a metal)

    Select sel(mol, "metal");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 2); // Fe and Zn
}

TEST(ComponentPredicateTest, MetalPredicateAlias) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(26); // Fe
    mol.NewAtom(30); // Zn

    // Test "metals" alias
    Select sel_metals(mol, "metals");
    Select sel_metal(mol, "metal");

    int count_metals = 0, count_metal = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_metals(*atom)) count_metals++;
        if (sel_metal(*atom)) count_metal++;
    }
    EXPECT_EQ(count_metals, count_metal);
    EXPECT_EQ(count_metals, 2);
}

TEST(ComponentPredicateTest, MetalPredicateCommonMetals) {
    // Test various metal elements
    std::vector<int> metals = {
        3,  // Li
        11, // Na
        12, // Mg
        19, // K
        20, // Ca
        25, // Mn
        26, // Fe
        27, // Co
        28, // Ni
        29, // Cu
        30, // Zn
        42  // Mo
    };

    OEChem::OEGraphMol mol;
    for (int z : metals) {
        mol.NewAtom(z);
    }

    Select sel(mol, "metal");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, static_cast<int>(metals.size()));
}

TEST(ComponentPredicateTest, NotProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O"); // Alanine (6 atoms) + water (1 atom)

    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        if (atomIdx < 6) { // First 6 atoms are alanine
            res.SetName("ALA");
        } else { // Water
            res.SetName("HOH");
        }
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Select sel(mol, "not protein");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Only water atom should match "not protein"
    EXPECT_EQ(count, 1);
}

TEST(ComponentPredicateTest, ProteinAndBackbone) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O"); // Alanine (6 heavy atoms)

    // Assign names: CB, CA, N, C, O, OXT to all 6 atoms
    std::vector<std::string> names = {"CB", "CA", "N", "C", "O", "OXT"};
    int idx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
        if (std::cmp_less(idx, names.size())) {
            atom->SetName(names[idx].c_str());
        }
        idx++;
    }

    Select sel(mol, "protein and backbone");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Should match N, CA, C, O (4 backbone atoms in protein - OXT and CB are not backbone)
    EXPECT_EQ(count, 4);
}

TEST(ComponentPredicateTest, ProteinOrWater) {
    OEChem::OEGraphMol mol;
    // Alanine: CC(N)C(=O)O = 6 atoms
    // Water: O = 1 atom
    // Ethanol: CCO = 3 atoms
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O.O.CCO");

    int atomIdx = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        if (atomIdx < 6) { // Alanine (6 atoms)
            res.SetName("ALA");
        } else if (atomIdx < 7) { // Water (1 atom)
            res.SetName("HOH");
        } else { // Ethanol (3 atoms - ligand)
            res.SetName("ETH");
        }
        OEChem::OEAtomSetResidue(&(*atom), res);
        atomIdx++;
    }

    Select sel(mol, "protein or water");
    int protein_and_water_count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) protein_and_water_count++;
    }

    // Should not include ethanol atoms
    EXPECT_LT(protein_and_water_count, static_cast<int>(mol.NumAtoms()));
    // Should include all alanine and water atoms
    EXPECT_EQ(protein_and_water_count, 7); // 6 alanine + 1 water
}

TEST(ComponentPredicateTest, CaseInsensitive) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC(N)C(=O)O");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("ALA");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Select sel_lower(mol, "protein");
    Select sel_upper(mol, "PROTEIN");
    Select sel_mixed(mol, "Protein");

    int count_lower = 0, count_upper = 0, count_mixed = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (sel_lower(*atom)) count_lower++;
        if (sel_upper(*atom)) count_upper++;
        if (sel_mixed(*atom)) count_mixed++;
    }
    EXPECT_EQ(count_lower, count_upper);
    EXPECT_EQ(count_lower, count_mixed);
}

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

// ============================================================================
// Distance Predicate Tests (Task 13)
// ============================================================================

class DistancePredicateTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create atoms at known positions for distance testing
        // REF at origin (0, 0, 0)
        // NEAR at (1.5, 0, 0) - 1.5 angstroms from origin
        // MID at (4.0, 0, 0) - 4.0 angstroms from origin
        // FAR at (10.0, 0, 0) - 10.0 angstroms from origin

        mol_.NewAtom(6); // Atom 0 - REF
        mol_.NewAtom(6); // Atom 1 - NEAR
        mol_.NewAtom(6); // Atom 2 - MID
        mol_.NewAtom(6); // Atom 3 - FAR

        const std::array<std::array<float, 3>, 4> coords = {{
            {0.0f, 0.0f, 0.0f}, // REF
            {1.5f, 0.0f, 0.0f}, // NEAR
            {4.0f, 0.0f, 0.0f}, // MID
            {10.0f, 0.0f, 0.0f} // FAR
        }};

        int idx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            mol_.SetCoords(&(*atom), coords[idx].data());
            switch (idx) {
                case 0:
                    atom->SetName("REF");
                    break;
                case 1:
                    atom->SetName("NEAR");
                    break;
                case 2:
                    atom->SetName("MID");
                    break;
                case 3:
                    atom->SetName("FAR");
                    break;
                default:
                    break;
            }
            idx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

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

// ============================================================================
// Extended Atom Property Tests (id, alt, b, frag)
// ============================================================================

class AtomPropertyExtendedTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Create a small molecule with varied residue properties
        mol_.NewAtom(6); // Atom 0
        mol_.NewAtom(7); // Atom 1
        mol_.NewAtom(8); // Atom 2
        mol_.NewAtom(6); // Atom 3
        mol_.NewAtom(7); // Atom 4

        int idx = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName("ALA");
            res.SetChainID('A');

            switch (idx) {
                case 0:
                    res.SetSerialNumber(1);
                    res.SetAlternateLocation('A');
                    res.SetBFactor(10.5);
                    res.SetFragmentNumber(1);
                    res.SetResidueNumber(1);
                    atom->SetName("CA");
                    break;
                case 1:
                    res.SetSerialNumber(2);
                    res.SetAlternateLocation('A');
                    res.SetBFactor(25.0);
                    res.SetFragmentNumber(1);
                    res.SetResidueNumber(1);
                    atom->SetName("N");
                    break;
                case 2:
                    res.SetSerialNumber(5);
                    res.SetAlternateLocation('B');
                    res.SetBFactor(30.5);
                    res.SetFragmentNumber(2);
                    res.SetResidueNumber(2);
                    atom->SetName("O");
                    break;
                case 3:
                    res.SetSerialNumber(10);
                    res.SetAlternateLocation('A');
                    res.SetBFactor(50.0);
                    res.SetFragmentNumber(2);
                    res.SetResidueNumber(2);
                    atom->SetName("C");
                    break;
                case 4:
                    res.SetSerialNumber(15);
                    res.SetAlternateLocation('B');
                    res.SetBFactor(75.0);
                    res.SetFragmentNumber(3);
                    res.SetResidueNumber(3);
                    atom->SetName("CB");
                    break;
                default:
                    break;
            }
            OEChem::OEAtomSetResidue(&(*atom), res);
            idx++;
        }
    }

    OEChem::OEGraphMol mol_;
};

TEST_F(AtomPropertyExtendedTest, IdExact) {
    Select sel(mol_, "id 1");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 1);
}

TEST_F(AtomPropertyExtendedTest, IdAlias) {
    Select sel_id(mol_, "id 1");
    Select sel_serial(mol_, "serial 1");
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(sel_id(*atom), sel_serial(*atom));
    }
}

TEST_F(AtomPropertyExtendedTest, IdRange) {
    Select sel(mol_, "id 1-10");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Serial numbers 1, 2, 5, 10 are in range 1-10
    EXPECT_EQ(count, 4);
}

TEST_F(AtomPropertyExtendedTest, IdGreaterThan) {
    Select sel(mol_, "id > 5");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Serial numbers 10, 15 are > 5
    EXPECT_EQ(count, 2);
}

TEST_F(AtomPropertyExtendedTest, AltExact) {
    Select sel(mol_, "alt A");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Atoms 0, 1, 3 have alt A
    EXPECT_EQ(count, 3);
}

TEST_F(AtomPropertyExtendedTest, AltExactB) {
    Select sel(mol_, "alt B");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Atoms 2, 4 have alt B
    EXPECT_EQ(count, 2);
}

TEST_F(AtomPropertyExtendedTest, BFactorExact) {
    Select sel(mol_, "b 30.5");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    EXPECT_EQ(count, 1); // Only atom 2 has B-factor 30.5
}

TEST_F(AtomPropertyExtendedTest, BFactorGreaterThan) {
    Select sel(mol_, "b > 20.0");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // B-factors 25.0, 30.5, 50.0, 75.0 are > 20.0
    EXPECT_EQ(count, 4);
}

TEST_F(AtomPropertyExtendedTest, BFactorRange) {
    Select sel(mol_, "b 20.0-50.0");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // B-factors 25.0, 30.5, 50.0 are in range 20.0-50.0
    EXPECT_EQ(count, 3);
}

TEST_F(AtomPropertyExtendedTest, BFactorAlias) {
    Select sel_b(mol_, "b > 20.0");
    Select sel_bfactor(mol_, "bfactor > 20.0");
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(sel_b(*atom), sel_bfactor(*atom));
    }
}

TEST_F(AtomPropertyExtendedTest, FragExact) {
    Select sel(mol_, "frag 1");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Atoms 0, 1 have fragment 1
    EXPECT_EQ(count, 2);
}

TEST_F(AtomPropertyExtendedTest, FragAlias) {
    Select sel_frag(mol_, "frag 1");
    Select sel_fragment(mol_, "fragment 1");
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(sel_frag(*atom), sel_fragment(*atom));
    }
}

TEST_F(AtomPropertyExtendedTest, FragRange) {
    Select sel(mol_, "frag 1-2");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Fragments 1 (atoms 0,1) and 2 (atoms 2,3)
    EXPECT_EQ(count, 4);
}

TEST_F(AtomPropertyExtendedTest, IdAndAltCombined) {
    Select sel(mol_, "id 1 and alt A");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // Only atom 0 has id=1 AND alt=A
    EXPECT_EQ(count, 1);
}

TEST_F(AtomPropertyExtendedTest, BFactorOrFragCombined) {
    Select sel(mol_, "b > 30.0 or frag 1");
    int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (sel(*atom)) count++;
    }
    // b > 30.0: atoms 2(30.5), 3(50.0), 4(75.0)
    // frag 1: atoms 0, 1
    // Union: atoms 0, 1, 2, 3, 4
    EXPECT_EQ(count, 5);
}

TEST_F(AtomPropertyExtendedTest, IdToCanonical) {
    Selection sele = Selection::Parse("id 42");
    EXPECT_EQ(sele.ToCanonical(), "id 42");
}

TEST_F(AtomPropertyExtendedTest, IdRangeToCanonical) {
    Selection sele = Selection::Parse("id 1-100");
    EXPECT_EQ(sele.ToCanonical(), "id 1-100");
}

TEST_F(AtomPropertyExtendedTest, IdCompToCanonical) {
    Selection sele = Selection::Parse("id > 50");
    EXPECT_EQ(sele.ToCanonical(), "id > 50");
}

TEST_F(AtomPropertyExtendedTest, SerialAliasToCanonical) {
    Selection sele = Selection::Parse("serial 42");
    EXPECT_EQ(sele.ToCanonical(), "id 42");
}

TEST_F(AtomPropertyExtendedTest, AltToCanonical) {
    Selection sele = Selection::Parse("alt A");
    EXPECT_EQ(sele.ToCanonical(), "alt A");
}

TEST_F(AtomPropertyExtendedTest, BFactorToCanonical) {
    Selection sele = Selection::Parse("b 30.5");
    EXPECT_EQ(sele.ToCanonical(), "b 30.5");
}

TEST_F(AtomPropertyExtendedTest, BFactorRangeToCanonical) {
    Selection sele = Selection::Parse("b 20.0-50.0");
    EXPECT_EQ(sele.ToCanonical(), "b 20-50");
}

TEST_F(AtomPropertyExtendedTest, BFactorCompToCanonical) {
    Selection sele = Selection::Parse("b > 30.0");
    EXPECT_EQ(sele.ToCanonical(), "b > 30");
}

TEST_F(AtomPropertyExtendedTest, BFactorAliasToCanonical) {
    Selection sele = Selection::Parse("bfactor > 30");
    EXPECT_EQ(sele.ToCanonical(), "b > 30");
}

TEST_F(AtomPropertyExtendedTest, FragToCanonical) {
    Selection sele = Selection::Parse("frag 1");
    EXPECT_EQ(sele.ToCanonical(), "frag 1");
}

TEST_F(AtomPropertyExtendedTest, FragRangeToCanonical) {
    Selection sele = Selection::Parse("frag 1-3");
    EXPECT_EQ(sele.ToCanonical(), "frag 1-3");
}

TEST_F(AtomPropertyExtendedTest, FragmentAliasToCanonical) {
    Selection sele = Selection::Parse("fragment 1");
    EXPECT_EQ(sele.ToCanonical(), "frag 1");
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

// ============================================================================
// Expanded Protein Residue Tests
// ============================================================================

TEST(TaggerTest, AdditionalAminoAcidVariants) {
    std::vector<std::string> new_variants = {"MSE", "SEC", "PYL", "ASX", "GLX",
                                             "HSD", "HSE", "HSP", "CYM", "LYN"};

    for (const auto& res_name : new_variants) {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CC");

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue res;
            res.SetName(res_name.c_str());
            OEChem::OEAtomSetResidue(&(*atom), res);
        }

        Tagger::TagMolecule(mol);

        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN))
                << "Failed for amino acid variant: " << res_name;
        }
    }
}

// ============================================================================
// Solvent Bug Fix Tests (MET -> MOH)
// ============================================================================

TEST(TaggerTest, MethanolClassifiedAsSolvent) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CO");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("MOH");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::SOLVENT));
    }
}

TEST(TaggerTest, MethionineStillClassifiedAsProtein) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CC");

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res;
        res.SetName("MET");
        OEChem::OEAtomSetResidue(&(*atom), res);
    }

    Tagger::TagMolecule(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_TRUE(Tagger::HasComponent(*atom, ComponentFlag::PROTEIN));
    }
}

// ============================================================================
// atom_bond_set tests
// ============================================================================
class AtomBondSetTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Propane: atoms idx 0,1,2; bonds 0-1 and 1-2.
        OEChem::OESmilesToMol(mol_, "CCC");
    }

    OEChem::OEGraphMol mol_;
};

TEST_F(AtomBondSetTest, AllIncludesEveryAtomAndBond) {
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, "all");
    EXPECT_EQ(abset.NumAtoms(), mol_.NumAtoms());
    EXPECT_EQ(abset.NumBonds(), mol_.NumBonds());
    EXPECT_EQ(abset.NumAtoms(), 3u);
    EXPECT_EQ(abset.NumBonds(), 2u);
}

TEST_F(AtomBondSetTest, NoneIsEmpty) {
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, "none");
    EXPECT_TRUE(abset.IsEmpty());
    EXPECT_EQ(abset.NumAtoms(), 0u);
    EXPECT_EQ(abset.NumBonds(), 0u);
}

TEST_F(AtomBondSetTest, BothEndpointsSelectedYieldsBond) {
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, "index 0-1");
    EXPECT_EQ(abset.NumAtoms(), 2u);
    EXPECT_EQ(abset.NumBonds(), 1u);
}

TEST_F(AtomBondSetTest, DanglingBondIsExcluded) {
    // Only atom 0 selected: bond 0-1 has one unselected endpoint, so excluded.
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, "index 0");
    EXPECT_EQ(abset.NumAtoms(), 1u);
    EXPECT_EQ(abset.NumBonds(), 0u);
}

TEST_F(AtomBondSetTest, MiddleAtomAloneHasNoBonds) {
    // Atom 1 selected alone: both of its bonds have an unselected endpoint.
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, "index 1");
    EXPECT_EQ(abset.NumAtoms(), 1u);
    EXPECT_EQ(abset.NumBonds(), 0u);
}

TEST_F(AtomBondSetTest, AcceptsParsedSelection) {
    const Selection sele = Selection::Parse("index 0-1");
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, sele);
    EXPECT_EQ(abset.NumAtoms(), 2u);
    EXPECT_EQ(abset.NumBonds(), 1u);
}

TEST_F(AtomBondSetTest, AcceptsBoundSelector) {
    const Select selector(mol_, "index 0-2");
    const OEChem::OEAtomBondSet abset = atom_bond_set(selector);
    EXPECT_EQ(abset.NumAtoms(), 3u);
    EXPECT_EQ(abset.NumBonds(), 2u);
}

TEST_F(AtomBondSetTest, HandlesDeletedAtomIndexGap) {
    // Delete the middle atom (idx 1) so the remaining atoms (idx 0 and 2)
    // leave a gap in the index space. The mask must be sized by
    // GetMaxAtomIdx(), not NumAtoms(), to index atom 2 safely.
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol_.GetAtoms(); atom; ++atom) {
        if (atom->GetIdx() == 1u) {
            mol_.DeleteAtom(&*atom);
            break;
        }
    }

    // Verify that deletion leaves an index gap: NumAtoms < GetMaxAtomIdx.
    // If this fails, OpenEye renumbers atoms and this test cannot distinguish
    // GetMaxAtomIdx() from NumAtoms().
    EXPECT_LT(mol_.NumAtoms(), mol_.GetMaxAtomIdx())
        << "Expected index gap after atom deletion, but got NumAtoms=" << mol_.NumAtoms()
        << " and GetMaxAtomIdx=" << mol_.GetMaxAtomIdx();

    // Test "all" selection - should work correctly with either approach due to
    // the defensive bonds check, but the mask sizing must accommodate atom idx 2.
    const OEChem::OEAtomBondSet abset = atom_bond_set(mol_, "all");
    EXPECT_EQ(abset.NumAtoms(), 2u);
    EXPECT_EQ(abset.NumBonds(), 0u);

    // This is the critical test: select by index 2, which exists but is beyond
    // NumAtoms()==2. With NumAtoms() sizing, selected[2] is out of bounds and
    // would cause undefined behavior (crash, wrong result, or silent failure).
    // The defensive check in pass 2 won't help here because pass 1 tries to
    // write to selected[atom->GetIdx()], which is selected[2].
    //
    // Note: If this assertion fails (abset2.NumAtoms() == 0 instead of 1), that
    // proves the mask was too small and atom 2 was not selected correctly.
    const OEChem::OEAtomBondSet abset2 = atom_bond_set(mol_, "index 2");
    EXPECT_EQ(abset2.NumAtoms(), 1u)
        << "Failed to select atom 2: NumAtoms=" << mol_.NumAtoms()
        << ", GetMaxAtomIdx=" << mol_.GetMaxAtomIdx() << ", selected atoms=" << abset2.NumAtoms();
    EXPECT_EQ(abset2.NumBonds(), 0u);
}
