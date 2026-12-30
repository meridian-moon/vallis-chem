// tests/cpp/select/test_selection_core.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>

#include <string>

#include "select_test_support.h"

using namespace vallis::chem::select;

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

TEST(ChainSelection, SlashForm) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "AA", "A-2", "1", "A B", ""});
    EXPECT_EQ(selected_atoms(mol, "//A-2/1/CA"), (std::vector<std::string>{"A-2/CA"}));
    EXPECT_EQ(selected_atoms(mol, "//A/1/CA"), (std::vector<std::string>{"A/CA"}));
    EXPECT_EQ(selected_atoms(mol, "//1/1/CA"), (std::vector<std::string>{"1/CA"}));
    EXPECT_EQ(selected_atoms(mol, "//AA//"), (std::vector<std::string>{"AA/N", "AA/CA"}));
    EXPECT_EQ(selected_atoms(mol, "//\"A B\"/1/CA"), (std::vector<std::string>{"A B/CA"}));
}

TEST(ChainSelection, SlashFormTellsABlankChainFromAnOmittedOne) {
    OEChem::OEGraphMol mol = chains_molecule({"A", ""});
    EXPECT_EQ(selected_atoms(mol, "//\"\"/1/CA"), (std::vector<std::string>{"/CA"}));
    EXPECT_EQ(selected_atoms(mol, "///1/CA"), (std::vector<std::string>{"A/CA", "/CA"}));
    // An omitted chain after a named one is still any chain.
    EXPECT_EQ(selected_atoms(mol, "//A/1/N or ///1/CA"),
              (std::vector<std::string>{"A/N", "A/CA", "/CA"}));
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
