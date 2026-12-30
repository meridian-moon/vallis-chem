// tests/cpp/select/test_atom_property.cpp
#include <gtest/gtest.h>

#include <oechem.h>
#include <vallis/chem/select.h>
#include <vallis/chem/select/detail/predicates/atom_property_predicates.h>

#include <set>
#include <string>
#include <vector>

#include "select_test_support.h"

using namespace vallis::chem::select;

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

TEST(ChainSelection, WholeId) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "AA", "A-2", "1", "a", "B_x"});
    for (const std::string chain : {"A", "AA", "A-2", "1", "a", "B_x"}) {
        const std::vector<std::string> expected = {chain + "/N", chain + "/CA"};
        EXPECT_EQ(selected_atoms(mol, "chain " + chain), expected);
        EXPECT_EQ(selected_atoms(mol, "chain \"" + chain + "\""), expected);
    }
    EXPECT_TRUE(selected_atoms(mol, "chain A-3").empty());
}

TEST(ChainSelection, KeywordsAfterAnId) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "A-2", "and"});
    const std::vector<std::string> only_ca = {"A-2/CA"};
    EXPECT_EQ(selected_atoms(mol, "chain A-2 and name CA"), only_ca);
    EXPECT_EQ(selected_atoms(mol, "(chain A-2) and name CA"), only_ca);
    EXPECT_EQ(selected_atoms(mol, "chain \"A-2\" and name CA"), only_ca);
    EXPECT_EQ(selected_atoms(mol, "not (chain A or chain and)"),
              (std::vector<std::string>{"A-2/N", "A-2/CA"}));
    EXPECT_EQ(selected_atoms(mol, "chain and and name CA"), (std::vector<std::string>{"and/CA"}));
}

TEST(ChainSelection, IdsThatNeedQuotes) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "A B", "-2", "A/1"});
    for (const std::string chain : {"A B", "-2", "A/1"}) {
        EXPECT_EQ(selected_atoms(mol, "chain \"" + chain + "\""),
                  (std::vector<std::string>{chain + "/N", chain + "/CA"}));
        EXPECT_THROW(Selection::Parse("chain " + chain), SelectionError);
    }
    EXPECT_THROW(Selection::Parse("chain \"A"), SelectionError);
    EXPECT_THROW(Selection::Parse("chain \"A\"B\""), SelectionError);
}

TEST(ChainSelection, CanonicalTextParsesBack) {
    const std::vector<std::string> chains = {"A", "A-2", "1", "A B", "-2", "", "\xc3\xa9"};
    OEChem::OEGraphMol mol = chains_molecule(chains);
    for (const std::string& chain : chains) {
        const std::string canonical = Selection::Parse("chain \"" + chain + "\"").ToCanonical();
        EXPECT_EQ(selected_atoms(mol, canonical),
                  (std::vector<std::string>{chain + "/N", chain + "/CA"}))
            << canonical;
    }
    EXPECT_EQ(Selection::Parse("chain \"A-2\"").ToCanonical(), "chain A-2");
    EXPECT_EQ(Selection::Parse("chain \" A \"").ToCanonical(), "chain A");
    EXPECT_EQ(Selection::Parse("chain \"A B\"").ToCanonical(), "chain \"A B\"");
    EXPECT_EQ(Selection::Parse("chain \" \"").ToCanonical(), "chain \"\"");
}

// No selection text can name such an id, but its canonical text must stay the
// same from call to call and differ from that of any other id.
TEST(ChainSelection, CanonicalTextOfAnIdWithAQuotationMark) {
    const detail::ChainPredicate predicate("A\"B");
    EXPECT_EQ(predicate.ToCanonical(), "chain \"A\"B\"");
    EXPECT_NE(predicate.ToCanonical(), detail::ChainPredicate("AB").ToCanonical());
}

TEST(ChainSelection, BlankChain) {
    OEChem::OEGraphMol mol = chains_molecule({"A", "", " "});
    OEChem::OEAtomBase* without_residue = mol.NewAtom(8);
    without_residue->SetName("O");
    const std::vector<std::string> blank = {"/N", "/CA", " /N", " /CA", " /O"};
    EXPECT_EQ(selected_atoms(mol, "chain \"\""), blank);
    EXPECT_EQ(selected_atoms(mol, "chain \" \""), blank);
}

TEST(ChainSelection, IdsAreTrimmed) {
    OEChem::OEGraphMol mol = chains_molecule({" A ", "B"});
    const std::vector<std::string> expected = {" A /N", " A /CA"};
    EXPECT_EQ(selected_atoms(mol, "chain A"), expected);
    EXPECT_EQ(selected_atoms(mol, "chain \" A\""), expected);
}

// OEResidue keeps a one-character and an extended id. SetChainID sets both, so
// a molecule built with it alone can be selected by chain.
TEST(ChainSelection, OneCharacterIdSetByHand) {
    OEChem::OEGraphMol mol = chains_molecule({"A-2"});
    OEChem::OEAtomBase* atom = mol.NewAtom(6);
    atom->SetName("CA");
    OEChem::OEResidue residue;
    residue.SetChainID('A');
    EXPECT_EQ(std::string(residue.GetExtChainID()), "A");
    OEChem::OEAtomSetResidue(atom, residue);
    EXPECT_EQ(selected_atoms(mol, "chain A"), (std::vector<std::string>{"A/CA"}));
}

TEST(ChainSelection, AltStaysOneCharacter) {
    EXPECT_NO_THROW(Selection::Parse("alt A"));
    for (const std::string text : {"alt AB", "alt A-2", "alt 1", "alt \"A\""}) {
        EXPECT_THROW(Selection::Parse(text), SelectionError) << text;
    }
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
