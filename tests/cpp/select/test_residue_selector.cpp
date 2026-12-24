// Tests for Selector's text format and wildcards, ResidueSelector, and full chain ids.
#include "select_test_support.h"

#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void read_multichain(OEChem::OEMolBase& mol) {
    const std::string path =
        std::string(VALLIS_SELECT_TEST_DATA_DIR) + "/mmcif/1crn_multichain.cif";
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

OEChem::OEAtomBase* add_atom(OEChem::OEMolBase& mol, const std::string& name, int number,
                             const std::string& chain, char insertion_code = ' ') {
    OEChem::OEAtomBase* atom = mol.NewAtom(OEChem::OEElemNo::C);
    OEChem::OEResidue residue;
    residue.SetName(name);
    residue.SetResidueNumber(number);
    residue.SetExtChainID(chain);
    residue.SetInsertCode(insertion_code);
    OEChem::OEAtomSetResidue(atom, residue);
    return atom;
}

/// The selectors of a set as text, in selector order.
std::vector<std::string> texts(const std::set<Selector>& selectors) {
    std::vector<std::string> result;
    result.reserve(selectors.size());
    for (const Selector& selector : selectors) {
        result.push_back(selector.ToString());
    }
    return result;
}

} // namespace

TEST(SelectorWildcards, ExactTextIsUnchanged) {
    auto s = Selector::FromString("ALA:123: :A");
    EXPECT_EQ(s, Selector("ALA", 123, "A"));
    EXPECT_FALSE(s.any_residue_number);
    EXPECT_EQ(s.ToString(), "ALA:123: :A");
    EXPECT_TRUE(s.Matches(Selector("ALA", 123, "A")));
    EXPECT_FALSE(s.Matches(Selector("ALA", 123, "A", "B"))); // a space means no insertion code
}

TEST(SelectorWildcards, EmptyFieldsMatchAnything) {
    auto n = Selector::FromString(":300::");
    EXPECT_TRUE(n.Matches(Selector("ARG", 300, "A")));
    EXPECT_TRUE(n.Matches(Selector("LYS", 300, "B", "A")));
    EXPECT_FALSE(n.Matches(Selector("ARG", 301, "A")));
    auto c = Selector::FromString(":::AB");
    EXPECT_TRUE(c.any_residue_number);
    EXPECT_EQ(c.residue_number, 0);
    EXPECT_TRUE(c.Matches(Selector("GLY", -5, "AB")));
    EXPECT_FALSE(c.Matches(Selector("GLY", -5, "A")));
    EXPECT_EQ(Selector::FromString("ARG: 300 : :A").residue_number, 300);
}

TEST(SelectorWildcards, FieldsAreTrimmed) {
    EXPECT_EQ(Selector::FromString(" ALA : 1 : B : A "), Selector("ALA", 1, "A", "B"));
    // A blank NUMBER field is a wildcard; blank NAME, ICODE and CHAIN fields are one space.
    const auto blank = Selector::FromString("  : \t:  :\t ");
    EXPECT_EQ(blank.name, " ");
    EXPECT_TRUE(blank.any_residue_number);
    EXPECT_EQ(blank.insert_code, " ");
    EXPECT_EQ(blank.chain, " ");
}

TEST(SelectorWildcards, RoundTrip) {
    for (const std::string text :
         {":300::", ":::AB", "ARG:::", "ALA:1: : ", ":::", "::B:", "ALA:-5:C:AB"}) {
        EXPECT_EQ(Selector::FromString(text).ToString(), text);
    }
}

TEST(SelectorWildcards, EqualityStaysExact) {
    EXPECT_NE(Selector::FromString(":300::"), Selector("ARG", 300, "A"));
    const auto any = Selector::FromString("ARG:: :A");
    const auto zero = Selector::FromString("ARG:0: :A");
    EXPECT_NE(any, zero);
    EXPECT_NE(any < zero, zero < any);
    EXPECT_EQ((std::set<Selector>{any, zero, any}).size(), 2U);
}

TEST(SelectorWildcards, BadTextThrows) {
    for (const std::string text : {"ARG:300:A", "ARG:x: :A", "A:1: :B:C", "", "ARG:300: :A:"}) {
        EXPECT_THROW(Selector::FromString(text), SelectionError) << text;
    }
}

TEST(SelectorWildcards, NamesAreComparedTrimmedAndCaseSensitively) {
    EXPECT_TRUE(Selector("DA", 1, "A").Matches(Selector(" DA", 1, "A")));
    EXPECT_TRUE(Selector(" DA ", 1, "A").Matches(Selector("DA", 1, "A")));
    EXPECT_FALSE(Selector("DA", 1, "A").Matches(Selector("da", 1, "A")));
    EXPECT_FALSE(Selector("DA", 1, "A", "B").Matches(Selector("DA", 1, "A", "b")));
}

TEST(SelectorWildcards, OnlyTheSelectorsOwnFieldsAreWildcards) {
    const Selector exact("ALA", 1, "A");
    EXPECT_FALSE(exact.Matches(Selector("", 1, "A")));
    EXPECT_FALSE(exact.Matches(Selector("ALA", 1, "")));
    EXPECT_FALSE(exact.Matches(Selector("ALA", 1, "A", "")));
    EXPECT_FALSE(exact.Matches(Selector::FromString("ALA:: :A")));
    // An empty name of the selector's own is a wildcard; spaces are not.
    EXPECT_TRUE(Selector("", 1, "A").Matches(exact));
    EXPECT_FALSE(Selector("   ", 1, "A").Matches(exact));
    // So are the empty chain and name of a default-constructed selector.
    Selector built;
    built.residue_number = 1;
    EXPECT_TRUE(built.Matches(exact));
    EXPECT_FALSE(built.Matches(Selector("ALA", 1, "A", "B")));
    built.insert_code.clear();
    EXPECT_TRUE(built.Matches(Selector("ALA", 1, "A", "B")));
}

TEST(SelectorBlankNames, ASpaceMatchesOnlyABlankName) {
    for (const std::string wanted : {" ", "   ", "\t"}) {
        const Selector blank(wanted, 1, "A");
        for (const std::string name : {"", " ", "   "}) {
            EXPECT_TRUE(blank.Matches(Selector(name, 1, "A")));
        }
        EXPECT_FALSE(blank.Matches(Selector("ALA", 1, "A")));
        EXPECT_FALSE(blank.Matches(Selector(" ", 2, "A")));
    }
    EXPECT_FALSE(Selector("ALA", 1, "A").Matches(Selector(" ", 1, "A")));
    EXPECT_TRUE(Selector("", 1, "A").Matches(Selector(" ", 1, "A")));
}

TEST(SelectorBlankNames, TextRoundTrips) {
    const auto blank = Selector::FromString(" :1: :A");
    EXPECT_EQ(blank, Selector(" ", 1, "A"));
    EXPECT_NE(blank, Selector::FromString(":1: :A"));
    EXPECT_EQ(Selector::FromString(" \t :1: :A"), blank);
    for (const std::string text : {" :1: :A", " :0: : ", " :::", " ::B:"}) {
        EXPECT_EQ(Selector::FromString(text).ToString(), text);
    }
}

TEST(SelectorBlankNames, FromResidueWritesOneSpace) {
    OEChem::OEGraphMol mol;
    for (const std::string name : {"", " ", "   "}) {
        const Selector selector = Selector::FromAtom(*add_atom(mol, name, 1, "A"));
        EXPECT_EQ(selector.name, " ");
        EXPECT_EQ(selector.ToString(), " :1: :A");
        EXPECT_EQ(Selector::FromString(selector.ToString()), selector);
    }
}

TEST(SelectorBlankNames, AListCannotHoldABlankName) {
    // The spaces before a selector in a list are dropped, so its name is a wildcard.
    EXPECT_EQ(parse_selector_set(" :300::"), std::set<Selector>{Selector::FromString(":300::")});
    EXPECT_EQ(texts(parse_selector_set("ALA:1: :A, :300::")),
              (std::vector<std::string>{":300::", "ALA:1: :A"}));
}

TEST(SelectorSetText, BlankChainsSurviveInAList) {
    using Texts = std::vector<std::string>;
    EXPECT_EQ(texts(parse_selector_set("ALA:1: : ,GLY:2: :A")), (Texts{"ALA:1: : ", "GLY:2: :A"}));
    EXPECT_EQ(texts(parse_selector_set("GLY:2: :A,ALA:1: : ")), (Texts{"ALA:1: : ", "GLY:2: :A"}));
    EXPECT_EQ(texts(parse_selector_set("GLY:2: :A;ALA:1: : &SER:3: :B")),
              (Texts{"ALA:1: : ", "GLY:2: :A", "SER:3: :B"}));
    EXPECT_EQ(texts(parse_selector_set("ALA:1: : ")), Texts{"ALA:1: : "});
    EXPECT_EQ(texts(parse_selector_set("ALA:1: : \r\nGLY:2: : \r\n")),
              (Texts{"ALA:1: : ", "GLY:2: : "}));
    // An empty chain stays a wildcard whatever the line ends are.
    EXPECT_EQ(texts(parse_selector_set("ALA:1: :\r\nGLY:2: :\r\n")),
              (Texts{"ALA:1: :", "GLY:2: :"}));
}

TEST(SelectorSetText, WhitespaceAroundSelectorsIsDropped) {
    const std::set<Selector> expected{Selector("ALA", 1, "A"), Selector("GLY", 2, "A")};
    EXPECT_EQ(parse_selector_set("  ALA:1: :A , \r\n GLY:2: :A \r\n\r\n"), expected);
    EXPECT_EQ(parse_selector_set("ALA:1: :A\r ,GLY:2: :A"), expected);
    EXPECT_TRUE(parse_selector_set(" \r\n , ").empty());
}

TEST(ResidueSelectorMatching, ExactSelectorsAgreeWithMatches) {
    OEChem::OEGraphMol mol;
    add_atom(mol, " DA", 1, "A");
    add_atom(mol, "DA", 1, "A");
    add_atom(mol, "DA", 1, "A", 'B');
    add_atom(mol, "DC", 1, "A");
    add_atom(mol, "da", 1, "A");
    add_atom(mol, "DA", 2, "A");
    add_atom(mol, "DA", 1, "AB");
    add_atom(mol, "DA", 1, "");
    add_atom(mol, "", 1, "A");
    for (const Selector& selector :
         {Selector("DA", 1, "A"), Selector(" DA ", 1, "A"), Selector("DA", 1, "A", "B"),
          Selector("DA", 1, " "), Selector("  ", 1, "A"), Selector("DA", 1, "")}) {
        const ResidueSelector predicate(std::set<Selector>{selector});
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            EXPECT_EQ(predicate(*atom), selector.Matches(Selector::FromAtom(*atom)))
                << selector.ToString() << " on atom " << atom->GetIdx();
        }
    }
}

TEST(ResidueSelectorMatching, BlankNamesAgreeWithMatches) {
    OEChem::OEGraphMol mol;
    const auto* named = add_atom(mol, "ALA", 1, "A");
    const auto* empty = add_atom(mol, "", 1, "A");
    const auto* spaces = add_atom(mol, "   ", 1, "A");
    // A blank name takes the lookup in the first two selectors and Matches in the third.
    for (const Selector& selector : {Selector(" ", 1, "A"), Selector("   ", 1, "A"),
                                     Selector(" ", 1, ""), Selector("", 1, "A")}) {
        const ResidueSelector predicate(std::set<Selector>{selector});
        for (const auto* atom : {named, empty, spaces}) {
            EXPECT_EQ(predicate(*atom), selector.Matches(Selector::FromAtom(*atom)))
                << selector.ToString() << " on atom " << atom->GetIdx();
        }
        EXPECT_TRUE(predicate(*empty));
        EXPECT_TRUE(predicate(*spaces));
        EXPECT_EQ(predicate(*named), selector.name.empty());
    }
}

TEST(ResidueSelectorMatching, ExactAndWildcardSelectorsCombine) {
    OEChem::OEGraphMol mol;
    const auto* ala = add_atom(mol, "ALA", 1, "A");
    const auto* gly = add_atom(mol, "GLY", 2, "A");
    const auto* ser = add_atom(mol, "SER", 2, "B", 'C');
    const auto* thr = add_atom(mol, "THR", 3, "B");
    const ResidueSelector predicate("ALA:1: :A,:2::");
    // OEChem keeps a copy of a predicate, which must carry both kinds of selector.
    const std::unique_ptr<OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>> copy(
        predicate.CreateCopy());
    for (const auto* atom : {ala, gly, ser}) {
        EXPECT_TRUE(predicate(*atom));
        EXPECT_TRUE((*copy)(*atom));
    }
    EXPECT_FALSE(predicate(*thr));
    EXPECT_FALSE((*copy)(*thr));
    EXPECT_FALSE(ResidueSelector("")(*ala));
    EXPECT_TRUE(ResidueSelector(":::")(*thr));
}

TEST(SelectorChains, MultiCharacterChainsStayApart) {
    OEChem::OEGraphMol mol;
    read_multichain(mol);
    const ResidueSelector in_first_chain(":::AA");
    std::set<std::string> chains;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const Selector selector = Selector::FromAtom(*atom);
        chains.insert(selector.chain);
        EXPECT_EQ(in_first_chain(*atom), selector.residue_number <= 20);
    }
    EXPECT_EQ(chains, (std::set<std::string>{"AA", "AB"}));
}

TEST(SelectorChains, TextOutputsCarryTheFullChain) {
    OEChem::OEGraphMol mol;
    const auto* atom = add_atom(mol, "ALA", 1, "AB");
    EXPECT_EQ(Selector::FromAtom(*atom).ToString(), "ALA:1: :AB");
    EXPECT_EQ(get_selector_string(*atom), "ALA:1: :AB");
    EXPECT_EQ(str_selector_set(mol, "all"), std::set<std::string>{"ALA:1: :AB"});
}

TEST(SelectorChains, BlankChainIsOneSpace) {
    OEChem::OEGraphMol mol;
    for (const std::string chain : {"", " ", "  "}) {
        EXPECT_EQ(Selector::FromAtom(*add_atom(mol, "ALA", 1, chain)).chain, " ");
    }
    EXPECT_EQ(Selector::FromAtom(*add_atom(mol, "ALA", 1, " B ")).chain, "B");
}

TEST(SelectorChains, FromResidueKeepsTheRestAsRead) {
    OEChem::OEGraphMol mol;
    const Selector selector = Selector::FromAtom(*add_atom(mol, " DA", 1, "A", 'b'));
    EXPECT_EQ(selector.name, " DA");
    EXPECT_EQ(selector.insert_code, "b");
    EXPECT_FALSE(selector.any_residue_number);
}
