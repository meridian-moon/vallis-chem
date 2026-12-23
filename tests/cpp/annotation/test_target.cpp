#include <gtest/gtest.h>

#include "annotation_test_helpers.h"
#include "vallis/chem/annotation/provenance.h"
#include "vallis/chem/annotation/target.h"

#include <oechem.h>

#include <limits>
#include <stdexcept>

namespace vallis::chem::annotation {

using test::read_test_molecule;

namespace {

// Copy the residue of an atom with a new extended chain id onto a fresh atom.
OEChem::OEResidue residue_with_chain(const OEChem::OEAtomBase& atom, const char* chain) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&atom);
    residue.SetExtChainID(chain);
    return residue;
}

} // namespace

TEST(Provenance, EmptyUntilAFieldIsSet) {
    Provenance p;
    EXPECT_TRUE(p.Empty());
    p.references.push_back({"PubMed", "123", ""});
    EXPECT_FALSE(p.Empty());
    Provenance q = p;
    EXPECT_EQ(p, q);
    q.created_by = "me";
    EXPECT_FALSE(p == q);
}

TEST(Keys, ReadIdentifiersFromAnAtom) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AtomKey k = atom_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    EXPECT_EQ(k.residue.chain, "A");
    EXPECT_EQ(k.residue.number, 1);
    EXPECT_EQ(k.residue.insertion_code, ' ');
    EXPECT_EQ(k.residue.name, "THR");
    EXPECT_EQ(k.atom_name, "N");
    EXPECT_EQ(k.alt_loc, ' ');
}

TEST(Keys, MultiCharacterChainsStayDistinct) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEAtomBase* a = mol.GetAtom(OEChem::OEHasAtomIdx(0));
    OEChem::OEAtomBase* b = mol.GetAtom(OEChem::OEHasAtomIdx(1));
    OEChem::OEAtomSetResidue(a, residue_with_chain(*a, "AA"));
    OEChem::OEAtomSetResidue(b, residue_with_chain(*a, "AB"));
    ResidueKey key_a = residue_key_of(*a);
    ResidueKey key_b = residue_key_of(*b);
    EXPECT_EQ(key_a.chain, "AA");
    EXPECT_FALSE(key_a == key_b);
    EXPECT_NE(std::hash<ResidueKey>{}(key_a), std::hash<ResidueKey>{}(key_b));
}

TEST(Keys, ResidueNameIsNotPartOfIdentity) {
    EXPECT_EQ((ResidueKey{"A", 5, ' ', "ALA", ""}), (ResidueKey{"A", 5, ' ', "GLY", ""}));
    EXPECT_EQ(std::hash<ResidueKey>{}({"A", 5, ' ', "ALA", ""}),
              std::hash<ResidueKey>{}({"A", 5, ' ', "GLY", ""}));
    EXPECT_FALSE(SameName({"A", 5, ' ', "ALA", ""}, {"A", 5, ' ', "GLY", ""}));
    EXPECT_TRUE(SameName({"A", 5, ' ', "", ""}, {"A", 5, ' ', "GLY", ""}));
}

TEST(Keys, AtomKeysOrderByResidueThenAtom) {
    AtomKey a{{"A", 1, ' ', "", ""}, "CA", ' '};
    AtomKey b{{"A", 1, ' ', "", ""}, "CB", ' '};
    AtomKey c{{"A", 2, ' ', "", ""}, "CA", ' '};
    EXPECT_LT(a, b);
    EXPECT_LT(b, c);
    EXPECT_FALSE(c < a);
}

TEST(Keys, SdfAtomHasEmptyChainAndNumberZero) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    ResidueKey k = residue_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    EXPECT_EQ(k.chain, "");
    EXPECT_EQ(k.number, 0);
    EXPECT_EQ(k.insertion_code, ' ');
    EXPECT_EQ(k.name, "");
}

TEST(Keys, PdbAtomKeepsItsResidue) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    ResidueKey k = residue_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    EXPECT_EQ(k.chain, "A");
    EXPECT_EQ(k.number, 1);
    EXPECT_EQ(k.name, "THR");
}

TEST(Keys, AtomWithoutResidueInPdbMoleculeHasEmptyKey) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEAtomBase* added = mol.NewAtom(OEChem::OEElemNo::C);
    ResidueKey k = residue_key_of(*added);
    EXPECT_EQ(k.chain, "");
    EXPECT_EQ(k.number, 0);
    EXPECT_EQ(k.insertion_code, ' ');
    EXPECT_EQ(k.name, "");
    EXPECT_EQ(atom_key_of(*added).alt_loc, ' ');
    ResidueKey original = residue_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    EXPECT_EQ(original.chain, "A");
    EXPECT_EQ(original.number, 1);
    EXPECT_EQ(original.name, "THR");
}

TEST(Targets, ResidueOrderPutsInsertionCodesBetweenNumbers) {
    EXPECT_LT(residue_order(52, ' '), residue_order(52, 'A'));
    EXPECT_LT(residue_order(52, 'B'), residue_order(53, ' '));
    EXPECT_EQ(residue_order(52, 'b'), residue_order(52, 'B'));
}

TEST(Targets, ResidueRangeMustNotEndBeforeItBegins) {
    EXPECT_NO_THROW(Target::ResidueRange("A", 52, ' ', 52, 'A', ROLE_SUBJECT).Check());
    EXPECT_THROW(Target::ResidueRange("A", 52, 'A', 52, ' ', ROLE_SUBJECT).Check(),
                 std::invalid_argument);
}

TEST(Targets, EmptyReferenceRangeMarksAnInsertionPoint) {
    EXPECT_NO_THROW(Target::ReferenceRange("UniProtKB:P1", 11, 10, ROLE_SUBJECT).Check());
    EXPECT_THROW(Target::ReferenceRange("UniProtKB:P1", 12, 10, ROLE_SUBJECT).Check(),
                 std::invalid_argument);
    EXPECT_THROW(Target::ReferenceRange("", 1, 2, ROLE_SUBJECT).Check(), std::invalid_argument);
    EXPECT_THROW(Target::ReferenceRange("UniProtKB:P1", 0, 0, ROLE_SUBJECT).Check(),
                 std::invalid_argument);
    EXPECT_THROW(Target::ReferenceRange("UniProtKB:P1", -1, 2, ROLE_SUBJECT).Check(),
                 std::invalid_argument);
    EXPECT_NO_THROW(Target::ReferenceRange("UniProtKB:P1", 1, 0, ROLE_SUBJECT).Check());
}

TEST(Targets, ReferenceRangeMayEndAtTheLargestPosition) {
    const int last = std::numeric_limits<int>::max();
    EXPECT_NO_THROW(Target::ReferenceRange("UniProtKB:P1", 1, last, ROLE_SUBJECT).Check());
    EXPECT_NO_THROW(Target::ReferenceRange("UniProtKB:P1", last, last, ROLE_SUBJECT).Check());
}

TEST(Targets, AtomNameNeedsAOnePositionRange) {
    Target t = Target::ReferenceRange("r", 5, 6, ROLE_SUBJECT);
    t.atom_name = "SG";
    EXPECT_THROW(t.Check(), std::invalid_argument);
    t.end = 5;
    EXPECT_NO_THROW(t.Check());
}

TEST(Targets, MalformedTargetsAreRejected) {
    EXPECT_THROW(Target::FragmentOfAtoms({}, ROLE_SUBJECT).Check(), std::invalid_argument);
    EXPECT_THROW(Target::Component("", ROLE_SUBJECT).Check(), std::invalid_argument);
    AtomKey k{{"A", 1, ' ', "", ""}, "CA", ' '};
    EXPECT_THROW(Target::Interaction("", {k}, {k}, ROLE_PARTNER).Check(), std::invalid_argument);
    EXPECT_THROW(Target::Interaction("hbond", {}, {k}, ROLE_PARTNER).Check(),
                 std::invalid_argument);
    EXPECT_NO_THROW(Target::Interaction("hbond", {k}, {k}, ROLE_PARTNER).Check());
    Target t = Target::Point({1, 2, 3}, ROLE_SUBJECT);
    t.conformer = -2;
    EXPECT_THROW(t.Check(), std::invalid_argument);
}

TEST(Targets, ConformerDefaultsToUnset) {
    EXPECT_EQ(Target::Point({1, 2, 3}, ROLE_SUBJECT).conformer, -1);
}

TEST(Targets, EqualityComparesEveryField) {
    Target a = Target::Component("A", ROLE_SUBJECT);
    Target b = a;
    EXPECT_EQ(a, b);
    b.role = ROLE_CONTEXT;
    EXPECT_FALSE(a == b);
}

TEST(Target, ResidueOrderIsNonNegativeForEveryInsertionCode) {
    for (int c = 0x20; c <= 0x7E; ++c) {
        const int rank = residue_order(10, static_cast<char>(c)).second;
        EXPECT_GE(rank, 0) << c;
        EXPECT_LE(rank, 154) << c;
    }
    EXPECT_EQ(residue_order(10, 'a'), residue_order(10, 'A'));
    EXPECT_LT(residue_order(10, 'Z'), residue_order(10, '0'));
    // A char with the high bit set still ranks inside the range.
    const int high = residue_order(10, static_cast<char>(0xE9)).second;
    EXPECT_GE(high, 0);
    EXPECT_LE(high, 154);
}

TEST(Target, LowerCaseInsertionCodeKeysEqualUpperCase) {
    const ResidueKey lower{"A", 10, 'a', "", ""};
    const ResidueKey upper{"A", 10, 'A', "", ""};
    EXPECT_TRUE(lower == upper);
    EXPECT_FALSE(lower < upper);
    EXPECT_FALSE(upper < lower);
    EXPECT_EQ(std::hash<ResidueKey>{}(lower), std::hash<ResidueKey>{}(upper));
    const AtomKey atom_lower{lower, "CA", ' '};
    const AtomKey atom_upper{upper, "CA", ' '};
    EXPECT_TRUE(atom_lower == atom_upper);
    EXPECT_FALSE(atom_lower < atom_upper);
    EXPECT_FALSE(atom_upper < atom_lower);
    EXPECT_EQ(std::hash<AtomKey>{}(atom_lower), std::hash<AtomKey>{}(atom_upper));
}

TEST(Target, ResidueKeyOrderingMatchesResidueOrder) {
    const std::string codes = std::string(" aAbBzZ09") + "!~";
    for (const char x : codes) {
        for (const char y : codes) {
            ResidueKey a;
            a.chain = "A";
            a.number = 10;
            a.insertion_code = x;
            ResidueKey b = a;
            b.insertion_code = y;
            const auto ra = residue_order(10, x);
            const auto rb = residue_order(10, y);
            EXPECT_EQ(a < b, ra < rb) << '[' << x << "] [" << y << ']';
            EXPECT_EQ(a == b, ra == rb) << '[' << x << "] [" << y << ']';
        }
    }
    ResidueKey zed;
    zed.insertion_code = 'Z';
    ResidueKey zero;
    zero.insertion_code = '0';
    EXPECT_LT(zed, zero);
}

} // namespace vallis::chem::annotation
