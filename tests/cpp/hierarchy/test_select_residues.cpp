#include "vallis/chem/hierarchy.h"
#include "vallis/chem/select.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::hierarchy::test {

namespace {

using Indices = std::vector<std::size_t>;
using select::parse_selector_set;
using select::Selector;

void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_HIERARCHY_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path)) {
        throw std::runtime_error("cannot open " + path);
    }
    stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                OEChem::OEIFlavor::PDB::Default |
                                                OEChem::OEIFlavor::PDB::ALTLOC);
    if (!OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

void add_atom(OEChem::OEMolBase& mol, const std::string& name, int number, const std::string& chain,
              char insertion_code = ' ') {
    OEChem::OEAtomBase* atom = mol.NewAtom(OEChem::OEElemNo::C);
    OEChem::OEResidue residue;
    residue.SetName(name);
    residue.SetResidueNumber(number);
    residue.SetExtChainID(chain);
    residue.SetInsertCode(insertion_code);
    OEChem::OEAtomSetResidue(atom, residue);
}

} // namespace

TEST(SelectResidues, SelectorOfRoundTrips) {
    EXPECT_EQ(selector_of({"A", 52, 'A', "GLY", ""}).ToString(), "GLY:52:A:A");
    EXPECT_EQ(selector_of({"A", 52, ' ', "GLY", ""}).ToString(), "GLY:52: :A");
}

TEST(SelectResidues, SelectorOfWritesBlanksAsOneSpace) {
    EXPECT_EQ(selector_of({"", 52, '\0', "GLY", ""}).ToString(), "GLY:52: : ");
    // The insertion code is normalised, as in the key's own comparisons.
    EXPECT_EQ(selector_of({"AB", 52, 'a', "GLY", ""}).ToString(), "GLY:52:A:AB");
    EXPECT_EQ(selector_of({"A", 52, ' ', "GLY", "ligand"}), selector_of({"A", 52, ' ', "GLY", ""}));
}

TEST(SelectResidues, SelectorOfWritesABlankNameAsOneSpace) {
    EXPECT_EQ(selector_of({}).ToString(), " :0: : ");
    EXPECT_EQ(selector_of({"A", 52, ' ', "  ", ""}).ToString(), " :52: :A");
    // A name that is not blank is kept as it is.
    EXPECT_EQ(selector_of({"A", 52, ' ', " DA", ""}).name, " DA");
}

TEST(SelectResidues, SelectorOfIsExactForAtomsWithoutResidueData) {
    OEChem::OEGraphMol mol;
    mol.NewAtom(OEChem::OEElemNo::C); // no residue data: the empty key
    add_atom(mol, "GLY", 0, "");
    add_atom(mol, "GLY", 5, "A");
    add_atom(mol, "  ", 5, "A");
    const ResidueTable table(mol);
    ASSERT_EQ(table.Residues().size(), 4U);
    for (std::size_t i = 0; i < table.Residues().size(); ++i) {
        EXPECT_EQ(select_residues(table, selector_of(table.Residues()[i].key)), Indices{i});
    }
    EXPECT_EQ(select_residues(table, Selector::FromString(" :0: : ")), Indices{0});
    EXPECT_EQ(select_residues(table, Selector::FromString(":0: : ")), (Indices{0, 1}));
}

TEST(SelectResidues, WildcardsAndSets) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const ResidueTable table(mol);
    EXPECT_EQ(select_residues(table, Selector::FromString(":10::")), Indices{9});
    EXPECT_EQ(select_residues(table, parse_selector_set(":12::,:10::,:10::A")), (Indices{9, 11}));
    EXPECT_TRUE(select_residues(table, Selector::FromString(":::B")).empty());
    EXPECT_TRUE(select_residues(table, std::set<Selector>{}).empty());
    EXPECT_EQ(select_residues(table, Selector::FromString(":::")).size(), 46U);
    for (std::size_t i = 0; i < table.Residues().size(); ++i) {
        EXPECT_EQ(select_residues(table, selector_of(table.Residues()[i].key)), Indices{i});
    }
}

TEST(SelectResidues, NameSeparatesMicroheterogeneousResidues) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1CBN.pdb");
    const ResidueTable table(mol);
    const Indices both = select_residues(table, Selector::FromString(":22: :A"));
    ASSERT_EQ(both.size(), 2U);
    EXPECT_EQ(select_residues(table, Selector::FromString("PRO:22: :A")), Indices{both[1]});
}

TEST(SelectResidues, InsertionCodesAreNormalised) {
    OEChem::OEGraphMol mol;
    add_atom(mol, "GLY", 52, "A");
    add_atom(mol, "GLY", 52, "A", 'a');
    add_atom(mol, "GLY", 52, "", 'B');
    const ResidueTable table(mol);
    EXPECT_EQ(select_residues(table, Selector::FromString("GLY:52:a:A")), Indices{1});
    EXPECT_EQ(select_residues(table, parse_selector_set("GLY:52:a:A,GLY:52:b: ")), (Indices{1, 2}));
    EXPECT_EQ(select_residues(table, Selector("GLY", 52, "A", std::string(1, '\0'))), Indices{0});
    EXPECT_EQ(select_residues(table, Selector::FromString("GLY:52::")), (Indices{0, 1, 2}));
    EXPECT_EQ(select_residues(table, Selector::FromString("GLY:52:: ")), Indices{2});
}

TEST(SelectResidues, MultiCharacterChains) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/1crn_multichain.cif");
    const ResidueTable table(mol);
    EXPECT_EQ(select_residues(table, Selector::FromString(":::AB")), table.ResiduesInChain("AB"));
    EXPECT_TRUE(select_residues(table, Selector::FromString(":::A")).empty());
}

} // namespace vallis::chem::hierarchy::test
