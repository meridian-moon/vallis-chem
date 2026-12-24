#include "vallis/chem/hierarchy.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::hierarchy::test {

namespace {

using Indices = std::vector<std::size_t>;

/// Read a file from tests/data, keeping every alternate location of a PDB file.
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

ResidueKey make_key(const std::string& chain, int number, char insertion_code = ' ',
                    const std::string& name = "") {
    ResidueKey key;
    key.chain = chain;
    key.number = number;
    key.insertion_code = insertion_code;
    key.name = name;
    return key;
}

OEChem::OEAtomBase* add_atom(OEChem::OEMolBase& mol, const std::string& atom_name,
                             const ResidueKey& key, char alt_loc = ' ') {
    OEChem::OEAtomBase* atom = mol.NewAtom(OEChem::OEElemNo::C);
    atom->SetName(atom_name);
    OEChem::OEResidue residue;
    residue.SetName(key.name);
    residue.SetExtChainID(key.chain);
    residue.SetResidueNumber(key.number);
    residue.SetInsertCode(key.insertion_code);
    residue.SetAlternateLocation(alt_loc);
    OEChem::OEAtomSetResidue(atom, residue);
    return atom;
}

/// Check a key's fields one by one, because its equality ignores the name.
void expect_key(const ResidueKey& key, const std::string& chain, int number, char insertion_code,
                const std::string& name) {
    EXPECT_EQ(key.chain, chain);
    EXPECT_EQ(key.number, number);
    EXPECT_EQ(key.insertion_code, insertion_code);
    EXPECT_EQ(key.name, name);
    EXPECT_EQ(key.component, "");
}

} // namespace

TEST(ResidueTable, CrambinHas46ResiduesInFileOrder) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const ResidueTable table(mol);
    const std::vector<Residue>& residues = table.Residues();
    ASSERT_EQ(residues.size(), 46U);
    expect_key(residues.front().key, "A", 1, ' ', "THR");
    expect_key(residues.back().key, "A", 46, ' ', "ASN");
    EXPECT_EQ(table.Chains(), std::vector<std::string>{"A"});

    const Indices in_chain = table.ResiduesInChain("A");
    ASSERT_EQ(in_chain.size(), 46U);
    std::size_t next_atom = 0;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        EXPECT_EQ(in_chain[i], i);
        EXPECT_EQ(residues[i].key.number, static_cast<int>(i) + 1);
        EXPECT_TRUE(residues[i].alt_locs.empty());
        EXPECT_TRUE(residues[i].alternate_residues.empty());
        for (const std::size_t atom : residues[i].atom_indices) {
            EXPECT_EQ(atom, next_atom++);
        }
    }
    EXPECT_EQ(next_atom, 327U);
    EXPECT_TRUE(table.ResiduesInChain("B").empty());
}

TEST(ResidueTable, MicroheterogeneityKeepsBothResidues) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1CBN.pdb");
    const ResidueTable table(mol);
    const std::vector<Residue>& residues = table.Residues();

    const Indices found = table.Find(make_key("A", 22));
    ASSERT_EQ(found.size(), 2U);
    EXPECT_LT(found[0], found[1]);
    EXPECT_EQ(residues[found[0]].key.name, "SER");
    EXPECT_EQ(residues[found[1]].key.name, "PRO");
    EXPECT_EQ(residues[found[0]].alt_locs, (std::vector<char>{'A', 'B'}));
    EXPECT_EQ(residues[found[1]].alt_locs, std::vector<char>{'C'});
    EXPECT_EQ(residues[found[0]].alternate_residues, Indices{found[1]});
    EXPECT_EQ(residues[found[1]].alternate_residues, Indices{found[0]});

    EXPECT_EQ(table.FindNamed(make_key("A", 22, ' ', "SER")), found[0]);
    EXPECT_EQ(table.FindNamed(make_key("A", 22, ' ', "PRO")), found[1]);
    EXPECT_EQ(table.FindNamed(make_key("A", 22, ' ', "GLY")), std::nullopt);
    // An empty name is not a wildcard here, as it is for SameName.
    EXPECT_EQ(table.FindNamed(make_key("A", 22)), std::nullopt);
    // Find ignores the name.
    EXPECT_EQ(table.Find(make_key("A", 22, ' ', "GLY")), found);
}

TEST(ResidueTable, AlternateLocationsStayInOneResidue) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1CBN.pdb");
    const ResidueTable table(mol);
    const Indices found = table.Find(make_key("A", 1));
    ASSERT_EQ(found.size(), 1U);
    const Residue& residue = table.Residues()[found[0]];
    EXPECT_EQ(residue.key.name, "THR");
    EXPECT_EQ(residue.atom_indices.size(), 21U);
    // C and O have a blank alternate location, which is left out.
    EXPECT_EQ(residue.alt_locs, (std::vector<char>{'A', 'B'}));
    EXPECT_EQ(table.FindAtoms(found[0], "CA"), (Indices{2, 3}));
    EXPECT_EQ(table.FindAtoms(found[0], "C"), Indices{4});
}

TEST(ResidueTable, MultiCharacterChainsStayApart) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/1crn_multichain.cif");
    const ResidueTable table(mol);
    EXPECT_EQ(table.Chains(), (std::vector<std::string>{"AA", "AB"}));
    EXPECT_EQ(table.ResiduesInChain("AA").size(), 20U);
    EXPECT_EQ(table.ResiduesInChain("AB").size(), 26U);
    EXPECT_TRUE(table.ResiduesInChain("A").empty());
}

TEST(ResidueTable, HoldsNoReferenceToTheMolecule) {
    auto mol = std::make_unique<OEChem::OEGraphMol>();
    read_test_molecule(*mol, "1crn.pdb");
    const ResidueTable table(*mol);
    mol.reset();

    std::size_t atoms = 0;
    for (const Residue& residue : table.Residues()) {
        EXPECT_EQ(residue.key.chain, "A");
        EXPECT_EQ(residue.key.name.size(), 3U);
        atoms += residue.atom_indices.size();
    }
    EXPECT_EQ(atoms, 327U);
    EXPECT_EQ(table.FindAtoms(0, "CA"), Indices{1});
}

TEST(ResidueTable, CopiesAndMovesAreIndependent) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    auto original = std::make_unique<ResidueTable>(mol);
    const ResidueTable copy(*original);
    original.reset();
    EXPECT_EQ(copy.Find(make_key("A", 2)), Indices{1});
    EXPECT_EQ(copy.FindAtoms(1, "CA"), Indices{8});
}

TEST(ResidueTable, FindAtomsTrimsNamesAndChecksTheIndex) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const ResidueTable table(mol);
    EXPECT_EQ(table.FindAtoms(0, " CA "), Indices{1});
    EXPECT_TRUE(table.FindAtoms(0, "XX").empty());
    EXPECT_THROW(table.FindAtoms(46, "CA"), std::out_of_range);
}

TEST(ResidueTable, FindComparesWithTheKeysEquality) {
    OEChem::OEGraphMol mol;
    add_atom(mol, " CA ", make_key("A", 10, 'a', "GLY"));
    add_atom(mol, " CB ", make_key("A", 10, 'A', "GLY"));
    add_atom(mol, " CA ", make_key("A", 10, ' ', "GLY"));
    const ResidueTable table(mol);
    ASSERT_EQ(table.Residues().size(), 2U);
    expect_key(table.Residues()[0].key, "A", 10, 'A', "GLY");
    EXPECT_EQ(table.Residues()[0].atom_indices, (Indices{0, 1}));
    EXPECT_EQ(table.Find(make_key("A", 10, 'a')), Indices{0});
    EXPECT_EQ(table.Find(make_key("A", 10, 'A')), Indices{0});
    EXPECT_EQ(table.Find(make_key("A", 10, '\0')), Indices{1});
    EXPECT_EQ(table.FindNamed(make_key("A", 10, 'a', "GLY")), 0U);
    EXPECT_TRUE(table.Residues()[0].alternate_residues.empty());

    ResidueKey with_component = make_key("A", 10, ' ', "GLY");
    with_component.component = "ligand";
    EXPECT_TRUE(table.Find(with_component).empty());
    EXPECT_EQ(table.FindNamed(with_component), std::nullopt);
}

TEST(ResidueTable, ThreeNamesAtOnePositionListEachOther) {
    OEChem::OEGraphMol mol;
    add_atom(mol, "CA", make_key("A", 5, ' ', "SER"), 'A');
    add_atom(mol, "CA", make_key("A", 5, ' ', "PRO"), 'B');
    add_atom(mol, "CA", make_key("A", 5, ' ', "GLY"), 'C');
    const ResidueTable table(mol);
    ASSERT_EQ(table.Residues().size(), 3U);
    EXPECT_EQ(table.Residues()[0].alternate_residues, (Indices{1, 2}));
    EXPECT_EQ(table.Residues()[1].alternate_residues, (Indices{0, 2}));
    EXPECT_EQ(table.Residues()[2].alternate_residues, (Indices{0, 1}));
}

TEST(ResidueTable, InterleavedAtomsJoinTheirResidue) {
    OEChem::OEGraphMol mol;
    const ResidueKey first = make_key("B", 7, ' ', "ALA");
    const ResidueKey second = make_key("A", 3, ' ', "GLY");
    OEChem::OEAtomBase* deleted = add_atom(mol, "N", second);
    add_atom(mol, "N", first, 'b');
    add_atom(mol, "N", second);
    add_atom(mol, "N", first, 'a');
    add_atom(mol, "CA", first, 'a');
    mol.DeleteAtom(deleted);
    const ResidueTable table(mol);
    ASSERT_EQ(table.Residues().size(), 2U);
    expect_key(table.Residues()[0].key, "B", 7, ' ', "ALA");
    EXPECT_EQ(table.Residues()[0].atom_indices, (Indices{1, 3, 4}));
    EXPECT_EQ(table.Residues()[0].alt_locs, (std::vector<char>{'a', 'b'}));
    EXPECT_EQ(table.FindAtoms(0, "N"), (Indices{1, 3}));
    // Chains come in order of first appearance, not sorted.
    EXPECT_EQ(table.Chains(), (std::vector<std::string>{"B", "A"}));
}

TEST(ResidueTable, AtomsWithoutResidueDataShareAnEmptyKey) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const ResidueTable table(mol);
    ASSERT_EQ(table.Residues().size(), 1U);
    expect_key(table.Residues()[0].key, "", 0, ' ', "");
    EXPECT_EQ(table.Residues()[0].atom_indices, (Indices{0, 1, 2}));
    EXPECT_EQ(table.Find(ResidueKey{}), Indices{0});

    OEChem::OEGraphMol empty;
    EXPECT_TRUE(ResidueTable(empty).Residues().empty());
    EXPECT_TRUE(ResidueTable(empty).Chains().empty());
}

} // namespace vallis::chem::hierarchy::test
