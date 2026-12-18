#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::MolAnnotation {

using test::read_test_molecule;

namespace {

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return {};
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

ResidueKey residue(const std::string& chain, int number, char insertion_code = ' ',
                   const std::string& name = "", const std::string& component = "") {
    ResidueKey key;
    key.chain = chain;
    key.number = number;
    key.insertion_code = insertion_code;
    key.name = name;
    key.component = component;
    return key;
}

AtomKey atom(const ResidueKey& residue_key, const std::string& atom_name, char alt_loc = ' ') {
    AtomKey key;
    key.residue = residue_key;
    key.atom_name = atom_name;
    key.alt_loc = alt_loc;
    return key;
}

std::string add_note(AnnotationSet& set, std::vector<Target> targets) {
    Annotation note("note");
    for (Target& target : targets) {
        note.AddTarget(std::move(target));
    }
    return set.Add(std::move(note));
}

/// Sorted positions (component "", conformer -1) of the atoms meeting ``keep``.
std::vector<AtomPosition> positions_where(
    const OEChem::OEMolBase& mol, const std::function<bool(const OEChem::OEAtomBase&)>& keep,
    const std::string& component = "") {
    std::vector<AtomPosition> positions;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (keep(*a)) {
            positions.push_back({component, a->GetIdx(), -1});
        }
    }
    std::sort(positions.begin(), positions.end());
    return positions;
}

/// True for the atoms of one residue, by chain, number and insertion code.
struct InResidue {
    std::string chain;
    int number = 0;
    char insertion_code = ' ';

    bool operator()(const OEChem::OEAtomBase& a) const {
        const ResidueKey key = residue_key_of(a);
        return key.chain == chain && key.number == number && key.insertion_code == insertion_code;
    }
};

InResidue in_residue(const std::string& chain, int number, char insertion_code = ' ') {
    return InResidue{chain, number, insertion_code};
}

void set_residue(OEChem::OEMolBase& mol, const std::function<void(OEChem::OEResidue&)>& edit,
                 const std::function<bool(const OEChem::OEResidue&)>& select) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        OEChem::OEResidue res = OEChem::OEAtomGetResidue(&*a);
        if (select(res)) {
            edit(res);
            OEChem::OEAtomSetResidue(&*a, res);
        }
    }
}

void read_with_alternate_locations(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_MOLANNOTATION_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(path));
    stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                OEChem::OEIFlavor::PDB::Default |
                                                OEChem::OEIFlavor::PDB::ALTLOC);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
}

std::string read_fasta_sequence(const std::string& file_name) {
    std::ifstream in(std::string(VALLIS_MOLANNOTATION_TEST_DATA_DIR) + "/sequences/" + file_name);
    if (!in) {
        throw std::runtime_error("cannot read " + file_name);
    }
    std::string line;
    std::string sequence;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] != '>') {
            sequence += line;
        }
    }
    return sequence;
}

/// The atom index of the named atom of a residue.
unsigned atom_index(const OEChem::OEMolBase& mol, const std::string& chain, int number,
                    const std::string& atom_name) {
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (in_residue(chain, number)(*a) && trimmed(a->GetName()) == atom_name) {
            return a->GetIdx();
        }
    }
    throw std::runtime_error("no atom " + atom_name);
}

/// The atoms of one chain of a molecule, without waters.
class ChainAtoms : public OESystem::OEUnaryPredicate<OEChem::OEAtomBase> {
public:
    explicit ChainAtoms(std::string chain) : chain_(std::move(chain)) {}
    bool operator()(const OEChem::OEAtomBase& a) const override {
        const ResidueKey key = residue_key_of(a);
        return key.chain == chain_ && key.name != "HOH";
    }
    OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* CreateCopy() const override {
        return new ChainAtoms(*this);
    }

private:
    std::string chain_;
};

} // namespace

TEST(Resolve, ResidueTargetCoversAllAlternateLocations) {
    // GLU A 4 of 1A6M has its side chain (CB to OE2) in alternate locations A and B.
    OEChem::OEGraphMol mol;
    read_with_alternate_locations(mol, "1A6M.pdb");
    AnnotationSet set;
    const std::string whole = add_note(set, {Target::Residue(residue("A", 4, ' ', "GLU"))});
    const std::string b_only =
        add_note(set, {Target::Atom(atom(residue("A", 4, ' ', "GLU"), "CB", 'B'))});

    const Resolution resolution = resolve(set, mol);
    EXPECT_TRUE(resolution.Unresolved().empty());

    const std::vector<AtomPosition> residue_atoms = resolution.AtomsFor(whole);
    EXPECT_EQ(residue_atoms, positions_where(mol, in_residue("A", 4)));
    // N, CA, C, O and five side-chain atoms in each of A and B.
    EXPECT_EQ(residue_atoms.size(), 14u);
    std::size_t a_atoms = 0;
    std::size_t b_atoms = 0;
    for (const AtomPosition& position : residue_atoms) {
        const char alt_loc =
            atom_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(position.index))).alt_loc;
        a_atoms += alt_loc == 'A' ? 1 : 0;
        b_atoms += alt_loc == 'B' ? 1 : 0;
    }
    EXPECT_EQ(a_atoms, 5u);
    EXPECT_EQ(b_atoms, 5u);

    const std::vector<AtomPosition> cb_b = resolution.AtomsFor(b_only);
    ASSERT_EQ(cb_b.size(), 1u);
    const OEChem::OEAtomBase* cb_b_atom = mol.GetAtom(OEChem::OEHasAtomIdx(cb_b[0].index));
    const AtomKey cb_b_key = atom_key_of(*cb_b_atom);
    EXPECT_EQ(cb_b_key.atom_name, "CB");
    EXPECT_EQ(cb_b_key.alt_loc, 'B');

    const std::vector<Annotation> on_b_atom = set.ForAtom(*cb_b_atom);
    ASSERT_EQ(on_b_atom.size(), 1u);
    EXPECT_EQ(on_b_atom[0].GetId(), b_only);
    EXPECT_EQ(resolution.AnnotationsOn(cb_b[0].index), (std::vector<std::string>{whole, b_only}));
}

TEST(Resolve, MultiCharacterChainsResolveSeparately) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEGraphMol second;
    read_test_molecule(second, "1crn.pdb");
    const auto all = [](const OEChem::OEResidue&) { return true; };
    set_residue(mol, [](OEChem::OEResidue& r) { r.SetExtChainID("AA"); }, all);
    set_residue(second, [](OEChem::OEResidue& r) { r.SetExtChainID("AB"); }, all);
    const unsigned first_count = mol.GetMaxAtomIdx();
    OEChem::OEAddMols(mol, second);

    AnnotationSet set;
    const std::string in_aa = add_note(set, {Target::Residue(residue("AA", 10))});
    const std::string in_ab = add_note(set, {Target::Residue(residue("AB", 10))});
    const std::string range_ab = add_note(set, {Target::ResidueRange("AB", 1, ' ', 2, ' ')});
    const Resolution resolution = resolve(set, mol);
    EXPECT_TRUE(resolution.Unresolved().empty());

    const std::vector<AtomPosition> aa = resolution.AtomsFor(in_aa);
    const std::vector<AtomPosition> ab = resolution.AtomsFor(in_ab);
    EXPECT_EQ(aa, positions_where(mol, in_residue("AA", 10)));
    EXPECT_EQ(ab, positions_where(mol, in_residue("AB", 10)));
    ASSERT_FALSE(aa.empty());
    ASSERT_EQ(aa.size(), ab.size());
    EXPECT_TRUE(std::all_of(aa.begin(), aa.end(),
                            [&](const AtomPosition& p) { return p.index < first_count; }));
    EXPECT_TRUE(std::all_of(ab.begin(), ab.end(),
                            [&](const AtomPosition& p) { return p.index >= first_count; }));
    const auto ab_1_or_2 = [](const OEChem::OEAtomBase& a) {
        return in_residue("AB", 1)(a) || in_residue("AB", 2)(a);
    };
    EXPECT_EQ(resolution.AtomsFor(range_ab), positions_where(mol, ab_1_or_2));
}

TEST(Resolve, ResidueRangeHonoursInsertionCodes) {
    // Residues 1 to 4 of crambin become 51A, 52, 52A and 53; the range 52..53 holds the last
    // three and not 51A.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const std::vector<std::pair<int, char>> renumbered{{51, 'A'}, {52, ' '}, {52, 'A'}, {53, ' '}};
    for (int original = 1; original <= 4; ++original) {
        const auto [number, code] = renumbered[static_cast<std::size_t>(original - 1)];
        set_residue(
            mol,
            [number = number, code = code](OEChem::OEResidue& r) {
                r.SetResidueNumber(number);
                r.SetInsertCode(code);
            },
            [original](const OEChem::OEResidue& r) {
                return r.GetResidueNumber() == original && r.GetInsertCode() == ' ';
            });
    }

    AnnotationSet set;
    const std::string id = add_note(set, {Target::ResidueRange("A", 52, ' ', 53, ' ')});
    const std::string from_52a = add_note(set, {Target::ResidueRange("A", 52, 'A', 53, ' ')});
    const std::string empty = add_note(set, {Target::ResidueRange("A", 60, ' ', 70, ' ')});
    const Resolution resolution = resolve(set, mol);

    const auto in_range = [](const OEChem::OEAtomBase& a) {
        return in_residue("A", 52)(a) || in_residue("A", 52, 'A')(a) || in_residue("A", 53)(a);
    };
    const std::vector<AtomPosition> atoms = resolution.AtomsFor(id);
    EXPECT_EQ(atoms, positions_where(mol, in_range));
    // THR (7 atoms), CYS (6) and CYS (6).
    EXPECT_EQ(atoms.size(), 19u);
    const auto from_52a_atoms = [](const OEChem::OEAtomBase& a) {
        return in_residue("A", 52, 'A')(a) || in_residue("A", 53)(a);
    };
    EXPECT_EQ(resolution.AtomsFor(from_52a), positions_where(mol, from_52a_atoms));

    ASSERT_EQ(resolution.Unresolved().size(), 1u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, empty);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "no residue A:60-70");
}

TEST(Resolve, ReferenceRangeResolvesThroughMaps) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    AnnotationSet set;
    ReferenceSequence reference;
    reference.id = "UniProtKB:P0DTD1";
    reference.sequence = read_fasta_sequence("P0DTD1.fasta");
    set.AddReference(reference);
    align_to_reference(set, "UniProtKB:P0DTD1", mol, "A");

    Target sg = Target::ReferenceRange("UniProtKB:P0DTD1", 3408, 3408);
    sg.atom_name = "SG";
    const std::string id = add_note(set, {sg});
    const std::string whole =
        add_note(set, {Target::ReferenceRange("UniProtKB:P0DTD1", 3408, 3408)});
    Target other_chain = Target::ReferenceRange("UniProtKB:P0DTD1", 3408, 3408);
    other_chain.chain = "B";
    const std::string no_map = add_note(set, {other_chain});
    const std::string outside = add_note(set, {Target::ReferenceRange("UniProtKB:P0DTD1", 10, 20)});
    const std::string insertion =
        add_note(set, {Target::ReferenceRange("UniProtKB:P0DTD1", 3409, 3408)});

    const Resolution resolution = resolve(set, mol);
    const unsigned sg_index = atom_index(mol, "A", 145, "SG");
    EXPECT_EQ(resolution.AtomsFor(id), (std::vector<AtomPosition>{{"", sg_index, -1}}));
    EXPECT_EQ(resolution.AtomsFor(id, ROLE_SUBJECT), resolution.AtomsFor(id));
    EXPECT_TRUE(resolution.AtomsFor(id, ROLE_ANCHOR).empty());
    EXPECT_EQ(resolution.AtomsFor(whole), positions_where(mol, in_residue("A", 145)));
    EXPECT_TRUE(resolution.AtomsFor(insertion).empty());

    ASSERT_EQ(resolution.Unresolved().size(), 2u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, no_map);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "no sequence map for UniProtKB:P0DTD1");
    EXPECT_EQ(resolution.Unresolved()[1].annotation_id, outside);
    EXPECT_EQ(resolution.Unresolved()[1].reason, "no residue UniProtKB:P0DTD1:10-20");
}

TEST(Resolve, NameMismatchIsUnresolved) {
    // Residue 9 of crambin is ALA.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set;
    const std::string wrong = add_note(set, {Target::Residue(residue("A", 9, ' ', "GLY"))});
    const std::string right = add_note(set, {Target::Residue(residue("A", 9, ' ', "ALA"))});
    const std::string wrong_atom =
        add_note(set, {Target::Atom(atom(residue("A", 9, ' ', "GLY"), "CB"))});
    const Resolution resolution = resolve(set, mol);

    EXPECT_TRUE(resolution.AtomsFor(wrong).empty());
    EXPECT_EQ(resolution.AtomsFor(right), positions_where(mol, in_residue("A", 9)));
    ASSERT_EQ(resolution.Unresolved().size(), 2u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, wrong);
    EXPECT_EQ(resolution.Unresolved()[0].target_index, 0u);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "residue name GLY does not match ALA");
    EXPECT_EQ(resolution.Unresolved()[1].annotation_id, wrong_atom);
    EXPECT_NE(resolution.Unresolved()[1].reason.find("does not match"), std::string::npos);
}

TEST(Resolve, StrictModeThrows) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set;
    add_note(set, {Target::Residue(residue("A", 999))});
    add_note(set, {Target::Atom(atom(residue("A", 1), "XX"))});
    ResolveOptions strict;
    strict.strict = true;
    try {
        resolve(set, mol, strict);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()), "annotation a1 target 0: no residue A:999");
    }

    const Resolution lenient = resolve(set, mol);
    ASSERT_EQ(lenient.Unresolved().size(), 2u);
    EXPECT_EQ(lenient.Unresolved()[1].reason, "no atom A:1.XX");
}

TEST(Resolve, ConformerOutOfRangeIsUnresolved) {
    OEChem::OEMol mol;
    read_test_molecule(mol, "1crn.pdb");
    std::vector<float> coords(static_cast<std::size_t>(mol.GetMaxAtomIdx()) * 3);
    mol.GetCoords(coords.data());
    ASSERT_NE(mol.NewConf(coords.data()), nullptr);
    ASSERT_EQ(mol.NumConfs(), 2u);

    AnnotationSet set;
    Target beyond = Target::Atom(atom(residue("A", 3), "SG"));
    beyond.conformer = 5;
    Target second = Target::Atom(atom(residue("A", 3), "SG"));
    second.conformer = 1;
    const std::string out_of_range = add_note(set, {beyond});
    const std::string in_range = add_note(set, {second});
    const Resolution resolution = resolve(set, mol);

    ASSERT_EQ(resolution.Unresolved().size(), 1u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, out_of_range);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "conformer 5 out of range");
    EXPECT_TRUE(resolution.AtomsFor(out_of_range).empty());
    const unsigned sg = atom_index(mol, "A", 3, "SG");
    EXPECT_EQ(resolution.AtomsFor(in_range), (std::vector<AtomPosition>{{"", sg, 1}}));
    // The lookup ignores the conformer of the position it is given.
    EXPECT_EQ(resolution.AnnotationsOn(AtomPosition{"", sg, 0}),
              (std::vector<std::string>{in_range}));
}

TEST(Resolve, DesignUnitComponentsShareChainIds) {
    // The protein (chain A) and the N3 inhibitor (chain C, residues 1 to 6) of 6LU7, with the
    // inhibitor relabelled as chain A so both components hold residues A:1 to A:6.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    OEChem::OEGraphMol protein;
    OEChem::OEGraphMol ligand;
    ASSERT_TRUE(OEChem::OESubsetMol(protein, mol, ChainAtoms("A")));
    ASSERT_TRUE(OEChem::OESubsetMol(ligand, mol, ChainAtoms("C")));
    set_residue(
        ligand, [](OEChem::OEResidue& r) { r.SetExtChainID("A"); },
        [](const OEChem::OEResidue&) { return true; });
    const OEBio::OEDesignUnit du(protein, ligand);

    AnnotationSet set;
    const std::string both = add_note(set, {Target::Residue(residue("A", 1))});
    const std::string ligand_only =
        add_note(set, {Target::Residue(residue("A", 1, ' ', "", "ligand"))});
    const std::string ligand_range =
        add_note(set, {Target::ResidueRange("A", 1, ' ', 400, ' ', ROLE_SUBJECT, "ligand")});
    const std::string component = add_note(set, {Target::Component("ligand")});
    const std::string named = add_note(set, {Target::Residue(residue("A", 1, ' ', "SER"))});
    const std::string absent = add_note(set, {Target::Component("cofactor")});
    const Resolution resolution = resolve(set, du);

    std::vector<AtomPosition> ligand_atoms;
    std::vector<AtomPosition> ligand_residue_1;
    std::vector<AtomPosition> protein_residue_1;
    for (OESystem::OEIter<std::pair<std::string, const OEChem::OEMolBase&>> tagged =
             du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All);
         tagged; ++tagged) {
        const std::vector<AtomPosition> residue_1 =
            positions_where(tagged->second, in_residue("A", 1), tagged->first);
        if (tagged->first == "ligand") {
            ligand_atoms = positions_where(
                tagged->second, [](const OEChem::OEAtomBase&) { return true; }, "ligand");
            ligand_residue_1 = residue_1;
        } else if (tagged->first == "protein") {
            protein_residue_1 = residue_1;
        }
    }
    ASSERT_EQ(ligand_atoms.size(), 49u);
    ASSERT_FALSE(ligand_residue_1.empty());
    ASSERT_FALSE(protein_residue_1.empty());

    std::vector<AtomPosition> expected_both = ligand_residue_1;
    expected_both.insert(expected_both.end(), protein_residue_1.begin(), protein_residue_1.end());
    std::sort(expected_both.begin(), expected_both.end());
    EXPECT_EQ(resolution.AtomsFor(both), expected_both);
    EXPECT_EQ(resolution.AtomsFor(ligand_only), ligand_residue_1);
    EXPECT_EQ(resolution.AtomsFor(ligand_range), ligand_atoms);
    EXPECT_EQ(resolution.AtomsFor(component), ligand_atoms);
    // The inhibitor's residue 1 is 02J, so a name selects the protein's SER 1 alone.
    EXPECT_EQ(resolution.AtomsFor(named), protein_residue_1);
    EXPECT_EQ(resolution.AnnotationsOn(ligand_residue_1.front()),
              (std::vector<std::string>{both, ligand_only, ligand_range, component}));

    ASSERT_EQ(resolution.Unresolved().size(), 1u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, absent);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "no component cofactor");
}

TEST(Resolve, AnnotationsOnIsALookup) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set;
    const std::string sg = add_note(set, {Target::Atom(atom(residue("A", 3, ' ', "CYS"), "SG"))});
    const std::string other = add_note(set, {Target::Residue(residue("A", 4))});
    add_note(set, {Target::Point(Point3{1.0, 2.0, 3.0})});
    add_note(set, {Target::Component("ligand")});
    const Resolution resolution = resolve(set, mol);

    EXPECT_TRUE(resolution.Unresolved().empty());
    const unsigned sg_index = atom_index(mol, "A", 3, "SG");
    EXPECT_EQ(resolution.AnnotationsOn(sg_index), (std::vector<std::string>{sg}));
    EXPECT_EQ(resolution.AnnotationsOn(atom_index(mol, "A", 4, "SG")),
              (std::vector<std::string>{other}));
    EXPECT_TRUE(resolution.AnnotationsOn(atom_index(mol, "A", 5, "CA")).empty());
    EXPECT_TRUE(resolution.AnnotationsOn(AtomPosition{"protein", sg_index, -1}).empty());
    EXPECT_TRUE(resolution.AtomsFor("a3").empty());
    EXPECT_TRUE(resolution.AtomsFor("unknown").empty());
}

TEST(Resolve, FragmentAndInteractionCoverEveryMember) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set;
    const AtomKey sg_3 = atom(residue("A", 3), "SG");
    const AtomKey sg_40 = atom(residue("A", 40), "SG");
    const std::string fragment = add_note(
        set, {Target::FragmentOfResidues({residue("A", 3), residue("A", 40)}, ROLE_CONTEXT)});
    const std::string interaction = add_note(set, {Target::Interaction("hbond", {sg_3}, {sg_40})});
    const std::string partial =
        add_note(set, {Target::FragmentOfAtoms({sg_3, atom(residue("A", 41), "SG")})});
    const Resolution resolution = resolve(set, mol);

    const auto residue_3_or_40 = [](const OEChem::OEAtomBase& a) {
        return in_residue("A", 3)(a) || in_residue("A", 40)(a);
    };
    EXPECT_EQ(resolution.AtomsFor(fragment, ROLE_CONTEXT), positions_where(mol, residue_3_or_40));
    const unsigned sg_3_index = atom_index(mol, "A", 3, "SG");
    std::vector<AtomPosition> both_sg{{"", sg_3_index, -1},
                                      {"", atom_index(mol, "A", 40, "SG"), -1}};
    std::sort(both_sg.begin(), both_sg.end());
    EXPECT_EQ(resolution.AtomsFor(interaction), both_sg);
    // A fragment with an absent member keeps the members it found and reports the absent one.
    EXPECT_EQ(resolution.AtomsFor(partial), (std::vector<AtomPosition>{{"", sg_3_index, -1}}));
    ASSERT_EQ(resolution.Unresolved().size(), 1u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, partial);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "no atom A:41.SG");
}

} // namespace Vallis::MolAnnotation
