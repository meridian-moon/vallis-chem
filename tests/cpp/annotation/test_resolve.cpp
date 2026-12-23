#include "vallis/chem/annotation.h"

#include "annotation_test_helpers.h"
#include "resolve_components.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <fstream>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

using test::chain_a_pdb;
using test::modres_line;
using test::read_pdb_text;
using test::read_test_molecule;
using test::read_with_alternate_locations;
using test::seqadv_line;
using test::seqres_line;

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

std::string read_fasta_sequence(const std::string& file_name) {
    std::ifstream in(std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/sequences/" + file_name);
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

/// Add a carbon atom with residue data in chain A.
unsigned add_residue_atom(OEChem::OEMolBase& mol, const std::string& residue_name, int number,
                          char alt_loc, const std::string& atom_name) {
    OEChem::OEAtomBase* a = mol.NewAtom(OEChem::OEElemNo::C);
    a->SetName(atom_name);
    OEChem::OEResidue res;
    res.SetName(residue_name);
    res.SetResidueNumber(number);
    res.SetExtChainID("A");
    res.SetAlternateLocation(alt_loc);
    OEChem::OEAtomSetResidue(a, res);
    return a->GetIdx();
}

/// GLY A:1, then a microheterogeneous A:2: SER in alternate location A, THR in B.
struct Microheterogeneous {
    OEChem::OEGraphMol mol;
    std::vector<AtomPosition> gly;
    std::vector<AtomPosition> ser;
    std::vector<AtomPosition> thr;
    unsigned ser_cb = 0;
    unsigned thr_cb = 0;

    Microheterogeneous() {
        for (const char* name : {"N", "CA"}) {
            gly.push_back({"", add_residue_atom(mol, "GLY", 1, ' ', name), -1});
        }
        for (const char* name : {"N", "CA", "CB", "OG"}) {
            ser.push_back({"", add_residue_atom(mol, "SER", 2, 'A', name), -1});
        }
        for (const char* name : {"N", "CA", "CB", "OG1", "CG2"}) {
            thr.push_back({"", add_residue_atom(mol, "THR", 2, 'B', name), -1});
        }
        ser_cb = ser[2].index;
        thr_cb = thr[2].index;
    }
};

/// A map of chain A onto a two-residue reference whose observed keys carry ``names``.
SequenceMap two_residue_map(const std::string& reference_id, const std::string& codes,
                            const std::vector<std::string>& names) {
    std::vector<ConstructResidue> residues;
    for (std::size_t i = 0; i < codes.size(); ++i) {
        ConstructResidue construct;
        construct.code = codes[i];
        construct.observed = true;
        construct.key = residue("A", static_cast<int>(i) + 1, ' ', names[i]);
        residues.push_back(construct);
    }
    return SequenceMap(reference_id, "A", "", {{RunType::MATCH, 1, 1, 2}}, residues);
}

void add_two_residue_reference(AnnotationSet& set, const std::string& id,
                               const std::string& sequence) {
    ReferenceSequence reference;
    reference.id = id;
    reference.sequence = sequence;
    set.AddReference(reference);
}

std::vector<AtomPosition> joined(std::vector<AtomPosition> first,
                                 const std::vector<AtomPosition>& second) {
    first.insert(first.end(), second.begin(), second.end());
    std::sort(first.begin(), first.end());
    return first;
}

/// Remove every atom of the residues of chain A with these numbers.
void delete_residues(OEChem::OEMolBase& mol, const std::vector<int>& numbers) {
    std::vector<OEChem::OEAtomBase*> doomed;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const ResidueKey key = residue_key_of(*a);
        if (key.chain == "A" &&
            std::find(numbers.begin(), numbers.end(), key.number) != numbers.end()) {
            doomed.push_back(&*a);
        }
    }
    for (OEChem::OEAtomBase* a : doomed) {
        mol.DeleteAtom(a);
    }
}

/// A map of chain A onto a reference as long as ``codes``, every position matched. Position i
/// is residue A:<numbers[i]>, or unobserved when that is 0.
SequenceMap chain_a_map(const std::string& reference_id, const std::string& codes,
                        const std::vector<int>& numbers, const std::string& component = "") {
    std::vector<ConstructResidue> residues(codes.size());
    for (std::size_t i = 0; i < codes.size(); ++i) {
        residues[i].code = codes[i];
        if (numbers[i] != 0) {
            residues[i].observed = true;
            residues[i].key = residue("A", numbers[i], ' ', "", component);
        }
    }
    return SequenceMap(reference_id, "A", component,
                       {{RunType::MATCH, 1, 1, static_cast<int>(codes.size())}}, residues);
}

std::vector<std::string> unresolved_text(const Resolution& resolution) {
    std::vector<std::string> text;
    for (const UnresolvedTarget& target : resolution.Unresolved()) {
        text.push_back(target.annotation_id + ": " + target.reason);
    }
    return text;
}

ResolveOptions strict_options() {
    ResolveOptions options;
    options.strict = true;
    return options;
}

/// Crambin as the protein and a copy of its residues 1 and 2 as the ligand, so both components
/// hold A:1 and A:2.
struct TwoComponents {
    OEBio::OEDesignUnit du;
    std::vector<AtomPosition> protein_1;
    std::vector<AtomPosition> ligand_1;

    TwoComponents() {
        OEChem::OEGraphMol protein;
        read_test_molecule(protein, "1crn.pdb");
        OEChem::OEGraphMol ligand(protein);
        std::vector<int> others;
        for (int number = 3; number <= 46; ++number) {
            others.push_back(number);
        }
        delete_residues(ligand, others);
        ligand.Compress();
        du = OEBio::OEDesignUnit(protein, ligand);
        protein_1 = positions_where(du.GetProtein(), in_residue("A", 1), "protein");
        ligand_1 = positions_where(du.GetLigand(), in_residue("A", 1), "ligand");
    }
};

/// A second conformer with the coordinates of the first.
void add_conformer(OEChem::OEMol& mol) {
    std::vector<float> coords(static_cast<std::size_t>(mol.GetMaxAtomIdx()) * 3);
    mol.GetCoords(coords.data());
    ASSERT_NE(mol.NewConf(coords.data()), nullptr);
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

TEST(Resolve, BlankAltLocAtomTargetsMatchEveryAlternateLocation) {
    // GLU A 4 of 1A6M has CB in alternate locations A and B, read with both kept.
    OEChem::OEGraphMol mol;
    read_with_alternate_locations(mol, "1A6M.pdb");
    AnnotationSet set;
    const ResidueKey glu = residue("A", 4, ' ', "GLU");
    const std::string any_cb = add_note(set, {Target::Atom(atom(glu, "CB"))});
    const std::string b_cb = add_note(set, {Target::Atom(atom(glu, "CB", 'B'))});

    const Resolution resolution = resolve(set, mol);
    EXPECT_TRUE(resolution.Unresolved().empty());
    const auto is_cb = [](const OEChem::OEAtomBase& a) {
        return in_residue("A", 4)(a) && atom_key_of(a).atom_name == "CB";
    };
    const std::vector<AtomPosition> both = positions_where(mol, is_cb);
    ASSERT_EQ(both.size(), 2u);
    EXPECT_EQ(resolution.AtomsFor(any_cb), both);
    // An explicit alternate location stays exact.
    const std::vector<AtomPosition> only_b = resolution.AtomsFor(b_cb);
    ASSERT_EQ(only_b.size(), 1u);
    const OEChem::OEAtomBase* cb_b = mol.GetAtom(OEChem::OEHasAtomIdx(only_b[0].index));
    EXPECT_EQ(atom_key_of(*cb_b).alt_loc, 'B');
    const unsigned cb_a_index = both[0] == only_b[0] ? both[1].index : both[0].index;
    const OEChem::OEAtomBase* cb_a = mol.GetAtom(OEChem::OEHasAtomIdx(cb_a_index));
    ASSERT_EQ(atom_key_of(*cb_a).alt_loc, 'A');

    // An atom read with an alternate location also finds the annotations keyed without one.
    const auto ids = [](const std::vector<Annotation>& found) {
        std::vector<std::string> result;
        result.reserve(found.size());
        for (const Annotation& a : found) {
            result.push_back(a.GetId());
        }
        return result;
    };
    EXPECT_EQ(ids(set.ForAtom(*cb_a)), (std::vector<std::string>{any_cb}));
    EXPECT_EQ(ids(set.ForAtom(*cb_b)), (std::vector<std::string>{any_cb, b_cb}));
    EXPECT_EQ(ids(set.ForAtom(atom(glu, "CB", 'A'))), (std::vector<std::string>{any_cb}));
    // A key without an alternate location stays exact.
    EXPECT_EQ(ids(set.ForAtom(atom(glu, "CB"))), (std::vector<std::string>{any_cb}));
    EXPECT_TRUE(set.ForAtom(atom(glu, "CA", 'A')).empty());
}

TEST(Resolve, HeaderDisulfidesResolveOnAtomsReadWithAnAlternateLocation) {
    // 1AHO's SSBOND 12-63 names no alternate location; the default reader keeps both SG atoms
    // with alternate location A.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/1aho.pdb.gz");
    AnnotationSet set;
    annotate_from_header(mol, set);
    const std::vector<Annotation> disulfides = set.OfKind(KIND_CONNECTION, CONNECTION_DISULFIDE);
    ASSERT_EQ(disulfides.size(), 4u);
    const Annotation& first = disulfides[0];
    ASSERT_EQ(first.GetTargets().size(), 2u);
    EXPECT_EQ(first.GetTargets()[0].atom.alt_loc, ' ');

    const Resolution resolution = resolve(set, mol);
    for (const UnresolvedTarget& unresolved : resolution.Unresolved()) {
        EXPECT_NE(set.Get(unresolved.annotation_id).GetKind(), KIND_CONNECTION)
            << unresolved.annotation_id << ": " << unresolved.reason;
    }
    std::vector<AtomPosition> sg{{"", atom_index(mol, "A", 12, "SG"), -1},
                                 {"", atom_index(mol, "A", 63, "SG"), -1}};
    std::sort(sg.begin(), sg.end());
    EXPECT_EQ(resolution.AtomsFor(first.GetId()), sg);
    for (const AtomPosition& position : sg) {
        EXPECT_EQ(atom_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(position.index))).alt_loc, 'A');
    }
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

TEST(Resolve, ResidueNamesSelectAtomsAtMicroheterogeneousPositions) {
    const Microheterogeneous structure;
    AnnotationSet set;
    const std::string ser_cb_b =
        add_note(set, {Target::Atom(atom(residue("A", 2, ' ', "SER"), "CB", 'B'))});
    const std::string thr_cb_b =
        add_note(set, {Target::Atom(atom(residue("A", 2, ' ', "THR"), "CB", 'B'))});
    const std::string ser_cb_a =
        add_note(set, {Target::Atom(atom(residue("A", 2, ' ', "SER"), "CB", 'A'))});
    const std::string unnamed_cb_b =
        add_note(set, {Target::Atom(atom(residue("A", 2), "CB", 'B'))});
    const std::string ser = add_note(set, {Target::Residue(residue("A", 2, ' ', "SER"))});
    const std::string thr = add_note(set, {Target::Residue(residue("A", 2, ' ', "THR"))});
    const std::string whole = add_note(set, {Target::Residue(residue("A", 2))});
    const std::string gly = add_note(set, {Target::Residue(residue("A", 2, ' ', "GLY"))});
    const std::string gly_cb_b =
        add_note(set, {Target::Atom(atom(residue("A", 2, ' ', "GLY"), "CB", 'B'))});

    add_two_residue_reference(set, "R", "GS");
    set.AddSequenceMap(two_residue_map("R", "GS", {"GLY", "SER"}));
    const std::string through_map = add_note(set, {Target::ReferenceRange("R", 2, 2)});
    Target cb_through_map = Target::ReferenceRange("R", 2, 2);
    cb_through_map.atom_name = "CB";
    const std::string cb_map = add_note(set, {cb_through_map});

    const Resolution resolution = resolve(set, structure.mol);
    EXPECT_EQ(resolution.AtomsFor(thr_cb_b),
              (std::vector<AtomPosition>{{"", structure.thr_cb, -1}}));
    EXPECT_EQ(resolution.AtomsFor(ser_cb_a),
              (std::vector<AtomPosition>{{"", structure.ser_cb, -1}}));
    EXPECT_EQ(resolution.AtomsFor(unnamed_cb_b),
              (std::vector<AtomPosition>{{"", structure.thr_cb, -1}}));
    EXPECT_TRUE(resolution.AtomsFor(ser_cb_b).empty());
    EXPECT_EQ(resolution.AtomsFor(ser), structure.ser);
    EXPECT_EQ(resolution.AtomsFor(thr), structure.thr);
    EXPECT_EQ(resolution.AtomsFor(whole), joined(structure.ser, structure.thr));
    EXPECT_EQ(resolution.AtomsFor(through_map), structure.ser);
    EXPECT_EQ(resolution.AtomsFor(cb_map), (std::vector<AtomPosition>{{"", structure.ser_cb, -1}}));

    ASSERT_EQ(resolution.Unresolved().size(), 3u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, ser_cb_b);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "residue name SER does not match THR");
    EXPECT_EQ(resolution.Unresolved()[1].annotation_id, gly);
    EXPECT_EQ(resolution.Unresolved()[1].reason, "residue name GLY does not match SER/THR");
    EXPECT_EQ(resolution.Unresolved()[2].annotation_id, gly_cb_b);
    EXPECT_EQ(resolution.Unresolved()[2].reason, "residue name GLY does not match THR");
}

TEST(Resolve, TargetsOnUnobservedResiduesResolveToNothing) {
    // A map of crambin chain A onto an 8-letter reference: construct positions 1 and 2 are
    // unobserved, 3 and 4 are A:1 and A:2, 5 is unobserved, 6 is A:3 and 7 is unobserved;
    // reference position 8 is aligned to nothing.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "TTTTCTCC");
    std::vector<ConstructResidue> residues(7);
    for (const auto& [position, number] :
         {std::make_pair(2, 1), std::make_pair(3, 2), std::make_pair(5, 3)}) {
        ConstructResidue& slot = residues[static_cast<std::size_t>(position)];
        slot.observed = true;
        slot.key = residue("A", number);
    }
    set.AddSequenceMap(SequenceMap("ref", "A", "",
                                   {{RunType::MATCH, 1, 1, 7}, {RunType::REFERENCE_ONLY, 8, -1, 1}},
                                   residues));

    const std::string unobserved = add_note(set, {Target::ReferenceRange("ref", 1, 2)});
    Target ca = Target::ReferenceRange("ref", 5, 5);
    ca.atom_name = "CA";
    const std::string unobserved_atom = add_note(set, {ca});
    const std::string mixed = add_note(set, {Target::ReferenceRange("ref", 2, 3)});
    const std::string unobserved_and_unaligned =
        add_note(set, {Target::ReferenceRange("ref", 7, 8)});
    // Author numbers -1 and 0 are counted back from A:1 over the two unobserved positions.
    const std::string before_first = add_note(set, {Target::ResidueRange("A", -1, ' ', 0, ' ')});
    const std::string unobserved_residue = add_note(set, {Target::Residue(residue("A", 0))});
    ResolveOptions strict;
    strict.strict = true;
    EXPECT_NO_THROW(resolve(set, mol, strict));

    const std::string unaligned = add_note(set, {Target::ReferenceRange("ref", 8, 8)});
    const std::string beyond_run = add_note(set, {Target::ResidueRange("A", -2, ' ', 0, ' ')});
    const std::string elsewhere = add_note(set, {Target::ResidueRange("B", -1, ' ', 0, ' ')});
    const std::string residue_beyond_run = add_note(set, {Target::Residue(residue("A", -2))});
    const Resolution resolution = resolve(set, mol);
    EXPECT_TRUE(resolution.AtomsFor(unobserved).empty());
    EXPECT_TRUE(resolution.AtomsFor(unobserved_atom).empty());
    EXPECT_TRUE(resolution.AtomsFor(unobserved_and_unaligned).empty());
    EXPECT_TRUE(resolution.AtomsFor(before_first).empty());
    EXPECT_TRUE(resolution.AtomsFor(unobserved_residue).empty());
    EXPECT_EQ(resolution.AtomsFor(mixed), positions_where(mol, in_residue("A", 1)));
    std::vector<std::string> unresolved;
    for (const UnresolvedTarget& target : resolution.Unresolved()) {
        unresolved.push_back(target.annotation_id + ": " + target.reason);
    }
    EXPECT_EQ(unresolved,
              (std::vector<std::string>{
                  unaligned + ": no residue ref:8-8", beyond_run + ": no residue A:-2-0",
                  elsewhere + ": no residue B:-1-0", residue_beyond_run + ": no residue A:-2"}));
}

TEST(Resolve, AbsentObservedResiduesStayUnresolvedNextToUnobservedOnes) {
    // A map of crambin chain A onto a 3-letter reference: construct positions 1 and 2 are A:1
    // and A:2, and 3 is unobserved. A:2 is then removed from the molecule, so the map names
    // an observed residue the structure does not hold.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    std::vector<OEChem::OEAtomBase*> doomed;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (in_residue("A", 2)(*a)) {
            doomed.push_back(&*a);
        }
    }
    ASSERT_FALSE(doomed.empty());
    for (OEChem::OEAtomBase* a : doomed) {
        mol.DeleteAtom(a);
    }
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "TTC");
    std::vector<ConstructResidue> residues(3);
    for (int number : {1, 2}) {
        ConstructResidue& slot = residues[static_cast<std::size_t>(number) - 1];
        slot.observed = true;
        slot.key = residue("A", number);
    }
    set.AddSequenceMap(SequenceMap("ref", "A", "", {{RunType::MATCH, 1, 1, 3}}, residues));
    const std::string id = add_note(set, {Target::ReferenceRange("ref", 2, 3)});

    const Resolution lenient = resolve(set, mol);
    EXPECT_TRUE(lenient.AtomsFor(id).empty());
    ASSERT_EQ(lenient.Unresolved().size(), 1u);
    EXPECT_EQ(lenient.Unresolved()[0].annotation_id, id);
    EXPECT_EQ(lenient.Unresolved()[0].reason, "no residue ref:2-3");
    ResolveOptions strict;
    strict.strict = true;
    try {
        resolve(set, mol, strict);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()), "annotation " + id + " target 0: no residue ref:2-3");
    }
}

TEST(Resolve, AbsentObservedResiduesInsideAnEstimatedUnobservedRunStayUnresolved) {
    // Author numbering that jumps back: the map holds A:1, two unobserved positions, A:10 and
    // then A:2. The unobserved run is counted from A:1 as A:2-3, which covers the observed
    // A:2. With A:2 and A:3 removed from the molecule, A:3 is unobserved but A:2 is absent.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    std::vector<OEChem::OEAtomBase*> doomed;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (in_residue("A", 2)(*a) || in_residue("A", 3)(*a)) {
            doomed.push_back(&*a);
        }
    }
    ASSERT_FALSE(doomed.empty());
    for (OEChem::OEAtomBase* a : doomed) {
        mol.DeleteAtom(a);
    }
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "TTCCT");
    std::vector<ConstructResidue> residues(5);
    for (const auto& [position, number] :
         {std::make_pair(0, 1), std::make_pair(3, 10), std::make_pair(4, 2)}) {
        ConstructResidue& slot = residues[static_cast<std::size_t>(position)];
        slot.observed = true;
        slot.key = residue("A", number);
    }
    set.AddSequenceMap(SequenceMap("ref", "A", "", {{RunType::MATCH, 1, 1, 5}}, residues));
    const std::string unobserved = add_note(set, {Target::Residue(residue("A", 3))});
    const std::string unobserved_range = add_note(set, {Target::ResidueRange("A", 3, ' ', 3, ' ')});
    ResolveOptions strict;
    strict.strict = true;
    EXPECT_NO_THROW(resolve(set, mol, strict));

    const std::string absent = add_note(set, {Target::Residue(residue("A", 2))});
    const std::string absent_range = add_note(set, {Target::ResidueRange("A", 2, ' ', 3, ' ')});
    const std::string absent_member =
        add_note(set, {Target::FragmentOfResidues({residue("A", 3), residue("A", 2)})});
    const Resolution lenient = resolve(set, mol);
    EXPECT_TRUE(lenient.AtomsFor(unobserved).empty());
    EXPECT_TRUE(lenient.AtomsFor(unobserved_range).empty());
    std::vector<std::string> unresolved;
    for (const UnresolvedTarget& target : lenient.Unresolved()) {
        unresolved.push_back(target.annotation_id + ": " + target.reason);
    }
    EXPECT_EQ(unresolved, (std::vector<std::string>{absent + ": no residue A:2",
                                                    absent_range + ": no residue A:2-3",
                                                    absent_member + ": no residue A:2"}));
    EXPECT_THROW(resolve(set, mol, strict), std::invalid_argument);
}

TEST(Resolve, UnobservedRunComparesOneLetterCodes) {
    // Crambin with the residues the map calls unobserved removed: G12 and S13 before A:14,
    // then A15, M16 and a residue without a code (17) before A:18, and T19 after it.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    delete_residues(mol, {12, 13, 15, 16, 17, 19});
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "GSPAMXLT");
    set.AddSequenceMap(chain_a_map("ref", "GSPAMXLT", {0, 0, 14, 0, 0, 0, 18, 0}));
    const auto named = [](int number, const std::string& name) {
        return residue("A", number, ' ', name);
    };

    // The code agrees, or one side has none: no name, a name without a code (a nucleotide, a
    // residue no table knows), or X in the construct. MSE has the code of MET. Nothing confirms
    // the count in the run before A:14, so there either code agrees with either number.
    for (const ResidueKey& key :
         {named(12, "GLY"), named(13, "SER"), named(12, "SER"), named(13, "GLY"), named(15, "ALA"),
          named(16, "MET"), named(16, "MSE"), named(19, "THR"), named(15, ""), named(15, "DA"),
          named(15, "G"), named(15, "ZZZ"), named(17, "TRP")}) {
        add_note(set, {Target::Residue(key)});
    }
    add_note(set, {Target::FragmentOfResidues({named(15, "ALA"), named(16, "MSE")})});
    // A range names no residue, so there is nothing to compare.
    add_note(set, {Target::ResidueRange("A", 15, ' ', 17, ' ')});
    EXPECT_NO_THROW(resolve(set, mol, strict_options()));

    std::vector<std::string> expected;
    // A name that occurs nowhere in a terminal run is as unknown as a wrong one at a position
    // the numbers fix.
    for (const ResidueKey& key : {named(12, "ALA"), named(13, "MSE"), named(15, "GLY"),
                                  named(16, "ALA"), named(15, "MSE"), named(19, "SER")}) {
        expected.push_back(add_note(set, {Target::Residue(key)}) +
                           ": no residue A:" + std::to_string(key.number));
    }
    const std::string fragment =
        add_note(set, {Target::FragmentOfResidues({named(15, "ALA"), named(16, "GLY")})});
    expected.push_back(fragment + ": no residue A:16");
    EXPECT_EQ(unresolved_text(resolve(set, mol)), expected);
}

TEST(Resolve, UnobservedRunAcrossANumberingJumpComparesItsWholeRun) {
    // Three unobserved residues between A:10 and A:20. They are counted from A:10 as 11 to 13,
    // but the numbers leave room for nine, so any of the three may be the one a number means.
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, chain_a_pdb({}, {{"ALA", 10}, {"LEU", 20}}));
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "AGSTL");
    set.AddSequenceMap(chain_a_map("ref", "AGSTL", {10, 0, 0, 0, 20}));
    for (const char* name : {"GLY", "SER", "THR"}) {
        add_note(set, {Target::Residue(residue("A", 13, ' ', name))});
    }
    EXPECT_NO_THROW(resolve(set, mol, strict_options()));
    const std::string other = add_note(set, {Target::Residue(residue("A", 13, ' ', "TRP"))});
    const std::string beyond = add_note(set, {Target::Residue(residue("A", 15, ' ', "GLY"))});
    EXPECT_EQ(
        unresolved_text(resolve(set, mol)),
        (std::vector<std::string>{other + ": no residue A:13", beyond + ": no residue A:15"}));
}

TEST(Resolve, HeaderInsertionsInARunAcrossANumberingJumpStayResolved) {
    // SEQRES ALA GLY SER THR LEU with A:10 and A:20 observed. The SEQADV names GLY 13, which
    // counting from A:10 puts on THR.
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, chain_a_pdb({seqres_line({"ALA", "GLY", "SER", "THR", "LEU"}),
                                    seqadv_line("GLY", 13, "CLONING ARTIFACT")},
                                   {{"ALA", 10}, {"LEU", 20}}));
    AnnotationSet set;
    annotate_from_header(mol, set);
    ASSERT_EQ(set.OfKind(KIND_VARIANT).size(), 1u);
    EXPECT_NO_THROW(resolve(set, mol, strict_options()));
}

TEST(Resolve, HeaderInsertionsInATagWhoseNumbersSkipOneStayResolved) {
    // The unobserved tag GLY SER HIS is numbered -3, -2, -1 and MET is 1, so counting back from
    // MET puts SER -2 on GLY and HIS -1 on SER.
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, chain_a_pdb({seqres_line({"GLY", "SER", "HIS", "MET", "ALA", "LEU"}),
                                    seqadv_line("SER", -2, "CLONING ARTIFACT"),
                                    seqadv_line("HIS", -1, "CLONING ARTIFACT")},
                                   {{"MET", 1}, {"ALA", 2}, {"LEU", 3}}));
    AnnotationSet set;
    annotate_from_header(mol, set);
    ASSERT_EQ(set.SequenceMaps().size(), 1u);
    ASSERT_EQ(set.OfKind(KIND_VARIANT).size(), 2u);
    EXPECT_NO_THROW(resolve(set, mol, strict_options()));

    const std::string other = add_note(set, {Target::Residue(residue("A", -1, ' ', "TRP"))});
    EXPECT_EQ(unresolved_text(resolve(set, mol)),
              (std::vector<std::string>{other + ": no residue A:-1"}));

    // The same after the last observed residue, where 4 is skipped: GLY 5 and SER 6 are counted
    // as 4 and 5.
    OEChem::OEGraphMol tail;
    read_pdb_text(tail, chain_a_pdb({seqres_line({"MET", "ALA", "LEU", "GLY", "SER"}),
                                     seqadv_line("GLY", 5, "CLONING ARTIFACT")},
                                    {{"MET", 1}, {"ALA", 2}, {"LEU", 3}}));
    AnnotationSet tail_set;
    annotate_from_header(tail, tail_set);
    ASSERT_EQ(tail_set.OfKind(KIND_VARIANT).size(), 1u);
    EXPECT_NO_THROW(resolve(tail_set, tail, strict_options()));
}

TEST(Resolve, HeaderModifiedResiduesHaveTheirModresParent) {
    // PCA is GLU in the built-in table, but MODRES may name GLN, and the construct follows it.
    for (const auto& [parent, code] : {std::make_pair("GLN", 'Q'), std::make_pair("GLU", 'E')}) {
        SCOPED_TRACE(parent);
        // PCA 12 and VAL 13 are unobserved at the start, PCA 17 between observed residues.
        OEChem::OEGraphMol mol;
        read_pdb_text(
            mol, chain_a_pdb({seqres_line({"PCA", "VAL", "LEU", "LYS", "TRP", "PCA", "HIS", "PHE"}),
                              seqadv_line("PCA", 12, "MODIFIED RESIDUE", ' ', parent, "2"),
                              modres_line("PCA", 12, parent), modres_line("PCA", 17, parent)},
                             {{"LEU", 14}, {"LYS", 15}, {"TRP", 16}, {"HIS", 18}, {"PHE", 19}}));
        AnnotationSet set;
        annotate_from_header(mol, set);
        const std::string sequence = std::string(1, code) + "VLKW" + code + "HF";
        ASSERT_EQ(set.SequenceMaps().size(), 1u);
        ASSERT_EQ(set.SequenceMaps()[0].ConstructSequence(), sequence);
        ASSERT_EQ(set.OfKind(KIND_VARIANT).size(), 1u);
        ASSERT_EQ(set.OfKind(KIND_SITE, SITE_MODIFIED_RESIDUE).size(), 2u);
        // The SEQADV names a UniProt position, which needs a map of that reference.
        add_two_residue_reference(set, "UniProtKB:P00000", "M" + sequence);
        align_to_reference(set, "UniProtKB:P00000", mol, "A");
        EXPECT_NO_THROW(resolve(set, mol, strict_options()));

        // The parent does not make a modified residue agree with every code.
        const std::string other = add_note(set, {Target::Residue(residue("A", 13, ' ', "MSE"))});
        EXPECT_EQ(unresolved_text(resolve(set, mol)),
                  (std::vector<std::string>{other + ": no residue A:13"}));
    }
}

TEST(Resolve, ModifiedResidueParentsComeFromTheSetThenTheTable) {
    // PCA is observed at A:10; the sites point there, so that they resolve themselves.
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, chain_a_pdb({}, {{"PCA", 10}, {"LEU", 13}}));
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "QQEL");
    set.AddSequenceMap(chain_a_map("ref", "QQEL", {10, 0, 0, 13}));
    const std::string on_gln = add_note(set, {Target::Residue(residue("A", 11, ' ', "PCA"))});
    const std::string on_glu = add_note(set, {Target::Residue(residue("A", 12, ' ', "PCA"))});
    const std::vector<std::string> table{on_gln + ": no residue A:11"};
    EXPECT_EQ(unresolved_text(resolve(set, mol)), table);

    // A site on a residue without a name, or without a parent as text, leaves it to the table.
    SiteAnnotation site;
    site.SetSiteType(SITE_MODIFIED_RESIDUE);
    site.AddTarget(Target::Residue(residue("A", 10, ' ', "PCA")));
    set.Add(site);
    site.SetProperty("standard_residue", Value::FromString(""));
    set.Add(site);
    site.SetProperty("standard_residue", Value::FromInt(1));
    set.Add(site);
    SiteAnnotation unnamed;
    unnamed.SetSiteType(SITE_MODIFIED_RESIDUE);
    unnamed.AddTarget(Target::Residue(residue("A", 10)));
    unnamed.SetProperty("standard_residue", Value::FromString("GLN"));
    set.Add(unnamed);
    EXPECT_EQ(unresolved_text(resolve(set, mol)), table);

    // A construct takes parents by residue name, so the site at A:10 counts for A:11 and A:12.
    site.SetProperty("standard_residue", Value::FromString("GLN"));
    set.Add(site);
    EXPECT_EQ(unresolved_text(resolve(set, mol)),
              (std::vector<std::string>{on_glu + ": no residue A:12"}));
}

TEST(Resolve, HeaderInsertionsOnModifiedResiduesTheTableLacksStayResolved) {
    // MODRES gives MLZ, an unobserved cloning artifact, the parent LYS, so the construct has K
    // there.
    OEChem::OEGraphMol mol;
    read_pdb_text(
        mol, chain_a_pdb({seqres_line({"MLZ", "GLY", "ALA", "SER"}),
                          seqadv_line("MLZ", 0, "CLONING ARTIFACT"), modres_line("MLZ", 0, "LYS")},
                         {{"GLY", 1}, {"ALA", 2}, {"SER", 3}}));
    AnnotationSet set;
    annotate_from_header(mol, set);
    ASSERT_EQ(set.SequenceMaps().size(), 1u);
    ASSERT_EQ(set.SequenceMaps()[0].ConstructSequence(), "KGAS");
    ASSERT_EQ(set.OfKind(KIND_VARIANT).size(), 1u);
    EXPECT_NO_THROW(resolve(set, mol, strict_options()));
}

TEST(Resolve, HeaderAnnotationsOnAbsentResiduesAreNotUnresolved) {
    // 2BUK's header lists residues 1-12 of entity 1 as missing.
    OEChem::OEGraphMol buk;
    read_test_molecule(buk, "mmcif/2buk.cif.gz");
    AnnotationSet buk_set;
    annotate_from_header(buk, buk_set);
    ResolveOptions strict;
    strict.strict = true;
    EXPECT_NO_THROW(resolve(buk_set, buk, strict));

    // 1IEP's SEQADV rows name the cloning artifacts A and B 223-228, of which 223 and 224 are
    // unobserved, as insertions on those residues.
    OEChem::OEGraphMol iep;
    read_test_molecule(iep, "1IEP.pdb");
    AnnotationSet iep_set;
    annotate_from_header(iep, iep_set);
    EXPECT_NO_THROW(resolve(iep_set, iep, strict));

    // 2RH1 has seven unobserved expression-tag residues (A -6 to 0) and two missing runs; its
    // three engineered mutations name references the set does not hold.
    OEChem::OEGraphMol rh1;
    read_test_molecule(rh1, "mmcif/2rh1.cif.gz");
    AnnotationSet rh1_set;
    annotate_from_header(rh1, rh1_set);
    std::vector<std::string> unresolved;
    const Resolution rh1_resolution = resolve(rh1_set, rh1);
    for (const UnresolvedTarget& target : rh1_resolution.Unresolved()) {
        const Annotation annotation = rh1_set.Get(target.annotation_id);
        unresolved.push_back(annotation.GetType() + ": " + target.reason);
    }
    EXPECT_EQ(unresolved, (std::vector<std::string>{
                              "substitution: no sequence map for UniProtKB:P07550",
                              "substitution: no sequence map for UniProtKB:P00720",
                              "substitution: no sequence map for UniProtKB:P00720",
                          }));
}

TEST(Resolve, MapResidueNameMismatchIsReported) {
    // The map names A:2 GLY, but the structure holds SER and THR there.
    const Microheterogeneous structure;
    AnnotationSet set;
    add_two_residue_reference(set, "W", "GG");
    set.AddSequenceMap(two_residue_map("W", "GG", {"GLY", "GLY"}));
    const std::string mismatch = add_note(set, {Target::ReferenceRange("W", 2, 2)});
    const std::string partial = add_note(set, {Target::ReferenceRange("W", 1, 2)});

    const Resolution resolution = resolve(set, structure.mol);
    EXPECT_TRUE(resolution.AtomsFor(mismatch).empty());
    EXPECT_EQ(resolution.AtomsFor(partial), structure.gly);
    ASSERT_EQ(resolution.Unresolved().size(), 1u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, mismatch);
    EXPECT_EQ(resolution.Unresolved()[0].reason, "residue name GLY does not match SER/THR");

    ResolveOptions strict;
    strict.strict = true;
    try {
        resolve(set, structure.mol, strict);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()),
                  "annotation " + mismatch + " target 0: residue name GLY does not match SER/THR");
    }
}

TEST(Resolve, ReferenceRangeVisitsOnlyMappedPositions) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    AnnotationSet set;
    ReferenceSequence reference;
    reference.id = "UniProtKB:P0DTD1";
    reference.sequence = read_fasta_sequence("P0DTD1.fasta");
    set.AddReference(reference);
    align_to_reference(set, "UniProtKB:P0DTD1", mol, "A");

    const int last = std::numeric_limits<int>::max();
    const std::string everything =
        add_note(set, {Target::ReferenceRange("UniProtKB:P0DTD1", 1, last)});
    const std::string beyond =
        add_note(set, {Target::ReferenceRange("UniProtKB:P0DTD1", 100000, last)});
    const Resolution resolution = resolve(set, mol);

    const SequenceMap map = set.GetSequenceMap("UniProtKB:P0DTD1", "A");
    std::vector<ResidueKey> mapped;
    for (const ConstructResidue& construct : map.GetResidues()) {
        if (construct.observed) {
            mapped.push_back(construct.key);
        }
    }
    ASSERT_FALSE(mapped.empty());
    const auto is_mapped = [&](const OEChem::OEAtomBase& a) {
        return std::find(mapped.begin(), mapped.end(), residue_key_of(a)) != mapped.end();
    };
    EXPECT_EQ(resolution.AtomsFor(everything), positions_where(mol, is_mapped));
    ASSERT_EQ(resolution.Unresolved().size(), 1u);
    EXPECT_EQ(resolution.Unresolved()[0].annotation_id, beyond);
    EXPECT_EQ(resolution.Unresolved()[0].reason,
              "no residue UniProtKB:P0DTD1:100000-" + std::to_string(last));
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

TEST(Resolve, DesignUnitStoresOneConformerPerComponent) {
    // OEDesignUnit keeps one conformer per component: both its constructor and
    // OEUpdateDesignUnit drop the second conformer of this protein. Every component therefore
    // has one conformer, and conformer 1 is out of range in each. A tag the design unit lacks
    // sets no limit, so its lookup fails for its own reason.
    OEChem::OEMol protein;
    read_test_molecule(protein, "1crn.pdb");
    add_conformer(protein);
    ASSERT_EQ(protein.NumConfs(), 2u);
    OEChem::OEGraphMol ligand;
    ASSERT_TRUE(OEChem::OESmilesToMol(ligand, "CCO"));
    const OEBio::OEDesignUnit du(protein, ligand);
    const auto* protein_component = dynamic_cast<const OEChem::OEMCMolBase*>(&du.GetProtein());
    EXPECT_TRUE(protein_component == nullptr || protein_component->NumConfs() == 1u);

    AnnotationSet set;
    Target protein_sg = Target::Atom(atom(residue("A", 3, ' ', "", "protein"), "SG"));
    protein_sg.conformer = 0;
    Target protein_sg_1 = protein_sg;
    protein_sg_1.conformer = 1;
    Target ligand_component = Target::Component("ligand");
    ligand_component.conformer = 1;
    Target anywhere = Target::Residue(residue("A", 3));
    anywhere.conformer = 0;
    Target beyond = Target::Residue(residue("A", 3));
    beyond.conformer = 1;
    Target absent = Target::Component("cofactors");
    absent.conformer = 1;
    const std::string in_protein = add_note(set, {protein_sg});
    const std::string protein_beyond = add_note(set, {protein_sg_1});
    const std::string in_ligand = add_note(set, {ligand_component});
    const std::string unqualified = add_note(set, {anywhere});
    const std::string out_everywhere = add_note(set, {beyond});
    const std::string no_component = add_note(set, {absent});
    const Resolution resolution = resolve(set, du);

    const unsigned sg = atom_index(du.GetProtein(), "A", 3, "SG");
    EXPECT_EQ(resolution.AtomsFor(in_protein), (std::vector<AtomPosition>{{"protein", sg, 0}}));
    std::vector<AtomPosition> residue_3 =
        positions_where(du.GetProtein(), in_residue("A", 3), "protein");
    for (AtomPosition& position : residue_3) {
        position.conformer = 0;
    }
    EXPECT_EQ(resolution.AtomsFor(unqualified), residue_3);
    EXPECT_TRUE(resolution.AtomsFor(in_ligand).empty());

    EXPECT_EQ(unresolved_text(resolution),
              (std::vector<std::string>{protein_beyond + ": conformer 1 out of range",
                                        in_ligand + ": conformer 1 out of range",
                                        out_everywhere + ": conformer 1 out of range",
                                        no_component + ": no component cofactors"}));
}

TEST(Resolve, DesignUnitConformersAreCheckedPerComponent) {
    // A protein with two conformers and a ligand with one. OEDesignUnit stores one conformer
    // per component, so the components are given to the step under the design-unit overload. A
    // check against the smallest count would reject conformer 1 everywhere.
    OEChem::OEMol protein;
    read_test_molecule(protein, "1crn.pdb");
    add_conformer(protein);
    ASSERT_EQ(protein.NumConfs(), 2u);
    OEChem::OEMol ligand;
    add_residue_atom(ligand, "LIG", 3, ' ', "SG");
    ASSERT_EQ(ligand.NumConfs(), 1u);

    const auto sg_target = [](const std::string& component) {
        Target target = Target::Atom(atom(residue("A", 3, ' ', "", component), "SG"));
        target.conformer = 1;
        return target;
    };
    AnnotationSet set;
    const std::string in_protein = add_note(set, {sg_target("protein")});
    const std::string in_ligand = add_note(set, {sg_target("ligand")});
    const std::string unqualified = add_note(set, {sg_target("")});
    const std::string in_absent = add_note(set, {sg_target("cofactors")});
    const Resolution resolution =
        detail::resolve_components(set, [&](const detail::ComponentVisitor& visit) {
            visit("protein", protein);
            visit("ligand", ligand);
        });

    const std::vector<AtomPosition> protein_sg{{"protein", atom_index(protein, "A", 3, "SG"), 1}};
    EXPECT_EQ(resolution.AtomsFor(in_protein), protein_sg);
    EXPECT_EQ(resolution.AtomsFor(unqualified), protein_sg);
    EXPECT_EQ(unresolved_text(resolution),
              (std::vector<std::string>{in_ligand + ": conformer 1 out of range",
                                        in_absent + ": no atom cofactors/A:3.SG"}));
}

TEST(Resolve, DesignUnitUsesTheMinimumConformerCount) {
    // Two cofactors share the tag "cofactors", one with two conformers and one with one, in
    // either order: a conformer resolves only when both have it.
    OEChem::OEMol two;
    const unsigned two_atom = add_residue_atom(two, "LIG", 1, ' ', "C1");
    add_conformer(two);
    ASSERT_EQ(two.NumConfs(), 2u);
    OEChem::OEMol one;
    add_residue_atom(one, "LIG", 2, ' ', "C1");
    add_residue_atom(one, "LIG", 2, ' ', "C2");
    ASSERT_EQ(one.NumConfs(), 1u);

    Target first = Target::Component("cofactors");
    first.conformer = 0;
    Target second = Target::Residue(residue("A", 1, ' ', "", "cofactors"));
    second.conformer = 1;
    AnnotationSet set;
    const std::string in_range = add_note(set, {first});
    const std::string beyond = add_note(set, {second});
    for (const bool two_first : {true, false}) {
        SCOPED_TRACE(two_first);
        const Resolution resolution =
            detail::resolve_components(set, [&](const detail::ComponentVisitor& visit) {
                visit("cofactors", two_first ? two : one);
                visit("cofactors", two_first ? one : two);
            });
        EXPECT_EQ(resolution.AtomsFor(in_range),
                  (std::vector<AtomPosition>{{"cofactors", two_atom, 0}, {"cofactors", 1, 0}}));
        EXPECT_TRUE(resolution.AtomsFor(beyond).empty());
        EXPECT_EQ(unresolved_text(resolution),
                  (std::vector<std::string>{beyond + ": conformer 1 out of range"}));
    }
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

TEST(Resolve, ReferenceRangeFiltersByComponent) {
    const TwoComponents structure;
    ASSERT_FALSE(structure.protein_1.empty());
    ASSERT_FALSE(structure.ligand_1.empty());
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "TT");
    set.AddSequenceMap(chain_a_map("ref", "TT", {1, 2}, "protein"));
    set.AddSequenceMap(chain_a_map("ref", "TT", {1, 2}, "ligand"));
    const auto in_component = [](const std::string& component) {
        Target target = Target::ReferenceRange("ref", 1, 1);
        target.component = component;
        return target;
    };
    const std::string everywhere = add_note(set, {in_component("")});
    const std::string in_protein = add_note(set, {in_component("protein")});
    const std::string in_ligand = add_note(set, {in_component("ligand")});
    const std::string in_absent = add_note(set, {in_component("cofactors")});
    const Resolution resolution = resolve(set, structure.du);
    EXPECT_EQ(resolution.AtomsFor(everywhere), joined(structure.ligand_1, structure.protein_1));
    EXPECT_EQ(resolution.AtomsFor(in_protein), structure.protein_1);
    EXPECT_EQ(resolution.AtomsFor(in_ligand), structure.ligand_1);
    EXPECT_EQ(unresolved_text(resolution),
              (std::vector<std::string>{in_absent + ": no sequence map for ref"}));
}

TEST(Resolve, TwoMapsDeduplicateAtoms) {
    // A map without a component and one of the protein both lead to the protein's A:1.
    const TwoComponents structure;
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "TT");
    set.AddSequenceMap(chain_a_map("ref", "TT", {1, 2}));
    set.AddSequenceMap(chain_a_map("ref", "TT", {1, 2}, "protein"));
    const std::string id = add_note(set, {Target::ReferenceRange("ref", 1, 1)});
    const Resolution resolution = resolve(set, structure.du);
    const std::vector<AtomPosition> expected = joined(structure.ligand_1, structure.protein_1);
    EXPECT_EQ(resolution.AtomsFor(id), expected);
    EXPECT_EQ(resolution.AtomsFor(id, ROLE_SUBJECT), expected);
    ASSERT_FALSE(structure.protein_1.empty());
    EXPECT_EQ(resolution.AnnotationsOn(structure.protein_1.front()),
              (std::vector<std::string>{id}));
}

TEST(Resolve, EmptyComponentMapOnADesignUnit) {
    // A map without a component places its positions in every component, but is not a map of
    // any one component.
    const TwoComponents structure;
    AnnotationSet set;
    add_two_residue_reference(set, "ref", "GTT");
    set.AddSequenceMap(chain_a_map("ref", "GTT", {0, 1, 2}));
    const std::string first = add_note(set, {Target::ReferenceRange("ref", 2, 2)});
    const std::string unobserved = add_note(set, {Target::ReferenceRange("ref", 1, 1)});
    Target in_protein = Target::ReferenceRange("ref", 2, 2);
    in_protein.component = "protein";
    const std::string filtered = add_note(set, {in_protein});
    const Resolution resolution = resolve(set, structure.du);
    EXPECT_EQ(resolution.AtomsFor(first), joined(structure.ligand_1, structure.protein_1));
    EXPECT_TRUE(resolution.AtomsFor(unobserved).empty());
    EXPECT_EQ(unresolved_text(resolution),
              (std::vector<std::string>{filtered + ": no sequence map for ref"}));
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

} // namespace vallis::chem::annotation
