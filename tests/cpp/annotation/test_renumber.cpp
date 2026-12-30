/// \file test_renumber.cpp
/// \brief renumber_residues on sets with every target form and sequence maps.

#include "annotation_test_helpers.h"

#include "vallis/chem/hierarchy.h"

#include <nlohmann/json.hpp>

#include <gtest/gtest.h>

#include <oechem.h>

#include <algorithm>
#include <initializer_list>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;
using vallis::chem::annotation::test::atom;
using vallis::chem::annotation::test::make_rich_set;
using vallis::chem::annotation::test::read_test_molecule;
using vallis::chem::annotation::test::residue;
using vallis::chem::hierarchy::RenumberedResidue;
using vallis::chem::hierarchy::ResidueRenumbering;
using vallis::chem::hierarchy::ResidueTable;

namespace {

/// A residue of chain A without insertion codes.
RenumberedResidue moved(int from, int to, const std::string& name = "GLY") {
    return {residue("A", from, name), residue("A", to, name)};
}

RenumberedResidue heterogen(int from, int to, const std::string& name) {
    RenumberedResidue entry = moved(from, to, name);
    entry.polymer = false;
    return entry;
}

/// GLY residues of chain A, each given as (old number, new number).
ResidueRenumbering glycines(std::initializer_list<std::pair<int, int>> pairs) {
    std::vector<RenumberedResidue> residues;
    for (const auto& [from, to] : pairs) {
        residues.push_back(moved(from, to));
    }
    return ResidueRenumbering(std::move(residues));
}

ResidueKey in_component(ResidueKey key, const std::string& component) {
    key.component = component;
    return key;
}

Annotation note(std::vector<Target> targets) {
    Annotation a("note");
    for (Target& target : targets) {
        a.AddTarget(std::move(target));
    }
    return a;
}

AnnotationSet set_of(std::vector<Target> targets) {
    AnnotationSet s;
    s.Add(note(std::move(targets)));
    return s;
}

Target range(int begin, int end, const std::string& component = "") {
    return Target::ResidueRange("A", begin, ' ', end, ' ', ROLE_SUBJECT, component);
}

std::vector<Target> targets_of(const AnnotationSet& set, const std::string& id = "a1") {
    return set.Get(id).GetTargets();
}

/// Check the name too, which key equality ignores.
void expect_key(const ResidueKey& key, const ResidueKey& expected) {
    EXPECT_EQ(key, expected) << key.number << " is not " << expected.number;
    EXPECT_EQ(key.name, expected.name);
}

/// Expect std::invalid_argument with every given text in its message, and the set unchanged.
void expect_refused(const AnnotationSet& set, const ResidueRenumbering& renumbering,
                    const std::vector<std::string>& texts, const std::string& component = "") {
    const std::string before = to_json(set);
    try {
        renumber_residues(set, renumbering, component);
        ADD_FAILURE() << "nothing was thrown";
    } catch (const std::invalid_argument& e) {
        for (const std::string& text : texts) {
            EXPECT_NE(std::string(e.what()).find(text), std::string::npos)
                << "'" << text << "' is not in: " << e.what();
        }
    }
    EXPECT_EQ(to_json(set), before);
}

ReferenceSequence reference_r() {
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "MKVLATGHEW";
    return r;
}

ConstructResidue observed(char code, const ResidueKey& key) {
    ConstructResidue position;
    position.code = code;
    position.observed = true;
    position.key = key;
    return position;
}

/// A map of chain A on the reference ``r`` whose positions are all observed.
SequenceMap map_of(const std::vector<int>& numbers, const std::string& component = "") {
    std::vector<std::pair<int, ResidueKey>> pairs;
    pairs.reserve(numbers.size());
    for (const int number : numbers) {
        pairs.emplace_back(static_cast<int>(pairs.size()) + 1, residue("A", number, "GLY"));
    }
    return sequence_map_from_pairs("r", "A", pairs, component);
}

AnnotationSet set_with_map(const SequenceMap& map) {
    AnnotationSet s;
    s.AddReference(reference_r());
    s.AddSequenceMap(map);
    return s;
}

/// Every residue of the molecule moved by the shift.
ResidueRenumbering shifted(const OEChem::OEMolBase& mol, int shift, bool back = false) {
    std::vector<RenumberedResidue> residues;
    const ResidueTable table(mol);
    for (const auto& entry : table.Residues()) {
        ResidueKey to = entry.key;
        to.number += shift;
        const bool polymer =
            !OEChem::OEAtomGetResidue(mol.GetAtom(OEChem::OEHasAtomIdx(
                                          static_cast<unsigned int>(entry.atom_indices.front()))))
                 .IsHetAtom();
        residues.push_back(back ? RenumberedResidue{to, entry.key, polymer}
                                : RenumberedResidue{entry.key, to, polymer});
    }
    return ResidueRenumbering(std::move(residues));
}

// --- rename_chains
// ------------------------------------------------------------------------------

ResidueKey glycine(const std::string& chain, int number, const std::string& component = "") {
    return {chain, number, ' ', "GLY", component};
}

/// Every chain of the keys of a target, with its component, in the order of the fields.
std::vector<std::string> chains_in(const Target& t) {
    std::vector<std::string> out;
    const auto add = [&out](const ResidueKey& key) { out.push_back(key.chain + key.component); };
    switch (t.form) {
        case TargetForm::ATOM:
            add(t.atom.residue);
            break;
        case TargetForm::RESIDUE:
            add(t.residue);
            break;
        case TargetForm::RESIDUE_RANGE:
        case TargetForm::REFERENCE_RANGE:
            out.push_back(t.chain + t.component);
            break;
        default:
            for (const AtomKey& a : t.atoms) add(a.residue);
            for (const ResidueKey& r : t.residues) add(r);
            for (const AtomKey& a : t.begin_atoms) add(a.residue);
            for (const AtomKey& a : t.end_atoms) add(a.residue);
            break;
    }
    return out;
}

TEST(AnnotationRenameChains, EveryTargetFormFollows) {
    const AtomKey a{glycine("A", 1), "CA", ' '};
    const AtomKey b{glycine("B", 1), "CA", ' '};
    Target of_chain = Target::ReferenceRange("P1", 1, 3);
    of_chain.chain = "A";
    const std::vector<Target> targets = {
        Target::Atom(a),
        Target::Residue(glycine("B", 2)),
        range(1, 3),
        Target::FragmentOfAtoms({a, b}),
        Target::FragmentOfResidues({glycine("B", 1), glycine("C", 1)}),
        Target::Interaction("contact", {a}, {b}),
        of_chain,
        Target::ReferenceRange("P1", 1, 3),
        Target::Component("A"),
    };
    const AnnotationSet set = set_of(targets);
    const AnnotationSet swapped = rename_chains(set, {{"A", "B"}, {"B", "A"}});
    std::vector<std::vector<std::string>> chains;
    for (const Target& target : targets_of(swapped)) chains.push_back(chains_in(target));
    EXPECT_EQ(chains,
              (std::vector<std::vector<std::string>>{
                  {"B"}, {"A"}, {"B"}, {"B", "A"}, {"A", "C"}, {"B", "A"}, {"B"}, {""}, {}}));
    EXPECT_EQ(targets_of(swapped)[8].component, "A");
    EXPECT_EQ(targets_of(swapped)[0].atom.residue.name, "GLY");
    EXPECT_EQ(to_json(rename_chains(swapped, {{"A", "B"}, {"B", "A"}})), to_json(set));
    EXPECT_EQ(targets_of(set)[0].atom.residue.chain, "A");
}

TEST(AnnotationRenameChains, OnlyTheComponentChanges) {
    const AnnotationSet set =
        set_of({Target::Residue(glycine("A", 1)), Target::Residue(glycine("A", 1, "protein")),
                range(1, 3, "protein")});
    const auto chains = [](const AnnotationSet& s) {
        std::vector<std::string> out;
        for (const Target& target : targets_of(s)) out.push_back(chains_in(target).front());
        return out;
    };
    EXPECT_EQ(chains(rename_chains(set, {{"A", "X"}})),
              (std::vector<std::string>{"X", "Aprotein", "Aprotein"}));
    EXPECT_EQ(chains(rename_chains(set, {{"A", "X"}}, "protein")),
              (std::vector<std::string>{"A", "Xprotein", "Xprotein"}));
    EXPECT_EQ(chains(rename_chains(set, {{"A", "X"}}, "ligand")), chains(set));
}

TEST(AnnotationRenameChains, SequenceMapsFollow) {
    ConstructResidue seen;
    seen.code = 'G';
    seen.observed = true;
    seen.key = glycine("A", 1);
    ConstructResidue unseen;
    unseen.code = 'A';
    AnnotationSet set;
    ReferenceSequence reference;
    reference.id = "P1";
    reference.sequence = "GA";
    set.AddReference(reference);
    set.AddSequenceMap(SequenceMap("P1", "A", "", {{RunType::MATCH, 1, 1, 2}}, {seen, unseen}));
    const AnnotationSet renamed = rename_chains(set, {{"A", "LONG"}});
    const std::vector<SequenceMap> maps = renamed.SequenceMaps();
    ASSERT_EQ(maps.size(), 1u);
    const SequenceMap& map = maps[0];
    EXPECT_EQ(map.GetChain(), "LONG");
    EXPECT_EQ(map.ResidueToReference(glycine("LONG", 1)), 1);
    EXPECT_EQ(map.ResidueToReference(glycine("A", 1)), -1);
    EXPECT_EQ(map.GetResidues()[1].key.chain, "");
    EXPECT_EQ(to_json(rename_chains(renamed, {{"LONG", "A"}})), to_json(set));
}

TEST(AnnotationRenameChains, RefusesBadNames) {
    const AnnotationSet set =
        set_of({Target::Residue(glycine("A", 1)), Target::Residue(glycine("C", 1)),
                Target::Residue(glycine("D", 1, "protein"))});
    using Names = std::map<std::string, std::string>;
    for (const Names& names : {Names{{"A", ""}}, Names{{"A", "A,B"}}, Names{{"A", "A B"}},
                               Names{{"A", "A:B"}}, Names{{"A", "A;B"}}, Names{{"A", "A'"}},
                               Names{{"A", "C"}}, Names{{"A", "X"}, {"C", "X"}}}) {
        EXPECT_THROW(rename_chains(set, names), std::invalid_argument) << names.begin()->second;
    }
    // A chain of another component does not count, and one that no key names is ignored.
    EXPECT_NO_THROW(rename_chains(set, {{"A", "D"}}));
    EXPECT_EQ(to_json(rename_chains(set, {{"Z", "Y"}})), to_json(set));
    EXPECT_EQ(to_json(rename_chains(set, {{"A", "A"}})), to_json(set));
    EXPECT_EQ(to_json(rename_chains(set, {})), to_json(set));
}

} // namespace

TEST(RenumberAnnotations, EveryTargetFormMoves) {
    const ResidueKey first = residue("A", 10, "GLY");
    const ResidueKey second = residue("A", 11, "GLY");
    const ResidueKey new_first = residue("A", 110, "GLY");
    const ResidueKey new_second = residue("A", 111, "GLY", 'B');
    const Target reference_range = Target::ReferenceRange("r", 10, 11);
    const Target component = Target::Component("A");
    const Target point = Target::Point({10.0, 11.0, 12.0});

    AnnotationSet s;
    s.Add(note({Target::Atom(atom(first, "CA", 'B'), ROLE_ANCHOR)}));
    s.Add(note({Target::Residue(second)}));
    s.Add(note({range(10, 11)}));
    s.Add(note({Target::FragmentOfAtoms({atom(first, "N"), atom(second, "C", 'A')})}));
    s.Add(note({Target::FragmentOfResidues({second, first})}));
    s.Add(note({Target::Interaction("hydrogen_bond", {atom(first, "N"), atom(first, "CA")},
                                    {atom(second, "O")})}));
    s.Add(note({reference_range, component, point}));
    const AnnotationSet out = renumber_residues(
        s, ResidueRenumbering({moved(10, 110), {residue("A", 11, "GLY"), new_second}}));

    ASSERT_EQ(out.Size(), 7U);
    const Target moved_atom = targets_of(out, "a1").at(0);
    EXPECT_EQ(moved_atom, Target::Atom(atom(new_first, "CA", 'B'), ROLE_ANCHOR));
    EXPECT_EQ(moved_atom.atom.residue.name, "GLY");
    EXPECT_EQ(targets_of(out, "a2").at(0), Target::Residue(new_second));
    EXPECT_EQ(targets_of(out, "a2").at(0).residue.name, "GLY");
    EXPECT_EQ(targets_of(out, "a3").at(0), Target::ResidueRange("A", 110, ' ', 111, 'B'));
    EXPECT_EQ(targets_of(out, "a4").at(0),
              Target::FragmentOfAtoms({atom(new_first, "N"), atom(new_second, "C", 'A')}));
    EXPECT_EQ(targets_of(out, "a5").at(0), Target::FragmentOfResidues({new_second, new_first}));
    EXPECT_EQ(targets_of(out, "a6").at(0),
              Target::Interaction("hydrogen_bond", {atom(new_first, "N"), atom(new_first, "CA")},
                                  {atom(new_second, "O")}));
    EXPECT_EQ(targets_of(out, "a7"), (std::vector<Target>{reference_range, component, point}));
}

TEST(RenumberAnnotations, QueriesFindTheNewNumbers) {
    AnnotationSet s = set_of({Target::Atom(atom(residue("A", 10, "GLY"), "CA"))});
    s.Add(note({range(10, 11)}));
    AnnotationSet out = renumber_residues(s, glycines({{10, 110}, {11, 111}}));
    EXPECT_EQ(out.ForResidue(residue("A", 110, "GLY")).size(), 2U);
    EXPECT_EQ(out.ForAtom(atom(residue("A", 110, "GLY"), "CA")).size(), 1U);
    EXPECT_TRUE(out.ForResidue(residue("A", 10, "GLY")).empty());
    out.Remove("a1");
    EXPECT_EQ(out.ForResidue(residue("A", 110, "GLY")).size(), 1U);
}

TEST(RenumberAnnotations, SequenceMapsMove) {
    ConstructResidue unobserved;
    unobserved.code = 'T';
    unobserved.expression_tag = true;
    unobserved.key = residue("A", 4, "THR");
    const SequenceMap map(
        "r", "A", "",
        {{RunType::MATCH, 1, 1, 2}, {RunType::REFERENCE_ONLY, 3, -1, 1}, {RunType::MATCH, 4, 3, 2}},
        {observed('M', residue("A", 1, "MET")), observed('K', residue("A", 2, "")),
         observed('A', residue("A", 3, "ALA")), unobserved});
    const AnnotationSet s = set_with_map(map);
    const AnnotationSet out = renumber_residues(
        s, ResidueRenumbering({moved(1, 51, "MET"), moved(2, 52, "LYS"), moved(3, 53, "ALA")}));

    const SequenceMap before = s.GetSequenceMap("r", "A");
    const SequenceMap after = out.GetSequenceMap("r", "A");
    for (const int number : {1, 2, 3}) {
        EXPECT_EQ(after.ResidueToReference(residue("A", number + 50, "")),
                  before.ResidueToReference(residue("A", number, "")));
        EXPECT_EQ(after.ResidueToReference(residue("A", number, "")), -1);
    }
    ASSERT_EQ(after.GetRuns().size(), before.GetRuns().size());
    for (std::size_t i = 0; i < after.GetRuns().size(); ++i) {
        EXPECT_EQ(after.GetRuns()[i].type, before.GetRuns()[i].type);
        EXPECT_EQ(after.GetRuns()[i].reference_begin, before.GetRuns()[i].reference_begin);
        EXPECT_EQ(after.GetRuns()[i].construct_begin, before.GetRuns()[i].construct_begin);
        EXPECT_EQ(after.GetRuns()[i].length, before.GetRuns()[i].length);
    }
    EXPECT_GT(before.GetIdentity(), 0.0);
    EXPECT_DOUBLE_EQ(after.GetIdentity(), before.GetIdentity());
    EXPECT_DOUBLE_EQ(after.GetCoverage(), before.GetCoverage());
    ASSERT_EQ(after.GetResidues().size(), 4U);
    expect_key(after.GetResidues()[0].key, residue("A", 51, "MET"));
    expect_key(after.GetResidues()[1].key, residue("A", 52, ""));
    EXPECT_FALSE(after.GetResidues()[3].observed);
    EXPECT_TRUE(after.GetResidues()[3].expression_tag);
    expect_key(after.GetResidues()[3].key, unobserved.key);
}

TEST(RenumberAnnotations, SequenceMapsKeepTheirOrder) {
    AnnotationSet s = set_with_map(map_of({1, 2}, "protein"));
    ReferenceSequence other = reference_r();
    other.id = "q";
    s.AddReference(other);
    s.AddSequenceMap(sequence_map_from_pairs("q", "A", {{3, residue("A", 1, "GLY")}}));
    s.AddSequenceMap(map_of({2}));
    const AnnotationSet out = renumber_residues(s, glycines({{1, 11}, {2, 12}}));
    const std::vector<SequenceMap> maps = out.SequenceMaps();
    ASSERT_EQ(maps.size(), 3U);
    EXPECT_TRUE(maps[0].SameContent(s.GetSequenceMap("r", "A", "protein")));
    EXPECT_EQ(maps[1].GetReferenceId(), "q");
    EXPECT_EQ(maps[1].ResidueToReference(residue("A", 11, "")), 3);
    EXPECT_EQ(maps[2].GetReferenceId(), "r");
    EXPECT_EQ(maps[2].ResidueToReference(residue("A", 12, "")), 1);
    EXPECT_TRUE(out.HasSequenceMap("r", "A"));
}

TEST(RenumberAnnotations, IdsOrderAndReferencesStay) {
    AnnotationSet s = make_rich_set();
    s.Remove("a2");
    s.Add(RegionAnnotation::OfResidues(REGION_HELIX, "A", 10, ' ', 20, 'A'));
    std::vector<RenumberedResidue> residues;
    for (const ResidueKey& key : {residue("A", 10, "GLY"), residue("A", 20, "ALA", 'A'),
                                  residue("A", 41, "HIS", 'B'), residue("A", 145, "CYS")}) {
        ResidueKey to = key;
        to.number += 100;
        residues.push_back({key, to});
    }
    const AnnotationSet out = renumber_residues(s, ResidueRenumbering(residues));
    EXPECT_EQ(out.References(), s.References());

    // Every field but the targets is equal, the order of the annotations included.
    nlohmann::json before = nlohmann::json::parse(to_json(s));
    nlohmann::json after = nlohmann::json::parse(to_json(out));
    EXPECT_NE(before, after);
    for (nlohmann::json* document : {&before, &after}) {
        for (nlohmann::json& annotation : document->at("annotations")) {
            annotation.erase("targets");
        }
    }
    EXPECT_EQ(before, after);

    for (RenumberedResidue& entry : residues) {
        std::swap(entry.from, entry.to);
    }
    EXPECT_EQ(to_json(renumber_residues(out, ResidueRenumbering(residues))), to_json(s));
}

TEST(RenumberAnnotations, IdCounterCarriesOver) {
    AnnotationSet s;
    const Annotation on_residue = note({Target::Residue(residue("A", 10, "GLY"))});
    s.Add(on_residue);
    s.Add(on_residue);
    s.Remove("a2");
    AnnotationSet out = renumber_residues(s, glycines({{10, 20}}));
    AnnotationSet unchanged = renumber_residues(s, ResidueRenumbering());
    EXPECT_EQ(s.Add(on_residue), "a3");
    EXPECT_EQ(out.Add(on_residue), "a3");
    EXPECT_EQ(unchanged.Add(on_residue), "a3");
}

TEST(RenumberAnnotations, OtherComponentsStay) {
    const ResidueKey protein = in_component(residue("A", 10, "GLY"), "protein");
    const ResidueKey ligand = in_component(residue("A", 10, "GLY"), "ligand");
    const ResidueKey new_protein = in_component(residue("A", 20, "GLY"), "protein");
    const Target mixed = Target::Interaction(
        "hydrogen_bond", {atom(protein, "N"), atom(ligand, "O1")}, {atom(ligand, "O2")});
    const AnnotationSet s = set_of({Target::Residue(protein), Target::Residue(ligand),
                                    Target::Residue(residue("A", 10, "GLY")), mixed,
                                    Target::FragmentOfResidues({ligand, protein})});
    const ResidueRenumbering renumbering = glycines({{10, 20}});

    EXPECT_EQ(targets_of(renumber_residues(s, renumbering, "protein")),
              (std::vector<Target>{
                  Target::Residue(new_protein), Target::Residue(ligand),
                  Target::Residue(residue("A", 10, "GLY")),
                  Target::Interaction("hydrogen_bond", {atom(new_protein, "N"), atom(ligand, "O1")},
                                      {atom(ligand, "O2")}),
                  Target::FragmentOfResidues({ligand, new_protein})}));
    std::vector<Target> without_component = targets_of(s);
    without_component[2].residue.number = 20;
    EXPECT_EQ(targets_of(renumber_residues(s, renumbering)), without_component);
}

TEST(RenumberAnnotations, RangesMoveByTheirOwnComponent) {
    // Reversed, so a range that wrongly took part would throw.
    const ResidueRenumbering reversed = glycines({{10, 12}, {11, 11}, {12, 10}});
    const AnnotationSet s = set_of({range(10, 12, "ligand"), range(10, 12)});
    EXPECT_EQ(targets_of(renumber_residues(s, reversed, "protein")), targets_of(s));
    expect_refused(s, reversed, {"annotation a1"}, "ligand");
    EXPECT_EQ(targets_of(renumber_residues(s, glycines({{10, 20}, {12, 22}}), "ligand")),
              (std::vector<Target>{range(20, 22, "ligand"), range(10, 12)}));
}

TEST(RenumberAnnotations, SequenceMapsMoveByTheirComponent) {
    AnnotationSet s = set_with_map(map_of({1, 2}, "protein"));
    s.AddSequenceMap(map_of({1, 2}));
    const AnnotationSet out = renumber_residues(s, glycines({{1, 11}, {2, 12}}), "protein");
    const ResidueKey new_key = in_component(residue("A", 11, "GLY"), "protein");
    EXPECT_EQ(out.GetSequenceMap("r", "A", "protein").ResidueToReference(new_key), 1);
    EXPECT_TRUE(out.GetSequenceMap("r", "A").SameContent(s.GetSequenceMap("r", "A")));
}

TEST(RenumberAnnotations, AbsentResidueMovesWithItsNeighbours) {
    const ResidueRenumbering renumbering = glycines({{10, 110}, {11, 111}, {14, 114}});
    const AnnotationSet s = set_of({Target::Residue(residue("A", 12, "SER")), range(11, 13),
                                    range(12, 13), Target::Residue(residue("B", 12, "SER"))});
    const std::vector<Target> targets = targets_of(renumber_residues(s, renumbering));
    expect_key(targets.at(0).residue, residue("A", 112, "SER"));
    EXPECT_EQ(targets.at(1), range(111, 113));
    EXPECT_EQ(targets.at(2), range(112, 113));
    expect_key(targets.at(3).residue, residue("B", 12, "SER"));
}

TEST(RenumberAnnotations, NoPlaceThrowsAndNamesTheAnnotation) {
    const ResidueRenumbering split = glycines({{11, 111}, {14, 112}});
    const ResidueKey absent = residue("A", 12, "SER");
    for (const Target& target :
         {Target::Residue(absent), Target::Atom(atom(absent, "CA")),
          Target::FragmentOfResidues({absent}), Target::FragmentOfAtoms({atom(absent, "CA")}),
          Target::Interaction("contact", {atom(residue("A", 11, "GLY"), "N")}, {atom(absent, "O")}),
          Target::Interaction("contact", {atom(absent, "O")}, {atom(residue("A", 11, "GLY"), "N")}),
          range(11, 12), range(12, 14)}) {
        AnnotationSet s = set_of({Target::Residue(residue("A", 11, "GLY"))});
        Annotation named = note({target});
        named.SetId("broken");
        s.Add(named);
        expect_refused(s, split, {"annotation broken", "A:12"});
    }
}

TEST(RenumberAnnotations, SharedPositionThrows) {
    const ResidueRenumbering renumbering(
        {moved(300, 300), moved(301, 301), heterogen(500, 301, "LIG")});
    expect_refused(set_of({Target::Residue(residue("A", 301, "GLY"))}), renumbering,
                   {"annotation a1", "A:301"});
    expect_refused(set_of({Target::Atom(atom(residue("A", 500, "LIG"), "C1"))}), renumbering,
                   {"annotation a1", "A:500"});
    expect_refused(set_with_map(map_of({300, 301})), renumbering, {"'r'", "'A'", "A:301"});
    const AnnotationSet neither =
        set_of({Target::Residue(residue("A", 300, "GLY")), Target::Residue(residue("B", 301, ""))});
    EXPECT_EQ(to_json(renumber_residues(neither, renumbering)), to_json(neither));
}

TEST(RenumberAnnotations, ResiduesThatShareAPositionMayMoveTogether) {
    const Target serine = Target::Residue(residue("A", 22, "SER"));
    const ResidueRenumbering together({moved(22, 5, "PRO"), moved(22, 5, "SER")});
    EXPECT_EQ(targets_of(renumber_residues(set_of({serine, range(22, 22)}), together)),
              (std::vector<Target>{Target::Residue(residue("A", 5, "SER")), range(5, 5)}));

    const ResidueRenumbering apart({moved(22, 5, "PRO"), moved(22, 6, "SER")});
    EXPECT_EQ(targets_of(renumber_residues(set_of({serine}), apart)).at(0).residue.number, 6);
    // The end of a range has no name, so it cannot say which of the two it means.
    expect_refused(set_of({range(22, 22)}), apart, {"annotation a1", "A:22"});

    // A third residue at the shared new position is another residue, even beside the pair.
    const ResidueRenumbering joined({moved(22, 5, "PRO"), moved(22, 5, "SER"), moved(23, 5)});
    expect_refused(set_of({serine}), joined, {"annotation a1", "A:22"});
}

TEST(RenumberAnnotations, RangeThatWouldCoverOthersThrows) {
    expect_refused(set_of({range(10, 12)}), glycines({{10, 10}, {11, 50}, {12, 12}}),
                   {"annotation a1", "A:10-12"});
    // A water that ends inside the range counts, and so does one that was in it.
    expect_refused(set_of({range(10, 12)}),
                   ResidueRenumbering({moved(10, 110), moved(12, 112), heterogen(401, 111, "HOH")}),
                   {"annotation a1", "A:10-12"});
    expect_refused(set_of({range(10, 12)}),
                   ResidueRenumbering({moved(10, 110), heterogen(11, 11, "HOH"), moved(12, 112)}),
                   {"annotation a1", "A:10-12"});
    const AnnotationSet out = renumber_residues(
        set_of({range(10, 12)}), ResidueRenumbering({moved(10, 110), heterogen(11, 111, "HOH"),
                                                     moved(12, 112), heterogen(401, 401, "HOH")}));
    EXPECT_EQ(targets_of(out).at(0), range(110, 112));
}

TEST(RenumberAnnotations, RangeEndThatWouldNameAnotherResidueThrows) {
    // The range would still cover the same three residues, but its end names two of them.
    expect_refused(set_of({range(10, 12)}), glycines({{10, 10}, {11, 12}, {12, 12}}),
                   {"annotation a1", "A:12"});
}

TEST(RenumberAnnotations, RangeCoversByInsertionCode) {
    const ResidueRenumbering renumbering({moved(52, 52),
                                          {residue("A", 53, "GLY"), residue("A", 52, "GLY", 'A')},
                                          {residue("A", 54, "GLY"), residue("A", 52, "GLY", 'B')}});
    const AnnotationSet out = renumber_residues(set_of({range(52, 53)}), renumbering);
    EXPECT_EQ(targets_of(out).at(0), Target::ResidueRange("A", 52, ' ', 52, 'A'));
}

TEST(RenumberAnnotations, RangeOverAReversedChainThrows) {
    const ResidueRenumbering reversed = glycines({{10, 12}, {11, 11}, {12, 10}});
    expect_refused(set_of({range(10, 12)}), reversed, {"annotation a1", "A:10-12"});
    const AnnotationSet out =
        renumber_residues(set_of({range(10, 10), Target::Residue(residue("A", 12, ""))}), reversed);
    EXPECT_EQ(targets_of(out).at(0), range(12, 12));
    EXPECT_EQ(targets_of(out).at(1).residue.number, 10);
}

TEST(RenumberAnnotations, SequenceMapErrorsNameTheReferenceAndTheChain) {
    expect_refused(set_with_map(map_of({11, 12})), glycines({{11, 111}, {14, 112}}),
                   {"'r'", "'A'", "A:12", "no place"});
    // The absent residues 9 and 69 follow different neighbors and meet at 99.
    expect_refused(set_with_map(map_of({9, 69})), glycines({{10, 100}, {20, 50}}),
                   {"'r'", "'A'", "A:69", "repeat"});
}

TEST(RenumberAnnotations, NoChangeGivesAnEqualSet) {
    AnnotationSet s = make_rich_set();
    s.AddSequenceMap(sequence_map_from_pairs(
        "bare", "A", {{1, residue("A", 145, "CYS")}, {3, residue("A", 146, "ASP")}}));
    EXPECT_EQ(to_json(renumber_residues(s, ResidueRenumbering())), to_json(s));
    const ResidueRenumbering unchanged({moved(145, 145, "CYS"), moved(146, 146, "ASP")});
    EXPECT_EQ(to_json(renumber_residues(s, unchanged)), to_json(s));
    // Another chain changes, so the set is rewritten.
    const ResidueRenumbering elsewhere({moved(145, 145, "CYS"),
                                        moved(146, 146, "ASP"),
                                        {residue("Z", 1, "GLY"), residue("Z", 2, "GLY")}});
    EXPECT_EQ(to_json(renumber_residues(s, elsewhere)), to_json(s));
    EXPECT_EQ(to_json(renumber_residues(AnnotationSet(), elsewhere)), to_json(AnnotationSet()));
}

TEST(RenumberAnnotations, HeaderAnnotationsOf2RH1) {
    for (const char* file : {"mmcif/2rh1.cif.gz", "mmcif/2rh1.pdb.gz"}) {
        SCOPED_TRACE(file);
        OEChem::OEMol mol;
        read_test_molecule(mol, file);
        AnnotationSet s;
        ASSERT_FALSE(annotate_from_header(mol, s).empty());

        const AnnotationSet out = renumber_residues(s, shifted(mol, 1000));
        ResidueKey first;
        ASSERT_TRUE(s.GetSequenceMap("entity:1", "A").ReferenceToResidue(36, first));
        EXPECT_EQ(first.number, 29);
        ASSERT_TRUE(out.GetSequenceMap("entity:1", "A").ReferenceToResidue(36, first));
        EXPECT_EQ(first.number, 1029);
        EXPECT_NE(to_json(out), to_json(s));
        EXPECT_EQ(to_json(renumber_residues(out, shifted(mol, 1000, true))), to_json(s));
    }
}
