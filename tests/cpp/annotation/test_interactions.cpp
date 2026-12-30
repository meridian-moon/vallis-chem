#include "vallis/chem/annotation.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <set>
#include <string>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

/// The protein atoms of a structure, or its HETATM atoms other than waters.
class HetAtoms : public OESystem::OEUnaryPredicate<OEChem::OEAtomBase> {
public:
    explicit HetAtoms(bool het) : het_(het) {}
    bool operator()(const OEChem::OEAtomBase& a) const override {
        const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&a);
        if (!het_) {
            return !residue.IsHetAtom();
        }
        return residue.IsHetAtom() && std::string(residue.GetName()) != "HOH";
    }
    OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* CreateCopy() const override {
        return new HetAtoms(*this);
    }

private:
    bool het_;
};

/// The perceived interaction hints of 6LU7: the protein against the HETATM ligand. The
/// molecules are members because the hints refer to their atoms.
class Interactions : public ::testing::Test {
protected:
    void SetUp() override {
        OEChem::OEGraphMol mol;
        test::read_test_molecule(mol, "6LU7.pdb");
        ASSERT_TRUE(OEChem::OESubsetMol(protein_, mol, HetAtoms(false)));
        ASSERT_TRUE(OEChem::OESubsetMol(ligand_, mol, HetAtoms(true)));
        container_ = std::make_unique<OEBio::OEInteractionHintContainer>(protein_, ligand_);
        ASSERT_TRUE(OEBio::OEPerceiveInteractionHints(*container_));
        for (OESystem::OEIter<const OEBio::OEInteractionHint> hint = container_->GetInteractions();
             hint; ++hint) {
            hints_.push_back(&*hint);
        }
        ASSERT_GE(hints_.size(), 2u);
    }

    OEChem::OEGraphMol protein_;
    OEChem::OEGraphMol ligand_;
    std::unique_ptr<OEBio::OEInteractionHintContainer> container_;
    std::vector<const OEBio::OEInteractionHint*> hints_;
};

} // namespace

TEST_F(Interactions, HintsPerceivedOn6LU7AreMatchedByKey) {
    const OEBio::OEInteractionHint& h = *hints_[0];
    AnnotationSet set;
    set.Add(InteractionAnnotation::For(interaction_target(h)));
    ASSERT_EQ(annotations_for_hint(set, h).size(), 1u);
    EXPECT_EQ(set.ForInteraction(h).size(), 1u);
    EXPECT_EQ(find_hint_index(*container_, set.Get("a1")), 0);
    EXPECT_EQ(find_hint(*container_, set.Get("a1")), &h);
}

TEST_F(Interactions, TargetCarriesTheTypeAndBothSides) {
    const OEBio::OEInteractionHint& h = *hints_[0];
    const Target t = interaction_target(h, ROLE_PARTNER);
    EXPECT_EQ(t.form, TargetForm::INTERACTION);
    EXPECT_EQ(t.role, ROLE_PARTNER);
    EXPECT_EQ(t.interaction_type, h.GetInteractionType().GetName());
    EXPECT_FALSE(t.begin_atoms.empty());
    EXPECT_FALSE(t.end_atoms.empty());
}

TEST_F(Interactions, OtherHintsDoNotMatch) {
    // Distinct keys: two hints of the same type and atoms would otherwise share an annotation.
    const Target first = interaction_target(*hints_[0]);
    std::size_t other = 1;
    while (other < hints_.size() && interaction_target(*hints_[other]) == first) {
        ++other;
    }
    ASSERT_LT(other, hints_.size());
    AnnotationSet set;
    set.Add(InteractionAnnotation::For(first));
    EXPECT_TRUE(annotations_for_hint(set, *hints_[other]).empty());
    EXPECT_TRUE(set.ForInteraction(*hints_[other]).empty());
    EXPECT_EQ(find_hint_index(*container_, set.Get("a1")), 0);
}

TEST_F(Interactions, KeyIgnoresAtomOrderWithinASide) {
    // Most hints have one atom per side, where reversing is a no-op; pick one with several.
    std::size_t chosen = hints_.size();
    for (std::size_t i = 0; i < hints_.size() && chosen == hints_.size(); ++i) {
        const Target candidate = interaction_target(*hints_[i]);
        if (candidate.begin_atoms.size() > 1 && candidate.end_atoms.size() > 1) {
            chosen = i;
        }
    }
    ASSERT_LT(chosen, hints_.size());
    Target t = interaction_target(*hints_[chosen]);
    std::reverse(t.begin_atoms.begin(), t.begin_atoms.end());
    std::reverse(t.end_atoms.begin(), t.end_atoms.end());
    AnnotationSet set;
    set.Add(InteractionAnnotation::For(t));
    EXPECT_EQ(annotations_for_hint(set, *hints_[chosen]).size(), 1u);
    EXPECT_EQ(find_hint(*container_, set.Get("a1")), hints_[chosen]);
}

TEST_F(Interactions, ExchangedSidesDoNotMatch) {
    Target t = interaction_target(*hints_[0]);
    std::swap(t.begin_atoms, t.end_atoms);
    AnnotationSet set;
    set.Add(InteractionAnnotation::For(t));
    EXPECT_TRUE(annotations_for_hint(set, *hints_[0]).empty());
}

TEST_F(Interactions, MatchesEveryAnnotationInInsertionOrder) {
    const Target t = interaction_target(*hints_[0]);
    AnnotationSet set;
    set.Add(InteractionAnnotation::For(t));
    set.Add(InteractionAnnotation::For(interaction_target(*hints_[1])));
    set.Add(InteractionAnnotation::For(t));
    const std::vector<Annotation> found = set.ForInteraction(*hints_[0]);
    ASSERT_EQ(found.size(), 2u);
    EXPECT_EQ(found[0].GetId(), "a1");
    EXPECT_EQ(found[1].GetId(), "a3");
}

TEST_F(Interactions, UnrelatedAnnotationsFindNoHint) {
    AnnotationSet empty;
    EXPECT_TRUE(empty.ForInteraction(*hints_[0]).empty());
    Annotation note("note");
    note.AddTarget(Target::Atom(test::atom(test::residue("A", 3, "CYS"), "SG")));
    EXPECT_EQ(find_hint_index(*container_, note), -1);
    EXPECT_EQ(find_hint(*container_, note), nullptr);
}

TEST_F(Interactions, OnlyTheSubjectInteractionIsMatched) {
    const Target first = interaction_target(*hints_[0]);
    std::size_t other = 1;
    while (other < hints_.size() && interaction_target(*hints_[other]) == first) {
        ++other;
    }
    ASSERT_LT(other, hints_.size());
    // The context target names an earlier hint than the subject, so a scan over every
    // INTERACTION target would return hint 0.
    InteractionAnnotation annotation =
        InteractionAnnotation::For(interaction_target(*hints_[other]));
    annotation.AddTarget(interaction_target(*hints_[0], ROLE_CONTEXT));
    EXPECT_EQ(find_hint_index(*container_, annotation), static_cast<int>(other));
    EXPECT_EQ(find_hint(*container_, annotation), hints_[other]);

    Annotation note("note");
    note.AddTarget(interaction_target(*hints_[0], ROLE_CONTEXT));
    EXPECT_EQ(find_hint_index(*container_, note), -1);
    EXPECT_EQ(find_hint(*container_, note), nullptr);
}

TEST_F(Interactions, NonBlankAltLocHintTargetResolves) {
    // Put one atom of the first hint in alternate location B and perceive again, so the hint's
    // own key carries it, then name the hint with a target built by hand.
    Target wanted = interaction_target(*hints_[0]);
    ASSERT_FALSE(wanted.begin_atoms.empty());
    const AtomKey blank = wanted.begin_atoms.front();
    ASSERT_EQ(normalize_alt_loc(blank.alt_loc), ' ');
    OEChem::OEGraphMol complex;
    std::size_t moved = 0;
    for (OEChem::OEGraphMol* part : {&protein_, &ligand_}) {
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = part->GetAtoms(); atom; ++atom) {
            if (atom_key_of(*atom) == blank) {
                OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
                residue.SetAlternateLocation('B');
                OEChem::OEAtomSetResidue(&*atom, residue);
                ++moved;
            }
        }
        OEChem::OEAddMols(complex, *part);
    }
    ASSERT_EQ(moved, 1u);
    OEBio::OEInteractionHintContainer container(protein_, ligand_);
    ASSERT_TRUE(OEBio::OEPerceiveInteractionHints(container));

    wanted.begin_atoms.front().alt_loc = 'B';
    AnnotationSet set;
    const std::string id = set.Add(InteractionAnnotation::For(wanted));
    const OEBio::OEInteractionHint* hint = find_hint(container, set.Get(id));
    ASSERT_NE(hint, nullptr);
    EXPECT_EQ(interaction_target(*hint), wanted);
    EXPECT_GE(find_hint_index(container, set.Get(id)), 0);
    ASSERT_EQ(annotations_for_hint(set, *hint).size(), 1u);
    EXPECT_EQ(annotations_for_hint(set, *hint)[0].GetId(), id);
    const Resolution resolution = resolve(set, complex);
    EXPECT_TRUE(resolution.Unresolved().empty());
    EXPECT_EQ(resolution.AtomsFor(id).size(), wanted.begin_atoms.size() + wanted.end_atoms.size());

    // Hint keys compare the alternate location exactly.
    wanted.begin_atoms.front().alt_loc = ' ';
    EXPECT_EQ(find_hint(container, InteractionAnnotation::For(wanted)), nullptr);
}

TEST_F(Interactions, HintLookupComparesKeysAsTheKeysDo) {
    // A null alternate location and insertion code are the blank ones.
    Target t = interaction_target(*hints_[0]);
    for (std::vector<AtomKey>* side : {&t.begin_atoms, &t.end_atoms}) {
        for (AtomKey& key : *side) {
            ASSERT_EQ(normalize_alt_loc(key.alt_loc), ' ');
            ASSERT_EQ(normalize_insertion_code(key.residue.insertion_code), ' ');
            key.alt_loc = '\0';
            key.residue.insertion_code = '\0';
        }
    }
    EXPECT_EQ(find_hint_index(*container_, InteractionAnnotation::For(t)), 0);
    EXPECT_EQ(find_hint(*container_, InteractionAnnotation::For(t)), hints_[0]);

    // An insertion code matches in either case.
    const ResidueKey residue = t.begin_atoms.front().residue;
    for (OEChem::OEGraphMol* part : {&protein_, &ligand_}) {
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = part->GetAtoms(); atom; ++atom) {
            if (atom_key_of(*atom).residue == residue) {
                OEChem::OEResidue changed = OEChem::OEAtomGetResidue(&*atom);
                changed.SetInsertCode('A');
                OEChem::OEAtomSetResidue(&*atom, changed);
            }
        }
    }
    OEBio::OEInteractionHintContainer container(protein_, ligand_);
    ASSERT_TRUE(OEBio::OEPerceiveInteractionHints(container));
    EXPECT_EQ(find_hint(container, InteractionAnnotation::For(t)), nullptr);
    for (AtomKey& key : t.begin_atoms) {
        key.residue.insertion_code = 'a';
    }
    EXPECT_NE(find_hint(container, InteractionAnnotation::For(t)), nullptr);
}

TEST_F(Interactions, MultiTargetPlainAnnotationResolvesEveryTarget) {
    const Target first = interaction_target(*hints_[0]);
    std::size_t other = 1;
    while (other < hints_.size() && interaction_target(*hints_[other]) == first) {
        ++other;
    }
    ASSERT_LT(other, hints_.size());
    const Target second = interaction_target(*hints_[other]);
    // The later hint comes first in the annotation: the container's order decides which hint is
    // found, not the order of the targets.
    Annotation note("note");
    note.AddTarget(second);
    note.AddTarget(first);
    AnnotationSet set;
    const std::string id = set.Add(note);

    for (const std::size_t position : {std::size_t{0}, other}) {
        const std::vector<Annotation> found = annotations_for_hint(set, *hints_[position]);
        ASSERT_EQ(found.size(), 1u) << position;
        EXPECT_EQ(found[0].GetId(), id);
    }
    EXPECT_EQ(find_hint_index(*container_, set.Get(id)), 0);
    EXPECT_EQ(find_hint(*container_, set.Get(id)), hints_[0]);
    Annotation only_second("note");
    only_second.AddTarget(second);
    EXPECT_EQ(find_hint_index(*container_, only_second), static_cast<int>(other));

    OEChem::OEGraphMol complex;
    OEChem::OEAddMols(complex, protein_);
    OEChem::OEAddMols(complex, ligand_);
    const Resolution resolution = resolve(set, complex);
    EXPECT_TRUE(resolution.Unresolved().empty());
    std::set<unsigned> expected;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = complex.GetAtoms(); atom; ++atom) {
        const AtomKey key = atom_key_of(*atom);
        for (const Target* target : {&first, &second}) {
            for (const std::vector<AtomKey>* side : {&target->begin_atoms, &target->end_atoms}) {
                if (std::find(side->begin(), side->end(), key) != side->end()) {
                    expected.insert(atom->GetIdx());
                }
            }
        }
    }
    std::set<unsigned> resolved;
    for (const AtomPosition& position : resolution.AtomsFor(id)) {
        resolved.insert(position.index);
    }
    EXPECT_EQ(resolved, expected);
}
