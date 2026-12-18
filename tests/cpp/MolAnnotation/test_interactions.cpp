#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <string>
#include <vector>

using namespace Vallis::MolAnnotation;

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
