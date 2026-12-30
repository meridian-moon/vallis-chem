#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

ResidueKey rkey(int number) { return ResidueKey{"A", number, ' ', "", ""}; }

Annotation note_on(int residue, const std::string& id = "") {
    Annotation a("note");
    a.SetId(id);
    a.AddTarget(Target::Residue(rkey(residue)));
    return a;
}

ReferenceSequence reference_r(const std::string& sequence = "MKVLATGHEW") {
    ReferenceSequence r;
    r.id = "r";
    r.sequence = sequence;
    return r;
}

SequenceMap map_r() {
    std::vector<ConstructResidue> residues;
    for (int i = 1; i <= 4; ++i) {
        ConstructResidue residue;
        residue.code = "MKVL"[i - 1];
        residue.observed = true;
        residue.key = rkey(i);
        residues.push_back(residue);
    }
    return SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 4}}, residues);
}

std::vector<std::string> ids_of(const AnnotationSet& s) {
    std::vector<std::string> ids;
    for (const Annotation& a : s.Annotations()) {
        ids.push_back(a.GetId());
    }
    return ids;
}

} // namespace

TEST(Merge, ReservedIdsAreRenumbered) {
    AnnotationSet a;
    a.Add(note_on(1));
    a.Add(note_on(2));
    AnnotationSet b;
    b.Add(note_on(3));
    a.Merge(b);
    EXPECT_EQ(ids_of(a), (std::vector<std::string>{"a1", "a2", "a3"}));
    EXPECT_EQ(a.Get("a3").GetTargets()[0].residue.number, 3);
}

TEST(Merge, UnusedReservedIdsKeepTheirNumber) {
    AnnotationSet a;
    a.Add(note_on(1));
    AnnotationSet b;
    b.Add(note_on(2));
    b.Add(note_on(3));
    b.Remove("a1");
    a.Merge(b);
    EXPECT_EQ(ids_of(a), (std::vector<std::string>{"a1", "a2"}));
    a.Add(note_on(4));
    EXPECT_TRUE(a.Contains("a3"));
}

TEST(Merge, GivenIdClashThrowsAndLeavesTheSetUnchanged) {
    AnnotationSet a;
    a.Add(note_on(1, "kinase"));
    a.Add(note_on(2));
    AnnotationSet b;
    b.Add(note_on(3));
    b.Add(note_on(4, "kinase"));
    EXPECT_THROW(a.Merge(b), std::invalid_argument);
    EXPECT_EQ(a.Size(), 2U);
    EXPECT_EQ(ids_of(a), (std::vector<std::string>{"kinase", "a1"}));
    EXPECT_TRUE(a.ForResidue(rkey(3)).empty());
}

TEST(Merge, EqualReferencesAndMapsAreKeptOnce) {
    AnnotationSet a;
    a.AddReference(reference_r());
    a.AddSequenceMap(map_r());
    AnnotationSet b;
    b.AddReference(reference_r());
    b.AddSequenceMap(map_r());
    a.Merge(b);
    EXPECT_EQ(a.References().size(), 1U);
    EXPECT_EQ(a.SequenceMaps().size(), 1U);
}

TEST(Merge, NewReferencesAndMapsAreAdded) {
    AnnotationSet a;
    AnnotationSet b;
    b.AddReference(reference_r());
    b.AddSequenceMap(map_r());
    a.Merge(b);
    EXPECT_TRUE(a.HasReference("r"));
    EXPECT_TRUE(a.HasSequenceMap("r", "A"));
}

TEST(Merge, ConflictingReferenceThrowsBeforeAnyChange) {
    AnnotationSet a;
    a.AddReference(reference_r());
    a.Add(note_on(1));
    AnnotationSet b;
    b.AddReference(reference_r("MKVLATGHEWAA"));
    b.Add(note_on(2));
    EXPECT_THROW(a.Merge(b), std::invalid_argument);
    EXPECT_EQ(a.Size(), 1U);
    EXPECT_EQ(a.GetReference("r").sequence, "MKVLATGHEW");
    EXPECT_TRUE(a.ForResidue(rkey(2)).empty());
}

TEST(Merge, ConflictingMapThrowsAndLeavesTheSetUnchanged) {
    AnnotationSet a;
    a.AddReference(reference_r());
    a.AddSequenceMap(map_r());
    AnnotationSet b;
    b.AddReference(reference_r());
    std::vector<ConstructResidue> residues;
    ConstructResidue residue;
    residue.code = 'M';
    residue.observed = true;
    residue.key = rkey(1);
    residues.push_back(residue);
    b.AddSequenceMap(SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 1}}, residues));
    b.Add(note_on(2));
    EXPECT_THROW(a.Merge(b), std::invalid_argument);
    EXPECT_EQ(a.Size(), 0U);
    EXPECT_EQ(a.SequenceMaps().size(), 1U);
}

TEST(Merge, IndexesCoverMergedAnnotations) {
    AnnotationSet a;
    a.Add(note_on(1));
    AnnotationSet b;
    b.Add(note_on(7));
    b.Add(note_on(8, "named"));
    a.Merge(b);
    ASSERT_EQ(a.ForResidue(rkey(7)).size(), 1U);
    EXPECT_EQ(a.ForResidue(rkey(7))[0].GetId(), "a2");
    EXPECT_EQ(a.ForResidue(rkey(8))[0].GetId(), "named");
    EXPECT_EQ(a.OfKind("note").size(), 3U);
}

TEST(Merge, AnAnnotationAddedAfterMergeGetsAFreeId) {
    AnnotationSet a;
    a.Add(note_on(1));
    AnnotationSet b;
    b.Add(note_on(2));
    b.Add(note_on(3));
    a.Merge(b);
    EXPECT_EQ(a.Add(note_on(4)), "a4");
}

TEST(Merge, MergingASetIntoItselfRenumbersEveryAnnotation) {
    AnnotationSet a;
    a.Add(note_on(1));
    a.Merge(a);
    EXPECT_EQ(ids_of(a), (std::vector<std::string>{"a1", "a2"}));
}

TEST(Merge, RenumbersClashingGeneratedIds) {
    AnnotationSet a;
    Annotation first = note_on(1);
    first.SetLabel("this one");
    a.Add(first);
    Annotation second = note_on(2);
    second.SetLabel("this two");
    a.Add(second);
    AnnotationSet b;
    Annotation other_first = note_on(3);
    other_first.SetLabel("other one");
    other_first.AddTag("incoming");
    b.Add(other_first);
    b.Add(note_on(4));
    Annotation other_third = note_on(5);
    other_third.SetLabel("other three");
    b.Add(other_third);
    b.Remove("a2");
    ASSERT_EQ(ids_of(b), (std::vector<std::string>{"a1", "a3"}));

    a.Merge(b);
    // b's a1 clashes and takes the next free a3; b's a3 then clashes with it and takes a4.
    EXPECT_EQ(ids_of(a), (std::vector<std::string>{"a1", "a2", "a3", "a4"}));
    const auto expect_note = [&a](const std::string& id, int residue, const std::string& label) {
        const Annotation got = a.Get(id);
        ASSERT_EQ(got.GetTargets().size(), 1U) << id;
        EXPECT_EQ(got.GetTargets()[0].residue.number, residue) << id;
        EXPECT_EQ(got.GetLabel(), label) << id;
    };
    expect_note("a1", 1, "this one");
    expect_note("a2", 2, "this two");
    expect_note("a3", 3, "other one");
    expect_note("a4", 5, "other three");
    EXPECT_TRUE(a.Get("a3").HasTag("incoming"));
    ASSERT_EQ(a.ForResidue(rkey(5)).size(), 1U);
    EXPECT_EQ(a.ForResidue(rkey(5))[0].GetId(), "a4");
    EXPECT_EQ(a.Add(note_on(6)), "a5");
}

TEST(Merge, LookAlikeIdsAreUserIds) {
    AnnotationSet a;
    // A zero or a leading zero is not the generated a<N> form, so Add accepts both.
    EXPECT_EQ(a.Add(note_on(1, "a0")), "a0");
    EXPECT_EQ(a.Add(note_on(2, "a01")), "a01");
    EXPECT_EQ(a.Add(note_on(3)), "a1");
    AnnotationSet b;
    b.Add(note_on(4, "a01"));
    // Only generated ids are renumbered, so a clash on a01 is an error like any user id.
    EXPECT_THROW(a.Merge(b), std::invalid_argument);
    EXPECT_EQ(ids_of(a), (std::vector<std::string>{"a0", "a01", "a1"}));
    EXPECT_TRUE(a.ForResidue(rkey(4)).empty());
}
