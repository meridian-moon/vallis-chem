#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

using namespace Vallis::MolAnnotation;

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
