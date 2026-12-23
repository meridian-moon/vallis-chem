#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

Annotation note_with_id(const std::string& id) {
    Annotation a("note");
    a.SetId(id);
    return a;
}

Annotation note_on(int residue, const std::string& tag = "") {
    Annotation a("note");
    a.AddTarget(Target::Residue(ResidueKey{"A", residue, ' ', "", ""}));
    if (!tag.empty()) {
        a.AddTag(tag);
    }
    return a;
}

std::vector<std::string> ids_of(const std::vector<Annotation>& found) {
    std::vector<std::string> ids;
    ids.reserve(found.size());
    for (const Annotation& a : found) {
        ids.push_back(a.GetId());
    }
    return ids;
}

/// What every index answers for the set, so a test can check a failed call left them alone.
std::vector<std::vector<std::string>> index_answers(const AnnotationSet& s) {
    Query any_tag;
    any_tag.tags_any = {"x", "y"};
    Query reference;
    reference.reference_id = "r";
    reference.reference_begin = 1;
    reference.reference_end = 10;
    return {ids_of(s.ForResidue(ResidueKey{"A", 3, ' ', "", ""})),
            ids_of(s.ForResidue(ResidueKey{"A", 8, ' ', "", ""})),
            ids_of(s.OfKind("note")),
            ids_of(s.OfKind(KIND_REGION)),
            ids_of(s.WithTag("x")),
            ids_of(s.Find(any_tag)),
            ids_of(s.Find(reference)),
            ids_of(s.Annotations())};
}

ReferenceSequence reference_r(const std::string& sequence = "MKVL") {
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
        residue.key = ResidueKey{"A", i, ' ', "", ""};
        residues.push_back(residue);
    }
    return SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 4}}, residues);
}

} // namespace

TEST(AnnotationSet, GeneratedIdsCountUp) {
    AnnotationSet s;
    EXPECT_EQ(s.Add(Annotation("note")), "a1");
    EXPECT_EQ(s.Add(Annotation("note")), "a2");
    EXPECT_EQ(s.Size(), 2u);
}

TEST(AnnotationSet, ReservedIdFormIsRejectedFromCallers) {
    AnnotationSet s;
    try {
        s.Add(note_with_id("a7"));
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "id 'a7' is reserved for generated ids");
    }
    EXPECT_THROW(s.Add(note_with_id("a10")), std::invalid_argument);
    // A leading zero, a prefix other than a, or no digits is not the reserved form.
    EXPECT_NO_THROW(s.Add(note_with_id("a07")));
    EXPECT_NO_THROW(s.Add(note_with_id("a0")));
    EXPECT_NO_THROW(s.Add(note_with_id("a")));
    EXPECT_NO_THROW(s.Add(note_with_id("b7")));
    EXPECT_NO_THROW(s.Add(note_with_id("a7x")));
}

TEST(AnnotationSet, DuplicateGivenIdThrows) {
    AnnotationSet s;
    EXPECT_EQ(s.Add(note_with_id("kinase")), "kinase");
    try {
        s.Add(note_with_id("kinase"));
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "id 'kinase' is already used");
    }
}

TEST(AnnotationSet, AddValidatesThroughTheRegistry) {
    AnnotationSet s;
    EXPECT_THROW(s.Add(RegionAnnotation()), std::invalid_argument);
    EXPECT_EQ(s.Size(), 0u);
}

TEST(AnnotationSet, GetReturnsACopy) {
    AnnotationSet s;
    std::string id = s.Add(Annotation("note"));
    Annotation a = s.Get(id);
    a.SetLabel("changed");
    EXPECT_EQ(s.Get(id).GetLabel(), "");
}

TEST(AnnotationSet, GetStoresTheAssignedId) {
    AnnotationSet s;
    std::string id = s.Add(Annotation("note"));
    EXPECT_EQ(s.Get(id).GetId(), id);
}

TEST(AnnotationSet, RemoveAndReplaceUnknownIdThrowOutOfRange) {
    AnnotationSet s;
    try {
        s.Remove("missing");
        FAIL() << "expected std::out_of_range";
    } catch (const std::out_of_range& e) {
        EXPECT_STREQ(e.what(), "no annotation 'missing'");
    }
    EXPECT_THROW(s.Replace(note_with_id("missing")), std::out_of_range);
    EXPECT_THROW(s.Get("missing"), std::out_of_range);
}

TEST(AnnotationSet, RemoveRenumbersLaterAnnotations) {
    AnnotationSet s;
    s.Add(Annotation("note"));
    s.Add(Annotation("note"));
    s.Add(Annotation("note"));
    s.Remove("a1");
    EXPECT_FALSE(s.Contains("a1"));
    EXPECT_EQ(s.Get("a3").GetId(), "a3");
    auto all = s.Annotations();
    ASSERT_EQ(all.size(), 2u);
    EXPECT_EQ(all[0].GetId(), "a2");
    EXPECT_EQ(all[1].GetId(), "a3");
    // A removed generated id is not handed out again.
    EXPECT_EQ(s.Add(Annotation("note")), "a4");
}

TEST(AnnotationSet, ReplaceKeepsPositionAndValidates) {
    AnnotationSet s;
    s.Add(Annotation("note"));
    s.Add(Annotation("note"));
    Annotation changed("note");
    changed.SetId("a1");
    changed.SetLabel("new");
    s.Replace(changed);
    EXPECT_EQ(s.Annotations()[0].GetLabel(), "new");
    EXPECT_EQ(s.Size(), 2u);

    Annotation bad = RegionAnnotation();
    bad.SetId("a2");
    EXPECT_THROW(s.Replace(bad), std::invalid_argument);
    EXPECT_EQ(s.Get("a2").GetKind(), "note");
}

TEST(AnnotationSet, EqualReferenceIsANoOpAndDifferentOrganismThrows) {
    AnnotationSet s;
    ReferenceSequence r{"UniProtKB:P1", "MKV", "", "Homo sapiens", 9606, {}};
    s.AddReference(r);
    EXPECT_NO_THROW(s.AddReference(r));
    EXPECT_EQ(s.References().size(), 1u);
    r.organism = "Mus musculus";
    try {
        s.AddReference(r);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "reference 'UniProtKB:P1' already exists with different content");
    }
}

TEST(AnnotationSet, EmptyReferenceSequenceIsRejected) {
    AnnotationSet s;
    EXPECT_THROW(s.AddReference({"UniProtKB:P1", "", "", "", 0, {}}), std::invalid_argument);
    EXPECT_TRUE(s.References().empty());
}

TEST(AnnotationSet, ReferenceLookupAndCheck) {
    AnnotationSet s;
    s.AddReference({"B", "MK", "", "", 0, {}});
    s.AddReference({"A", "MV", "", "", 0, {}});
    EXPECT_TRUE(s.HasReference("A"));
    EXPECT_FALSE(s.HasReference("C"));
    EXPECT_EQ(s.GetReference("A").sequence, "MV");
    EXPECT_THROW(s.GetReference("C"), std::out_of_range);
    auto refs = s.References();
    ASSERT_EQ(refs.size(), 2u);
    EXPECT_EQ(refs[0].id, "B");
    EXPECT_EQ(refs[1].id, "A");

    EXPECT_THROW(s.AddReference({"", "MK", "", "", 0, {}}), std::invalid_argument);
    EXPECT_THROW(s.AddReference({"D", "mk", "", "", 0, {}}), std::invalid_argument);
    EXPECT_THROW(s.AddReference({"D", "M K", "", "", 0, {}}), std::invalid_argument);
    EXPECT_THROW(s.AddReference({"D", "", "", "", 0, {}}), std::invalid_argument);
    EXPECT_NO_THROW(s.AddReference({"D", "M", "", "", 0, {}}));
}

TEST(AnnotationSet, TypedGetConvertsToTheClass) {
    AnnotationSet s;
    std::string id = s.Add(RegionAnnotation::Domain("UniProtKB:P1", 1, 10, "kinase"));
    auto region = s.Get<RegionAnnotation>(id);
    EXPECT_EQ(region.GetKind(), KIND_REGION);
    EXPECT_EQ(region.GetLabel(), "kinase");
    EXPECT_THROW(s.Get<SiteAnnotation>(id), std::invalid_argument);
}

TEST(AnnotationSet, RestoringKeepsTheGeneratedCounterAboveRestoredIds) {
    AnnotationSet s;
    detail::AnnotationSetAccess::AddRestoring(s, note_with_id("a5"));
    EXPECT_EQ(s.Add(Annotation("note")), "a6");
    EXPECT_THROW(detail::AnnotationSetAccess::AddRestoring(s, note_with_id("a5")),
                 std::invalid_argument);
    // A restored id below the counter does not lower it.
    detail::AnnotationSetAccess::AddRestoring(s, note_with_id("a2"));
    EXPECT_EQ(s.Add(Annotation("note")), "a7");
}

TEST(AnnotationSet, ReservedFormIsLexicalSoHugeNumbersAreRejectedToo) {
    AnnotationSet s;
    const std::string huge = "a" + std::string(100, '9');
    try {
        s.Add(note_with_id(huge));
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()), "id '" + huge + "' is reserved for generated ids");
    }
    EXPECT_THROW(s.Add(note_with_id("a18446744073709551616")), std::invalid_argument);
    EXPECT_EQ(s.Size(), 0u);
}

TEST(AnnotationSet, RestoringAnIdTheCounterCannotPassThrowsAndLeavesTheSetUnchanged) {
    AnnotationSet s;
    const std::string max_id = "a" + std::to_string(SIZE_MAX);
    try {
        detail::AnnotationSetAccess::AddRestoring(s, note_with_id(max_id));
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()), "id '" + max_id + "' is too large for a generated id");
    }
    EXPECT_THROW(
        detail::AnnotationSetAccess::AddRestoring(s, note_with_id("a18446744073709551616")),
        std::invalid_argument);
    EXPECT_EQ(s.Size(), 0u);
    EXPECT_EQ(s.Add(Annotation("note")), "a1");
}

TEST(AnnotationSet, GeneratedIdsStopBeforeTheCounterWouldWrap) {
    AnnotationSet s;
    detail::AnnotationSetAccess::AddRestoring(s, note_with_id("a" + std::to_string(SIZE_MAX - 2)));
    EXPECT_EQ(s.Add(Annotation("note")), "a" + std::to_string(SIZE_MAX - 1));
    // a<SIZE_MAX> is never generated, so the counter cannot wrap to a0.
    const std::size_t before = s.Size();
    EXPECT_THROW(s.Add(Annotation("note")), std::overflow_error);
    EXPECT_EQ(s.Size(), before);
}

TEST(AnnotationSet, AddAllAddsInOrderLikeAdd) {
    AnnotationSet s;
    s.Add(note_on(1));
    std::vector<Annotation> batch{note_on(3, "x"),
                                  RegionAnnotation::OfResidues("helix", "A", 2, ' ', 9, ' ')};
    batch.push_back(note_on(8));
    batch.back().SetId("named");
    EXPECT_EQ(detail::AnnotationSetAccess::AddAll(s, batch),
              (std::vector<std::string>{"a2", "a3", "named"}));
    EXPECT_EQ(ids_of(s.ForResidue(ResidueKey{"A", 3, ' ', "", ""})),
              (std::vector<std::string>{"a2", "a3"}));
    EXPECT_EQ(ids_of(s.ForResidue(ResidueKey{"A", 8, ' ', "", ""})),
              (std::vector<std::string>{"a3", "named"}));
    EXPECT_EQ(ids_of(s.WithTag("x")), (std::vector<std::string>{"a2"}));
    EXPECT_EQ(s.Add(note_on(4)), "a4");
    EXPECT_TRUE(detail::AnnotationSetAccess::AddAll(s, {}).empty());
    EXPECT_EQ(s.Size(), 5U);
}

TEST(AnnotationSet, AddAllIsAllOrNothing) {
    AnnotationSet s;
    s.AddReference(reference_r());
    Annotation existing = RegionAnnotation::OfResidues("helix", "A", 1, ' ', 5, ' ');
    existing.AddTag("x");
    s.Add(existing);
    s.Add(note_on(8, "y"));
    Annotation on_reference("note");
    on_reference.AddTarget(Target::ReferenceRange("r", 2, 3));
    s.Add(on_reference);
    const auto before = index_answers(s);
    ASSERT_EQ(before[0].size(), 1U);
    ASSERT_EQ(before[5].size(), 2U);
    ASSERT_EQ(before[6].size(), 1U);

    // Two valid annotations that every index would pick up, then a third that fails.
    Annotation ranged = RegionAnnotation::OfResidues("helix", "A", 2, ' ', 9, ' ');
    ranged.AddTag("y");
    Annotation spanning("note");
    spanning.AddTag("x");
    spanning.AddTarget(Target::Residue(ResidueKey{"A", 3, ' ', "", ""}));
    spanning.AddTarget(Target::ReferenceRange("r", 1, 4));
    const std::vector<Annotation> valid{ranged, spanning};

    std::vector<Annotation> invalid_third = valid;
    invalid_third.push_back(RegionAnnotation());
    EXPECT_THROW(detail::AnnotationSetAccess::AddAll(s, invalid_third), std::invalid_argument);
    EXPECT_EQ(s.Size(), 3U);
    EXPECT_EQ(index_answers(s), before);

    std::vector<Annotation> used_id = valid;
    used_id.push_back(note_on(4));
    used_id.back().SetId(s.Annotations()[0].GetId());
    EXPECT_THROW(detail::AnnotationSetAccess::AddAll(s, used_id), std::invalid_argument);
    EXPECT_EQ(index_answers(s), before);

    std::vector<Annotation> repeated_id = valid;
    repeated_id[0].SetId("twice");
    repeated_id[1].SetId("twice");
    EXPECT_THROW(detail::AnnotationSetAccess::AddAll(s, repeated_id), std::invalid_argument);
    EXPECT_FALSE(s.Contains("twice"));
    EXPECT_EQ(index_answers(s), before);

    std::vector<Annotation> reserved_id = valid;
    reserved_id.push_back(note_on(4));
    reserved_id.back().SetId("a9");
    EXPECT_THROW(detail::AnnotationSetAccess::AddAll(s, reserved_id), std::invalid_argument);
    EXPECT_EQ(index_answers(s), before);

    // The failed calls generated no ids, so the counter still continues from a4.
    EXPECT_EQ(s.Add(note_on(4)), "a4");
}

TEST(AnnotationSet, AddAllWithReferencesAndMapsIsAllOrNothing) {
    AnnotationSet s;
    s.Add(note_on(1));
    ReferenceSequence other = reference_r("MKVLA");
    other.id = "other";
    EXPECT_THROW(detail::AnnotationSetAccess::AddAll(s, {reference_r(), other}, {map_r()},
                                                     {note_on(2), RegionAnnotation()}),
                 std::invalid_argument);
    EXPECT_EQ(s.Size(), 1U);
    EXPECT_FALSE(s.HasReference("r"));
    EXPECT_FALSE(s.HasReference("other"));
    EXPECT_TRUE(s.References().empty());
    EXPECT_TRUE(s.SequenceMaps().empty());
    EXPECT_FALSE(s.HasSequenceMap("r", "A"));
    // A later add of the same content works, so nothing stale was left behind.
    const auto ids =
        detail::AnnotationSetAccess::AddAll(s, {reference_r(), other}, {map_r()}, {note_on(2)});
    EXPECT_EQ(ids, (std::vector<std::string>{"a2"}));
    EXPECT_EQ(s.References().size(), 2U);
    EXPECT_TRUE(s.HasSequenceMap("r", "A"));
    // A map conflicting with a stored one is also rolled back with its new reference.
    ReferenceSequence third = reference_r("MKV");
    third.id = "third";
    std::vector<ConstructResidue> residues(1);
    residues[0].code = 'M';
    residues[0].observed = true;
    residues[0].key = ResidueKey{"A", 1, ' ', "", ""};
    EXPECT_THROW(
        detail::AnnotationSetAccess::AddAll(
            s, {third}, {SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 1}}, residues)}, {}),
        std::invalid_argument);
    EXPECT_FALSE(s.HasReference("third"));
    EXPECT_EQ(s.References().size(), 2U);
    EXPECT_TRUE(s.GetSequenceMap("r", "A").SameContent(map_r()));
    EXPECT_EQ(s.SequenceMaps().size(), 1U);
}
