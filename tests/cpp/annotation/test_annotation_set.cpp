#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <stdexcept>
#include <string>

using namespace vallis::chem::annotation;

namespace {

Annotation note_with_id(const std::string& id) {
    Annotation a("note");
    a.SetId(id);
    return a;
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
