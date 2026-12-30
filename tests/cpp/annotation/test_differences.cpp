#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

const char* const REFERENCE = "MKVLATGHEWRS";

ResidueKey rkey(int number, const std::string& chain = "A", const std::string& name = "") {
    return ResidueKey{chain, number, ' ', name, ""};
}

/// Construct residues for ``codes``: position i is residue A<i>, observed unless listed in
/// ``unobserved``, and an expression tag when listed in ``tags``.
std::vector<ConstructResidue> residues_of(const std::string& codes,
                                          const std::set<int>& unobserved = {},
                                          const std::set<int>& tags = {}) {
    std::vector<ConstructResidue> residues;
    residues.reserve(codes.size());
    for (std::size_t i = 0; i < codes.size(); ++i) {
        const int position = static_cast<int>(i) + 1;
        ConstructResidue residue;
        residue.code = codes[i];
        residue.observed = unobserved.count(position) == 0;
        if (residue.observed) {
            residue.key = rkey(position);
        }
        residue.expression_tag = tags.count(position) != 0;
        residues.push_back(residue);
    }
    return residues;
}

AnnotationSet set_with(const std::string& id = "r", const std::string& sequence = REFERENCE) {
    AnnotationSet s;
    ReferenceSequence reference;
    reference.id = id;
    reference.sequence = sequence;
    s.AddReference(reference);
    return s;
}

/// The added annotations of one kind and type, in order.
std::vector<Annotation> added(const AnnotationSet& s, const std::vector<std::string>& ids,
                              const std::string& kind, const std::string& type) {
    std::vector<Annotation> found;
    for (const std::string& id : ids) {
        Annotation a = s.Get(id);
        if (a.GetKind() == kind && a.GetType() == type) {
            found.push_back(a);
        }
    }
    return found;
}

std::size_t count_kind(const AnnotationSet& s, const std::vector<std::string>& ids,
                       const std::string& kind) {
    std::size_t count = 0;
    for (const std::string& id : ids) {
        count += s.Get(id).GetKind() == kind ? 1 : 0;
    }
    return count;
}

void expect_anchor(const Target& anchor, int number, const std::string& atom_name) {
    EXPECT_EQ(anchor.form, TargetForm::ATOM);
    EXPECT_EQ(anchor.role, ROLE_ANCHOR);
    EXPECT_EQ(anchor.atom.residue, rkey(number));
    EXPECT_EQ(anchor.atom.atom_name, atom_name);
}

void expect_range(const Target& range, const std::string& reference_id, int begin, int end) {
    EXPECT_EQ(range.form, TargetForm::REFERENCE_RANGE);
    EXPECT_EQ(range.reference_id, reference_id);
    EXPECT_EQ(range.begin, begin);
    EXPECT_EQ(range.end, end);
    EXPECT_EQ(range.chain, "A");
}

} // namespace

TEST(SequenceDifferences, SubstitutionCarriesBothLetters) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "", {{RunType::MATCH, 1, 1, 12}}, residues_of("MKVLTTGHEWRS"));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    const std::vector<Annotation> found = added(s, ids, KIND_VARIANT, VARIANT_SUBSTITUTION);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 1U);
    const VariantAnnotation v = VariantAnnotation::FromAnnotation(found[0]);
    EXPECT_EQ(v.GetReferenceResidues(), "A");
    EXPECT_EQ(v.GetObservedResidues(), "T");
    Target range;
    ASSERT_TRUE(v.GetReferenceRange(range));
    expect_range(range, "r", 5, 5);
    EXPECT_EQ(v.ObservedResidueKeys(), std::vector<ResidueKey>{rkey(5)});
}

TEST(SequenceDifferences, DeletionInsideTheSpanHasAnchors) {
    AnnotationSet s = set_with();
    const SequenceMap m(
        "r", "A", "",
        {{RunType::MATCH, 1, 1, 4}, {RunType::REFERENCE_ONLY, 5, -1, 2}, {RunType::MATCH, 7, 5, 6}},
        residues_of("MKVLGHEWRS"));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    const std::vector<Annotation> found = added(s, ids, KIND_VARIANT, VARIANT_DELETION);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 1U);
    const VariantAnnotation v = VariantAnnotation::FromAnnotation(found[0]);
    Target range;
    ASSERT_TRUE(v.GetReferenceRange(range));
    expect_range(range, "r", 5, 6);
    EXPECT_EQ(v.GetReferenceResidues(), "AT");
    EXPECT_EQ(v.GetObservedResidues(), "");
    const std::vector<Target> anchors = v.Anchors();
    ASSERT_EQ(anchors.size(), 2U);
    expect_anchor(anchors[0], 4, "C");
    expect_anchor(anchors[1], 5, "N");
}

TEST(SequenceDifferences, InsertionUsesTheEmptyRange) {
    AnnotationSet s = set_with();
    const SequenceMap m(
        "r", "A", "",
        {{RunType::MATCH, 1, 1, 5}, {RunType::CONSTRUCT_ONLY, -1, 6, 2}, {RunType::MATCH, 6, 8, 7}},
        residues_of("MKVLAPPTGHEWRS"));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    const std::vector<Annotation> found = added(s, ids, KIND_VARIANT, VARIANT_INSERTION);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 1U);
    const VariantAnnotation v = VariantAnnotation::FromAnnotation(found[0]);
    Target range;
    ASSERT_TRUE(v.GetReferenceRange(range));
    expect_range(range, "r", 6, 5);
    EXPECT_EQ(v.GetReferenceResidues(), "");
    EXPECT_EQ(v.GetObservedResidues(), "PP");
    EXPECT_EQ(v.ObservedResidueKeys(), (std::vector<ResidueKey>{rkey(6), rkey(7)}));
    const std::vector<Target> anchors = v.Anchors();
    ASSERT_EQ(anchors.size(), 2U);
    expect_anchor(anchors[0], 5, "C");
    expect_anchor(anchors[1], 8, "N");
}

TEST(SequenceDifferences, AdjacentGapsBecomeOneDelins) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "",
                        {{RunType::MATCH, 1, 1, 4},
                         {RunType::REFERENCE_ONLY, 5, -1, 2},
                         {RunType::CONSTRUCT_ONLY, -1, 5, 1},
                         {RunType::MATCH, 7, 6, 6}},
                        residues_of("MKVLPGHEWRS"));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    const std::vector<Annotation> found = added(s, ids, KIND_VARIANT, VARIANT_DELINS);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 1U);
    const VariantAnnotation v = VariantAnnotation::FromAnnotation(found[0]);
    Target range;
    ASSERT_TRUE(v.GetReferenceRange(range));
    expect_range(range, "r", 5, 6);
    EXPECT_EQ(v.GetReferenceResidues(), "AT");
    EXPECT_EQ(v.GetObservedResidues(), "P");
    EXPECT_EQ(v.ObservedResidueKeys(), std::vector<ResidueKey>{rkey(5)});
    const std::vector<Target> anchors = v.Anchors();
    ASSERT_EQ(anchors.size(), 2U);
    expect_anchor(anchors[0], 4, "C");
    expect_anchor(anchors[1], 6, "N");
}

TEST(SequenceDifferences, LeadingReferenceOnlyColumnsAreIgnored) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "",
                        {{RunType::REFERENCE_ONLY, 1, -1, 2},
                         {RunType::MATCH, 3, 1, 6},
                         {RunType::REFERENCE_ONLY, 9, -1, 4}},
                        residues_of("VLATGH"));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 0U);
    ASSERT_EQ(ids.size(), 1U);
    const auto segment = s.Get<SegmentAnnotation>(ids[0]);
    EXPECT_EQ(segment.GetSegmentType(), SEGMENT_REFERENCE);
    EXPECT_EQ(segment.GetSourceBegin(), 3);
    EXPECT_EQ(segment.GetSourceEnd(), 8);
}

TEST(SequenceDifferences, TerminalTagsBecomeExpressionTagSegments) {
    const std::vector<vallis::chem::annotation::Run> runs = {{RunType::CONSTRUCT_ONLY, -1, 1, 3},
                                                             {RunType::MATCH, 1, 4, 12}};
    const std::string codes = std::string("GSH") + REFERENCE;

    AnnotationSet tagged = set_with();
    const std::vector<std::string> ids = annotate_sequence_differences(
        tagged, SequenceMap("r", "A", "", runs, residues_of(codes, {}, {1, 2, 3})));
    EXPECT_EQ(count_kind(tagged, ids, KIND_VARIANT), 0U);
    const std::vector<Annotation> tags = added(tagged, ids, KIND_SEGMENT, SEGMENT_EXPRESSION_TAG);
    ASSERT_EQ(tags.size(), 1U);
    const Target subject = tags[0].TargetsWithRole(ROLE_SUBJECT).at(0);
    EXPECT_EQ(subject.form, TargetForm::RESIDUE_RANGE);
    EXPECT_EQ(subject.chain, "A");
    EXPECT_EQ(subject.begin_number, 1);
    EXPECT_EQ(subject.end_number, 3);

    // The same leading run without the expression-tag flags is an insertion before position 1.
    AnnotationSet untagged = set_with();
    const std::vector<std::string> plain_ids = annotate_sequence_differences(
        untagged, SequenceMap("r", "A", "", runs, residues_of(codes)));
    EXPECT_TRUE(added(untagged, plain_ids, KIND_SEGMENT, SEGMENT_EXPRESSION_TAG).empty());
    const std::vector<Annotation> insertions =
        added(untagged, plain_ids, KIND_VARIANT, VARIANT_INSERTION);
    ASSERT_EQ(insertions.size(), 1U);
    const VariantAnnotation v = VariantAnnotation::FromAnnotation(insertions[0]);
    Target range;
    ASSERT_TRUE(v.GetReferenceRange(range));
    expect_range(range, "r", 1, 0);
    EXPECT_EQ(v.GetObservedResidues(), "GSH");
    const std::vector<Target> anchors = v.Anchors();
    ASSERT_EQ(anchors.size(), 1U);
    expect_anchor(anchors[0], 4, "N");
}

TEST(SequenceDifferences, UnobservedRunsBecomeMissingSegments) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "", {{RunType::MATCH, 1, 1, 12}},
                        residues_of(REFERENCE, {1, 2, 5, 6, 7, 12}));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    const std::vector<Annotation> found = added(s, ids, KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(found.size(), 3U);

    const MissingAnnotation n_terminal = MissingAnnotation::FromAnnotation(found[0]);
    EXPECT_EQ(n_terminal.GetSegmentPosition(), SEGMENT_N_TERMINAL);
    EXPECT_EQ(n_terminal.GetLength(), 2);
    ASSERT_EQ(n_terminal.Anchors().size(), 1U);
    expect_anchor(n_terminal.Anchors()[0], 3, "N");
    expect_range(n_terminal.TargetsWithRole(ROLE_SUBJECT).at(0), "r", 1, 2);

    const MissingAnnotation internal = MissingAnnotation::FromAnnotation(found[1]);
    EXPECT_EQ(internal.GetSegmentPosition(), SEGMENT_INTERNAL);
    EXPECT_EQ(internal.GetLength(), 3);
    ASSERT_EQ(internal.Anchors().size(), 2U);
    expect_anchor(internal.Anchors()[0], 4, "C");
    expect_anchor(internal.Anchors()[1], 8, "N");
    const std::vector<Target> subjects = internal.TargetsWithRole(ROLE_SUBJECT);
    ASSERT_EQ(subjects.size(), 1U);
    expect_range(subjects[0], "r", 5, 7);

    const MissingAnnotation c_terminal = MissingAnnotation::FromAnnotation(found[2]);
    EXPECT_EQ(c_terminal.GetSegmentPosition(), SEGMENT_C_TERMINAL);
    EXPECT_EQ(c_terminal.GetLength(), 1);
    ASSERT_EQ(c_terminal.Anchors().size(), 1U);
    expect_anchor(c_terminal.Anchors()[0], 11, "C");
}

TEST(SequenceDifferences, MissingRunBetweenObservedResiduesHasAnchors) {
    // Construct positions 5 and 6 are unobserved and align to nothing, so the run gets no
    // reference range; its observed neighbours still anchor it.
    AnnotationSet s = set_with();
    const SequenceMap m(
        "r", "A", "",
        {{RunType::MATCH, 1, 1, 4}, {RunType::CONSTRUCT_ONLY, -1, 5, 2}, {RunType::MATCH, 5, 7, 8}},
        residues_of("MKVLPPATGHEWRS", {5, 6}));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    const std::vector<Annotation> found = added(s, ids, KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(found.size(), 1U);
    const MissingAnnotation missing = MissingAnnotation::FromAnnotation(found[0]);
    EXPECT_EQ(missing.GetSegmentPosition(), SEGMENT_INTERNAL);
    EXPECT_EQ(missing.GetLength(), 2);
    EXPECT_TRUE(missing.TargetsWithRole(ROLE_SUBJECT).empty());
    ASSERT_EQ(missing.Anchors().size(), 2U);
    expect_anchor(missing.Anchors()[0], 4, "C");
    expect_anchor(missing.Anchors()[1], 7, "N");
}

TEST(SequenceDifferences, MatchRunsBecomeReferenceSegments) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "", {{RunType::MATCH, 1, 1, 12}}, residues_of(REFERENCE));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    ASSERT_EQ(ids.size(), 1U);
    const auto segment = s.Get<SegmentAnnotation>(ids[0]);
    EXPECT_EQ(segment.GetSegmentType(), SEGMENT_REFERENCE);
    EXPECT_EQ(segment.GetSourceReference(), "r");
    EXPECT_EQ(segment.GetSourceBegin(), 1);
    EXPECT_EQ(segment.GetSourceEnd(), 12);
    const Target subject = segment.TargetsWithRole(ROLE_SUBJECT).at(0);
    EXPECT_EQ(subject.form, TargetForm::RESIDUE_RANGE);
    EXPECT_EQ(subject.chain, "A");
    EXPECT_EQ(subject.begin_number, 1);
    EXPECT_EQ(subject.end_number, 12);
}

TEST(SequenceDifferences, UnobservedMatchRunsUseTheEntityRange) {
    // A map against the entity itself places the segment on the run's entity positions.
    AnnotationSet own = set_with("entity:1");
    const std::vector<std::string> own_ids = annotate_sequence_differences(
        own, SequenceMap("entity:1", "A", "", {{RunType::MATCH, 1, 1, 12}},
                         residues_of(REFERENCE, {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12})));
    const std::vector<Annotation> own_segments =
        added(own, own_ids, KIND_SEGMENT, SEGMENT_REFERENCE);
    ASSERT_EQ(own_segments.size(), 1U);
    expect_range(own_segments[0].TargetsWithRole(ROLE_SUBJECT).at(0), "entity:1", 1, 12);

    // A UniProtKB-style map of the same chain borrows the entity map's positions for a run
    // with no observed residue.
    const std::string entity = "GSMKVLGHEWRS";
    const std::set<int> unobserved = {3, 4, 5, 6};
    const SequenceMap reference_map("r", "A", "",
                                    {{RunType::CONSTRUCT_ONLY, -1, 1, 2},
                                     {RunType::MATCH, 1, 3, 4},
                                     {RunType::REFERENCE_ONLY, 5, -1, 2},
                                     {RunType::MATCH, 7, 7, 6}},
                                    residues_of(entity, unobserved));
    AnnotationSet s = set_with();
    ReferenceSequence entity_reference;
    entity_reference.id = "entity:1";
    entity_reference.sequence = entity;
    s.AddReference(entity_reference);
    s.AddSequenceMap(SequenceMap("entity:1", "A", "", {{RunType::MATCH, 1, 1, 12}},
                                 residues_of(entity, unobserved)));
    const std::vector<std::string> ids = annotate_sequence_differences(s, reference_map);
    const std::vector<Annotation> segments = added(s, ids, KIND_SEGMENT, SEGMENT_REFERENCE);
    ASSERT_EQ(segments.size(), 2U);
    const SegmentAnnotation hidden = SegmentAnnotation::FromAnnotation(segments[0]);
    expect_range(hidden.TargetsWithRole(ROLE_SUBJECT).at(0), "entity:1", 3, 6);
    EXPECT_EQ(hidden.GetSourceReference(), "r");
    EXPECT_EQ(hidden.GetSourceBegin(), 1);
    EXPECT_EQ(hidden.GetSourceEnd(), 4);
    EXPECT_EQ(segments[1].TargetsWithRole(ROLE_SUBJECT).at(0).form, TargetForm::RESIDUE_RANGE);

    // Without an entity, a run with no observed residue has nothing to point at.
    AnnotationSet bare = set_with();
    const std::vector<std::string> bare_ids = annotate_sequence_differences(bare, reference_map);
    const std::vector<Annotation> bare_segments =
        added(bare, bare_ids, KIND_SEGMENT, SEGMENT_REFERENCE);
    ASSERT_EQ(bare_segments.size(), 1U);
    EXPECT_EQ(SegmentAnnotation::FromAnnotation(bare_segments[0]).GetSourceBegin(), 7);
}

TEST(SequenceDifferences, OptionsSetOriginAndProvenance) {
    AnnotationSet s = set_with();
    // A substitution at 2, a delins over 5..6 and an unobserved position 10.
    const SequenceMap m("r", "A", "",
                        {{RunType::MATCH, 1, 1, 4},
                         {RunType::REFERENCE_ONLY, 5, -1, 2},
                         {RunType::CONSTRUCT_ONLY, -1, 5, 1},
                         {RunType::MATCH, 7, 6, 6}},
                        residues_of("MRVLPGHEWRS", {10}));
    DifferenceOptions options;
    EXPECT_EQ(options.origin, ORIGIN_UNCLASSIFIED);
    options.origin = ORIGIN_SPECIES_DIFFERENCE;
    options.provenance.source = "UniProtKB";
    const std::vector<std::string> ids = annotate_sequence_differences(s, m, options);

    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 2U);
    EXPECT_EQ(count_kind(s, ids, KIND_SEGMENT), 2U);
    EXPECT_EQ(count_kind(s, ids, KIND_MISSING), 1U);
    for (const std::string& id : ids) {
        const Annotation a = s.Get(id);
        EXPECT_EQ(a.GetProvenance().source, "UniProtKB") << id;
        if (a.GetKind() == KIND_VARIANT) {
            EXPECT_EQ(VariantAnnotation::FromAnnotation(a).GetOrigin(), ORIGIN_SPECIES_DIFFERENCE);
        }
    }
}

TEST(SequenceDifferences, ResultsValidate) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "",
                        {{RunType::CONSTRUCT_ONLY, -1, 1, 2},
                         {RunType::MATCH, 1, 3, 4},
                         {RunType::REFERENCE_ONLY, 5, -1, 2},
                         {RunType::MATCH, 7, 7, 3},
                         {RunType::CONSTRUCT_ONLY, -1, 10, 1},
                         {RunType::MATCH, 10, 11, 3},
                         {RunType::CONSTRUCT_ONLY, -1, 14, 2}},
                        residues_of("GSMKVIGHEPWRSHH", {4, 8, 15}, {14, 15}));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    EXPECT_FALSE(ids.empty());
    EXPECT_EQ(ids.size(), s.Size());
    for (const std::string& id : ids) {
        EXPECT_NO_THROW(KindRegistry::Instance().Validate(s.Get(id))) << id;
    }
    EXPECT_EQ(added(s, ids, KIND_VARIANT, VARIANT_INSERTION).size(), 2U);
    EXPECT_EQ(added(s, ids, KIND_VARIANT, VARIANT_DELETION).size(), 1U);
    EXPECT_EQ(added(s, ids, KIND_VARIANT, VARIANT_SUBSTITUTION).size(), 1U);
    EXPECT_EQ(added(s, ids, KIND_SEGMENT, SEGMENT_EXPRESSION_TAG).size(), 1U);
    EXPECT_EQ(added(s, ids, KIND_SEGMENT, SEGMENT_REFERENCE).size(), 3U);
    EXPECT_EQ(added(s, ids, KIND_MISSING, MISSING_RESIDUES).size(), 3U);
}

TEST(SequenceDifferences, UnknownReferenceAndOverrunThrow) {
    AnnotationSet s = set_with();
    const SequenceMap unknown("q", "A", "", {{RunType::MATCH, 1, 1, 2}}, residues_of("MK"));
    EXPECT_THROW(annotate_sequence_differences(s, unknown), std::invalid_argument);
    const SequenceMap overrun("r", "A", "", {{RunType::MATCH, 11, 1, 3}}, residues_of("RSX"));
    EXPECT_THROW(annotate_sequence_differences(s, overrun), std::invalid_argument);
    EXPECT_EQ(s.Size(), 0U);
}

TEST(SequenceDifferences, FullyUnobservedConstructIsOneMissingSegment) {
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "", {{RunType::MATCH, 1, 1, 12}},
                        residues_of(REFERENCE, {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    // No residue is observed and there is no entity, so the MATCH run has no segment.
    ASSERT_EQ(ids.size(), 1U);
    const auto missing = s.Get<MissingAnnotation>(ids[0]);
    EXPECT_EQ(missing.GetMissingType(), MISSING_RESIDUES);
    EXPECT_EQ(missing.GetLength(), 12);
    EXPECT_EQ(missing.GetSegmentPosition(), SEGMENT_N_TERMINAL);
    EXPECT_TRUE(missing.Anchors().empty());
    ASSERT_EQ(missing.GetTargets().size(), 1U);
    expect_range(missing.TargetsWithRole(ROLE_SUBJECT).at(0), "r", 1, 12);
}

TEST(SequenceDifferences, NonMonotonicNumberingSplitsReferenceSegments) {
    // Author numbers 10, 11, 12, 1, 2, 3 over reference positions 1..6, named to match MKVLAT.
    AnnotationSet s = set_with();
    const SequenceMap pairs = sequence_map_from_pairs("r", "A",
                                                      {{1, rkey(10, "A", "MET")},
                                                       {2, rkey(11, "A", "LYS")},
                                                       {3, rkey(12, "A", "VAL")},
                                                       {4, rkey(1, "A", "LEU")},
                                                       {5, rkey(2, "A", "ALA")},
                                                       {6, rkey(3, "A", "THR")}});
    const std::vector<std::string> ids = annotate_sequence_differences(s, pairs);
    const std::vector<Annotation> segments = added(s, ids, KIND_SEGMENT, SEGMENT_REFERENCE);
    ASSERT_EQ(segments.size(), 2U);
    const SegmentAnnotation first = SegmentAnnotation::FromAnnotation(segments[0]);
    const Target first_subject = first.TargetsWithRole(ROLE_SUBJECT).at(0);
    EXPECT_EQ(first_subject.form, TargetForm::RESIDUE_RANGE);
    EXPECT_EQ(first_subject.begin_number, 10);
    EXPECT_EQ(first_subject.end_number, 12);
    EXPECT_EQ(first.GetSourceBegin(), 1);
    EXPECT_EQ(first.GetSourceEnd(), 3);
    const SegmentAnnotation second = SegmentAnnotation::FromAnnotation(segments[1]);
    const Target second_subject = second.TargetsWithRole(ROLE_SUBJECT).at(0);
    EXPECT_EQ(second_subject.begin_number, 1);
    EXPECT_EQ(second_subject.end_number, 3);
    EXPECT_EQ(second.GetSourceBegin(), 4);
    EXPECT_EQ(second.GetSourceEnd(), 6);

    // An unobserved column stays inside its piece, and 1 < 1A < 2 is increasing order.
    std::vector<ConstructResidue> residues = residues_of("MKVLAT", {2});
    const std::vector<ResidueKey> keys = {rkey(10), {}, rkey(12), rkey(1), rkey(1), rkey(2)};
    for (std::size_t i = 0; i < residues.size(); ++i) {
        residues[i].key = keys[i];
    }
    residues[4].key.insertion_code = 'A';
    AnnotationSet gapped = set_with();
    const std::vector<std::string> gapped_ids = annotate_sequence_differences(
        gapped, SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 6}}, residues));
    const std::vector<Annotation> pieces =
        added(gapped, gapped_ids, KIND_SEGMENT, SEGMENT_REFERENCE);
    ASSERT_EQ(pieces.size(), 2U);
    const SegmentAnnotation head = SegmentAnnotation::FromAnnotation(pieces[0]);
    EXPECT_EQ(head.TargetsWithRole(ROLE_SUBJECT).at(0).begin_number, 10);
    EXPECT_EQ(head.TargetsWithRole(ROLE_SUBJECT).at(0).end_number, 12);
    EXPECT_EQ(head.GetSourceBegin(), 1);
    EXPECT_EQ(head.GetSourceEnd(), 3);
    const SegmentAnnotation tail = SegmentAnnotation::FromAnnotation(pieces[1]);
    const Target tail_subject = tail.TargetsWithRole(ROLE_SUBJECT).at(0);
    EXPECT_EQ(tail_subject.begin_number, 1);
    EXPECT_EQ(tail_subject.begin_insertion_code, ' ');
    EXPECT_EQ(tail_subject.end_number, 2);
    EXPECT_EQ(tail.GetSourceBegin(), 4);
    EXPECT_EQ(tail.GetSourceEnd(), 6);
}

TEST(SequenceDifferences, UnobservedTerminalTagsTagTheMissingSegment) {
    // The tag run has no observed residue and there is no entity, so no expression_tag
    // segment can be built; the missing-residue annotation over it keeps the fact.
    AnnotationSet s = set_with();
    const SequenceMap m("r", "A", "",
                        {{RunType::CONSTRUCT_ONLY, -1, 1, 3}, {RunType::MATCH, 1, 4, 12}},
                        residues_of(std::string("GSH") + REFERENCE, {1, 2, 3, 11}, {1, 2, 3}));
    const std::vector<std::string> ids = annotate_sequence_differences(s, m);

    EXPECT_TRUE(added(s, ids, KIND_SEGMENT, SEGMENT_EXPRESSION_TAG).empty());
    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 0U);
    const std::vector<Annotation> found = added(s, ids, KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(found.size(), 2U);
    const MissingAnnotation tag = MissingAnnotation::FromAnnotation(found[0]);
    EXPECT_EQ(tag.GetSegmentPosition(), SEGMENT_N_TERMINAL);
    EXPECT_EQ(tag.GetLength(), 3);
    EXPECT_TRUE(tag.HasTag("expression_tag"));
    ASSERT_EQ(tag.Anchors().size(), 1U);
    expect_anchor(tag.Anchors()[0], 4, "N");
    EXPECT_TRUE(tag.TargetsWithRole(ROLE_SUBJECT).empty());

    const MissingAnnotation internal = MissingAnnotation::FromAnnotation(found[1]);
    EXPECT_EQ(internal.GetSegmentPosition(), SEGMENT_INTERNAL);
    EXPECT_FALSE(internal.HasTag("expression_tag"));
}

TEST(SequenceDifferences, AFailedAddLeavesTheSetUnchanged) {
    // Only one generated id is left, a<SIZE_MAX - 1>: the reference segment takes it and
    // adding the substitution after it throws.
    AnnotationSet s = set_with();
    Annotation restored("note");
    restored.SetId("a" + std::to_string(SIZE_MAX - 2));
    detail::AnnotationSetAccess::AddRestoring(s, restored);
    const SequenceMap m("r", "A", "", {{RunType::MATCH, 1, 1, 12}}, residues_of("MKVLTTGHEWRS"));

    EXPECT_THROW(annotate_sequence_differences(s, m), std::overflow_error);
    EXPECT_EQ(s.Size(), 1U);
    EXPECT_FALSE(s.Contains("a" + std::to_string(SIZE_MAX - 1)));
    // The counter did not move either.
    EXPECT_EQ(s.Add(Annotation("note")), "a" + std::to_string(SIZE_MAX - 1));
}

TEST(SequenceDifferences, UnknownResiduesAreNotSubstitutions) {
    // sequence_map_from_pairs derives each code from the residue name: names that agree with the
    // reference give no difference, an unnamed residue is X and never differs, and a named
    // residue that disagrees is a substitution.
    const std::vector<std::string> names = {"MET", "LYS", "VAL", "LEU", "ALA", "THR",
                                            "GLY", "HIS", "GLU", "TRP", "ARG", "SER"};
    AnnotationSet pairs_set = set_with();
    std::vector<std::pair<int, ResidueKey>> pairs;
    for (int position = 1; position <= 12; ++position) {
        pairs.emplace_back(position,
                           rkey(position, "A", names[static_cast<std::size_t>(position - 1)]));
    }
    const std::vector<std::string> pairs_ids =
        annotate_sequence_differences(pairs_set, sequence_map_from_pairs("r", "A", pairs));
    EXPECT_EQ(count_kind(pairs_set, pairs_ids, KIND_VARIANT), 0U);

    AnnotationSet unnamed_set = set_with();
    std::vector<std::pair<int, ResidueKey>> unnamed;
    for (int position = 1; position <= 12; ++position) {
        unnamed.emplace_back(position, rkey(position));
    }
    const std::vector<std::string> unnamed_ids =
        annotate_sequence_differences(unnamed_set, sequence_map_from_pairs("r", "A", unnamed));
    EXPECT_EQ(count_kind(unnamed_set, unnamed_ids, KIND_VARIANT), 0U);

    AnnotationSet differing_set = set_with();
    pairs[4].second.name = "PRO";
    const std::vector<std::string> differing_ids =
        annotate_sequence_differences(differing_set, sequence_map_from_pairs("r", "A", pairs));
    EXPECT_EQ(count_kind(differing_set, differing_ids, KIND_VARIANT), 1U);

    // X in the reference at 4 and in the construct at 7; the known pair A/T at 5 differs.
    AnnotationSet s = set_with("r", "MKVXATGHEWRS");
    const std::vector<std::string> ids = annotate_sequence_differences(
        s, SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 12}}, residues_of("MKVLTTXHEWRS")));
    const std::vector<Annotation> found = added(s, ids, KIND_VARIANT, VARIANT_SUBSTITUTION);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(count_kind(s, ids, KIND_VARIANT), 1U);
    const VariantAnnotation v = VariantAnnotation::FromAnnotation(found[0]);
    EXPECT_EQ(v.GetReferenceResidues(), "A");
    EXPECT_EQ(v.GetObservedResidues(), "T");
    Target range;
    ASSERT_TRUE(v.GetReferenceRange(range));
    expect_range(range, "r", 5, 5);
}
