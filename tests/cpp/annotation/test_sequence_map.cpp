#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

ResidueKey rkey(const std::string& chain, int number, char code = ' ', const std::string& name = "",
                const std::string& component = "") {
    return ResidueKey{chain, number, code, name, component};
}

ReferenceSequence reference_r() {
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "MKVLATGHEW";
    return r;
}

ConstructResidue observed(char code, const ResidueKey& key) {
    ConstructResidue residue;
    residue.code = code;
    residue.observed = true;
    residue.key = key;
    return residue;
}

/// Construct residues A1..A8 with codes "MKVLGHEW" against "MKVLATGHEW":
/// MATCH(1,1,4), REFERENCE_ONLY(5,-1,2), MATCH(7,5,4).
SequenceMap gapped_map(const std::string& chain = "A", const std::string& component = "") {
    const std::string codes = "MKVLGHEW";
    std::vector<ConstructResidue> residues;
    residues.reserve(10);
    for (int i = 0; i < 8; ++i) {
        residues.push_back(observed(codes[static_cast<std::size_t>(i)], rkey(chain, i + 1)));
    }
    return SequenceMap(
        "r", chain, component,
        {{RunType::MATCH, 1, 1, 4}, {RunType::REFERENCE_ONLY, 5, -1, 2}, {RunType::MATCH, 7, 5, 4}},
        residues);
}

AnnotationSet set_with_reference() {
    AnnotationSet s;
    s.AddReference(reference_r());
    return s;
}

} // namespace

TEST(SequenceMap, LooksUpBothDirections) {
    SequenceMap m = gapped_map();
    EXPECT_EQ(m.ReferenceToConstruct(7), 5);
    EXPECT_EQ(m.ReferenceToConstruct(5), -1);
    EXPECT_EQ(m.ReferenceToConstruct(0), -1);
    EXPECT_EQ(m.ReferenceToConstruct(11), -1);
    EXPECT_EQ(m.ConstructToReference(5), 7);
    EXPECT_EQ(m.ConstructToReference(9), -1);
    ResidueKey k;
    ASSERT_TRUE(m.ReferenceToResidue(8, k));
    EXPECT_EQ(k.number, 6);
    EXPECT_FALSE(m.ReferenceToResidue(5, k));
    EXPECT_EQ(m.ResidueToReference({"A", 6, ' ', "", ""}), 8);
    EXPECT_EQ(m.ResidueToReference({"B", 6, ' ', "", ""}), -1);
    EXPECT_EQ(m.ConstructSequence(), "MKVLGHEW");
}

TEST(SequenceMap, UnobservedPositionsHaveNoResidue) {
    std::vector<ConstructResidue> residues = {observed('M', rkey("A", 1)), ConstructResidue{}};
    residues[1].code = 'K';
    SequenceMap m("r", "A", "", {{RunType::MATCH, 1, 1, 2}}, residues);
    ResidueKey k;
    EXPECT_TRUE(m.ReferenceToResidue(1, k));
    EXPECT_FALSE(m.ReferenceToResidue(2, k));
    EXPECT_EQ(m.ReferenceToConstruct(2), 2);
}

TEST(SequenceMap, RunsMustCoverTheConstruct) {
    std::vector<ConstructResidue> residues;
    residues.reserve(10);
    for (int i = 0; i < 8; ++i) {
        residues.push_back(observed('M', rkey("A", i + 1)));
    }
    EXPECT_THROW(SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 7}}, residues),
                 std::invalid_argument);
    // A construct position covered twice, or out of order, is also rejected.
    EXPECT_THROW(
        SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 5}, {RunType::MATCH, 6, 5, 4}}, residues),
        std::invalid_argument);
    EXPECT_THROW(
        SequenceMap("r", "A", "", {{RunType::MATCH, 1, 5, 4}, {RunType::MATCH, 5, 1, 4}}, residues),
        std::invalid_argument);
    // Reference positions must increase.
    EXPECT_THROW(
        SequenceMap("r", "A", "", {{RunType::MATCH, 5, 1, 4}, {RunType::MATCH, 3, 5, 4}}, residues),
        std::invalid_argument);
    EXPECT_NO_THROW(SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 8}}, residues));
}

TEST(SequenceMap, ChainAndComponentMustNotHoldTheKeySeparator) {
    // A set keys its maps by component and chain joined with '\x1f', so ("a", "x\x1fy") and
    // ("a\x1fx", "y") would share a key if either were accepted.
    const auto message_for = [](const std::string& chain, const std::string& component) {
        try {
            gapped_map(chain, component);
        } catch (const std::invalid_argument& e) {
            return std::string(e.what());
        }
        return std::string("no error");
    };
    EXPECT_EQ(message_for("x\x1fy", "a"), "sequence map chain must not contain the unit separator");
    EXPECT_EQ(message_for("y", "a\x1fx"),
              "sequence map component must not contain the unit separator");
    EXPECT_THROW(sequence_map_from_pairs("r", "\x1f", {{1, rkey("A", 1)}}), std::invalid_argument);
    EXPECT_EQ(message_for("A", "protein"), "no error");
}

TEST(SequenceMap, IdentityAndCoverageExcludeExpressionTags) {
    // Two expression-tag positions with no reference residue, then 8 aligned positions of
    // which the last differs from the reference ("MKVLATGH").
    std::vector<ConstructResidue> residues;
    residues.reserve(10);
    for (int i = 0; i < 2; ++i) {
        ConstructResidue tag;
        tag.code = 'H';
        tag.expression_tag = true;
        residues.push_back(tag);
    }
    const std::string codes = "MKVLATGA";
    for (int i = 0; i < 8; ++i) {
        residues.push_back(observed(codes[static_cast<std::size_t>(i)], rkey("A", i + 1)));
    }
    SequenceMap m("r", "A", "", {{RunType::CONSTRUCT_ONLY, -1, 1, 2}, {RunType::MATCH, 1, 3, 8}},
                  residues);
    m.Recompute(reference_r());
    EXPECT_DOUBLE_EQ(m.GetCoverage(), 1.0);
    EXPECT_DOUBLE_EQ(m.GetIdentity(), 0.875);
}

TEST(SequenceMap, NoMatchColumnsGiveZeroIdentityAndCoverage) {
    SequenceMap m("r", "A", "", {}, {});
    m.Recompute(reference_r());
    EXPECT_DOUBLE_EQ(m.GetIdentity(), 0.0);
    EXPECT_DOUBLE_EQ(m.GetCoverage(), 0.0);
}

TEST(SequenceMap, SameContentIgnoresTheComputedNumbers) {
    SequenceMap a = gapped_map();
    SequenceMap b = gapped_map();
    a.Recompute(reference_r());
    EXPECT_TRUE(a.SameContent(b));
    EXPECT_FALSE(a.SameContent(gapped_map("B")));
    SequenceMap c = gapped_map();
    std::vector<ConstructResidue> residues = c.GetResidues();
    residues[0].code = 'A';
    SequenceMap d(
        "r", "A", "",
        {{RunType::MATCH, 1, 1, 4}, {RunType::REFERENCE_ONLY, 5, -1, 2}, {RunType::MATCH, 7, 5, 4}},
        residues);
    EXPECT_FALSE(c.SameContent(d));
}

TEST(SequenceMap, FromPairsFillsReferenceGaps) {
    SequenceMap m = sequence_map_from_pairs(
        "r", "A", {{10, rkey("A", 1)}, {11, rkey("A", 2)}, {15, rkey("A", 3)}});
    const std::vector<vallis::chem::annotation::Run>& runs = m.GetRuns();
    ASSERT_EQ(runs.size(), 3u);
    EXPECT_EQ(runs[0].type, RunType::MATCH);
    EXPECT_EQ(runs[0].reference_begin, 10);
    EXPECT_EQ(runs[0].construct_begin, 1);
    EXPECT_EQ(runs[0].length, 2);
    EXPECT_EQ(runs[1].type, RunType::REFERENCE_ONLY);
    EXPECT_EQ(runs[1].reference_begin, 12);
    EXPECT_EQ(runs[1].construct_begin, -1);
    EXPECT_EQ(runs[1].length, 3);
    EXPECT_EQ(runs[2].type, RunType::MATCH);
    EXPECT_EQ(runs[2].reference_begin, 15);
    EXPECT_EQ(runs[2].construct_begin, 3);
    EXPECT_EQ(runs[2].length, 1);
    EXPECT_EQ(m.GetResidues()[0].code, 'X');
    EXPECT_TRUE(m.GetResidues()[0].observed);
    EXPECT_EQ(m.ReferenceToConstruct(15), 3);
}

TEST(SequenceMap, FromPairsRejectsUnsortedPairs) {
    EXPECT_THROW(sequence_map_from_pairs("r", "A", {{5, rkey("A", 1)}, {5, rkey("A", 2)}}),
                 std::invalid_argument);
    EXPECT_THROW(sequence_map_from_pairs("r", "A", {{5, rkey("A", 1)}, {4, rkey("A", 2)}}),
                 std::invalid_argument);
}

TEST(SequenceMap, PairsDeriveOneLetterCodes) {
    const SequenceMap m = sequence_map_from_pairs("r", "A",
                                                  {{1, rkey("A", 1, ' ', "ALA")},
                                                   {2, rkey("A", 2, ' ', "MSE")},
                                                   {3, rkey("A", 3, ' ', "UNK")}});
    ASSERT_EQ(m.GetResidues().size(), 3u);
    EXPECT_EQ(m.GetResidues()[0].code, 'A');
    EXPECT_EQ(m.GetResidues()[1].code, 'M');
    EXPECT_EQ(m.GetResidues()[2].code, 'X');
}

TEST(SequenceMap, JsonMapKeepsStoredCodes) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(sequence_map_from_pairs("r", "A", {{1, rkey("A", 1, ' ', "UNK")}}));
    // A hand-built map may store X for a residue whose name would give another code.
    std::vector<ConstructResidue> residues = {observed('X', rkey("B", 1, ' ', "ALA"))};
    const SequenceMap stored("r", "B", "", {{RunType::MATCH, 1, 1, 1}}, residues);
    s.AddSequenceMap(stored);
    const AnnotationSet back = from_json(to_json(s));
    const SequenceMap restored = back.GetSequenceMap("r", "B");
    EXPECT_EQ(restored.GetResidues()[0].code, 'X');
    EXPECT_TRUE(restored.SameContent(stored));
}

TEST(SequenceMap, DuplicateResidueKeyThrows) {
    std::vector<ConstructResidue> residues = {observed('M', rkey("A", 1)),
                                              observed('K', rkey("A", 1))};
    EXPECT_THROW(SequenceMap("r", "A", "", {{RunType::MATCH, 1, 1, 2}}, residues),
                 std::invalid_argument);
}

TEST(SequenceMap, PastTheEndReferencePositionIsRejected) {
    // The reference "MKVLATGHEW" has 10 residues.
    AnnotationSet s = set_with_reference();
    std::vector<ConstructResidue> residues = {observed('W', rkey("A", 1))};
    const SequenceMap past("r", "A", "", {{RunType::MATCH, 11, 1, 1}}, residues);
    EXPECT_THROW(s.AddSequenceMap(past), std::invalid_argument);
    // A run that starts inside the reference but ends past it is also rejected.
    std::vector<ConstructResidue> two = {observed('E', rkey("A", 1)), observed('W', rkey("A", 2))};
    const SequenceMap overrun("r", "A", "", {{RunType::MATCH, 10, 1, 2}}, two);
    EXPECT_THROW(s.AddSequenceMap(overrun), std::invalid_argument);
    EXPECT_TRUE(s.SequenceMaps().empty());
    const SequenceMap last("r", "A", "", {{RunType::MATCH, 10, 1, 1}}, residues);
    EXPECT_NO_THROW(s.AddSequenceMap(last));
}

TEST(SequenceMap, KeyOnAnotherChainIsRejected) {
    AnnotationSet s = set_with_reference();
    std::vector<ConstructResidue> residues = {observed('M', rkey("B", 1))};
    const SequenceMap map("r", "A", "", {{RunType::MATCH, 1, 1, 1}}, residues);
    try {
        s.AddSequenceMap(map);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(),
                     "sequence map construct position 1 has a residue on chain 'B', not 'A'");
    }
    EXPECT_TRUE(s.SequenceMaps().empty());
}

TEST(SequenceMap, PositionNearIntMaxIsRejectedBeforeArithmetic) {
    AnnotationSet s = set_with_reference();
    constexpr int INT_MAX_VALUE = std::numeric_limits<int>::max();
    for (const int begin : {INT_MAX_VALUE, INT_MAX_VALUE - 1}) {
        std::vector<ConstructResidue> residues = {observed('M', rkey("A", 1)),
                                                  observed('K', rkey("A", 2))};
        const SequenceMap map("r", "A", "", {{RunType::MATCH, begin, 1, 2}}, residues);
        EXPECT_THROW(s.AddSequenceMap(map), std::invalid_argument) << begin;
    }
    EXPECT_TRUE(s.SequenceMaps().empty());
}

TEST(AnnotationSet, MapIdentityIncludesComponent) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(gapped_map("A", "protein"));
    s.AddSequenceMap(gapped_map("A", "cofactor"));
    EXPECT_EQ(s.SequenceMaps().size(), 2u);
    EXPECT_EQ(s.GetSequenceMaps("r").size(), 2u);
    EXPECT_EQ(s.GetSequenceMap("r", "A", "protein").GetComponent(), "protein");
    EXPECT_EQ(s.GetSequenceMap("r", "A", "cofactor").GetComponent(), "cofactor");
    EXPECT_TRUE(s.HasSequenceMap("r", "A", "protein"));
    EXPECT_FALSE(s.HasSequenceMap("r", "A"));
    EXPECT_THROW(s.GetSequenceMap("r", "A"), std::out_of_range);
    // Adding computes identity and coverage.
    EXPECT_DOUBLE_EQ(s.GetSequenceMap("r", "A", "protein").GetIdentity(), 1.0);
}

TEST(AnnotationSet, MapWithUnknownReferenceThrows) {
    AnnotationSet s;
    try {
        s.AddSequenceMap(gapped_map());
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "sequence map references unknown reference 'r'");
    }
    EXPECT_TRUE(s.SequenceMaps().empty());
}

TEST(AnnotationSet, DifferentMapWithSameIdentityThrows) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(gapped_map());
    EXPECT_NO_THROW(s.AddSequenceMap(gapped_map()));
    EXPECT_EQ(s.SequenceMaps().size(), 1u);
    SequenceMap different = sequence_map_from_pairs("r", "A", {{1, rkey("A", 1)}});
    try {
        s.AddSequenceMap(different);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "sequence map for r//A already exists with different content");
    }
    EXPECT_EQ(s.SequenceMaps().size(), 1u);
}

TEST(AnnotationSet, CopiesCarryTheirMaps) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(gapped_map());
    AnnotationSet copy = s;
    s = AnnotationSet();
    EXPECT_TRUE(copy.HasSequenceMap("r", "A"));
    Annotation domain = RegionAnnotation::Domain("r", 5, 8, "d");
    copy.Add(domain);
    EXPECT_EQ(copy.ForResidue(rkey("A", 5)).size(), 1u);
}

TEST(Query, ResidueFindsReferenceRangeAnnotationsThroughMaps) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(gapped_map());
    s.Add(RegionAnnotation::Domain("r", 5, 8, "domain"));
    // A5 is reference position 7; A3 is reference position 3.
    EXPECT_EQ(s.ForResidue(rkey("A", 5)).size(), 1u);
    EXPECT_TRUE(s.ForResidue(rkey("A", 3)).empty());
    // A residue that is not in a map, or in another chain, is not found either.
    EXPECT_TRUE(s.ForResidue(rkey("B", 5)).empty());
    EXPECT_TRUE(s.ForResidue(rkey("A", 50)).empty());
    // The residue name must still agree.
    EXPECT_EQ(s.ForResidue(rkey("A", 5, ' ', "")).size(), 1u);
    Query query;
    query.use_residue = true;
    query.residue = rkey("A", 5);
    query.kind = "region";
    EXPECT_EQ(s.Find(query).size(), 1u);
    query.kind = "site";
    EXPECT_TRUE(s.Find(query).empty());
}

TEST(Query, MapsAddedAfterAnnotationsStillApply) {
    AnnotationSet s = set_with_reference();
    s.Add(RegionAnnotation::Domain("r", 5, 8, "domain"));
    EXPECT_TRUE(s.ForResidue(rkey("A", 5)).empty());
    s.AddSequenceMap(gapped_map());
    EXPECT_EQ(s.ForResidue(rkey("A", 5)).size(), 1u);
}

TEST(Query, TargetChainRestrictsTheMapsUsed) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(gapped_map("A"));
    s.AddSequenceMap(gapped_map("B"));
    Annotation on_b("note");
    Target target = Target::ReferenceRange("r", 5, 8);
    target.chain = "B";
    on_b.AddTarget(target);
    s.Add(on_b);
    EXPECT_TRUE(s.ForResidue(rkey("A", 5)).empty());
    EXPECT_EQ(s.ForResidue(rkey("B", 5)).size(), 1u);
}

TEST(Query, ComponentQualifiedReferenceRangeUsesOnlyThatComponentsMap) {
    AnnotationSet s = set_with_reference();
    s.AddSequenceMap(gapped_map("A", "protein"));
    s.AddSequenceMap(gapped_map("A", "cofactor"));
    Annotation note("note");
    Target target = Target::ReferenceRange("r", 5, 8);
    target.component = "protein";
    note.AddTarget(target);
    s.Add(note);
    EXPECT_EQ(s.ForResidue(rkey("A", 5, ' ', "", "protein")).size(), 1u);
    EXPECT_TRUE(s.ForResidue(rkey("A", 5, ' ', "", "cofactor")).empty());
    // Without a component on the residue, no map applies.
    EXPECT_TRUE(s.ForResidue(rkey("A", 5)).empty());
}
