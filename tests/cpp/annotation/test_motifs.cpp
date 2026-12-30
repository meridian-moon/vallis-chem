#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <cstddef>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

ResidueKey rkey(int number, const std::string& chain = "A") {
    return ResidueKey{chain, number, ' ', "", ""};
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

AnnotationSet set_with(const std::string& id, const std::string& sequence) {
    AnnotationSet s;
    ReferenceSequence reference;
    reference.id = id;
    reference.sequence = sequence;
    s.AddReference(reference);
    return s;
}

/// Construct residues for ``codes``: position i is residue A<i>, observed unless listed in
/// ``unobserved``.
std::vector<ConstructResidue> residues_of(const std::string& codes,
                                          const std::set<int>& unobserved = {}) {
    std::vector<ConstructResidue> residues;
    for (std::size_t i = 0; i < codes.size(); ++i) {
        const int position = static_cast<int>(i) + 1;
        ConstructResidue residue;
        residue.code = codes[i];
        residue.observed = unobserved.count(position) == 0;
        if (residue.observed) {
            residue.key = rkey(position);
        }
        residues.push_back(residue);
    }
    return residues;
}

/// The (begin, end) of the single REFERENCE_RANGE subject of each annotation.
std::vector<std::pair<int, int>> reference_ranges(const AnnotationSet& s,
                                                  const std::vector<std::string>& ids) {
    std::vector<std::pair<int, int>> ranges;
    for (const std::string& id : ids) {
        // Get returns a temporary, so it is bound before its targets are iterated.
        const Annotation annotation = s.Get(id);
        for (const Target& target : annotation.GetTargets()) {
            if (target.form == TargetForm::REFERENCE_RANGE) {
                ranges.emplace_back(target.begin, target.end);
            }
        }
    }
    return ranges;
}

/// The message of the std::invalid_argument find_motifs throws for a PROSITE pattern, or
/// "no error".
std::string pattern_error(const std::string& pattern) {
    AnnotationSet s = set_with("r", "AAAA");
    try {
        find_motifs(s, pattern);
    } catch (const std::invalid_argument& error) {
        return error.what();
    }
    return "no error";
}

} // namespace

TEST(Prosite, TranslatesEveryElement) {
    EXPECT_EQ(prosite_to_regex("C-x(2,4)-C-x(3)-[LIVMFYWC]"), "C.{2,4}C.{3}[LIVMFYWC]");
    EXPECT_EQ(prosite_to_regex("<M-{P}-x."), "^M[^P].");
    EXPECT_EQ(prosite_to_regex("[ST]-x-G>"), "[ST].G$");
    EXPECT_THROW(prosite_to_regex("C-?"), std::invalid_argument);
}

TEST(Prosite, RejectsMalformedPatterns) {
    for (const char* bad :
         {"", "C--C", "C-x(", "C-x(a)", "C-x(2", "[]", "[AB", "{a}", "c", "C-x()"}) {
        EXPECT_THROW(prosite_to_regex(bad), std::invalid_argument) << bad;
    }
    try {
        prosite_to_regex("C-?");
        FAIL();
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "invalid PROSITE pattern: C-?");
    }
}

TEST(Motifs, OverlappingMatchesInAReference) {
    AnnotationSet s = set_with("r", "NGTNGT");
    const std::vector<std::string> ids = find_motifs(s, "N-{P}-[ST]");
    EXPECT_EQ(reference_ranges(s, ids), (std::vector<std::pair<int, int>>{{1, 3}, {4, 6}}));
    const RegionAnnotation region = RegionAnnotation::FromAnnotation(s.Get(ids[0]));
    EXPECT_EQ(region.GetRegionType(), REGION_MOTIF);
    EXPECT_EQ(region.GetPattern(), "N-{P}-[ST]");
    EXPECT_EQ(region.GetLabel(), "");

    // One match per start position, so NNTT gives N-N-T and N-T-T.
    AnnotationSet overlap = set_with("r", "NNTT");
    const std::vector<std::string> overlap_ids = find_motifs(overlap, "N-x-T");
    EXPECT_EQ(reference_ranges(overlap, overlap_ids),
              (std::vector<std::pair<int, int>>{{1, 3}, {2, 4}}));
}

TEST(Motifs, SearchesEveryReferenceAndStampsLabelAndProvenance) {
    AnnotationSet s = set_with("a", "CAAC");
    ReferenceSequence other;
    other.id = "b";
    other.sequence = "GCGGC";
    s.AddReference(other);
    MotifOptions options;
    options.label = "zinc knuckle";
    options.provenance.source = "test";
    const std::vector<std::string> ids = find_motifs(s, "C-x(2)-C", options);
    ASSERT_EQ(ids.size(), 2U);
    EXPECT_EQ(s.Get(ids[0]).GetLabel(), "zinc knuckle");
    EXPECT_EQ(s.Get(ids[1]).GetProvenance().source, "test");
    EXPECT_EQ(s.Get(ids[0]).GetTargets()[0].reference_id, "a");
    EXPECT_EQ(s.Get(ids[1]).GetTargets()[0].reference_id, "b");
}

TEST(Motifs, AnchorsAndSkipsZeroLengthMatches) {
    AnnotationSet s = set_with("r", "MAAGAM");
    EXPECT_EQ(reference_ranges(s, find_motifs(s, "<M")),
              (std::vector<std::pair<int, int>>{{1, 1}}));
    EXPECT_EQ(reference_ranges(s, find_motifs(s, "M>")),
              (std::vector<std::pair<int, int>>{{6, 6}}));

    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    // "G*" matches nothing at most positions; only the real G is reported.
    EXPECT_EQ(reference_ranges(s, find_motifs(s, "G*", regex)),
              (std::vector<std::pair<int, int>>{{4, 4}}));
}

TEST(Motifs, ChainSearchUsesObservedResiduesAndEntityRange) {
    AnnotationSet s = set_with("entity:1", "MNGTK");
    s.AddSequenceMap(
        SequenceMap("entity:1", "A", "", {{RunType::MATCH, 1, 1, 5}}, residues_of("MNGTK", {3})));
    MotifOptions options;
    options.chain = "A";
    const std::vector<std::string> ids = find_motifs(s, "N-x-T", options);
    ASSERT_EQ(ids.size(), 1U);
    const RegionAnnotation region = RegionAnnotation::FromAnnotation(s.Get(ids[0]));
    ASSERT_EQ(region.GetTargets().size(), 2U);
    const Target& fragment = region.GetTargets()[0];
    EXPECT_EQ(fragment.form, TargetForm::FRAGMENT);
    EXPECT_EQ(fragment.residues, (std::vector<ResidueKey>{rkey(2), rkey(4)}));
    EXPECT_EQ(reference_ranges(s, ids), (std::vector<std::pair<int, int>>{{2, 4}}));
    EXPECT_EQ(region.GetTargets()[1].reference_id, "entity:1");
    EXPECT_TRUE(region.GetProperty("partially_observed").AsBool());
    EXPECT_EQ(region.GetPattern(), "N-x-T");
}

TEST(Motifs, ChainMatchOnAnotherReferenceHasNoRangeAndNoUnobservedOnlyMatch) {
    AnnotationSet s = set_with("UniProtKB:X", "MNGTKNAT");
    s.AddSequenceMap(SequenceMap("UniProtKB:X", "A", "", {{RunType::MATCH, 1, 1, 8}},
                                 residues_of("MNGTKNAT", {6, 7, 8})));
    MotifOptions options;
    options.chain = "A";
    const std::vector<std::string> ids = find_motifs(s, "N-x-T", options);
    // N2-G-T4 is fully observed; N6-A-T8 has no observed residue and no entity range.
    ASSERT_EQ(ids.size(), 1U);
    const Annotation annotation = s.Get(ids[0]);
    ASSERT_EQ(annotation.GetTargets().size(), 1U);
    EXPECT_EQ(annotation.GetTargets()[0].residues,
              (std::vector<ResidueKey>{rkey(2), rkey(3), rkey(4)}));
    EXPECT_FALSE(annotation.HasProperty("partially_observed"));
}

TEST(Motifs, ChainWithoutMapThrows) {
    AnnotationSet s = set_with("r", "NGT");
    MotifOptions options;
    options.chain = "Z";
    try {
        find_motifs(s, "N-x-T", options);
        FAIL();
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "no sequence map for chain Z");
    }
    EXPECT_EQ(s.Size(), 0U);
}

TEST(Motifs, RegexSyntax) {
    AnnotationSet s = set_with("r", "AACAACAAC");
    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    const std::vector<std::string> regex_ids = find_motifs(s, "C..C", regex);
    AnnotationSet t = set_with("r", "AACAACAAC");
    const std::vector<std::string> prosite_ids = find_motifs(t, "C-x(2)-C");
    EXPECT_EQ(reference_ranges(s, regex_ids), reference_ranges(t, prosite_ids));
    EXPECT_EQ(reference_ranges(s, regex_ids), (std::vector<std::pair<int, int>>{{3, 6}, {6, 9}}));
}

TEST(Motifs, MalformedRegexThrowsInvalidArgumentAndLeavesTheSetUnchanged) {
    AnnotationSet s = set_with("r", "AACAAC");
    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    try {
        find_motifs(s, "C(", regex);
        FAIL();
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find("C("), std::string::npos);
    }
    EXPECT_EQ(s.Size(), 0U);
}

TEST(Motifs, BadPatternThrowsWhenNothingIsSearched) {
    AnnotationSet empty;
    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    EXPECT_THROW(find_motifs(empty, "C(", regex), std::invalid_argument);
    EXPECT_THROW(find_motifs(empty, R"(C\b)", regex), std::invalid_argument);
    EXPECT_THROW(find_motifs(empty, "C-x(2"), std::invalid_argument);
    // The pattern is checked before the chain's map is looked up.
    regex.chain = "A";
    try {
        find_motifs(empty, "C(", regex);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find("invalid regular expression"), std::string::npos)
            << error.what();
    }
}

TEST(Motifs, LongReferenceCompletes) {
    const std::string sequence = read_fasta_sequence("P0DTD1.fasta");
    ASSERT_GT(sequence.size(), 7000U);
    // N-{P}-[ST]-{P}, counted by hand: the N-glycosylation sequon.
    std::size_t expected = 0;
    for (std::size_t i = 0; i + 4 <= sequence.size(); ++i) {
        if (sequence[i] == 'N' && sequence[i + 1] != 'P' &&
            (sequence[i + 2] == 'S' || sequence[i + 2] == 'T') && sequence[i + 3] != 'P') {
            ++expected;
        }
    }
    ASSERT_GT(expected, 0U);
    AnnotationSet s = set_with("UniProtKB:P0DTD1", sequence);
    EXPECT_EQ(find_motifs(s, "N-{P}-[ST]-{P}").size(), expected);
}

TEST(Motifs, WhollyUnobservedEntityMatchHasOnlyAReferenceRangeAndIsPartiallyObserved) {
    AnnotationSet s = set_with("entity:1", "MNGTK");
    s.AddSequenceMap(SequenceMap("entity:1", "A", "", {{RunType::MATCH, 1, 1, 5}},
                                 residues_of("MNGTK", {2, 3, 4})));
    MotifOptions options;
    options.chain = "A";
    const std::vector<std::string> ids = find_motifs(s, "N-x-T", options);
    ASSERT_EQ(ids.size(), 1U);
    const RegionAnnotation region = RegionAnnotation::FromAnnotation(s.Get(ids[0]));
    ASSERT_EQ(region.GetTargets().size(), 1U);
    EXPECT_EQ(region.GetTargets()[0].form, TargetForm::REFERENCE_RANGE);
    EXPECT_EQ(reference_ranges(s, ids), (std::vector<std::pair<int, int>>{{2, 4}}));
    ASSERT_TRUE(region.HasProperty("partially_observed"));
    EXPECT_TRUE(region.GetProperty("partially_observed").AsBool());
}

TEST(Motifs, AnchorsHoldAtInternalOffsets) {
    AnnotationSet s = set_with("r", "AA");
    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    EXPECT_EQ(reference_ranges(s, find_motifs(s, "^A", regex)),
              (std::vector<std::pair<int, int>>{{1, 1}}));
    EXPECT_EQ(reference_ranges(s, find_motifs(s, "A$", regex)),
              (std::vector<std::pair<int, int>>{{2, 2}}));
}

TEST(Motifs, WordBoundaryAssertionsAreRejected) {
    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    for (const char* bad : {"\\bA", "\\BA", "A\\b", "(?:\\bA)", "[A]\\B", R"(\\\bA)"}) {
        AnnotationSet s = set_with("r", "AA");
        try {
            find_motifs(s, bad, regex);
            FAIL() << bad;
        } catch (const std::invalid_argument& error) {
            EXPECT_EQ(std::string(error.what()),
                      std::string("word-boundary assertions are not supported in motif "
                                  "patterns: ") +
                          bad);
        }
        EXPECT_EQ(s.Size(), 0U);
    }
}

TEST(Motifs, EscapedBackslashAndBackspaceClassAreNotWordBoundaries) {
    AnnotationSet s = set_with("r", "AA");
    MotifOptions regex;
    regex.syntax = MotifSyntax::REGEX;
    // ``\\b`` is a literal backslash then b, and ``[\b]`` is a backspace character.
    EXPECT_TRUE(find_motifs(s, "\\\\b", regex).empty());
    EXPECT_TRUE(find_motifs(s, "[\\b]", regex).empty());
    EXPECT_EQ(find_motifs(s, "[A\\b]", regex).size(), 2U);
}

TEST(Motifs, RepeatWithMinAboveMaxIsRejected) {
    EXPECT_EQ(pattern_error("x(4,2)"),
              "invalid PROSITE pattern: x(4,2): the repeat (4,2) has a minimum above its maximum");
    EXPECT_EQ(pattern_error("A-[ST](3,1)-x"),
              "invalid PROSITE pattern: A-[ST](3,1)-x: the repeat (3,1) has a minimum above its "
              "maximum");
    EXPECT_EQ(prosite_to_regex("x(2,2)"), ".{2,2}");
}

TEST(Motifs, OverflowingRepeatIsRejected) {
    for (const std::string counts :
         {"(99999999999)", "(2147483648)", "(99999999999999999999999999)", "(1,99999999999)",
          "(99999999999,99999999999)",
          // These fit in an int, but the regular-expression engine cannot take them.
          "(2147483640)", "(2147483647)", "(1,2147483645)", "(2147483640,2147483647)"}) {
        std::string expected = "invalid PROSITE pattern: x";
        expected += counts;
        expected += ": the repeat ";
        expected += counts;
        expected += " has a count that is too large";
        EXPECT_EQ(pattern_error("x" + counts), expected);
    }
    EXPECT_THROW(prosite_to_regex("x(2147483640)"), std::invalid_argument);
    EXPECT_EQ(prosite_to_regex("x(10000)"), ".{10000}");
    EXPECT_EQ(pattern_error("x(10000)"), "no error");
}

TEST(Motifs, TerminalAnchorInsideBrackets) {
    const auto ranges = [](const std::string& sequence, const std::string& pattern) {
        AnnotationSet s = set_with("r", sequence);
        return reference_ranges(s, find_motifs(s, pattern));
    };
    using Ranges = std::vector<std::pair<int, int>>;
    EXPECT_EQ(ranges("AAS", "A-[ST>]"), (Ranges{{2, 3}}));
    EXPECT_EQ(ranges("AAT", "A-[ST>]"), (Ranges{{2, 3}}));
    // The last A is followed by the C-terminus; the others are followed by an A.
    EXPECT_EQ(ranges("AAA", "A-[ST>]"), (Ranges{{3, 3}}));
    EXPECT_EQ(ranges("ASA", "A-[ST>]"), (Ranges{{1, 2}, {3, 3}}));
    EXPECT_EQ(ranges("AAS", "[ST>]"), (Ranges{{3, 3}}));
    // The anchor may stand anywhere in the brackets, and a trailing dot is still dropped.
    EXPECT_EQ(ranges("AAA", "A-[>ST]."), (Ranges{{3, 3}}));
    // PS00267, the tachykinin family signature.
    EXPECT_EQ(prosite_to_regex("F-[IVFY]-G-[LM]-M-[G>]."), "F[IVFY]G[LM]M(?:[G]|$)");
    EXPECT_EQ(prosite_to_regex("A-[ST>]>"), "A(?:[ST]|$)$");
}

TEST(Motifs, MisplacedAnchorsInsideBracketsAreRejected) {
    // Nothing can follow the C-terminus.
    EXPECT_EQ(pattern_error("[ST>]-A"),
              "invalid PROSITE pattern: [ST>]-A: '>' inside brackets is only allowed in the last "
              "element");
    EXPECT_EQ(pattern_error("A-[ST>](2)"),
              "invalid PROSITE pattern: A-[ST>](2): an element with '>' inside brackets cannot "
              "repeat");
    for (const std::string pattern : {"[<ST]", "[<ST]-A", "A-[ST<]", "{<P}"}) {
        EXPECT_EQ(pattern_error(pattern),
                  "invalid PROSITE pattern: " + pattern + ": '<' is not allowed inside brackets");
    }
    for (const std::string pattern : {"[>]", "[S>T>]", "{P>}"}) {
        EXPECT_EQ(pattern_error(pattern), "invalid PROSITE pattern: " + pattern);
    }
}

TEST(Motifs, ChainSearchPrefersTheEntityMap) {
    const SequenceMap chain_map("UniProtKB:X", "A", "", {{RunType::MATCH, 3, 1, 5}},
                                residues_of("MNGTK"));
    const SequenceMap entity_map("entity:1", "A", "", {{RunType::MATCH, 1, 1, 5}},
                                 residues_of("MNGTK"));
    for (const bool entity_first : {false, true}) {
        SCOPED_TRACE(entity_first);
        AnnotationSet s = set_with("UniProtKB:X", "GGMNGTK");
        ReferenceSequence entity;
        entity.id = "entity:1";
        entity.sequence = "MNGTK";
        s.AddReference(entity);
        s.AddSequenceMap(entity_first ? entity_map : chain_map);
        s.AddSequenceMap(entity_first ? chain_map : entity_map);
        MotifOptions options;
        options.chain = "A";
        const std::vector<std::string> ids = find_motifs(s, "N-x-T", options);
        ASSERT_EQ(ids.size(), 1U);
        const std::vector<Target> targets = s.Get(ids[0]).GetTargets();
        ASSERT_EQ(targets.size(), 2U);
        EXPECT_EQ(targets[1].form, TargetForm::REFERENCE_RANGE);
        EXPECT_EQ(targets[1].reference_id, "entity:1");
        EXPECT_EQ(reference_ranges(s, ids), (std::vector<std::pair<int, int>>{{2, 4}}));
    }
}
