#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/identity.h"

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

using namespace vallis::chem::detail::sequence;

namespace {

/// MATCH_MISMATCH 1/-1 with every end free.
AlignOptions semi_global() {
    AlignOptions options;
    options.matrix = Matrix::MATCH_MISMATCH;
    const GapCost free{0.0, 0.0};
    options.end_gaps = EndGapCosts{free, free, free, free};
    return options;
}

/// A global alignment of the given runs, spanning both sequences completely.
Alignment spanning(const std::vector<Run>& runs, const std::string& a, const std::string& b) {
    return Alignment{0.0, 0, a.size(), 0, b.size(), runs};
}

IdentityOptions no_end_gaps() {
    IdentityOptions options;
    options.include_end_gaps = false;
    return options;
}

} // namespace

TEST(Identity, CountsIdenticalOverCountedColumns) {
    const Alignment al = align("ACDE", "ACDF", {}).front();
    EXPECT_DOUBLE_EQ(identity(al, "ACDE", "ACDF"), 0.75);
}

TEST(Identity, EndGapsExcludedUpToFirstAndLastIdenticalColumn) {
    const Alignment al = align("WWACDEWW", "ACDE", semi_global()).front();
    EXPECT_DOUBLE_EQ(identity(al, "WWACDEWW", "ACDE"), 0.5);
    EXPECT_DOUBLE_EQ(identity(al, "WWACDEWW", "ACDE", no_end_gaps()), 1.0);
}

TEST(Identity, TerminalMismatchesAreEndColumnsWhenExcluded) {
    const Alignment al = spanning({{RunKind::MATCH, 6}}, "QACDEQ", "WACDEW");
    EXPECT_DOUBLE_EQ(identity(al, "QACDEQ", "WACDEW"), 4.0 / 6.0);
    EXPECT_DOUBLE_EQ(identity(al, "QACDEQ", "WACDEW", no_end_gaps()), 1.0);
}

TEST(Identity, InternalColumnsStayWhenEndGapsAreExcluded) {
    // Q/W, A/A, C/-, D/E, E/E, Q/W: the trimmed columns are A/A to E/E.
    const Alignment al = spanning({{RunKind::MATCH, 2}, {RunKind::A_ONLY, 1}, {RunKind::MATCH, 3}},
                                  "QACDEQ", "WAEEW");
    EXPECT_DOUBLE_EQ(identity(al, "QACDEQ", "WAEEW", no_end_gaps()), 0.5);
}

TEST(Identity, LettersAreComparedExactly) {
    const Alignment al = spanning({{RunKind::MATCH, 2}}, "Ac", "AC");
    EXPECT_DOUBLE_EQ(identity(al, "Ac", "AC"), 0.5);
}

TEST(Identity, IgnoreRemovesColumnsWhereEitherLetterMatches) {
    const Alignment al = spanning({{RunKind::MATCH, 4}}, "AXCD", "AKCD");
    IdentityOptions options;
    options.ignore = "X";
    EXPECT_DOUBLE_EQ(identity(al, "AXCD", "AKCD", options), 1.0);
    EXPECT_DOUBLE_EQ(identity(al, "AKCD", "AXCD", options), 1.0);
}

TEST(Identity, IgnoreDropsAGapColumnWhoseOneLetterIsIgnored) {
    const Alignment al =
        spanning({{RunKind::MATCH, 2}, {RunKind::A_ONLY, 1}, {RunKind::B_ONLY, 1}}, "ACX", "ACY");
    IdentityOptions options;
    options.ignore = "XY";
    EXPECT_DOUBLE_EQ(identity(al, "ACX", "ACY", options), 1.0);
}

TEST(Identity, IgnoredColumnsAreRemovedBeforeTheEndsAreTrimmed) {
    // Without the ignored X column the last identical column is A/A, so C/D is an end column.
    const Alignment al = spanning({{RunKind::MATCH, 3}}, "ACX", "ADX");
    IdentityOptions options = no_end_gaps();
    options.ignore = "X";
    EXPECT_DOUBLE_EQ(identity(al, "ACX", "ADX", options), 1.0);
}

TEST(Identity, AllIgnoredGivesZero) {
    const Alignment al = spanning({{RunKind::MATCH, 3}}, "XXX", "XXX");
    IdentityOptions options;
    options.ignore = "X";
    EXPECT_DOUBLE_EQ(identity(al, "XXX", "XXX", options), 0.0);
}

TEST(Identity, NoCountedColumnGivesZero) {
    EXPECT_DOUBLE_EQ(identity(Alignment{}, "", ""), 0.0);
    const Alignment al = spanning({{RunKind::MATCH, 2}}, "AC", "DE");
    EXPECT_DOUBLE_EQ(identity(al, "AC", "DE", no_end_gaps()), 0.0);
}

TEST(Identity, WildcardCountsAsIdentical) {
    const Alignment al = spanning({{RunKind::MATCH, 4}}, "AXCD", "AKCD");
    IdentityOptions options;
    options.wildcard = 'X';
    EXPECT_DOUBLE_EQ(identity(al, "AXCD", "AKCD", options), 1.0);
    EXPECT_DOUBLE_EQ(identity(al, "AKCD", "AXCD", options), 1.0);
    options.wildcard = 'x';
    EXPECT_DOUBLE_EQ(identity(al, "AXCD", "AKCD", options), 0.75);
}

TEST(Identity, AGapColumnHoldingTheWildcardCountsAsIdentical) {
    const Alignment al = spanning({{RunKind::MATCH, 1}, {RunKind::A_ONLY, 1}}, "AX", "A");
    IdentityOptions options;
    options.wildcard = 'X';
    EXPECT_DOUBLE_EQ(identity(al, "AX", "A", options), 1.0);
    options.ignore = "X";
    EXPECT_DOUBLE_EQ(identity(al, "AX", "A", options), 1.0);
}

TEST(Identity, CountsOnlyColumnsInsideTheSpan) {
    const Alignment al{0.0, 2, 4, 1, 3, {{RunKind::MATCH, 2}}};
    EXPECT_DOUBLE_EQ(identity(al, "WWACWW", "QACQ"), 1.0);
}

TEST(Identity, RejectsAnAlignmentThatDoesNotFitTheSequences) {
    constexpr std::size_t HUGE_LENGTH = std::numeric_limits<std::size_t>::max();
    const auto throws = [](const Alignment& al) {
        EXPECT_THROW(identity(al, "ACDE", "ACDE"), std::invalid_argument);
    };
    // A span past its sequence, and one that begins after its end.
    throws({0.0, 0, 5, 0, 4, {{RunKind::MATCH, 4}, {RunKind::A_ONLY, 1}}});
    throws({0.0, 0, 4, 0, 5, {{RunKind::MATCH, 4}, {RunKind::B_ONLY, 1}}});
    throws({0.0, 3, 2, 0, 0, {}});
    throws({0.0, 0, 0, 3, 2, {}});
    // Runs shorter and longer than the spans.
    throws({0.0, 0, 4, 0, 4, {{RunKind::MATCH, 3}}});
    throws({0.0, 0, 4, 0, 4, {{RunKind::MATCH, 5}}});
    throws({0.0, 0, 4, 0, 3, {{RunKind::MATCH, 4}}});
    throws({0.0, 0, 3, 0, 4, {{RunKind::MATCH, 4}}});
    // Lengths whose sum wraps around to the span.
    throws({0.0,
            0,
            4,
            0,
            4,
            {{RunKind::MATCH, 4}, {RunKind::MATCH, HUGE_LENGTH}, {RunKind::MATCH, 1}}});
    throws({0.0, 0, 4, 0, 4, {{static_cast<RunKind>(3), 4}}});
}
