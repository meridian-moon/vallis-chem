#include <gtest/gtest.h>

#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/differences.h"

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace vallis::chem::detail::sequence;

namespace {

using Differences = std::vector<Difference>;

constexpr DifferenceKind SUB = DifferenceKind::SUBSTITUTION;
constexpr DifferenceKind INS = DifferenceKind::INSERTION;
constexpr DifferenceKind DEL = DifferenceKind::DELETION;
constexpr DifferenceKind DELINS = DifferenceKind::DELINS;

/// A global alignment of the given runs, spanning both sequences completely.
Differences of_runs(const std::vector<Run>& runs, const std::string& a, const std::string& b) {
    return differences(Alignment{0.0, 0, a.size(), 0, b.size(), runs}, a, b);
}

Differences of_best(const std::string& a, const std::string& b, const AlignOptions& options = {}) {
    return differences(align(a, b, options).front(), a, b);
}

} // namespace

TEST(Differences, EachKind) {
    EXPECT_EQ(of_best("MKVLATGHEW", "MKVLSTGHEW"), (Differences{{SUB, false, 4, 5, 4, 5}}));
    EXPECT_EQ(of_best("MKVLATGHEW", "MKVLGHEW"), (Differences{{DEL, false, 4, 6, 4, 4}}));
    EXPECT_EQ(of_best("MKVLGHEW", "MKVLATGHEW"), (Differences{{INS, false, 4, 4, 4, 6}}));
    EXPECT_EQ(
        of_runs(
            {{RunKind::MATCH, 2}, {RunKind::A_ONLY, 2}, {RunKind::B_ONLY, 1}, {RunKind::MATCH, 2}},
            "MKVLAT", "MKPAT"),
        (Differences{{DELINS, false, 2, 4, 2, 3}}));
}

TEST(Differences, EveryGapStretchBetweenMatchesIsOneDelins) {
    EXPECT_EQ(of_runs({{RunKind::MATCH, 1},
                       {RunKind::A_ONLY, 1},
                       {RunKind::B_ONLY, 2},
                       {RunKind::A_ONLY, 1},
                       {RunKind::MATCH, 1}},
                      "MKVT", "MPPT"),
              (Differences{{DELINS, false, 1, 3, 1, 3}}));
    EXPECT_EQ(
        of_runs(
            {{RunKind::MATCH, 1}, {RunKind::B_ONLY, 1}, {RunKind::A_ONLY, 1}, {RunKind::MATCH, 1}},
            "MKT", "MPT"),
        (Differences{{DELINS, false, 1, 2, 1, 2}}));
}

TEST(Differences, ComeInColumnOrder) {
    EXPECT_EQ(of_runs({{RunKind::MATCH, 3}, {RunKind::A_ONLY, 1}, {RunKind::MATCH, 2}}, "MKVLAT",
                      "MRVAS"),
              (Differences{
                  {SUB, false, 1, 2, 1, 2}, {DEL, false, 3, 4, 3, 3}, {SUB, false, 5, 6, 4, 5}}));
}

TEST(Differences, NeighbouringRunsOfOneKindAreOneRun) {
    EXPECT_EQ(of_runs({{RunKind::A_ONLY, 1},
                       {RunKind::A_ONLY, 1},
                       {RunKind::MATCH, 1},
                       {RunKind::B_ONLY, 1},
                       {RunKind::A_ONLY, 0},
                       {RunKind::B_ONLY, 1}},
                      "WWM", "MPP"),
              (Differences{{DEL, true, 0, 2, 0, 0}, {INS, true, 3, 3, 1, 3}}));
    // A run of no columns is not a MATCH run either.
    EXPECT_EQ(of_runs({{RunKind::A_ONLY, 1}, {RunKind::MATCH, 0}, {RunKind::B_ONLY, 1}}, "W", "P"),
              (Differences{{DEL, true, 0, 1, 0, 0}, {INS, true, 1, 1, 0, 1}}));
}

TEST(Differences, TerminalRunsAreFlaggedAndNeverDelins) {
    AlignOptions a_ends_free;
    a_ends_free.end_gaps =
        EndGapCosts{{0.0, 0.0}, {0.0, 0.0}, a_ends_free.internal, a_ends_free.internal};
    EXPECT_EQ(of_best("AAAAMKVLAT", "MKVLAT", a_ends_free), (Differences{{DEL, true, 0, 4, 0, 0}}));
    EXPECT_EQ(of_best("MKVLAT", "MKVLATGG", a_ends_free), (Differences{{INS, true, 6, 6, 6, 8}}));
    // Both ends hold an A_ONLY run next to a B_ONLY run.
    EXPECT_EQ(of_runs({{RunKind::B_ONLY, 1},
                       {RunKind::A_ONLY, 1},
                       {RunKind::MATCH, 2},
                       {RunKind::A_ONLY, 1},
                       {RunKind::B_ONLY, 1}},
                      "WMKW", "PMKP"),
              (Differences{{INS, true, 0, 0, 0, 1},
                           {DEL, true, 0, 1, 1, 1},
                           {DEL, true, 3, 4, 3, 3},
                           {INS, true, 4, 4, 3, 4}}));
}

TEST(Differences, WithNoMatchRunEveryRunIsTerminal) {
    EXPECT_EQ(of_runs({{RunKind::A_ONLY, 2}, {RunKind::B_ONLY, 3}}, "MK", "PPP"),
              (Differences{{DEL, true, 0, 2, 0, 0}, {INS, true, 2, 2, 0, 3}}));
    EXPECT_EQ(of_runs({}, "", ""), Differences{});
}

TEST(Differences, LettersAreComparedExactly) {
    EXPECT_EQ(of_runs({{RunKind::MATCH, 2}}, "Ac", "AC"), (Differences{{SUB, false, 1, 2, 1, 2}}));
}

TEST(Differences, LocalReportsOnlyInsideTheSpan) {
    AlignOptions local;
    local.mode = AlignMode::LOCAL;
    EXPECT_EQ(of_best("WWWMKVLATWWW", "MKVLAT", local), Differences{});
    // Positions are positions in the whole sequences.
    EXPECT_EQ(differences(Alignment{0.0, 2, 4, 1, 3, {{RunKind::MATCH, 2}}}, "WWACWW", "QADQ"),
              (Differences{{SUB, false, 3, 4, 2, 3}}));
}

TEST(Differences, EqualityComparesEveryField) {
    const Difference base{SUB, false, 1, 2, 3, 4};
    EXPECT_TRUE(base == base);
    for (const Difference& other : Differences{{INS, false, 1, 2, 3, 4},
                                               {SUB, true, 1, 2, 3, 4},
                                               {SUB, false, 0, 2, 3, 4},
                                               {SUB, false, 1, 0, 3, 4},
                                               {SUB, false, 1, 2, 0, 4},
                                               {SUB, false, 1, 2, 3, 0}}) {
        EXPECT_FALSE(base == other);
    }
}

TEST(Differences, RejectsAnAlignmentThatDoesNotFitTheSequences) {
    constexpr std::size_t HUGE_LENGTH = std::numeric_limits<std::size_t>::max();
    const auto throws = [](const Alignment& al) {
        EXPECT_THROW(differences(al, "ACDE", "ACDE"), std::invalid_argument);
    };
    throws({0.0, 0, 5, 0, 4, {{RunKind::MATCH, 4}, {RunKind::A_ONLY, 1}}});
    throws({0.0, 0, 4, 0, 5, {{RunKind::MATCH, 4}, {RunKind::B_ONLY, 1}}});
    throws({0.0, 3, 2, 0, 0, {}});
    throws({0.0, 0, 0, 3, 2, {}});
    throws({0.0, 0, 4, 0, 4, {{RunKind::MATCH, 3}}});
    throws({0.0, 0, 4, 0, 4, {{RunKind::MATCH, 5}}});
    throws({0.0, 0, 4, 0, 3, {{RunKind::MATCH, 4}}});
    throws({0.0, 0, 3, 0, 4, {{RunKind::MATCH, 4}}});
    throws({0.0,
            0,
            4,
            0,
            4,
            {{RunKind::MATCH, 4}, {RunKind::MATCH, HUGE_LENGTH}, {RunKind::MATCH, 1}}});
    throws({0.0, 0, 4, 0, 4, {{static_cast<RunKind>(3), 4}}});
}
