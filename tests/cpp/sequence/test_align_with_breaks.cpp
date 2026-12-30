#include <gtest/gtest.h>

#include "alignment_reference.h"
#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/matrices.h"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

using namespace vallis::chem::detail::sequence;

namespace {

constexpr std::string_view CRAMBIN = "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN";

/// The settings with which vallis-bio matches chains: BLOSUM62, 10 and 1, all ends free.
AlignOptions free_ends() {
    AlignOptions options;
    options.end_gaps = EndGapCosts{{0, 0}, {0, 0}, {0, 0}, {0, 0}};
    return options;
}

/// A chain that lacks residues of a full sequence.
struct GappedChain {
    std::string letters;
    std::vector<std::size_t> numbers; ///< The 1-based place of each letter in the full sequence.
    std::vector<ChainBreak> breaks;   ///< With `missing` as the numbers tell it.
};

/// The chain without the residues of these spans, each a first and a last number.
GappedChain without(std::string_view full,
                    const std::vector<std::pair<std::size_t, std::size_t>>& spans) {
    GappedChain chain;
    for (std::size_t number = 1; number <= full.size(); ++number) {
        if (std::any_of(spans.begin(), spans.end(), [number](const auto& span) {
                return span.first <= number && number <= span.second;
            })) {
            continue;
        }
        if (!chain.numbers.empty() && chain.numbers.back() + 1 != number) {
            chain.breaks.push_back({chain.letters.size(), number - chain.numbers.back() - 1});
        }
        chain.letters += full[number - 1];
        chain.numbers.push_back(number);
    }
    return chain;
}

/// The same breaks without the number of missing residues.
std::vector<ChainBreak> links_only(std::vector<ChainBreak> breaks) {
    for (ChainBreak& chain_break : breaks) {
        chain_break.missing.reset();
    }
    return breaks;
}

/// The aligned positions of `a` and `b`, 0-based.
std::vector<std::pair<std::size_t, std::size_t>> pairs_of(const Alignment& alignment) {
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    std::size_t i = alignment.a_begin;
    std::size_t j = alignment.b_begin;
    for (const Run& run : alignment.runs) {
        for (std::size_t k = 0; k < run.length; ++k) {
            if (run.kind == RunKind::MATCH) {
                pairs.emplace_back(i, j);
            }
            i += run.kind != RunKind::B_ONLY ? 1 : 0;
            j += run.kind != RunKind::A_ONLY ? 1 : 0;
        }
    }
    return pairs;
}

/// The number that each residue of the chain gets from its partner in the full sequence, 0 for
/// one without a partner.
std::vector<std::size_t> partner_numbers(const GappedChain& chain, const Alignment& alignment) {
    std::vector<std::size_t> numbers(chain.letters.size(), 0);
    for (const auto& [i, j] : pairs_of(alignment)) {
        numbers[i] = j + 1;
    }
    return numbers;
}

double self_score(const std::string& letters) {
    double score = 0.0;
    for (const char letter : letters) {
        score += matrix_score(Matrix::BLOSUM62, letter, letter);
    }
    return score;
}

/// What align_with_breaks compares, in its order: the score, the breaks with a gap of the
/// length `missing`, and the breaks with a gap.
using Merit = std::tuple<double, std::size_t, std::size_t>;

const ChainBreak* find_break(const std::vector<ChainBreak>& breaks, std::size_t position) {
    const auto found = std::find_if(breaks.begin(), breaks.end(), [position](const ChainBreak& b) {
        return b.before == position;
    });
    return found == breaks.end() ? nullptr : &*found;
}

/// The merit of an alignment, from its runs alone.
Merit merit_of(const std::vector<Run>& runs, std::string_view a, std::string_view b,
               const AlignOptions& options, const ChainBreaks& breaks) {
    const EndGapCosts ends = options.end_gaps.value_or(
        EndGapCosts{options.internal, options.internal, options.internal, options.internal});
    double score = 0.0;
    std::size_t agreeing = 0;
    std::size_t with_gap = 0;
    std::size_t i = 0;
    std::size_t j = 0;
    for (const Run& run : runs) {
        if (run.kind == RunKind::MATCH) {
            for (std::size_t k = 0; k < run.length; ++k) {
                score += options.matrix == Matrix::MATCH_MISMATCH
                             ? (a[i + k] == b[j + k] ? options.match : options.mismatch)
                             : matrix_score(options.matrix, a[i + k], b[j + k]);
            }
            i += run.length;
            j += run.length;
            continue;
        }
        const bool in_a = run.kind == RunKind::A_ONLY;
        // The gap lies between two neighbors of the sequence that has no residues in it.
        const std::size_t place = in_a ? j : i;
        const std::size_t length = in_a ? b.size() : a.size();
        if (const ChainBreak* chain_break = find_break(in_a ? breaks.b : breaks.a, place)) {
            ++with_gap;
            agreeing += chain_break->missing == run.length ? 1 : 0;
        } else {
            const GapCost leading = in_a ? ends.a_leading : ends.b_leading;
            const GapCost trailing = in_a ? ends.a_trailing : ends.b_trailing;
            const GapCost cost =
                place == 0 ? leading : (place == length ? trailing : options.internal);
            score -= cost.open + static_cast<double>(run.length - 1) * cost.extend;
        }
        (in_a ? i : j) += run.length;
    }
    return {score, agreeing, with_gap};
}

/// The best alignment by enumeration of all of them.
class ExhaustiveSearch {
public:
    ExhaustiveSearch(std::string_view a, std::string_view b, const AlignOptions& options,
                     const ChainBreaks& breaks)
        : a_(a), b_(b), options_(options), breaks_(breaks) {
        Visit(a.size(), b.size());
    }

    Merit merit{-std::numeric_limits<double>::infinity(), 0, 0};
    std::vector<Run> runs;

private:
    /// align's order of equal alignments: the end cell, then the steps from there backwards.
    using Order = std::tuple<std::size_t, std::size_t, std::vector<RunKind>>;

    void Visit(std::size_t i, std::size_t j) {
        if (i == 0 && j == 0) {
            Judge();
            return;
        }
        const auto step = [&](RunKind kind, std::size_t from_i, std::size_t from_j) {
            steps_.push_back(kind);
            Visit(from_i, from_j);
            steps_.pop_back();
        };
        if (i > 0 && j > 0) {
            step(RunKind::MATCH, i - 1, j - 1);
        }
        if (i > 0) {
            step(RunKind::A_ONLY, i - 1, j);
        }
        if (j > 0) {
            step(RunKind::B_ONLY, i, j - 1);
        }
    }

    void Judge() {
        std::vector<Run> candidate;
        std::for_each(steps_.rbegin(), steps_.rend(), [&candidate](RunKind kind) {
            if (candidate.empty() || candidate.back().kind != kind) {
                candidate.push_back({kind, 0});
            }
            ++candidate.back().length;
        });
        const Merit found = merit_of(candidate, a_, b_, options_, breaks_);
        if (found < merit) {
            return;
        }
        Order order = OrderOf();
        if (found > merit || order < order_) {
            merit = found;
            runs = std::move(candidate);
            order_ = std::move(order);
        }
    }

    Order OrderOf() const {
        const GapCost free{0.0, 0.0};
        const RunKind last = steps_.front();
        const bool overhang = options_.end_gaps &&
                              ((last == RunKind::A_ONLY && options_.end_gaps->a_trailing == free) ||
                               (last == RunKind::B_ONLY && options_.end_gaps->b_trailing == free));
        const auto begin = overhang ? std::find_if(steps_.begin(), steps_.end(),
                                                   [last](RunKind kind) { return kind != last; })
                                    : steps_.begin();
        const auto skipped = static_cast<std::size_t>(begin - steps_.begin());
        return {a_.size() - (last == RunKind::A_ONLY ? skipped : 0),
                b_.size() - (last == RunKind::B_ONLY ? skipped : 0),
                std::vector<RunKind>(begin, steps_.end())};
    }

    std::string_view a_;
    std::string_view b_;
    const AlignOptions& options_;
    const ChainBreaks& breaks_;
    std::vector<RunKind> steps_; // From the end backwards.
    Order order_;
};

/// Expect the alignment that the exhaustive search finds.
void expect_best(const std::string& a, const std::string& b, const AlignOptions& options,
                 const ChainBreaks& breaks) {
    const ExhaustiveSearch best(a, b, options, breaks);
    SCOPED_TRACE(testing::Message() << a << " and " << b);
    const Alignment found = align_with_breaks(a, b, options, breaks);
    EXPECT_EQ(merit_of(found.runs, a, b, options, breaks), best.merit);
    EXPECT_EQ(found.score, std::get<0>(best.merit));
    // Among alignments of equal merit it is the first in align's order.
    EXPECT_EQ(found.runs, best.runs) << text(found);
    EXPECT_EQ(std::tie(found.a_begin, found.a_end, found.b_begin, found.b_end),
              std::make_tuple(std::size_t{0}, a.size(), std::size_t{0}, b.size()));
}

/// Draws from a generator whose sequence the standard fixes, so every platform has one set of
/// cases.
class Draw {
public:
    explicit Draw(unsigned seed) : generator_(seed) {}

    /// A number from `low` to `high`, both included.
    std::size_t From(std::size_t low, std::size_t high) {
        return low + generator_() % (high - low + 1);
    }

    std::string Letters(const std::string& alphabet, std::size_t length) {
        std::string letters;
        for (std::size_t k = 0; k < length; ++k) {
            letters += alphabet[From(0, alphabet.size() - 1)];
        }
        return letters;
    }

    /// Up to two breaks of a sequence of this length, some with a number of missing residues.
    std::vector<ChainBreak> Breaks(std::size_t length) {
        std::set<std::size_t> places;
        const std::size_t count = std::min(From(0, 2), length - 1);
        while (places.size() < count) {
            places.insert(From(1, length - 1));
        }
        std::vector<ChainBreak> breaks;
        for (const std::size_t place : places) {
            const std::size_t missing = From(0, 3);
            breaks.push_back({place, missing == 0 ? std::nullopt : std::optional(missing)});
        }
        return breaks;
    }

    GapCost Cost(std::size_t highest) {
        const auto open = static_cast<double>(From(0, highest));
        return {open, static_cast<double>(From(0, 2))};
    }

private:
    std::mt19937 generator_;
};

} // namespace

TEST(AlignWithBreaks, WithoutBreaksIsAlign) {
    std::size_t compared = 0;
    for (const ReferenceRow& row : read_reference()) {
        if (row.options.mode != AlignMode::GLOBAL) {
            continue;
        }
        SCOPED_TRACE(row.case_id);
        const std::vector<Alignment> expected = align(row.a, row.b, row.options);
        ASSERT_EQ(expected.size(), 1u);
        const Alignment found = align_with_breaks(row.a, row.b, row.options, {});
        EXPECT_EQ(found, expected.front()) << text(found);
        ++compared;
    }
    EXPECT_GT(compared, 100u);
}

TEST(AlignWithBreaks, NumbersPlaceAResidueBetweenTwoGaps) {
    const std::vector<std::vector<std::pair<std::size_t, std::size_t>>> cases = {
        {{5, 7}, {9, 16}},    // V8 stands alone; V15 has the same letter.
        {{10, 11}, {13, 14}}, // N12 stands alone; N14 has the same letter.
        {{12, 13}, {15, 16}}, // N14 stands alone; N12 has the same letter.
    };
    for (const auto& spans : cases) {
        SCOPED_TRACE(spans.front().first);
        const GappedChain chain = without(CRAMBIN, spans);
        const Alignment found =
            align_with_breaks(chain.letters, CRAMBIN, free_ends(), {chain.breaks, {}});
        EXPECT_EQ(partner_numbers(chain, found), chain.numbers);
        // And with the sequences the other way round.
        const Alignment turned =
            align_with_breaks(CRAMBIN, chain.letters, free_ends(), {{}, chain.breaks});
        std::vector<std::size_t> numbers;
        for (const auto& [i, j] : pairs_of(turned)) {
            numbers.push_back(i + 1);
        }
        EXPECT_EQ(numbers, chain.numbers);
    }
}

TEST(AlignWithBreaks, ResidueBesideAnEndGap) {
    // T1 could also pair with T2, with no gap at the break and one residue before the chain.
    const GappedChain chain = without(CRAMBIN, {{2, 2}});
    ASSERT_EQ(chain.breaks, (std::vector<ChainBreak>{{1, 1}}));
    const Alignment found =
        align_with_breaks(chain.letters, CRAMBIN, free_ends(), {chain.breaks, {}});
    EXPECT_EQ(partner_numbers(chain, found), chain.numbers);
}

TEST(AlignWithBreaks, LinksAloneKeepAFragmentTogether) {
    // The chain's own place has every letter right and no gap inside a fragment, so a gap
    // inside one is never needed. Pairs of missing stretches all over crambin.
    for (std::size_t first = 2; first + 8 < CRAMBIN.size(); ++first) {
        for (std::size_t second = first + 4; second + 4 < CRAMBIN.size(); second += 3) {
            SCOPED_TRACE(std::to_string(first) + " and " + std::to_string(second));
            const GappedChain chain = without(CRAMBIN, {{first, first + 2}, {second, second + 3}});
            const std::vector<ChainBreak> breaks = links_only(chain.breaks);
            const Alignment found =
                align_with_breaks(chain.letters, CRAMBIN, free_ends(), {breaks, {}});
            const std::vector<std::size_t> numbers = partner_numbers(chain, found);
            for (std::size_t k = 1; k < numbers.size(); ++k) {
                ASSERT_NE(numbers[k], 0u);
                if (find_break(breaks, k) == nullptr) {
                    ASSERT_EQ(numbers[k], numbers[k - 1] + 1);
                }
            }
        }
    }
}

TEST(AlignWithBreaks, GapAtABreakIsFree) {
    const GappedChain chain = without(CRAMBIN, {{8, 12}, {25, 31}});
    const Alignment found =
        align_with_breaks(chain.letters, CRAMBIN, free_ends(), {chain.breaks, {}});
    EXPECT_DOUBLE_EQ(found.score, self_score(chain.letters));
    EXPECT_EQ(text(found), "0:34:0:46:M7B5M12B7M15");
    // align charges 10 + 4 and 10 + 6 for the same two gaps.
    EXPECT_DOUBLE_EQ(align(chain.letters, CRAMBIN, free_ends()).front().score,
                     self_score(chain.letters) - 30.0);
    // A gap inside linked residues costs the same as in align, also when a break is elsewhere.
    const Alignment linked =
        align_with_breaks(chain.letters, CRAMBIN, free_ends(), {{chain.breaks.front()}, {}});
    EXPECT_DOUBLE_EQ(linked.score, self_score(chain.letters) - 16.0);
}

TEST(AlignWithBreaks, EndGapsKeepTheirCosts) {
    // Without end settings the residues of `b` before and after the chain cost 10 + 3 and
    // 10 + 2, and the gap at the break nothing.
    const GappedChain chain = without(CRAMBIN, {{1, 4}, {20, 24}, {44, 46}});
    ASSERT_EQ(chain.breaks.size(), 1u);
    const Alignment found =
        align_with_breaks(chain.letters, CRAMBIN, AlignOptions{}, {chain.breaks, {}});
    EXPECT_EQ(partner_numbers(chain, found), chain.numbers);
    EXPECT_DOUBLE_EQ(found.score, self_score(chain.letters) - 25.0);
}

TEST(AlignWithBreaks, BreaksOfBothSequences) {
    const GappedChain a = without(CRAMBIN, {{5, 7}});
    const GappedChain b = without(CRAMBIN, {{20, 24}});
    const Alignment found =
        align_with_breaks(a.letters, b.letters, free_ends(), {a.breaks, b.breaks});
    const auto pairs = pairs_of(found);
    EXPECT_EQ(pairs.size(), CRAMBIN.size() - 8);
    for (const auto& [i, j] : pairs) {
        EXPECT_EQ(a.numbers[i], b.numbers[j]);
    }
}

TEST(AlignWithBreaks, WrongNumbersDoNotBeatLetters) {
    GappedChain chain = without(CRAMBIN, {{20, 27}});
    ASSERT_EQ(chain.breaks.front().missing, 8u);
    for (const std::size_t missing : {std::size_t{3}, std::numeric_limits<std::size_t>::max()}) {
        chain.breaks.front().missing = missing;
        const Alignment found =
            align_with_breaks(chain.letters, CRAMBIN, free_ends(), {chain.breaks, {}});
        EXPECT_EQ(partner_numbers(chain, found), chain.numbers);
        EXPECT_DOUBLE_EQ(found.score, self_score(chain.letters));
    }
}

TEST(AlignWithBreaks, ARunBesideResiduesOfTheOtherKindLiesByItsPlace) {
    // G has no partner. The residues of `b` between it and K are at the break all the same, so
    // the number 2 decides which K of `b` pairs; without it the first one does.
    AlignOptions options = free_ends();
    options.matrix = Matrix::MATCH_MISMATCH;
    options.mismatch = -5.0;
    EXPECT_EQ(text(align_with_breaks("GK", "WKK", options, {{{1, 2}}, {}})), "0:2:0:3:A1B2M1");
    EXPECT_EQ(text(align_with_breaks("GK", "WKK", options, {{{1, 1}}, {}})), "0:2:0:3:A1B1M1B1");
    EXPECT_EQ(text(align_with_breaks("GK", "WKK", options, {{{1, std::nullopt}}, {}})),
              "0:2:0:3:A1B1M1B1");
}

TEST(AlignWithBreaks, AMissingCountOfZeroIsNoPreference) {
    const GappedChain chain = without(CRAMBIN, {{5, 7}, {9, 16}});
    std::vector<ChainBreak> zeros = chain.breaks;
    for (ChainBreak& chain_break : zeros) {
        chain_break.missing = 0;
    }
    EXPECT_EQ(
        align_with_breaks(chain.letters, CRAMBIN, free_ends(), {zeros, {}}),
        align_with_breaks(chain.letters, CRAMBIN, free_ends(), {links_only(chain.breaks), {}}));
}

TEST(AlignWithBreaks, MatchesAnExhaustiveSearch) {
    Draw draw(20261226);
    std::size_t decided_by_numbers = 0;
    for (int trial = 0; trial < 300; ++trial) {
        AlignOptions options;
        if (draw.From(0, 2) != 0) {
            options.matrix = Matrix::MATCH_MISMATCH;
            options.match = static_cast<double>(draw.From(1, 3));
            options.mismatch = -static_cast<double>(draw.From(0, 3));
        }
        options.internal = draw.Cost(4);
        switch (draw.From(0, 2)) {
            case 0:
                break;
            case 1:
                options.end_gaps = EndGapCosts{{0, 0}, {0, 0}, {0, 0}, {0, 0}};
                break;
            default:
                options.end_gaps =
                    EndGapCosts{draw.Cost(2), draw.Cost(2), draw.Cost(2), draw.Cost(2)};
        }
        // Very short sequences seldom leave a choice, so only some trials have them.
        const std::size_t shortest = trial % 6 == 0 ? 1 : 3;
        const std::string a = draw.Letters("ACS", draw.From(shortest, 8));
        const std::string b = draw.Letters("ACS", draw.From(shortest, 8));
        const ChainBreaks breaks{draw.Breaks(a.size()), draw.Breaks(b.size())};
        SCOPED_TRACE("trial " + std::to_string(trial));

        expect_best(a, b, options, breaks);
        const Alignment found = align_with_breaks(a, b, options, breaks);
        const Alignment without_numbers =
            align_with_breaks(a, b, options, {links_only(breaks.a), links_only(breaks.b)});
        decided_by_numbers += found == without_numbers ? 0 : 1;
    }
    // The cases reach the comparison of the counts, not only that of the scores.
    EXPECT_GT(decided_by_numbers, 20u);
}

TEST(AlignWithBreaks, EqualGapsOfDifferentLengthsFollowTheStepOrder) {
    // Ties that random cases seldom reach. In the first two, a gap of `missing` residues and a
    // shorter or longer one at the same break are equal. In the third, the best gap passes a
    // cell where a gap of `missing` residues would have ended.
    AlignOptions options = free_ends();
    options.matrix = Matrix::MATCH_MISMATCH;
    options.internal = {2, 1};
    const std::vector<std::tuple<std::string, std::string, std::vector<ChainBreak>>> cases = {
        {"CAA", "AAACA", {{1, 2}, {2, 2}}},
        {"CAA", "AAACA", {{1, 1}, {2, 1}}},
        {"ACAA", "ACCCC", {{3, 3}}},
    };
    for (const auto& [broken, whole, breaks] : cases) {
        expect_best(broken, whole, options, {breaks, {}});
        expect_best(whole, broken, options, {{}, breaks});
    }
}

TEST(AlignWithBreaks, MaxAlignmentsIsIgnored) {
    AlignOptions options = free_ends();
    const Alignment expected = align_with_breaks("MKV", "MV", options, {{{1, 1}}, {}});
    for (const std::size_t limit : {0, 5}) {
        options.max_alignments = limit;
        EXPECT_EQ(align_with_breaks("MKV", "MV", options, {{{1, 1}}, {}}), expected);
    }
}

TEST(AlignWithBreaks, EmptySequenceGivesNoRuns) {
    EXPECT_EQ(align_with_breaks("", "MK", {}, {}), Alignment{});
    EXPECT_EQ(align_with_breaks("MK", "", {}, {{{1, 1}}, {}}), Alignment{});
    EXPECT_EQ(align_with_breaks("", "", {}, {}), Alignment{});
}

TEST(AlignWithBreaks, RefusesBadBreaks) {
    const std::vector<std::vector<ChainBreak>> bad = {
        {{0, 1}},         {{4, 1}}, {{5, std::nullopt}}, {{2, std::nullopt}, {1, std::nullopt}},
        {{2, 1}, {2, 1}},
    };
    for (const std::vector<ChainBreak>& breaks : bad) {
        EXPECT_THROW(align_with_breaks("MKVL", "MKVLAT", {}, {breaks, {}}), std::invalid_argument);
        EXPECT_THROW(align_with_breaks("MKVLAT", "MKVL", {}, {{}, breaks}), std::invalid_argument);
    }
    // An empty sequence has no place for a break.
    EXPECT_THROW(align_with_breaks("", "MK", {}, {{{1, 1}}, {}}), std::invalid_argument);

    AlignOptions local;
    local.mode = AlignMode::LOCAL;
    EXPECT_THROW(align_with_breaks("MKVL", "MKVL", local, {}), std::invalid_argument);
}

TEST(AlignWithBreaks, RefusesTheOptionsThatAlignRefuses) {
    const std::vector<std::function<void(AlignOptions&)>> edits = {
        [](AlignOptions& o) { o.internal.open = -1; },
        [](AlignOptions& o) { o.match = std::numeric_limits<double>::infinity(); },
        [](AlignOptions& o) { o.end_gaps.emplace().b_trailing.extend = -1; },
        [](AlignOptions& o) {
            o.matrix = Matrix::MATCH_MISMATCH;
            o.match = std::numeric_limits<double>::max();
        },
    };
    for (std::size_t k = 0; k < edits.size(); ++k) {
        AlignOptions options;
        edits[k](options);
        EXPECT_THROW(align_with_breaks("MK", "MK", options, {{{1, 1}}, {}}), std::invalid_argument)
            << k;
    }
}

TEST(AlignWithBreaks, LongSequences) {
    // Two chains of one sequence of 5,100 residues, each without 25 stretches of 4.
    const std::string full = Draw(5).Letters("ARNDCQEGHILKMFPSTWYV", 5100);
    std::vector<std::pair<std::size_t, std::size_t>> a_spans;
    std::vector<std::pair<std::size_t, std::size_t>> b_spans;
    for (std::size_t k = 0; k < 25; ++k) {
        a_spans.emplace_back(200 * k + 50, 200 * k + 53);
        b_spans.emplace_back(200 * k + 150, 200 * k + 153);
    }
    const GappedChain a = without(full, a_spans);
    const GappedChain b = without(full, b_spans);
    ASSERT_EQ(a.letters.size(), 5000u);
    ASSERT_EQ(b.letters.size(), 5000u);
    ASSERT_EQ(a.breaks.size() + b.breaks.size(), 50u);
    const auto pairs =
        pairs_of(align_with_breaks(a.letters, b.letters, free_ends(), {a.breaks, b.breaks}));
    EXPECT_EQ(pairs.size(), 4900u);
    EXPECT_TRUE(std::all_of(pairs.begin(), pairs.end(), [&](const auto& pair) {
        return a.numbers[pair.first] == b.numbers[pair.second];
    }));
}

TEST(AlignWithBreaks, BreaksCompareByValue) {
    EXPECT_EQ((ChainBreaks{{{1, 2}}, {}}), (ChainBreaks{{{1, 2}}, {}}));
    EXPECT_FALSE((ChainBreaks{{{1, 2}}, {}}) == (ChainBreaks{{}, {{1, 2}}}));
    EXPECT_FALSE((ChainBreak{1, 2}) == (ChainBreak{1, std::nullopt}));
    EXPECT_FALSE((ChainBreak{1, 2}) == (ChainBreak{2, 2}));
}
