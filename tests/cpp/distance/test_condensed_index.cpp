#include <gtest/gtest.h>

#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include "vallis/chem/distance/condensed_index.h"
#include "vallis/chem/distance/error.h"

using namespace vallis::chem::distance;

TEST(CondensedIndexTest, RoundTripsEveryPair) {
    for (std::size_t n : {2, 3, 5, 7, 12, 64, 200}) {
        std::size_t expected_index = 0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                EXPECT_EQ(pair_to_condensed(i, j, n), expected_index) << "n=" << n;
                std::size_t decoded_i = 0;
                std::size_t decoded_j = 0;
                condensed_to_pair(expected_index, n, decoded_i, decoded_j);
                EXPECT_EQ(decoded_i, i) << "n=" << n;
                EXPECT_EQ(decoded_j, j) << "n=" << n;
                ++expected_index;
            }
        }
        EXPECT_EQ(expected_index, n * (n - 1) / 2) << "n=" << n;
    }
}

TEST(CondensedIndexTest, PairOrderDoesNotMatter) {
    EXPECT_EQ(pair_to_condensed(2, 5, 8), pair_to_condensed(5, 2, 8));
}

TEST(CondensedIndexTest, RejectsOutOfRangeIndex) {
    std::size_t i = 0;
    std::size_t j = 0;
    EXPECT_THROW(condensed_to_pair(10, 5, i, j), ComparisonError);
}

TEST(CondensedIndexTest, RejectsIdenticalIndices) {
    EXPECT_THROW(pair_to_condensed(3, 3, 5), ComparisonError);
    EXPECT_THROW(pair_to_condensed(0, 0, 5), ComparisonError);
}

// Regression: before validation, (2, 5) at n=5 returned 9 — the real offset of
// pair (3, 4) — so an out-of-range pair silently aliased a valid slot.
TEST(CondensedIndexTest, RejectsIndexNotBelowN) {
    EXPECT_THROW(pair_to_condensed(2, 5, 5), ComparisonError);
    EXPECT_THROW(pair_to_condensed(5, 2, 5), ComparisonError);
    EXPECT_THROW(pair_to_condensed(0, 7, 5), ComparisonError);
}

TEST(CondensedIndexTest, RejectsEveryIndexAtDegenerateSizes) {
    std::size_t i = 0;
    std::size_t j = 0;
    EXPECT_THROW(condensed_to_pair(0, 0, i, j), ComparisonError);
    EXPECT_THROW(condensed_to_pair(0, 1, i, j), ComparisonError);
    EXPECT_THROW(pair_to_condensed(0, 1, 1), ComparisonError);
}

// The offsets a row-boundary bug is most likely to land on: the first and last
// pair overall, and the pairs straddling the seam between two rows.
TEST(CondensedIndexTest, DecodesRowBoundaryOffsets) {
    const std::size_t n = 6;
    const std::size_t last = n * (n - 1) / 2 - 1;
    std::size_t i = 0;
    std::size_t j = 0;

    condensed_to_pair(0, n, i, j);
    EXPECT_EQ(i, 0u);
    EXPECT_EQ(j, 1u);

    condensed_to_pair(last, n, i, j);
    EXPECT_EQ(i, n - 2);
    EXPECT_EQ(j, n - 1);

    // Offset 4 is the last pair of row 0, offset 5 the first pair of row 1.
    condensed_to_pair(4, n, i, j);
    EXPECT_EQ(i, 0u);
    EXPECT_EQ(j, 5u);
    condensed_to_pair(5, n, i, j);
    EXPECT_EQ(i, 1u);
    EXPECT_EQ(j, 2u);

    EXPECT_THROW(condensed_to_pair(last + 1, n, i, j), ComparisonError);
}

// The largest domains. The helpers once formed n * (n - 1) and similar
// products before dividing, so an n near 2^63 passed the range check with a
// wrapped pair count and decoded to a wrong pair. They now halve before they
// multiply and refuse an n whose pair count does not fit size_t.
namespace {

/// Largest n whose pair count fits size_t: 18446744070963499500 pairs.
constexpr std::size_t LARGEST_N = 6074001000ULL;
constexpr std::size_t LARGEST_N_PAIRS = 18446744070963499500ULL;

/// The odd n below it, for the other branch of the halving: 18446744064889498501 pairs.
constexpr std::size_t LARGEST_ODD_N = LARGEST_N - 1;
constexpr std::size_t LARGEST_ODD_N_PAIRS = 18446744064889498501ULL;

/// Decodes an offset, as a pair, so the expectations below read as one line.
std::pair<std::size_t, std::size_t> decode(std::size_t index, std::size_t n) {
    std::size_t i = 0;
    std::size_t j = 0;
    condensed_to_pair(index, n, i, j);
    return {i, j};
}

/// Runs `call` and returns the message of the std::overflow_error it threw, or
/// a sentinel no expectation below can match.
template <typename Call>
std::string overflow_message(Call call) {
    try {
        call();
    } catch (const std::overflow_error& error) {
        return error.what();
    } catch (...) {
        return "<threw some other exception type>";
    }
    return "<threw nothing>";
}

using Pair = std::pair<std::size_t, std::size_t>;

} // namespace

TEST(CondensedIndexTest, EncodesTheEndsOfTheLargestDomains) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    for (const auto& [n, pairs] :
         {Pair{LARGEST_N, LARGEST_N_PAIRS}, Pair{LARGEST_ODD_N, LARGEST_ODD_N_PAIRS}}) {
        SCOPED_TRACE(testing::Message() << "n = " << n);
        EXPECT_EQ(pair_to_condensed(0, 1, n), 0u);
        EXPECT_EQ(pair_to_condensed(0, n - 1, n), n - 2); // last of row 0
        EXPECT_EQ(pair_to_condensed(1, 2, n), n - 1);     // first of row 1
        EXPECT_EQ(pair_to_condensed(n - 3, n - 1, n), pairs - 2);
        EXPECT_EQ(pair_to_condensed(n - 1, n - 2, n), pairs - 1);
        EXPECT_THROW(pair_to_condensed(n - 1, n, n), ComparisonError);
    }
}

TEST(CondensedIndexTest, DecodesTheEndsOfTheLargestDomains) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    for (const auto& [n, pairs] :
         {Pair{LARGEST_N, LARGEST_N_PAIRS}, Pair{LARGEST_ODD_N, LARGEST_ODD_N_PAIRS}}) {
        SCOPED_TRACE(testing::Message() << "n = " << n);
        EXPECT_EQ(decode(0, n), Pair(0, 1));
        EXPECT_EQ(decode(n - 2, n), Pair(0, n - 1));
        EXPECT_EQ(decode(n - 1, n), Pair(1, 2));
        EXPECT_EQ(decode(pairs - 2, n), Pair(n - 3, n - 1));
        EXPECT_EQ(decode(pairs - 1, n), Pair(n - 2, n - 1));
        std::size_t i = 0;
        std::size_t j = 0;
        EXPECT_THROW(condensed_to_pair(pairs, n, i, j), ComparisonError);
        EXPECT_THROW(condensed_to_pair(std::numeric_limits<std::size_t>::max(), n, i, j),
                     ComparisonError);
    }
}

TEST(CondensedIndexTest, RoundTripsTheEndsOfTheLargestDomains) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    for (const auto& [n, pairs] :
         {Pair{LARGEST_N, LARGEST_N_PAIRS}, Pair{LARGEST_ODD_N, LARGEST_ODD_N_PAIRS}}) {
        SCOPED_TRACE(testing::Message() << "n = " << n);
        // Row 0, the seam into row 1, the middle row, and the last two rows.
        const std::size_t mid = n / 2;
        for (const std::size_t index :
             {std::size_t{0}, n - 2, n - 1, pair_to_condensed(mid, mid + 1, n),
              pair_to_condensed(mid, n - 1, n), pairs - 3, pairs - 2, pairs - 1}) {
            const auto [i, j] = decode(index, n);
            EXPECT_EQ(pair_to_condensed(i, j, n), index) << "index = " << index;
        }
    }
}

TEST(CondensedIndexTest, RefusesTheFirstDomainWhosePairCountDoesNotFit) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    const std::size_t too_large = LARGEST_N + 1;
    std::size_t i = 0;
    std::size_t j = 0;
    EXPECT_EQ(overflow_message([&] { pair_to_condensed(0, 1, too_large); }),
              "Condensed index: item count 6074001001 has more pairs than size_t can hold");
    EXPECT_EQ(overflow_message([&] { condensed_to_pair(0, too_large, i, j); }),
              "Condensed index: item count 6074001001 has more pairs than size_t can hold");
}

TEST(CondensedIndexTest, RefusesADomainWhosePairCountWouldWrapToAValidLookingOne) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    // n * (n - 1) / 2 formed unchecked at 2^63 + 1 wraps to 2^62, so offset 0
    // passed the old range check and decoded to a wrong pair.
    const std::size_t n = (std::size_t{1} << 63) + 1;
    std::size_t i = 0;
    std::size_t j = 0;
    EXPECT_EQ(overflow_message([&] { condensed_to_pair(0, n, i, j); }),
              "Condensed index: item count 9223372036854775809 has more pairs than size_t can "
              "hold");
    EXPECT_EQ(overflow_message([&] { pair_to_condensed(0, 1, n); }),
              "Condensed index: item count 9223372036854775809 has more pairs than size_t can "
              "hold");
    const std::size_t max = std::numeric_limits<std::size_t>::max();
    EXPECT_EQ(overflow_message([&] { condensed_to_pair(0, max, i, j); }),
              "Condensed index: item count 18446744073709551615 has more pairs than size_t can "
              "hold");
    EXPECT_EQ(overflow_message([&] { pair_to_condensed(0, 1, max); }),
              "Condensed index: item count 18446744073709551615 has more pairs than size_t can "
              "hold");
}

// The unchecked helpers serve loops whose n was validated once. Within their
// precondition they must agree with the checked ones exactly.
TEST(CondensedIndexTest, TheLargestItemCountIsTheLastWhosePairCountFits) {
    EXPECT_TRUE(detail::condensed_pair_count(detail::MAX_CONDENSED_ITEMS).has_value());
    EXPECT_FALSE(detail::condensed_pair_count(detail::MAX_CONDENSED_ITEMS + 1).has_value());
    if (sizeof(std::size_t) == 8) {
        EXPECT_EQ(detail::MAX_CONDENSED_ITEMS, LARGEST_N);
    }
}

TEST(CondensedIndexTest, TheUncheckedPairCountMatchesTheCheckedOne) {
    for (const std::size_t n :
         {std::size_t{0}, std::size_t{1}, std::size_t{2}, std::size_t{3}, std::size_t{200},
          detail::MAX_CONDENSED_ITEMS - 1, detail::MAX_CONDENSED_ITEMS}) {
        EXPECT_EQ(detail::condensed_pair_count_unchecked(n), detail::condensed_pair_count(n))
            << "n = " << n;
        EXPECT_EQ(detail::checked_condensed_pair_count(n), detail::condensed_pair_count(n))
            << "n = " << n;
    }
}

TEST(CondensedIndexTest, TheUncheckedHelpersMatchTheCheckedOnesOnEveryPairOfSmallDomains) {
    for (std::size_t n : {2, 3, 5, 6, 7, 12, 64, 200}) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if (i != j) {
                    EXPECT_EQ(detail::pair_to_condensed_unchecked(i, j, n),
                              pair_to_condensed(i, j, n))
                        << "n=" << n << " i=" << i << " j=" << j;
                }
            }
        }
        for (std::size_t index = 0; index < n * (n - 1) / 2; ++index) {
            std::size_t i = 0;
            std::size_t j = 0;
            detail::condensed_to_pair_unchecked(index, n, i, j);
            EXPECT_EQ(Pair(i, j), decode(index, n)) << "n=" << n << " index=" << index;
        }
    }
}

TEST(CondensedIndexTest, TheUncheckedHelpersMatchTheCheckedOnesAtTheEndsOfTheLargestDomains) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    for (const auto& [n, pairs] :
         {Pair{LARGEST_N, LARGEST_N_PAIRS}, Pair{LARGEST_ODD_N, LARGEST_ODD_N_PAIRS}}) {
        SCOPED_TRACE(testing::Message() << "n = " << n);
        const std::size_t mid = n / 2;
        for (const auto& [a, b] : {Pair{0, 1}, Pair{0, n - 1}, Pair{1, 2}, Pair{mid, mid + 1},
                                   Pair{mid, n - 1}, Pair{n - 3, n - 1}, Pair{n - 1, n - 2}}) {
            EXPECT_EQ(detail::pair_to_condensed_unchecked(a, b, n), pair_to_condensed(a, b, n))
                << "pair = " << a << ", " << b;
        }
        for (const std::size_t index :
             {std::size_t{0}, n - 2, n - 1, pair_to_condensed(mid, mid + 1, n),
              pair_to_condensed(mid, n - 1, n), pairs - 3, pairs - 2, pairs - 1}) {
            std::size_t i = 0;
            std::size_t j = 0;
            detail::condensed_to_pair_unchecked(index, n, i, j);
            EXPECT_EQ(Pair(i, j), decode(index, n)) << "index = " << index;
        }
    }
}
