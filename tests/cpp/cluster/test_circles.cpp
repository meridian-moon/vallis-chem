/**
 * @file test_circles.cpp
 * @brief The #Circles packing over distance matrices and comparisons.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "vallis/chem/cluster/diversity_selection.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/facts.h"
#include "vallis/chem/distance/storage.h"

#include "diversity_test_support.h"

using namespace vallis::chem::distance;
using namespace vallis::chem::cluster;
namespace cluster = vallis::chem::cluster;
using namespace diversity_test;

namespace {

const double NaN = std::numeric_limits<double>::quiet_NaN();

CirclesOptions MethodOptions(CirclesMethod method) {
    CirclesOptions options;
    options.method = method;
    return options;
}

double CondensedAt(std::size_t n, const std::vector<double>& condensed, std::size_t a,
                   std::size_t b) {
    const std::size_t i = std::min(a, b);
    const std::size_t j = std::max(a, b);
    return condensed[n * i - i * (i + 1) / 2 + j - i - 1];
}

// The reference greedy pass, written from its definition.
std::vector<std::size_t> OracleSequential(std::size_t n, const std::vector<double>& condensed,
                                          double threshold) {
    std::vector<std::size_t> members;
    for (std::size_t candidate = 0; candidate < n; ++candidate) {
        bool accept = true;
        for (const std::size_t member : members) {
            accept = accept && CondensedAt(n, condensed, member, candidate) > threshold;
        }
        if (accept) {
            members.push_back(candidate);
        }
    }
    return members;
}

void ExpectInvalidArgument(const std::function<void()>& call, const std::string& message) {
    try {
        call();
        FAIL() << "expected std::invalid_argument: " << message;
    } catch (const std::invalid_argument& error) {
        EXPECT_EQ(std::string(error.what()), message);
    }
}

} // namespace

TEST(CirclesTest, BothMethodsFindTheKnownPacking) {
    const DenseStorage storage = MakeStorage(6, Positions({0, 0.5, 1, 3, 3.2, 10}));

    const CirclesResult maxmin = circles(storage, 1.0, MethodOptions(CirclesMethod::MAX_MIN));
    const CirclesResult sequential =
        circles(storage, 1.0, MethodOptions(CirclesMethod::SEQUENTIAL));

    EXPECT_EQ(maxmin.count, 3u);
    EXPECT_EQ(maxmin.members, std::vector<std::size_t>({0, 5, 4}));
    EXPECT_EQ(maxmin.threshold, 1.0);
    EXPECT_EQ(maxmin.method, CirclesMethod::MAX_MIN);
    EXPECT_EQ(sequential.count, 3u);
    EXPECT_EQ(sequential.members, std::vector<std::size_t>({0, 3, 5}));
    EXPECT_EQ(sequential.method, CirclesMethod::SEQUENTIAL);
}

// Either method yields a valid packing, hence a lower bound; neither dominates.
TEST(CirclesTest, TheMethodsCanDisagree) {
    const DenseStorage storage = MakeStorage(5, Positions({0, 2, 3, 4, 6}));

    EXPECT_EQ(circles(storage, 1.5, MethodOptions(CirclesMethod::MAX_MIN)).members,
              std::vector<std::size_t>({0, 4, 2}));
    EXPECT_EQ(circles(storage, 1.5, MethodOptions(CirclesMethod::SEQUENTIAL)).members,
              std::vector<std::size_t>({0, 1, 3, 4}));
}

TEST(CirclesTest, MaxMinIsTheThresholdSelectionFromItemZero) {
    for (const std::size_t n : {std::size_t{1}, std::size_t{2}, std::size_t{7}, std::size_t{12}}) {
        const DenseStorage storage = MakeStorage(n, Scrambled(n));
        for (const double threshold : {0.0, 1.0, 2.5, 4.0, 6.0}) {
            MaxMinOptions options;
            options.threshold = threshold;
            EXPECT_EQ(circles(storage, threshold, MethodOptions(CirclesMethod::MAX_MIN)).members,
                      maxmin_select(storage, options).indices)
                << "n " << n << ", threshold " << threshold;
        }
    }
}

TEST(CirclesTest, SequentialMatchesTheReferencePass) {
    for (const std::size_t n : {std::size_t{1}, std::size_t{2}, std::size_t{7}, std::size_t{12}}) {
        const std::vector<double> condensed = Scrambled(n);
        const DenseStorage storage = MakeStorage(n, condensed);
        for (const double threshold : {0.0, 1.0, 2.5, 4.0, 6.0}) {
            EXPECT_EQ(circles(storage, threshold, MethodOptions(CirclesMethod::SEQUENTIAL)).members,
                      OracleSequential(n, condensed, threshold))
                << "n " << n << ", threshold " << threshold;
        }
    }
}

TEST(CirclesTest, EveryPairOfMembersIsBeyondTheThreshold) {
    const std::size_t n = 15;
    const std::vector<double> condensed = Scrambled(n);
    const DenseStorage storage = MakeStorage(n, condensed);
    for (const CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
        for (const double threshold : {0.0, 1.0, 3.0, 5.0}) {
            const CirclesResult result = circles(storage, threshold, MethodOptions(method));
            EXPECT_EQ(result.count, result.members.size());
            for (std::size_t a = 0; a < result.members.size(); ++a) {
                for (std::size_t b = a + 1; b < result.members.size(); ++b) {
                    EXPECT_GT(CondensedAt(n, condensed, result.members[a], result.members[b]),
                              threshold);
                }
            }
        }
    }
}

TEST(CirclesTest, DuplicatesAtAZeroThresholdPackIntoOneCircle) {
    const DenseStorage storage = MakeStorage(4, std::vector<double>(6, 0.0));
    for (const CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
        EXPECT_EQ(circles(storage, 0.0, MethodOptions(method)).members,
                  std::vector<std::size_t>({0}));
    }
}

TEST(CirclesTest, OneItemIsOneCircle) {
    const DenseStorage storage = MakeStorage(1, {});
    for (const CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
        EXPECT_EQ(circles(storage, 0.5, MethodOptions(method)).count, 1u);
    }
}

TEST(CirclesTest, MaxMinRefusesANonFiniteDistanceItReads) {
    std::vector<double> condensed = Line(4);
    condensed[1] = NaN; // (0, 2)
    const DenseStorage storage = MakeStorage(4, condensed);

    ExpectInvalidArgument([&] { circles(storage, 0.5, MethodOptions(CirclesMethod::MAX_MIN)); },
                          "Diversity selection read a non-finite distance between items 0 and 2");
}

// Candidate 2 is already rejected by member 0, and the NaN to member 1 still
// refuses: an answer must not depend on which member was compared first.
TEST(CirclesTest, SequentialRefusesANaNEvenAfterAnEarlyRejection) {
    std::vector<double> condensed = Positions({0, 5, 0.5});
    condensed[2] = NaN; // (1, 2)
    const DenseStorage storage = MakeStorage(3, condensed);

    ExpectInvalidArgument([&] { circles(storage, 1.0, MethodOptions(CirclesMethod::SEQUENTIAL)); },
                          "Diversity selection read a non-finite distance between items 1 and 2");
}

TEST(CirclesValidationTest, RefusesEachInvalidRequest) {
    const DenseStorage storage = MakeStorage(4, Line(4));

    ExpectInvalidArgument(
        [&] { circles(storage, 1.0, MethodOptions(static_cast<CirclesMethod>(7))); },
        "Unknown #Circles method");

    CirclesOptions zero_chunk;
    zero_chunk.chunk_size = 0;
    ExpectInvalidArgument([&] { circles(storage, 1.0, zero_chunk); },
                          "#Circles chunk_size must be at least one");

    for (const double threshold : {NaN, std::numeric_limits<double>::infinity(), -1.0}) {
        ExpectInvalidArgument([&] { circles(storage, threshold, CirclesOptions()); },
                              "#Circles threshold must be finite and non-negative");
    }
}

TEST(CirclesValidationTest, RefusesStorageItCannotRead) {
    ExpectInvalidArgument([] { circles(SparseStorage(4, 0.5), 1.0, CirclesOptions()); },
                          "#Circles requires complete pairwise distances; SparseStorage is not "
                          "supported");
    ExpectInvalidArgument([] { circles(NullDataStorage(4), 1.0, CirclesOptions()); },
                          "#Circles requires contiguous dense or memory-mapped storage");
    ExpectInvalidArgument([] { circles(DenseStorage(0), 1.0, CirclesOptions()); },
                          "#Circles requires at least one item");
}

// Every packing is an independent set of the graph joining pairs at or within
// the threshold, so neither method can exceed the exhaustive maximum.
TEST(CirclesTest, NeitherMethodExceedsTheMaximumIndependentSet) {
    for (const std::size_t n : {std::size_t{4}, std::size_t{7}, std::size_t{10}}) {
        const std::vector<double> condensed = Scrambled(n);
        const DenseStorage storage = MakeStorage(n, condensed);
        for (const double threshold : {1.0, 2.5, 4.0}) {
            std::size_t maximum = 0;
            for (std::size_t subset = 1; subset < (std::size_t{1} << n); ++subset) {
                bool independent = true;
                std::size_t size = 0;
                for (std::size_t a = 0; a < n && independent; ++a) {
                    if ((subset >> a & 1u) == 0) {
                        continue;
                    }
                    ++size;
                    for (std::size_t b = a + 1; b < n; ++b) {
                        if ((subset >> b & 1u) != 0 &&
                            CondensedAt(n, condensed, a, b) <= threshold) {
                            independent = false;
                            break;
                        }
                    }
                }
                if (independent) {
                    maximum = std::max(maximum, size);
                }
            }
            for (const CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
                EXPECT_LE(circles(storage, threshold, MethodOptions(method)).count, maximum)
                    << "n " << n << ", threshold " << threshold;
            }
        }
    }
}

TEST(CirclesComparisonTest, MatchesTheMatrixAtEveryThreadCountAndChunkSize) {
    for (const std::size_t n : {std::size_t{1}, std::size_t{2}, std::size_t{7}, std::size_t{12}}) {
        const std::vector<double> condensed = Scrambled(n);
        const DenseStorage storage = MakeStorage(n, condensed);
        for (const CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
            for (const double threshold : {0.0, 2.5, 6.0}) {
                const CirclesResult expected = circles(storage, threshold, MethodOptions(method));
                for (const std::size_t threads : {std::size_t{1}, std::size_t{2}, std::size_t{8}}) {
                    for (const std::size_t chunk :
                         {std::size_t{1}, std::size_t{2}, std::size_t{256}}) {
                        CirclesOptions options = MethodOptions(method);
                        options.num_threads = threads;
                        options.chunk_size = chunk;
                        TableComparison table(n, condensed);
                        EXPECT_EQ(circles(table, threshold, options).members, expected.members)
                            << "n " << n << ", threshold " << threshold << ", threads " << threads
                            << ", chunk " << chunk;
                    }
                }
            }
        }
    }
}

// chunk_size 1 keeps the comparisons on the ParallelFor path, as in
// MaxMinSelectComparisonTest.CapsAnAbsurdThreadCount.
TEST(CirclesComparisonTest, CapsAnAbsurdThreadCount) {
    const std::size_t n = 9;
    const std::vector<double> condensed = Positions({0, 1, 3, 7, 8, 12, 13, 20, 21});
    for (const CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
        const CirclesResult expected =
            circles(MakeStorage(n, condensed), 1.5, MethodOptions(method));
        CirclesOptions options = MethodOptions(method);
        options.num_threads = std::size_t{1} << 61;
        options.chunk_size = 1;
        TableComparison table(n, condensed);
        EXPECT_EQ(circles(table, 1.5, options).members, expected.members);
    }
}

TEST(CirclesComparisonTest, SequentialRefusesANaNEvenAfterAnEarlyRejection) {
    std::vector<double> condensed = Positions({0, 5, 0.5});
    condensed[2] = NaN; // (1, 2)
    for (const std::size_t threads : {std::size_t{1}, std::size_t{2}, std::size_t{8}}) {
        for (const std::size_t chunk : {std::size_t{1}, std::size_t{256}}) {
            CirclesOptions options = MethodOptions(CirclesMethod::SEQUENTIAL);
            options.num_threads = threads;
            options.chunk_size = chunk;
            TableComparison table(3, condensed);

            ExpectInvalidArgument([&] { circles(table, 1.0, options); },
                                  "Diversity selection read a non-finite distance between "
                                  "items 1 and 2");
        }
    }
}

TEST(CirclesComparisonTest, RefusesComparisonsItsFactsRuleOut) {
    const auto expect = [](Facts facts, const std::string& message) {
        SCOPED_TRACE(message);
        CountingComparison counter(6, facts);
        try {
            circles(counter, 1.0, CirclesOptions());
            FAIL() << "expected ComparisonError: " << message;
        } catch (const ComparisonError& error) {
            EXPECT_EQ(std::string(error.what()), message);
        }
        EXPECT_EQ(counter.Count(), 0u) << "Compare called before facts refusal";
    };

    Facts similarity;
    similarity.is_distance = Capability::NO;
    expect(similarity,
           "#Circles requires distances, but the comparison reports "
           "similarities");

    Facts nonzero_self;
    nonzero_self.is_distance = Capability::YES;
    nonzero_self.zero_self = Capability::NO;
    expect(nonzero_self,
           "#Circles requires a zero self-distance, but the comparison "
           "reports that d(x, x) is not zero");

    Facts nan_present;
    nan_present.is_distance = Capability::YES;
    nan_present.zero_self = Capability::YES;
    nan_present.data_integrity = DataIntegrity::NAN_PRESENT;
    expect(nan_present,
           "#Circles cannot rank distances the comparison declares may be "
           "non-finite (missing='propagate')");

    Facts subset_scored;
    subset_scored.is_distance = Capability::YES;
    subset_scored.zero_self = Capability::YES;
    subset_scored.data_integrity = DataIntegrity::SUBSET_SCORED;
    expect(subset_scored,
           "#Circles cannot rank distances scored on per-pair feature "
           "subsets (missing='ignore'); they are not mutually comparable");
}

TEST(CirclesComparisonTest, SharesTheMatrixValidation) {
    TableComparison table(4, Line(4));
    ExpectInvalidArgument([&] { circles(table, -1.0, CirclesOptions()); },
                          "#Circles threshold must be finite and non-negative");

    TableComparison empty(0, {});
    ExpectInvalidArgument([&] { circles(empty, 1.0, CirclesOptions()); },
                          "#Circles requires at least one item");
}

TEST(CirclesComparisonTest, ProvesCloneIsolation) {
    const std::size_t n = 40;
    const std::vector<double> condensed = Scrambled(n);
    const DenseStorage storage = MakeStorage(n, condensed);
    const CirclesResult expected = circles(storage, 2.0, MethodOptions(CirclesMethod::SEQUENTIAL));

    CirclesOptions options = MethodOptions(CirclesMethod::SEQUENTIAL);
    options.num_threads = 4;
    options.chunk_size = 1;
    IsolationComparison comparison(n, condensed);

    const CirclesResult result = circles(comparison, 2.0, options);

    EXPECT_EQ(comparison.Violations(), 0u);
    EXPECT_TRUE(comparison.OverlapObserved())
        << "Overlap not observed; test may be flaky on this machine";
    EXPECT_EQ(result.members, expected.members);
}
