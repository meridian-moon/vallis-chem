/**
 * @file test_cdist.cpp
 * @brief Tests for cross-distance computation.
 */

#include <gtest/gtest.h>

#include <array>
#include <atomic>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "distance_test_support.h"
#include "vallis/chem/distance.h"

using namespace vallis::chem::distance;
using vallis::chem::distance::test::TableComparison;

namespace {

class BulkCDistComparison : public Comparison {
public:
    double Compare(std::size_t, std::size_t) override {
        used_compare = true;
        return 1.0;
    }

    bool TryCDist(std::size_t n_a, double* output, const CDistOptions& options) override {
        if (n_a != 1) {
            return false;
        }
        output[0] = 0.25;
        if (options.progress) {
            options.progress(1, 1);
        }
        used_bulk = true;
        return true;
    }

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<BulkCDistComparison>();
    }

    std::size_t Size() const override { return 2; }
    std::string ComparisonName() const override { return "bulk"; }

    bool used_bulk = false;
    bool used_compare = false;
};

} // namespace

/// Two rows and three columns: items 0 and 1 against items 2, 3 and 4. Every
/// case runs with and without a bulk kernel in the comparison.
class CDistTest : public ::testing::Test {
protected:
    static constexpr std::size_t N_A = 2;
    static constexpr std::size_t N_B = 3;
    static constexpr std::size_t N = N_A + N_B;

    /// ``output[i * N_B + j]`` is what ``Compare(i, N_A + j)`` answers.
    static void ExpectDirectValues(TableComparison& comparison, const std::vector<double>& output) {
        for (std::size_t i = 0; i < N_A; ++i) {
            for (std::size_t j = 0; j < N_B; ++j) {
                EXPECT_DOUBLE_EQ(output[i * N_B + j], comparison.Compare(i, N_A + j))
                    << "pair (" << i << ", " << j << ")";
            }
        }
    }

    /// As above, with every value above the cutoff written as 0.
    static void ExpectCutValues(TableComparison& comparison, const std::vector<double>& output,
                                double cutoff) {
        std::size_t cut = 0;
        for (std::size_t i = 0; i < N_A; ++i) {
            for (std::size_t j = 0; j < N_B; ++j) {
                const double value = comparison.Compare(i, N_A + j);
                cut += value > cutoff ? 1 : 0;
                EXPECT_DOUBLE_EQ(output[i * N_B + j], value > cutoff ? 0.0 : value)
                    << "pair (" << i << ", " << j << ")";
            }
        }
        // Otherwise the cutoff had nothing to do.
        EXPECT_GT(cut, 0u);
        EXPECT_LT(cut, N_A * N_B);
    }
};

TEST_F(CDistTest, OutputShape) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        std::vector<double> output(N_A * N_B, -1.0);
        cdist(comparison, N_A, output.data());
        // All values should be filled (not -1.0)
        for (const double value : output) {
            EXPECT_GE(value, 0.0);
            EXPECT_LE(value, 1.0);
        }
    }
}

TEST_F(CDistTest, MatchesDirectDistance) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        std::vector<double> output(N_A * N_B, 0.0);
        cdist(comparison, N_A, output.data());
        ExpectDirectValues(comparison, output);
    }
}

TEST_F(CDistTest, WithCutoff) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        std::vector<double> output(N_A * N_B, -1.0);
        CDistOptions opts;
        opts.cutoff = 0.3;
        cdist(comparison, N_A, output.data(), opts);
        ExpectCutValues(comparison, output, 0.3);
    }
}

TEST_F(CDistTest, ProgressCallback) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        std::vector<double> output(N_A * N_B, 0.0);
        CDistOptions opts;
        opts.num_threads = 2;
        opts.chunk_size = 1;
        std::size_t last_completed = 0;
        std::size_t last_total = 0;
        opts.progress = [&](std::size_t completed, std::size_t total) {
            EXPECT_GE(completed, last_completed);
            last_completed = completed;
            last_total = total;
        };
        cdist(comparison, N_A, output.data(), opts);
        EXPECT_EQ(last_completed, N_A * N_B);
        EXPECT_EQ(last_total, N_A * N_B);
    }
}

TEST(CDistBulkTest, UsesBulkComparisonWhenAvailable) {
    BulkCDistComparison comparison;
    std::vector<double> output(1, 0.0);
    std::size_t callback_count = 0;
    CDistOptions opts;
    opts.progress = [&](std::size_t completed, std::size_t total) {
        EXPECT_EQ(completed, 1);
        EXPECT_EQ(total, 1);
        callback_count++;
    };

    cdist(comparison, 1, output.data(), opts);

    EXPECT_TRUE(comparison.used_bulk);
    EXPECT_FALSE(comparison.used_compare);
    EXPECT_EQ(callback_count, 1);
    EXPECT_DOUBLE_EQ(output[0], 0.25);
}

// A positive cutoff zeroes every value above it, which for a similarity is
// exactly the closest pairs, so the driver refuses the pairing. A bulk kernel
// applies the cutoff itself, so the refusal must come before TryCDist.
TEST_F(CDistTest, SimilarityWithCutoffThrows) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, true, bulk);
        ASSERT_EQ(comparison.Facts().is_distance, Capability::NO);
        std::vector<double> output(N_A * N_B, -1.0);
        std::size_t progress_calls = 0;
        CDistOptions opts;
        opts.cutoff = 0.5;
        opts.progress = [&](std::size_t, std::size_t) { ++progress_calls; };

        EXPECT_THROW(cdist(comparison, N_A, output.data(), opts), ComparisonError);
        EXPECT_EQ(progress_calls, 0u);
        for (const double value : output) {
            EXPECT_EQ(value, -1.0);
        }
    }
}

TEST_F(CDistTest, SimilarityWithCutoffThrowsEvenWithNoPairs) {
    // The contract must not depend on how many pairs there are.
    TableComparison comparison(N, true, false);
    CDistOptions opts;
    opts.cutoff = 0.5;
    EXPECT_THROW(cdist(comparison, N, nullptr, opts), ComparisonError);
}

TEST_F(CDistTest, ASplitPastTheLastItemThrows) {
    // Unchecked, Size() - n_a wraps and the run writes far outside the output.
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        std::vector<double> output(N_A * N_B, -1.0);
        std::size_t progress_calls = 0;
        CDistOptions opts;
        opts.progress = [&](std::size_t, std::size_t) { ++progress_calls; };
        for (const std::size_t n_a : {N + 1, std::numeric_limits<std::size_t>::max()}) {
            SCOPED_TRACE(testing::Message() << "n_a = " << n_a);
            try {
                cdist(comparison, n_a, output.data(), opts);
                ADD_FAILURE() << "Expected ComparisonError";
            } catch (const ComparisonError& e) {
                EXPECT_STREQ(e.what(), "cdist split index is out of range");
            }
        }
        EXPECT_EQ(progress_calls, 0u);
        for (const double value : output) {
            EXPECT_EQ(value, -1.0);
        }
    }
}

TEST_F(CDistTest, ASplitAtEitherEndHasNoPairs) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        EXPECT_NO_THROW(cdist(comparison, 0, nullptr));
        EXPECT_NO_THROW(cdist(comparison, N, nullptr));
    }
}

namespace {

/// Thrown by HugeComparison::Compare, so a run that got past the checks shows
/// it without scoring 2^64 pairs.
class CompareCalled : public std::runtime_error {
public:
    CompareCalled() : std::runtime_error("Compare was called") {}
};

/// Stands in for more items than any test could score. Compare throws
/// CompareCalled; with ``bulk``, TryCDist records the split it was given and
/// claims the run without writing anything.
class HugeComparison : public Comparison {
public:
    HugeComparison(std::size_t size, bool bulk)
        : size_(size), bulk_(bulk), bulk_splits_(std::make_shared<std::vector<std::size_t>>()) {}

    double Compare(std::size_t, std::size_t) override { throw CompareCalled(); }

    bool TryCDist(std::size_t n_a, double*, const CDistOptions&) override {
        if (!bulk_) {
            return false;
        }
        bulk_splits_->push_back(n_a);
        return true;
    }

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<HugeComparison>(*this);
    }

    std::size_t Size() const override { return size_; }
    std::string ComparisonName() const override { return "huge"; }

    const std::vector<std::size_t>& BulkSplits() const { return *bulk_splits_; }

private:
    std::size_t size_;
    bool bulk_;
    std::shared_ptr<std::vector<std::size_t>> bulk_splits_;
};

constexpr std::size_t TWO_32 = std::size_t{1} << 32;

} // namespace

TEST_F(CDistTest, APairCountPastSizeMaxThrows) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    // 2^32 x 2^32 wraps to 0, which returned success having scored nothing;
    // (2^32 + 1) x (2^32 + 1) wraps to 2^33 + 1, which scored that many pairs
    // and reported them as the whole run.
    struct Case {
        std::size_t size;
        std::size_t n_a;
        const char* message;
    };
    const std::array<Case, 2> cases = {{
        {2 * TWO_32, TWO_32,
         "cdist: split of 8589934592 items at 4294967296 gives 4294967296 x 4294967296 pairs, "
         "more than size_t can hold"},
        {2 * TWO_32 + 2, TWO_32 + 1,
         "cdist: split of 8589934594 items at 4294967297 gives 4294967297 x 4294967297 pairs, "
         "more than size_t can hold"},
    }};
    for (const bool bulk : {false, true}) {
        for (const Case& c : cases) {
            SCOPED_TRACE(testing::Message() << "bulk = " << bulk << ", n_a = " << c.n_a);
            HugeComparison comparison(c.size, bulk);
            std::vector<double> output(4, -1.0);
            std::size_t progress_calls = 0;
            CDistOptions opts;
            opts.num_threads = 1;
            opts.progress = [&](std::size_t, std::size_t) { ++progress_calls; };
            try {
                cdist(comparison, c.n_a, output.data(), opts);
                ADD_FAILURE() << "Expected std::overflow_error";
            } catch (const std::overflow_error& e) {
                EXPECT_STREQ(e.what(), c.message);
            }
            EXPECT_TRUE(comparison.BulkSplits().empty());
            EXPECT_EQ(progress_calls, 0u);
            for (const double value : output) {
                EXPECT_EQ(value, -1.0);
            }
        }
    }
}

TEST_F(CDistTest, TheLargestSplitsThatFitRun) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    // Either side of the middle of 2^33 items, the pair count is 2^64 - 1.
    for (const std::size_t n_a : {TWO_32 - 1, TWO_32 + 1}) {
        SCOPED_TRACE(testing::Message() << "n_a = " << n_a);
        std::vector<double> output(4, -1.0);
        CDistOptions opts;
        opts.num_threads = 1;

        HugeComparison bulk(2 * TWO_32, true);
        EXPECT_NO_THROW(cdist(bulk, n_a, output.data(), opts));
        EXPECT_EQ(bulk.BulkSplits(), std::vector<std::size_t>{n_a});

        // The generic loop starts scoring, which is as far as a test can follow it.
        HugeComparison generic(2 * TWO_32, false);
        EXPECT_THROW(cdist(generic, n_a, output.data(), opts), CompareCalled);
    }
}

TEST_F(CDistTest, DistanceWithCutoffStillWorks) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        ASSERT_EQ(comparison.Facts().is_distance, Capability::YES);
        const double cutoff = 0.6;
        std::vector<double> output(N_A * N_B, -1.0);
        CDistOptions opts;
        opts.cutoff = cutoff;

        cdist(comparison, N_A, output.data(), opts);

        ExpectCutValues(comparison, output, cutoff);
    }
}

TEST_F(CDistTest, SimilarityWithoutCutoffStillWorks) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, true, bulk);
        std::vector<double> output(N_A * N_B, -1.0);

        cdist(comparison, N_A, output.data());

        ExpectDirectValues(comparison, output);
    }
}

namespace {

/// Distances |i - j| / n over four items, whose clones share one Clone()
/// counter.
class CloneCountingCDistComparison : public Comparison {
public:
    CloneCountingCDistComparison() : clones_(std::make_shared<std::atomic<std::size_t>>(0)) {}

    double Compare(std::size_t i, std::size_t j) override {
        return static_cast<double>(i > j ? i - j : j - i) / static_cast<double>(Size());
    }

    std::unique_ptr<Comparison> Clone() const override {
        clones_->fetch_add(1);
        return std::make_unique<CloneCountingCDistComparison>(*this);
    }

    std::size_t Size() const override { return 4; }
    std::string ComparisonName() const override { return "clone-counting"; }

    std::size_t Clones() const { return clones_->load(); }

private:
    std::shared_ptr<std::atomic<std::size_t>> clones_;
};

} // namespace

// TEST_F because CDistTest names the fixture above, and a suite cannot mix
// TEST and TEST_F.
TEST_F(CDistTest, AOneChunkProblemBuildsOneClone) {
    CloneCountingCDistComparison comparison; // 2x2 = 4 pairs, one chunk of 256
    std::vector<double> out(4, -1.0);
    CDistOptions opts;
    opts.num_threads = 8;
    cdist(comparison, 2, out.data(), opts);
    EXPECT_EQ(comparison.Clones(), 1u);
    EXPECT_DOUBLE_EQ(out[1], 0.75); // pair (0, 3)
}

TEST_F(CDistTest, AnAbsurdThreadCountBuildsAtMostOneClonePerChunk) {
    CloneCountingCDistComparison comparison;
    std::vector<double> out(4, -1.0);
    CDistOptions opts;
    opts.num_threads = std::size_t{1} << 61;
    opts.chunk_size = 2; // 4 pairs, 2 chunks
    EXPECT_NO_THROW(cdist(comparison, 2, out.data(), opts));
    EXPECT_LE(comparison.Clones(), 2u);
    EXPECT_DOUBLE_EQ(out[1], 0.75); // pair (0, 3)
}

TEST_F(CDistTest, AChunkSizeNearSizeMaxFillsTheBlock) {
    CloneCountingCDistComparison comparison;
    std::vector<double> out(4, -1.0);
    CDistOptions opts;
    opts.num_threads = 8;
    opts.chunk_size = std::numeric_limits<std::size_t>::max();
    cdist(comparison, 2, out.data(), opts);
    // Rows are items 0 and 1, columns items 2 and 3.
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 2; j < 4; ++j) {
            EXPECT_DOUBLE_EQ(out[i * 2 + (j - 2)], static_cast<double>(j - i) / 4.0)
                << "pair (" << i << ", " << j << ")";
        }
    }
    EXPECT_EQ(comparison.Clones(), 1u);
}
