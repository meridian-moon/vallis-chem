#include <gtest/gtest.h>

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include "distance_test_support.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/storage.h"

using namespace vallis::chem::distance;
using vallis::chem::distance::test::TableComparison;
using vallis::chem::distance::test::TempFile;

namespace {

/// Mock comparison: distance = |i - j| / n (always in [0, 1])
class MockComparison : public Comparison {
public:
    explicit MockComparison(std::size_t n) : n_(n) {}

    double Compare(std::size_t i, std::size_t j) override {
        return static_cast<double>(std::abs(static_cast<int>(i) - static_cast<int>(j))) /
               static_cast<double>(n_);
    }

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<MockComparison>(n_);
    }

    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "mock"; }

private:
    std::size_t n_;
};

class BulkPDistComparison : public MockComparison {
public:
    BulkPDistComparison() : MockComparison(2) {}

    bool TryPDist(StorageBackend& storage, const PDistOptions& options) override {
        storage.Set(0, 1, 0.125);
        if (options.progress) {
            options.progress(1, 1);
        }
        used_bulk = true;
        return true;
    }

    double Compare(std::size_t, std::size_t) override {
        used_compare = true;
        return 1.0;
    }

    bool used_bulk = false;
    bool used_compare = false;
};

} // namespace

TEST(PDistTest, BasicComputation) {
    MockComparison comparison(4);
    DenseStorage storage(4);
    pdist(comparison, storage);

    // Verify all pairs
    EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.25);
    EXPECT_DOUBLE_EQ(storage.Get(0, 2), 0.50);
    EXPECT_DOUBLE_EQ(storage.Get(0, 3), 0.75);
    EXPECT_DOUBLE_EQ(storage.Get(1, 2), 0.25);
    EXPECT_DOUBLE_EQ(storage.Get(1, 3), 0.50);
    EXPECT_DOUBLE_EQ(storage.Get(2, 3), 0.25);
}

TEST(PDistTest, MultiThreaded) {
    MockComparison comparison(100);
    DenseStorage storage(100);
    PDistOptions opts;
    opts.num_threads = 4;
    opts.chunk_size = 64;
    pdist(comparison, storage, opts);

    // Spot check
    EXPECT_DOUBLE_EQ(storage.Get(0, 50), 0.50);
    EXPECT_DOUBLE_EQ(storage.Get(99, 0), 0.99);
}

TEST(PDistTest, WithCutoff) {
    MockComparison comparison(4);
    SparseStorage storage(4, 0.3);
    PDistOptions opts;
    opts.cutoff = 0.3;
    pdist(comparison, storage, opts);

    // Only pairs with distance <= 0.3 should be stored
    // (0,1)=0.25, (1,2)=0.25, (2,3)=0.25 are <= 0.3
    // (0,2)=0.50, (0,3)=0.75, (1,3)=0.50 are > 0.3
    auto& entries = storage.Entries();
    EXPECT_EQ(entries.size(), 3);
}

TEST(PDistTest, ProgressCallback) {
    MockComparison comparison(10);
    DenseStorage storage(10);
    PDistOptions opts;
    opts.chunk_size = 5;
    std::size_t last_completed = 0;
    std::size_t callback_count = 0;
    opts.progress = [&](std::size_t completed, std::size_t total) {
        EXPECT_GE(completed, last_completed);
        EXPECT_EQ(total, 45); // 10*9/2
        last_completed = completed;
        callback_count++;
    };
    pdist(comparison, storage, opts);
    EXPECT_GT(callback_count, 0);
}

TEST(PDistTest, UsesBulkComparisonWhenAvailable) {
    BulkPDistComparison comparison;
    DenseStorage storage(2);
    std::size_t callback_count = 0;
    PDistOptions opts;
    opts.progress = [&](std::size_t completed, std::size_t total) {
        EXPECT_EQ(completed, 1);
        EXPECT_EQ(total, 1);
        callback_count++;
    };

    pdist(comparison, storage, opts);

    EXPECT_TRUE(comparison.used_bulk);
    EXPECT_FALSE(comparison.used_compare);
    EXPECT_EQ(callback_count, 1);
    EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.125);
}

// A backend sized differently from the comparison maps (i, j) through its own
// sample count: at n=4 into DenseStorage(3), pair (0, 3) overwrites pair
// (1, 2)'s slot and pair (2, 3) writes index 3 of a 3-element vector. Only a
// debug-only assert stood between that and a release-build heap write.
TEST(PDistTest, RejectsStorageSizeMismatch) {
    MockComparison comparison(4);

    DenseStorage too_small(3);
    EXPECT_THROW(pdist(comparison, too_small), ComparisonError);

    DenseStorage too_large(5);
    EXPECT_THROW(pdist(comparison, too_large), ComparisonError);
}

namespace {

/// A backend that only claims a size, as another StorageBackend could: the
/// bundled ones refuse a size whose pair count does not fit when built.
class ClaimedSizeStorage : public StorageBackend {
public:
    explicit ClaimedSizeStorage(std::size_t n) : n_(n) {}

    void Set(std::size_t, std::size_t, double) override { ++sets; }
    double Get(std::size_t, std::size_t) const override { return 0.0; }
    std::size_t NumSamples() const override { return n_; }
    std::size_t NumPairs() const override { return 0; }
    double* Data() override { return nullptr; }
    const double* Data() const override { return nullptr; }
    void Finalize() override { ++finalizes; }

    std::size_t sets = 0;
    std::size_t finalizes = 0;

private:
    std::size_t n_;
};

} // namespace

// The loop decodes offsets without checking n, so pdist validates it once
// itself rather than trusting the backend. 6074001001 is the first n whose
// pair count does not fit a 64-bit size_t; 2^63 + 1 wraps to 2^62 unchecked.
TEST(PDistTest, ASizeWithMorePairsThanSizeTCanHoldThrows) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    for (const std::size_t n : {std::size_t{6074001001ULL}, (std::size_t{1} << 63) + 1}) {
        SCOPED_TRACE(testing::Message() << "n = " << n);
        MockComparison comparison(n);
        ClaimedSizeStorage storage(n);
        EXPECT_THROW(pdist(comparison, storage), std::overflow_error);
        EXPECT_EQ(storage.sets, 0u);
        EXPECT_EQ(storage.finalizes, 0u);
    }
}

// A sparse backend keeps only values at or below its cutoff. For a similarity
// that discards exactly the closest pairs, so the driver refuses the pairing
// outright. A comparison with a bulk kernel writes into the same storage, so
// the refusal has to come before TryPDist; every case runs with and without one.
class PDistCutoffOrientationTest : public ::testing::Test {
protected:
    static constexpr std::size_t N = 3;
};

TEST_F(PDistCutoffOrientationTest, SimilarityIntoSparseStorageThrows) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, true, bulk);
        ASSERT_EQ(comparison.Facts().is_distance, Capability::NO);
        SparseStorage storage(N, 0.5);
        std::size_t progress_calls = 0;
        PDistOptions opts;
        opts.progress = [&](std::size_t, std::size_t) { ++progress_calls; };

        EXPECT_THROW(pdist(comparison, storage, opts), ComparisonError);
        EXPECT_EQ(progress_calls, 0u);
        storage.Finalize();
        EXPECT_TRUE(storage.Entries().empty());
    }
}

TEST_F(PDistCutoffOrientationTest, SimilarityIntoZeroCutoffSparseStorageThrows) {
    // A zero cutoff still filters: SparseStorage drops every value above it.
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, true, bulk);
        SparseStorage storage(N, 0.0);
        EXPECT_THROW(pdist(comparison, storage), ComparisonError);
    }
}

TEST_F(PDistCutoffOrientationTest, DistanceIntoSparseStorageStillWorks) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, false, bulk);
        ASSERT_EQ(comparison.Facts().is_distance, Capability::YES);
        const double cutoff = 0.5;
        SparseStorage storage(N, cutoff);

        pdist(comparison, storage);

        std::size_t expected = 0;
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                const double distance = comparison.Compare(i, j);
                if (distance <= cutoff) {
                    ++expected;
                    EXPECT_DOUBLE_EQ(storage.Get(i, j), distance);
                }
            }
        }
        // Two of the three pairs, so the cutoff has something to drop.
        EXPECT_EQ(expected, 2u);
        EXPECT_EQ(storage.Entries().size(), expected);
    }
}

TEST_F(PDistCutoffOrientationTest, SimilarityIntoDenseStorageStillWorks) {
    for (const bool bulk : {false, true}) {
        SCOPED_TRACE(testing::Message() << "bulk = " << bulk);
        TableComparison comparison(N, true, bulk);
        DenseStorage storage(N);

        pdist(comparison, storage);

        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                EXPECT_DOUBLE_EQ(storage.Get(i, j), comparison.Compare(i, j));
            }
        }
    }
}

namespace {

/// MockComparison whose clones share one Clone() counter.
class CloneCountingComparison : public MockComparison {
public:
    explicit CloneCountingComparison(std::size_t n)
        : MockComparison(n), clones_(std::make_shared<std::atomic<std::size_t>>(0)) {}

    std::unique_ptr<Comparison> Clone() const override {
        clones_->fetch_add(1);
        return std::make_unique<CloneCountingComparison>(*this);
    }

    std::size_t Clones() const { return clones_->load(); }

private:
    std::shared_ptr<std::atomic<std::size_t>> clones_;
};

} // namespace

TEST(PDistTest, AOneChunkProblemBuildsOneClone) {
    CloneCountingComparison comparison(4); // 6 pairs, one chunk of 256
    DenseStorage storage(4);
    PDistOptions opts;
    opts.num_threads = 8;
    pdist(comparison, storage, opts);
    EXPECT_EQ(comparison.Clones(), 1u);
    EXPECT_DOUBLE_EQ(storage.Get(0, 3), 0.75);
}

TEST(PDistTest, AnAbsurdThreadCountBuildsAtMostOneClonePerChunk) {
    CloneCountingComparison comparison(4);
    DenseStorage storage(4);
    PDistOptions opts;
    opts.num_threads = std::size_t{1} << 61;
    opts.chunk_size = 2; // 6 pairs, 3 chunks
    EXPECT_NO_THROW(pdist(comparison, storage, opts));
    EXPECT_LE(comparison.Clones(), 3u);
    EXPECT_DOUBLE_EQ(storage.Get(0, 3), 0.75);
}

TEST(PDistTest, AChunkSizeNearSizeMaxFillsTheMatrix) {
    CloneCountingComparison comparison(4);
    DenseStorage storage(4);
    PDistOptions opts;
    opts.num_threads = 8;
    opts.chunk_size = std::numeric_limits<std::size_t>::max();
    pdist(comparison, storage, opts);
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = i + 1; j < 4; ++j) {
            EXPECT_DOUBLE_EQ(storage.Get(i, j), static_cast<double>(j - i) / 4.0)
                << "pair (" << i << ", " << j << ")";
        }
    }
    EXPECT_EQ(comparison.Clones(), 1u);
}

// The memory-mapped writers share one mapping, which nothing else here fills
// from several threads.
TEST(PDistTest, FillsMemoryMappedStorageFromSeveralThreads) {
    const TempFile file("pdist.bin");
    MockComparison comparison(60);
    MMapStorage storage(file.String(), 60);
    PDistOptions opts;
    opts.num_threads = 4;
    opts.chunk_size = 16;
    pdist(comparison, storage, opts);
    for (std::size_t i = 0; i < 60; ++i) {
        for (std::size_t j = i + 1; j < 60; ++j) {
            ASSERT_DOUBLE_EQ(storage.Get(i, j), static_cast<double>(j - i) / 60.0)
                << "pair (" << i << ", " << j << ")";
        }
    }
}

TEST(PDistTest, AProgressCallbackThatThrowsStopsTheRun) {
    MockComparison comparison(100);
    DenseStorage storage(100);
    PDistOptions opts;
    opts.num_threads = 4;
    opts.chunk_size = 16;
    std::size_t calls = 0;
    opts.progress = [&](std::size_t, std::size_t) {
        ++calls;
        throw std::domain_error("stop");
    };
    EXPECT_THROW(pdist(comparison, storage, opts), std::domain_error);
    // The callbacks are serialised, and each worker makes at most one before
    // it sees the failure: far fewer than the 310 chunks.
    EXPECT_GE(calls, 1u);
    EXPECT_LE(calls, 4u);
}
