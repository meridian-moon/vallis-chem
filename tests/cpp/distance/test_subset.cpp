/**
 * @file test_subset.cpp
 * @brief take_pairs and Batch::Take: gathers, refusals and invariance.
 */
#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "distance_test_support.h"
#include "vallis/chem/distance/storage.h"
#include "vallis/chem/distance/subset.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/fingerprint.h"

using namespace vallis::chem::distance;
using vallis::chem::distance::test::TempFile;
namespace fingerprint = vallis::chem::fingerprint;

namespace {

// d(i, j) = 100 i + j for i < j: every pair carries its own identity, so a
// gather that lands a distance in the wrong slot is caught by value.
double pair_value(std::size_t i, std::size_t j) {
    if (i > j) {
        std::swap(i, j);
    }
    return 100.0 * static_cast<double>(i) + static_cast<double>(j);
}

DenseStorage make_dense(std::size_t n) {
    DenseStorage storage(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            storage.Set(i, j, pair_value(i, j));
        }
    }
    return storage;
}

// SparseStorage owns a mutex and cannot be returned by value.
void fill_sparse(SparseStorage& storage) {
    storage.Set(0, 1, 0.2);
    storage.Set(2, 3, 0.2);
    storage.Set(4, 5, 0.2);
    storage.Set(1, 4, 0.4);
    storage.Finalize();
}

void expect_gathered(const StorageBackend& source, const std::vector<std::size_t>& indices,
                     const StorageBackend& destination) {
    ASSERT_EQ(destination.NumSamples(), indices.size());
    for (std::size_t a = 0; a < indices.size(); ++a) {
        for (std::size_t b = a + 1; b < indices.size(); ++b) {
            EXPECT_DOUBLE_EQ(destination.Get(a, b), source.Get(indices[a], indices[b]))
                << "pair " << a << "," << b;
        }
    }
}

// An MMapStorage holding pair_value distances in a temporary file.
class TempMMap {
public:
    explicit TempMMap(std::size_t n) : file_("subset.bin"), storage_(file_.String(), n) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                storage_.Set(i, j, pair_value(i, j));
            }
        }
    }

    const MMapStorage& Storage() const { return storage_; }

private:
    // Declared first, so that the file is unmapped before it is removed.
    TempFile file_;
    MMapStorage storage_;
};

// A backend the gather does not support: it silently discards every write.
class DiscardingStorage : public StorageBackend {
public:
    explicit DiscardingStorage(std::size_t n) : n_(n) {}
    void Set(std::size_t, std::size_t, double) override {}
    double Get(std::size_t, std::size_t) const override { return 0.0; }
    std::size_t NumSamples() const override { return n_; }
    std::size_t NumPairs() const override { return n_ * (n_ - 1) / 2; }
    double* Data() override { return nullptr; }
    const double* Data() const override { return nullptr; }

private:
    std::size_t n_;
};

fingerprint::Fingerprint make_fp(std::size_t size_bits,
                                 std::initializer_list<std::size_t> on_bits) {
    fingerprint::Spec spec;
    spec.size_bits = size_bits;
    spec.value_type = fingerprint::ValueType::BINARY;
    spec.source_name = "test";
    fingerprint::Fingerprint fp(spec);
    for (const std::size_t bit : on_bits) {
        fp.SetBit(bit);
    }
    return fp;
}

} // namespace

TEST(TakePairsTest, DenseGatherFollowsTheIndexOrder) {
    DenseStorage source = make_dense(8);
    const std::vector<std::size_t> indices{6, 1, 4, 0};
    DenseStorage destination(4);
    take_pairs(source, indices, destination);
    expect_gathered(source, indices, destination);
    EXPECT_DOUBLE_EQ(destination.Get(0, 1), pair_value(6, 1));
}

TEST(TakePairsTest, MMapSourceGathersIntoDense) {
    const TempMMap mmap(7);
    const std::vector<std::size_t> indices{5, 2, 6};
    DenseStorage destination(3);
    take_pairs(mmap.Storage(), indices, destination);
    expect_gathered(mmap.Storage(), indices, destination);
}

TEST(TakePairsTest, SparseGatherKeepsOnlyStoredPairsAndTheCutoff) {
    SparseStorage source(6, 0.5);
    fill_sparse(source);
    const std::vector<std::size_t> indices{4, 1, 0, 3};
    SparseStorage destination(4, 0.5);
    take_pairs(source, indices, destination);
    EXPECT_DOUBLE_EQ(destination.Get(1, 2), 0.2); // source (1, 0)
    EXPECT_DOUBLE_EQ(destination.Get(0, 1), 0.4); // source (4, 1)
    EXPECT_DOUBLE_EQ(destination.Get(0, 3), 0.0); // source (4, 3): never stored
    EXPECT_DOUBLE_EQ(destination.Get(2, 3), 0.0); // source (0, 3): never stored
    EXPECT_EQ(destination.Entries().size(), 2u);
    EXPECT_DOUBLE_EQ(destination.Cutoff(), 0.5);
}

TEST(TakePairsTest, DenseDestinationIsFullyOverwritten) {
    DenseStorage source = make_dense(5);
    const std::vector<std::size_t> indices{4, 2, 0};
    DenseStorage destination(3);
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = a + 1; b < 3; ++b) {
            destination.Set(a, b, 99.0);
        }
    }
    take_pairs(source, indices, destination);
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = a + 1; b < 3; ++b) {
            EXPECT_NE(destination.Get(a, b), 99.0);
        }
    }
    expect_gathered(source, indices, destination);
}

TEST(TakePairsTest, ThreadCountDoesNotChangeTheResult) {
    DenseStorage source = make_dense(100);
    // m = 64 descending positions: with two workers the chunk rule gives
    // ceil(64 / 8) = 8 rows per chunk, so several chunks share the work.
    std::vector<std::size_t> indices;
    indices.reserve(64);
    for (std::size_t i = 0; i < 64; ++i) {
        indices.push_back(99 - i);
    }
    DenseStorage one(64);
    DenseStorage two(64);
    DenseStorage automatic(64);
    take_pairs(source, indices, one, 1);
    take_pairs(source, indices, two, 2);
    take_pairs(source, indices, automatic, 0);
    for (std::size_t a = 0; a < 64; ++a) {
        for (std::size_t b = a + 1; b < 64; ++b) {
            EXPECT_DOUBLE_EQ(one.Get(a, b), two.Get(a, b));
            EXPECT_DOUBLE_EQ(one.Get(a, b), automatic.Get(a, b));
        }
    }
    expect_gathered(source, indices, one);
}

TEST(TakePairsTest, RefusesBadIndicesAndShapes) {
    DenseStorage source = make_dense(5);
    DenseStorage destination(2);
    EXPECT_THROW(take_pairs(source, {}, destination), std::invalid_argument);
    EXPECT_THROW(take_pairs(source, {0, 5}, destination), std::invalid_argument);
    EXPECT_THROW(take_pairs(source, {1, 1}, destination), std::invalid_argument);
    EXPECT_THROW(take_pairs(source, {0, 1, 2}, destination), std::invalid_argument);
    EXPECT_THROW(take_pairs(source, {0, 1}, destination, 0, 0), std::invalid_argument);
    EXPECT_THROW(take_pairs(source, {0, 1, 2, 3, 4}, source), std::invalid_argument);
}

TEST(TakePairsTest, RefusesStorageKindAndCutoffMismatches) {
    DenseStorage dense_source = make_dense(5);
    SparseStorage sparse_source(6, 0.5);
    fill_sparse(sparse_source);

    SparseStorage sparse_for_dense(2, 0.5);
    EXPECT_THROW(take_pairs(dense_source, {0, 1}, sparse_for_dense), std::invalid_argument);
    DenseStorage dense_for_sparse(2);
    EXPECT_THROW(take_pairs(sparse_source, {0, 1}, dense_for_sparse), std::invalid_argument);

    SparseStorage lower(2, 0.4);
    EXPECT_THROW(take_pairs(sparse_source, {0, 1}, lower), std::invalid_argument);
    SparseStorage higher(2, 0.6);
    EXPECT_THROW(take_pairs(sparse_source, {0, 1}, higher), std::invalid_argument);

    SparseStorage stale(2, 0.5);
    stale.Set(0, 1, 0.1);
    stale.Finalize();
    EXPECT_THROW(take_pairs(sparse_source, {0, 1}, stale), std::invalid_argument);

    // A write still in a thread buffer is invisible to Entries() until
    // Finalize(); the gather must refuse it all the same.
    SparseStorage buffered(2, 0.5);
    buffered.Set(0, 1, 0.1);
    EXPECT_THROW(take_pairs(sparse_source, {0, 1}, buffered), std::invalid_argument);

    SparseStorage fresh(2, 0.5);
    EXPECT_NO_THROW(take_pairs(sparse_source, {0, 1}, fresh));
    EXPECT_DOUBLE_EQ(fresh.Get(0, 1), 0.2);
}

TEST(TakePairsTest, RefusesAMemoryMappedDestination) {
    const TempMMap source(4);
    const TempFile file("subset_alias.bin");
    MMapStorage destination(file.String(), 2);
    EXPECT_THROW(take_pairs(source.Storage(), {1, 0}, destination), std::invalid_argument);
}

TEST(TakePairsTest, HugeThreadCountDoesNotOverflowTheChunkRule) {
    DenseStorage source = make_dense(6);
    const std::vector<std::size_t> indices{4, 2, 0, 3, 1};
    DenseStorage destination(5);
    take_pairs(source, indices, destination, static_cast<std::size_t>(1) << 62);
    expect_gathered(source, indices, destination);
}

TEST(TakePairsTest, RefusesAnUnsupportedDestinationBackend) {
    DenseStorage source = make_dense(5);
    DiscardingStorage destination(2);
    EXPECT_THROW(take_pairs(source, {0, 1}, destination), std::invalid_argument);
}

TEST(TakePairsTest, EqualNaNCutoffsMatch) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    SparseStorage source(3, nan);
    source.Set(0, 1, 0.2);
    source.Set(1, 2, 0.9);
    source.Finalize();
    SparseStorage destination(2, nan);
    take_pairs(source, {2, 1}, destination);
    EXPECT_DOUBLE_EQ(destination.Get(0, 1), 0.9);
    SparseStorage other(2, 0.5);
    EXPECT_THROW(take_pairs(source, {2, 1}, other), std::invalid_argument);
}

// The rows of a fingerprint batch are taken with Batch::Take, whose refusals
// tests/cpp/fingerprint/test_batch.cpp covers.
TEST(TakeFingerprintsTest, CopiesRowsInOrderAndKeepsTheSpec) {
    const auto batch = fingerprint::Batch::FromFingerprints(
        {make_fp(128, {1, 2}), make_fp(128, {3, 64}), make_fp(128, {127}), make_fp(128, {5, 6, 7}),
         make_fp(128, {0})});
    const std::vector<std::size_t> indices{3, 0, 4};
    const fingerprint::Batch subset = batch.Take(indices);
    ASSERT_EQ(subset.Size(), 3u);
    EXPECT_TRUE(subset.Spec() == batch.Spec());
    ASSERT_EQ(subset.WordsPerFingerprint(), batch.WordsPerFingerprint());
    for (std::size_t a = 0; a < indices.size(); ++a) {
        const std::uint64_t* got = subset.RowWords(a);
        const std::uint64_t* want = batch.RowWords(indices[a]);
        for (std::size_t w = 0; w < batch.WordsPerFingerprint(); ++w) {
            EXPECT_EQ(got[w], want[w]) << "row " << a << " word " << w;
        }
        EXPECT_EQ(subset.PopCount(a), batch.PopCount(indices[a]));
    }
}
