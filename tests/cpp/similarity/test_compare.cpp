#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/count_batch64.h"
#include "vallis/chem/fingerprint/sparse.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/similarity/compare.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::similarity::test {
namespace {

fingerprint::Spec binary_spec(std::uint64_t size_bits) {
    fingerprint::Spec spec;
    spec.size_bits = size_bits;
    spec.value_type = fingerprint::ValueType::BINARY;
    spec.source_name = "unit-test";
    spec.source_type = "dense";
    spec.source_version = "1";
    spec.parameters = "size=" + std::to_string(size_bits);
    return spec;
}

fingerprint::Fingerprint fingerprint_with_bits(std::uint64_t size_bits,
                                               std::initializer_list<std::uint64_t> bits) {
    fingerprint::Fingerprint fp(binary_spec(size_bits));
    for (const auto bit : bits) {
        fp.SetBit(bit);
    }
    return fp;
}

fingerprint::Spec count_spec(std::uint64_t size_bits) {
    auto spec = binary_spec(size_bits);
    spec.value_type = fingerprint::ValueType::COUNTED;
    spec.source_type = "count";
    return spec;
}

fingerprint::CountFingerprint count_fingerprint(std::uint64_t size_bits,
                                                std::vector<std::uint32_t> indices,
                                                std::vector<std::uint32_t> counts) {
    return {count_spec(size_bits), std::move(indices), std::move(counts)};
}

fingerprint::CountFingerprint64 count_fingerprint64(std::uint64_t size_bits,
                                                    std::vector<std::uint64_t> indices,
                                                    std::vector<std::uint32_t> counts) {
    return {count_spec(size_bits), std::move(indices), std::move(counts)};
}

fingerprint::Spec sparse_binary_spec() {
    fingerprint::Spec spec;
    spec.size_bits = std::numeric_limits<std::uint64_t>::max();
    spec.value_type = fingerprint::ValueType::BINARY;
    spec.source_name = "unit-test";
    spec.source_type = "sparse-binary";
    spec.source_version = "1";
    spec.parameters = "sparse=true";
    return spec;
}

fingerprint::SparseFingerprint sparse_fingerprint(std::vector<std::uint32_t> indices) {
    return {sparse_binary_spec(), std::move(indices)};
}

/// \brief The same rows as a 32-bit and a 64-bit count batch, with their fingerprints.
struct CountBatchPair {
    std::vector<fingerprint::CountFingerprint> fingerprints;
    std::vector<fingerprint::CountFingerprint64> fingerprints64;
    fingerprint::CountBatch batch;
    fingerprint::CountBatch64 batch64;
};

using CountRow = std::pair<std::vector<std::uint32_t>, std::vector<std::uint32_t>>;

CountBatchPair count_batch_pair(std::uint64_t size_bits, const std::vector<CountRow>& rows) {
    CountBatchPair pair;
    for (const auto& [indices, counts] : rows) {
        pair.fingerprints.push_back(count_fingerprint(size_bits, indices, counts));
        pair.fingerprints64.push_back(
            count_fingerprint64(size_bits, {indices.begin(), indices.end()}, counts));
    }
    pair.batch = fingerprint::CountBatch::FromFingerprints(pair.fingerprints);
    pair.batch64 = fingerprint::CountBatch64::FromFingerprints(pair.fingerprints64);
    return pair;
}

/// \brief Every metric the count kernels accept for any fingerprint width.
std::vector<Metric> width_independent_metrics() {
    return {Metric::Euclidean(),      Metric::Manhattan(),      Metric::Chebyshev(),
            Metric::Minkowski(1.0),   Metric::Minkowski(2.0),   Metric::Minkowski(3.0),
            Metric::Hamming(),        Metric::Canberra(),       Metric::BrayCurtis(),
            Metric::Jaccard(),        Metric::Matching(),       Metric::Dice(),
            Metric::Kulsinski(),      Metric::RogersTanimoto(), Metric::RussellRao(),
            Metric::SokalMichener(),  Metric::SokalSneath(),    Metric::Tanimoto(),
            Metric::Tversky(0.5, 0.5)};
}

/// \brief The metrics whose parameters must match an 8-dimensional fingerprint.
std::vector<Metric> eight_dimensional_metrics() {
    // Distinct entries, so a value read at the wrong index changes the result.
    std::vector<double> weights;
    std::vector<double> inverse_covariance(64, 0.0);
    for (std::size_t i = 0; i < 8; ++i) {
        weights.push_back(0.5 + static_cast<double>(i));
        inverse_covariance[i * 8 + i] = 1.0 + static_cast<double>(i);
    }
    inverse_covariance[1] = inverse_covariance[8] = 0.25;
    return {Metric::Minkowski(3.0, weights), Metric::StandardizedEuclidean(weights),
            Metric::Mahalanobis(inverse_covariance)};
}

void expect_kernels_match(const CountBatchPair& pair, const Metric& metric) {
    SCOPED_TRACE(static_cast<int>(metric.Name()));
    KernelOptions threaded;
    threaded.num_threads = 4;
    threaded.chunk_size = 2;

    EXPECT_EQ(cdist(pair.batch64, pair.batch64, metric, threaded),
              cdist(pair.batch, pair.batch, metric));
    for (std::size_t a = 0; a < pair.fingerprints.size(); ++a) {
        EXPECT_EQ(compare(pair.fingerprints64[a], pair.batch64, metric, threaded),
                  compare(pair.fingerprints[a], pair.batch, metric));
        for (std::size_t b = 0; b < pair.fingerprints.size(); ++b) {
            EXPECT_EQ(compare(pair.fingerprints64[a], pair.fingerprints64[b], metric),
                      compare(pair.fingerprints[a], pair.fingerprints[b], metric));
        }
    }
    if (metric.IsSymmetric()) {
        EXPECT_EQ(pdist(pair.batch64, metric, threaded), pdist(pair.batch, metric));
    }
}

} // namespace

TEST(CompareTest, KernelOptionsDefaultsAreStable) {
    const KernelOptions options;

    EXPECT_EQ(options.num_threads, 0u);
    EXPECT_EQ(options.chunk_size, 256u);
}

TEST(CompareTest, ComputesTanimotoSimilarityAndJaccardDistance) {
    const auto a = fingerprint_with_bits(128, {0, 1});
    const auto b = fingerprint_with_bits(128, {1, 64, 100});

    EXPECT_NEAR(compare(a, b, Metric::Tanimoto()), 1.0 / 4.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Jaccard()), 1.0 - 1.0 / 4.0, 1.0e-12);
}

TEST(CompareTest, ComputesBooleanDistancesAndTverskySimilarity) {
    const auto a = fingerprint_with_bits(130, {0, 1, 64, 129});
    const auto b = fingerprint_with_bits(130, {1, 64, 100});

    EXPECT_NEAR(compare(a, b, Metric::Dice()), 3.0 / 7.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Matching()), 3.0 / 130.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::RogersTanimoto()), 6.0 / 133.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::RussellRao()), 128.0 / 130.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::SokalSneath()), 3.0 / 4.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Tversky(0.25, 0.75)), 2.0 / 3.25, 1.0e-12);
}

TEST(CompareTest, ComputesScikitLearnBooleanDistanceCatalog) {
    const auto a = fingerprint_with_bits(6, {0, 2, 5});
    const auto b = fingerprint_with_bits(6, {0, 1});

    EXPECT_NEAR(compare(a, b, Metric::Jaccard()), 3.0 / 4.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Matching()), 3.0 / 6.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Dice()), 3.0 / 5.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Kulsinski()), 8.0 / 9.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::RogersTanimoto()), 6.0 / 9.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::RussellRao()), 5.0 / 6.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::SokalMichener()), 6.0 / 9.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::SokalSneath()), 6.0 / 7.0, 1.0e-12);
}

TEST(CompareTest, BooleanDistancesWithZeroSelfDistanceReturnZeroForTwoEmptyFingerprints) {
    const auto empty = fingerprint_with_bits(8, {});

    // Every boolean distance whose self-distance is defined to be zero must say so for the
    // degenerate all-zero pair, where the quotient is 0/0.
    EXPECT_EQ(compare(empty, empty, Metric::Jaccard()), 0.0);
    EXPECT_EQ(compare(empty, empty, Metric::Matching()), 0.0);
    EXPECT_EQ(compare(empty, empty, Metric::Dice()), 0.0);
    EXPECT_EQ(compare(empty, empty, Metric::RogersTanimoto()), 0.0);
    EXPECT_EQ(compare(empty, empty, Metric::SokalMichener()), 0.0);
    EXPECT_EQ(compare(empty, empty, Metric::SokalSneath()), 0.0);
}

TEST(CompareTest, MahalanobisRejectsAnInverseCovarianceThatYieldsANegativeQuadraticForm) {
    const auto a = fingerprint_with_bits(2, {0});
    const auto b = fingerprint_with_bits(2, {1});

    EXPECT_THROW(compare(a, b, Metric::Mahalanobis({-1.0, 0.0, 0.0, -1.0})), std::invalid_argument);
    EXPECT_THROW(compare(a, b, Metric::Mahalanobis({1.0, 0.0, 0.0, -4.0})), std::invalid_argument);

    // A matrix that is not positive semidefinite but whose negative directions this particular
    // pair never probes is still accepted: the guard reads the quadratic form, not the spectrum.
    EXPECT_NEAR(compare(a, b, Metric::Mahalanobis({1.0, 0.0, 0.0, 1.0})), std::sqrt(2.0), 1.0e-12);
}

TEST(CompareTest, MahalanobisPropagatesNaNRatherThanReportingItAsNonSemidefinite) {
    const auto a = fingerprint_with_bits(2, {0});
    const auto b = fingerprint_with_bits(2, {1});
    const auto nan = std::numeric_limits<double>::quiet_NaN();

    // NaN < 0.0 is false, so the semidefiniteness guard leaves genuine NaN propagation alone.
    EXPECT_TRUE(std::isnan(compare(a, b, Metric::Mahalanobis({nan, 0.0, 0.0, 1.0}))));
}

TEST(CompareTest, ComputesScikitLearnRealAndIntegerDistanceCatalog) {
    const auto a = fingerprint_with_bits(4, {1, 2});
    const auto b = fingerprint_with_bits(4, {0, 1, 3});

    EXPECT_NEAR(compare(a, b, Metric::Euclidean()), std::sqrt(3.0), 1.0e-12);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 3.0);
    EXPECT_EQ(compare(a, b, Metric::Chebyshev()), 1.0);
    EXPECT_NEAR(compare(a, b, Metric::Minkowski(3.0)), std::pow(3.0, 1.0 / 3.0), 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Minkowski(3.0, {1.0, 2.0, 3.0, 4.0})), 2.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::StandardizedEuclidean({1.0, 2.0, 4.0, 8.0})),
                std::sqrt(1.0 + 1.0 / 4.0 + 1.0 / 8.0), 1.0e-12);
    EXPECT_NEAR(compare(a, b,
                        Metric::Mahalanobis({
                            1.0,
                            0.0,
                            0.0,
                            0.0,
                            0.0,
                            2.0,
                            0.0,
                            0.0,
                            0.0,
                            0.0,
                            3.0,
                            0.0,
                            0.0,
                            0.0,
                            0.0,
                            4.0,
                        })),
                std::sqrt(8.0), 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Hamming()), 3.0 / 4.0, 1.0e-12);
    EXPECT_EQ(compare(a, b, Metric::Canberra()), 3.0);
    EXPECT_NEAR(compare(a, b, Metric::BrayCurtis()), 3.0 / 5.0, 1.0e-12);
}

TEST(CompareTest, ComputesHaversineDistanceForTwoDimensionalFingerprints) {
    const auto a = fingerprint_with_bits(2, {0});
    const auto b = fingerprint_with_bits(2, {1});

    const auto expected =
        2.0 * std::asin(std::sqrt(std::sin(0.5) * std::sin(0.5) +
                                  std::cos(1.0) * std::cos(0.0) * std::sin(-0.5) * std::sin(-0.5)));
    EXPECT_NEAR(compare(a, b, Metric::Haversine()), expected, 1.0e-12);
    EXPECT_THROW(
        compare(fingerprint_with_bits(3, {0}), fingerprint_with_bits(3, {1}), Metric::Haversine()),
        std::invalid_argument);
}

TEST(CompareTest, AsymmetricTverskyDependsOnDirection) {
    const auto a = fingerprint_with_bits(64, {0, 1, 2, 3});
    const auto b = fingerprint_with_bits(64, {0, 4});
    const auto metric = Metric::Tversky(0.25, 0.75);

    EXPECT_NEAR(compare(a, b, metric), 1.0 / 2.5, 1.0e-12);
    EXPECT_NEAR(compare(b, a, metric), 1.0 / 3.5, 1.0e-12);
    EXPECT_NE(compare(a, b, metric), compare(b, a, metric));
}

TEST(CompareTest, ComputesManhattanDistance) {
    const auto a = fingerprint_with_bits(128, {0, 1, 64, 100});
    const auto b = fingerprint_with_bits(128, {1, 64, 65, 100, 127});

    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 3.0);
}

TEST(CompareTest, RejectsMismatchedSpecs) {
    const auto a = fingerprint_with_bits(64, {1, 3});
    const auto different_size = fingerprint_with_bits(65, {1, 3});

    auto metadata_spec = binary_spec(64);
    metadata_spec.source_version = "2";
    fingerprint::Fingerprint different_metadata(metadata_spec);
    different_metadata.SetBit(1);
    different_metadata.SetBit(3);

    EXPECT_THROW(compare(a, different_size, Metric::Tanimoto()), std::invalid_argument);
    EXPECT_THROW(compare(a, different_metadata, Metric::Tanimoto()), std::invalid_argument);
}

TEST(CompareTest, UsesZeroSimilarityForEmptyDenominators) {
    const auto a = fingerprint_with_bits(64, {});
    const auto b = fingerprint_with_bits(64, {});

    EXPECT_EQ(compare(a, b, Metric::Tanimoto()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Jaccard()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Dice()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Matching()), 0.0);
    // Kulsinski and Russell-Rao measure a nonzero self-distance by construction, so the
    // empty pair is not a degenerate case for them.
    EXPECT_EQ(compare(a, b, Metric::Kulsinski()), 1.0);
    EXPECT_EQ(compare(a, b, Metric::RogersTanimoto()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::RussellRao()), 1.0);
    EXPECT_EQ(compare(a, b, Metric::SokalMichener()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::SokalSneath()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Tversky(0.5, 0.5)), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 0.0);
}

TEST(CompareTest, HandlesZeroWidthFingerprintsWithEmptyDenominatorRule) {
    fingerprint::Fingerprint a(binary_spec(0));
    fingerprint::Fingerprint b(binary_spec(0));

    EXPECT_EQ(compare(a, b, Metric::Tanimoto()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Tversky(1.0, 0.0)), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 0.0);
}

TEST(CompareCountTest, ComputesBooleanSimilaritiesAndNumericDistances) {
    const auto a = count_fingerprint(16, {1u, 3u, 8u}, {2u, 4u, 1u});
    const auto b = count_fingerprint(16, {1u, 2u, 8u}, {1u, 5u, 3u});

    EXPECT_NEAR(compare(a, b, Metric::Tanimoto()), 2.0 / 4.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Jaccard()), 2.0 / 4.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Dice()), 2.0 / 6.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Tversky(0.25, 0.75)), 2.0 / 3.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Euclidean()), std::sqrt(46.0), 1.0e-12);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 12.0);
    EXPECT_EQ(compare(a, b, Metric::Chebyshev()), 5.0);
    EXPECT_NEAR(compare(a, b, Metric::Hamming()), 4.0 / 16.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Canberra()), 17.0 / 6.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::BrayCurtis()), 12.0 / 16.0, 1.0e-12);
}

TEST(CompareCountTest, RejectsMismatchedCountSpecs) {
    const auto a = count_fingerprint(16, {1u}, {2u});
    const auto different_size = count_fingerprint(32, {1u}, {2u});

    auto metadata_spec = count_spec(16);
    metadata_spec.source_version = "2";
    const fingerprint::CountFingerprint different_metadata(metadata_spec, {1u}, {2u});

    EXPECT_THROW(compare(a, different_size, Metric::Tanimoto()), std::invalid_argument);
    EXPECT_THROW(compare(a, different_metadata, Metric::Tanimoto()), std::invalid_argument);
}

TEST(CompareCountTest, UsesZeroSimilarityForEmptyCountDenominators) {
    const fingerprint::CountFingerprint a(count_spec(16));
    const fingerprint::CountFingerprint b(count_spec(16));

    EXPECT_EQ(compare(a, b, Metric::Tanimoto()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Jaccard()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Dice()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Matching()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Tversky(0.5, 0.5)), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 0.0);
}

TEST(CompareSparseBinaryTest, ComputesBinarySparseSimilaritiesAndDistances) {
    const auto a = sparse_fingerprint({1u, 3u, 9u, 20u});
    const auto b = sparse_fingerprint({3u, 9u, 10u});

    EXPECT_NEAR(compare(a, b, Metric::Tanimoto()), 2.0 / 5.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Jaccard()), 1.0 - 2.0 / 5.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Dice()), 3.0 / 7.0, 1.0e-12);
    EXPECT_NEAR(compare(a, b, Metric::Tversky(0.25, 0.75)), 2.0 / 3.25, 1.0e-12);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 3.0);
}

TEST(CompareSparseBinaryTest, AsymmetricTverskyDependsOnDirection) {
    const auto a = sparse_fingerprint({0u, 1u, 2u, 3u});
    const auto b = sparse_fingerprint({0u, 4u});
    const auto metric = Metric::Tversky(0.25, 0.75);

    EXPECT_NEAR(compare(a, b, metric), 1.0 / 2.5, 1.0e-12);
    EXPECT_NEAR(compare(b, a, metric), 1.0 / 3.5, 1.0e-12);
    EXPECT_NE(compare(a, b, metric), compare(b, a, metric));
}

TEST(CompareSparseBinaryTest, RejectsMismatchedSpecs) {
    const auto a = sparse_fingerprint({1u, 3u});

    auto metadata_spec = sparse_binary_spec();
    metadata_spec.source_version = "2";
    const fingerprint::SparseFingerprint different_metadata(metadata_spec, {1u, 3u});

    EXPECT_THROW(compare(a, different_metadata, Metric::Tanimoto()), std::invalid_argument);
}

TEST(CompareSparseBinaryTest, UsesZeroSimilarityForEmptyDenominators) {
    const fingerprint::SparseFingerprint a(sparse_binary_spec());
    const fingerprint::SparseFingerprint b(sparse_binary_spec());

    EXPECT_EQ(compare(a, b, Metric::Tanimoto()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Jaccard()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Dice()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Matching()), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Tversky(0.5, 0.5)), 0.0);
    EXPECT_EQ(compare(a, b, Metric::Manhattan()), 0.0);
}

TEST(CompareSparseBinaryBatchTest, QueryToBatchMatchesScalarComparison) {
    const auto query = sparse_fingerprint({1u, 7u});
    const auto first = sparse_fingerprint({1u, 7u});
    const auto second = sparse_fingerprint({0u, 7u});
    const auto third = sparse_fingerprint({64u});
    const auto batch = fingerprint::SparseBatch::FromFingerprints({first, second, third});

    const auto values = compare(query, batch, Metric::Tanimoto());

    ASSERT_EQ(values.size(), batch.Size());
    EXPECT_DOUBLE_EQ(values[0], compare(query, first, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[1], compare(query, second, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[2], compare(query, third, Metric::Tanimoto()));
}

TEST(CompareSparseBinaryBatchTest, CDistReturnsRowMajorValues) {
    const auto a0 = sparse_fingerprint({1u, 7u});
    const auto a1 = sparse_fingerprint({0u, 7u});
    const auto b0 = sparse_fingerprint({1u, 7u});
    const auto b1 = sparse_fingerprint({64u});
    const auto b2 = sparse_fingerprint({0u, 7u});
    const auto a = fingerprint::SparseBatch::FromFingerprints({a0, a1});
    const auto b = fingerprint::SparseBatch::FromFingerprints({b0, b1, b2});

    const auto values = cdist(a, b, Metric::Dice());

    ASSERT_EQ(values.size(), 6u);
    EXPECT_DOUBLE_EQ(values[0], compare(a0, b0, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[1], compare(a0, b1, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[2], compare(a0, b2, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[3], compare(a1, b0, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[4], compare(a1, b1, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[5], compare(a1, b2, Metric::Dice()));
}

TEST(CompareSparseBinaryBatchTest, PDistReturnsCondensedValues) {
    const auto first = sparse_fingerprint({1u, 7u});
    const auto second = sparse_fingerprint({0u, 7u});
    const auto third = sparse_fingerprint({64u});
    const auto batch = fingerprint::SparseBatch::FromFingerprints({first, second, third});

    const auto values = pdist(batch, Metric::Tanimoto());

    ASSERT_EQ(values.size(), 3u);
    EXPECT_DOUBLE_EQ(values[0], compare(first, second, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[1], compare(first, third, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[2], compare(second, third, Metric::Tanimoto()));
}

TEST(CompareSparseBinaryBatchTest, PDistRejectsAsymmetricMetric) {
    const auto batch = fingerprint::SparseBatch::FromFingerprints({
        sparse_fingerprint({1u}),
        sparse_fingerprint({2u}),
    });

    EXPECT_THROW(pdist(batch, Metric::Tversky(0.25, 0.75)), std::invalid_argument);
}

TEST(CompareSparseBinaryBatchTest, ThreadedPDistMatchesSingleThreadedOutput) {
    std::vector<fingerprint::SparseFingerprint> fingerprints;
    fingerprints.reserve(32);
    // Each fingerprint shares bit 64 with all others, and adjacent fingerprints (i, i+1)
    // share a second bit, so pairwise Tanimoto values are: 2/4 = 0.5 for adjacent pairs
    // (31 of them) and 1/5 = 0.2 for non-adjacent pairs (465 of them).
    for (std::uint32_t i = 0; i < 32; ++i) {
        fingerprints.push_back(sparse_fingerprint({i, static_cast<std::uint32_t>(i + 1u), 64u}));
    }
    const auto batch = fingerprint::SparseBatch::FromFingerprints(fingerprints);

    KernelOptions single_thread;
    single_thread.num_threads = 1;
    single_thread.chunk_size = 3;
    KernelOptions multi_thread;
    multi_thread.num_threads = 4;
    multi_thread.chunk_size = 3;

    const auto expected = pdist(batch, Metric::Tanimoto(), single_thread);
    const auto actual = pdist(batch, Metric::Tanimoto(), multi_thread);

    ASSERT_EQ(actual.size(), expected.size());
    // Guard against fixture degeneracy: if the expectation collapses to a constant, the
    // comparison carries no information and the test becomes vacuous.
    ASSERT_GT(expected.size(), 0u);
    bool has_nonzero = false;
    bool has_variation = false;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        if (expected[i] != 0.0) {
            has_nonzero = true;
        }
        if (expected[i] != expected[0]) {
            has_variation = true;
        }
    }
    ASSERT_TRUE(has_nonzero) << "Expected values are all zero";
    ASSERT_TRUE(has_variation) << "Expected values are all equal to " << expected[0];
    for (std::size_t i = 0; i < expected.size(); ++i) {
        EXPECT_DOUBLE_EQ(actual[i], expected[i]);
    }
}

TEST(CompareSparseBinaryBatchTest, OversizedChunkSizeMatchesDefaultOutput) {
    std::vector<fingerprint::SparseFingerprint> fingerprints;
    fingerprints.reserve(32);
    // Each fingerprint shares bit 64 with all others, and adjacent fingerprints (i, i+1)
    // share a second bit, so pairwise Tanimoto values are: 2/4 = 0.5 for adjacent pairs
    // (31 of them) and 1/5 = 0.2 for non-adjacent pairs (465 of them).
    for (std::uint32_t i = 0; i < 32; ++i) {
        fingerprints.push_back(sparse_fingerprint({i, static_cast<std::uint32_t>(i + 1u), 64u}));
    }
    const auto batch = fingerprint::SparseBatch::FromFingerprints(fingerprints);

    KernelOptions default_kernel;
    KernelOptions oversized_kernel;
    oversized_kernel.chunk_size = std::numeric_limits<std::size_t>::max();

    const auto expected = pdist(batch, Metric::Tanimoto(), default_kernel);
    const auto actual = pdist(batch, Metric::Tanimoto(), oversized_kernel);

    ASSERT_EQ(actual.size(), expected.size());
    // Guard against fixture degeneracy: if the expectation collapses to a constant, the
    // comparison carries no information and the test becomes vacuous.
    ASSERT_GT(expected.size(), 0u);
    bool has_nonzero = false;
    bool has_variation = false;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        if (expected[i] != 0.0) {
            has_nonzero = true;
        }
        if (expected[i] != expected[0]) {
            has_variation = true;
        }
    }
    ASSERT_TRUE(has_nonzero) << "Expected values are all zero";
    ASSERT_TRUE(has_variation) << "Expected values are all equal to " << expected[0];
    for (std::size_t i = 0; i < expected.size(); ++i) {
        EXPECT_DOUBLE_EQ(actual[i], expected[i]);
    }
}

TEST(CompareCountBatchTest, QueryToBatchMatchesScalarComparison) {
    const auto query = count_fingerprint(128, {1u, 7u}, {2u, 1u});
    const auto first = count_fingerprint(128, {1u, 7u}, {2u, 1u});
    const auto second = count_fingerprint(128, {0u, 7u}, {3u, 4u});
    const auto third = count_fingerprint(128, {64u}, {5u});
    const auto batch = fingerprint::CountBatch::FromFingerprints({first, second, third});

    const auto values = compare(query, batch, Metric::Tanimoto());

    ASSERT_EQ(values.size(), batch.Size());
    EXPECT_DOUBLE_EQ(values[0], compare(query, first, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[1], compare(query, second, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[2], compare(query, third, Metric::Tanimoto()));
}

TEST(CompareCountBatchTest, CDistReturnsRowMajorValues) {
    const auto a0 = count_fingerprint(128, {1u, 7u}, {2u, 1u});
    const auto a1 = count_fingerprint(128, {0u, 7u}, {3u, 4u});
    const auto b0 = count_fingerprint(128, {1u, 7u}, {2u, 1u});
    const auto b1 = count_fingerprint(128, {64u}, {5u});
    const auto b2 = count_fingerprint(128, {0u, 7u}, {3u, 4u});
    const auto a = fingerprint::CountBatch::FromFingerprints({a0, a1});
    const auto b = fingerprint::CountBatch::FromFingerprints({b0, b1, b2});

    const auto values = cdist(a, b, Metric::Dice());

    ASSERT_EQ(values.size(), 6u);
    EXPECT_DOUBLE_EQ(values[0], compare(a0, b0, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[1], compare(a0, b1, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[2], compare(a0, b2, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[3], compare(a1, b0, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[4], compare(a1, b1, Metric::Dice()));
    EXPECT_DOUBLE_EQ(values[5], compare(a1, b2, Metric::Dice()));
}

TEST(CompareCountBatchTest, PDistReturnsCondensedValues) {
    const auto first = count_fingerprint(128, {1u, 7u}, {2u, 1u});
    const auto second = count_fingerprint(128, {0u, 7u}, {3u, 4u});
    const auto third = count_fingerprint(128, {64u}, {5u});
    const auto batch = fingerprint::CountBatch::FromFingerprints({first, second, third});

    const auto values = pdist(batch, Metric::Tanimoto());

    ASSERT_EQ(values.size(), 3u);
    EXPECT_DOUBLE_EQ(values[0], compare(first, second, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[1], compare(first, third, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[2], compare(second, third, Metric::Tanimoto()));
}

TEST(CompareCountBatchTest, PDistRejectsAsymmetricMetric) {
    const auto batch = fingerprint::CountBatch::FromFingerprints({
        count_fingerprint(128, {1u}, {2u}),
        count_fingerprint(128, {2u}, {3u}),
    });

    EXPECT_THROW(pdist(batch, Metric::Tversky(0.25, 0.75)), std::invalid_argument);
}

TEST(CompareCountBatchTest, ThreadedPDistMatchesSingleThreadedOutput) {
    std::vector<fingerprint::CountFingerprint> fingerprints;
    fingerprints.reserve(32);
    for (std::uint32_t i = 0; i < 32; ++i) {
        fingerprints.push_back(count_fingerprint(256, {i, static_cast<std::uint32_t>(i + 64u)},
                                                 {static_cast<std::uint32_t>(i % 5u + 1u), 2u}));
    }
    const auto batch = fingerprint::CountBatch::FromFingerprints(fingerprints);

    KernelOptions single_thread;
    single_thread.num_threads = 1;
    single_thread.chunk_size = 3;
    KernelOptions multi_thread;
    multi_thread.num_threads = 4;
    multi_thread.chunk_size = 3;

    const auto expected = pdist(batch, Metric::Tanimoto(), single_thread);
    const auto actual = pdist(batch, Metric::Tanimoto(), multi_thread);

    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        EXPECT_DOUBLE_EQ(actual[i], expected[i]);
    }
}

TEST(CountBatch64Kernels, MatchCountBatchOnSmallIndices) {
    const std::vector<CountRow> narrow_rows = {
        {{0u, 1u, 5u}, {2u, 1u, 4u}}, {{1u, 5u, 7u}, {3u, 4u, 1u}}, {{}, {}}, {{6u}, {5u}}};
    const auto narrow = count_batch_pair(8, narrow_rows);
    // The top of the 32-bit range, where a signed or narrowed index would go wrong.
    const auto wide =
        count_batch_pair(std::uint64_t{1} << 32u, {{{3u, 0x80000001u}, {2u, 1u}},
                                                   {{3u, 0x80000001u, 0xffffffffu}, {1u, 6u, 2u}},
                                                   {{0xffffffffu}, {2u}}});

    auto metrics = width_independent_metrics();
    metrics.push_back(Metric::Tversky(0.25, 0.75));
    for (const auto& metric : metrics) {
        expect_kernels_match(narrow, metric);
        expect_kernels_match(wide, metric);
    }
    for (const auto& metric : eight_dimensional_metrics()) {
        expect_kernels_match(narrow, metric);
    }
    expect_kernels_match(count_batch_pair(2, {{{0u, 1u}, {1u, 2u}}, {{1u}, {1u}}, {{0u}, {3u}}}),
                         Metric::Haversine());
}

TEST(CountBatch64Kernels, IndicesWithEqualLowBitsStayDistinct) {
    // Both indices are 5 in their low 32 bits, so a truncated index would merge them.
    const auto low = count_fingerprint64(std::numeric_limits<std::uint64_t>::max(),
                                         {(std::uint64_t{1} << 32u) + 5u}, {2u});
    const auto high = count_fingerprint64(std::numeric_limits<std::uint64_t>::max(),
                                          {(std::uint64_t{1} << 33u) + 5u}, {5u});
    const auto batch = fingerprint::CountBatch64::FromFingerprints({low, high});

    const std::vector<std::pair<Metric, double>> expected = {
        {Metric::Tanimoto(), 0.0},
        {Metric::Manhattan(), 7.0},
        {Metric::Minkowski(3.0), std::cbrt(8.0 + 125.0)},
    };
    for (const auto& [metric, value] : expected) {
        SCOPED_TRACE(static_cast<int>(metric.Name()));
        EXPECT_DOUBLE_EQ(compare(low, high, metric), value);
        EXPECT_DOUBLE_EQ(compare(low, batch, metric).at(1), value);
        EXPECT_DOUBLE_EQ(cdist(batch, batch, metric).at(1), value);
        EXPECT_DOUBLE_EQ(pdist(batch, metric).at(0), value);
    }
}

TEST(CountBatch64Kernels, RejectWhatTheCountBatchKernelsReject) {
    const auto pair = count_batch_pair(8, {{{1u}, {2u}}, {{2u}, {3u}}});

    EXPECT_THROW(pdist(pair.batch, Metric::Tversky(0.25, 0.75)), std::invalid_argument);
    EXPECT_THROW(pdist(pair.batch64, Metric::Tversky(0.25, 0.75)), std::invalid_argument);
    const std::vector<Metric> wrong_width = {
        Metric::Haversine(), Metric::Minkowski(3.0, {1.0, 1.0}),
        Metric::StandardizedEuclidean({1.0, 1.0}), Metric::Mahalanobis({1.0})};
    for (const auto& metric : wrong_width) {
        SCOPED_TRACE(static_cast<int>(metric.Name()));
        EXPECT_THROW(pdist(pair.batch, metric), std::invalid_argument);
        EXPECT_THROW(pdist(pair.batch64, metric), std::invalid_argument);
        EXPECT_THROW(cdist(pair.batch64, pair.batch64, metric), std::invalid_argument);
        EXPECT_THROW(compare(pair.fingerprints64[0], pair.batch64, metric), std::invalid_argument);
        EXPECT_THROW(compare(pair.fingerprints64[0], pair.fingerprints64[1], metric),
                     std::invalid_argument);
    }
}

TEST(CountBatch64Kernels, RejectMismatchedSpecs) {
    const auto narrow = count_batch_pair(8, {{{1u}, {2u}}});
    const auto wide = count_batch_pair(16, {{{1u}, {2u}}});

    EXPECT_THROW(compare(narrow.fingerprints64[0], wide.fingerprints64[0], Metric::Tanimoto()),
                 std::invalid_argument);
    EXPECT_THROW(compare(narrow.fingerprints64[0], wide.batch64, Metric::Tanimoto()),
                 std::invalid_argument);
    EXPECT_THROW(cdist(narrow.batch64, wide.batch64, Metric::Tanimoto()), std::invalid_argument);
}

TEST(CompareBatchTest, QueryToBatchMatchesScalarComparison) {
    const auto query = fingerprint_with_bits(128, {0, 1, 64});
    const auto first = fingerprint_with_bits(128, {0, 1, 64});
    const auto second = fingerprint_with_bits(128, {1, 2});
    const auto third = fingerprint_with_bits(128, {70});
    const auto batch = fingerprint::Batch::FromFingerprints({first, second, third});

    const auto values = compare(query, batch, Metric::Tanimoto());

    ASSERT_EQ(values.size(), batch.Size());
    EXPECT_DOUBLE_EQ(values[0], compare(query, first, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[1], compare(query, second, Metric::Tanimoto()));
    EXPECT_DOUBLE_EQ(values[2], compare(query, third, Metric::Tanimoto()));
}

TEST(CompareBatchTest, CDistReturnsRowMajorValues) {
    const auto a = fingerprint::Batch::FromFingerprints({
        fingerprint_with_bits(64, {0, 1}),
        fingerprint_with_bits(64, {2, 3}),
    });
    const auto b = fingerprint::Batch::FromFingerprints({
        fingerprint_with_bits(64, {0, 1}),
        fingerprint_with_bits(64, {3}),
        fingerprint_with_bits(64, {9}),
    });

    const auto values = cdist(a, b, Metric::Tanimoto());

    ASSERT_EQ(values.size(), 6u);
    EXPECT_DOUBLE_EQ(values[0], 1.0);
    EXPECT_DOUBLE_EQ(values[1], 0.0);
    EXPECT_DOUBLE_EQ(values[2], 0.0);
    EXPECT_DOUBLE_EQ(values[3], 0.0);
    EXPECT_DOUBLE_EQ(values[4], 0.5);
    EXPECT_DOUBLE_EQ(values[5], 0.0);
}

TEST(CompareBatchTest, PDistReturnsCondensedValues) {
    const auto batch = fingerprint::Batch::FromFingerprints({
        fingerprint_with_bits(64, {0, 1}),
        fingerprint_with_bits(64, {0}),
        fingerprint_with_bits(64, {2}),
    });

    const auto values = pdist(batch, Metric::Tanimoto());

    ASSERT_EQ(values.size(), 3u);
    EXPECT_DOUBLE_EQ(values[0], 0.5);
    EXPECT_DOUBLE_EQ(values[1], 0.0);
    EXPECT_DOUBLE_EQ(values[2], 0.0);
}

TEST(CompareBatchTest, PDistRejectsAsymmetricMetric) {
    const auto batch = fingerprint::Batch::FromFingerprints({
        fingerprint_with_bits(64, {0, 1}),
        fingerprint_with_bits(64, {0}),
    });

    EXPECT_THROW(pdist(batch, Metric::Tversky(0.9, 0.1)), std::invalid_argument);
}

TEST(CompareBatchTest, IntoFunctionsRejectIncorrectOutputLengths) {
    const auto query = fingerprint_with_bits(64, {0, 1});
    const auto batch = fingerprint::Batch::FromFingerprints({
        fingerprint_with_bits(64, {0, 1}),
        fingerprint_with_bits(64, {2}),
    });
    std::vector<double> output(1, 0.0);

    EXPECT_THROW(
        detail::compare_into(query, batch, Metric::Tanimoto(), output.data(), output.size()),
        std::invalid_argument);
    EXPECT_THROW(detail::cdist_into(batch, batch, Metric::Tanimoto(), output.data(), output.size()),
                 std::invalid_argument);
    EXPECT_THROW(detail::pdist_into(batch, Metric::Tanimoto(), nullptr, 0), std::invalid_argument);
}

TEST(CompareBatchTest, ThreadedPDistMatchesSingleThreadedOutput) {
    std::vector<fingerprint::Fingerprint> fingerprints;
    fingerprints.reserve(32);
    for (std::uint64_t i = 0; i < 32; ++i) {
        auto fp = fingerprint_with_bits(128, {i, (i * 7) % 128, (i * 13) % 128});
        fingerprints.push_back(fp);
    }
    const auto batch = fingerprint::Batch::FromFingerprints(fingerprints);

    KernelOptions single_thread;
    single_thread.num_threads = 1;
    single_thread.chunk_size = 3;
    KernelOptions multi_thread;
    multi_thread.num_threads = 4;
    multi_thread.chunk_size = 3;

    const auto expected = pdist(batch, Metric::Tanimoto(), single_thread);
    const auto actual = pdist(batch, Metric::Tanimoto(), multi_thread);

    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        EXPECT_DOUBLE_EQ(actual[i], expected[i]);
    }
}

TEST(CompareBatchTest, AddressHelpersWriteIntoCallerOwnedOutput) {
    const auto query = fingerprint_with_bits(64, {0, 1});
    const auto batch = fingerprint::Batch::FromFingerprints({
        fingerprint_with_bits(64, {0, 1}),
        fingerprint_with_bits(64, {0}),
    });
    std::vector<double> query_output(2, -1.0);
    std::vector<double> cdist_output(4, -1.0);
    std::vector<double> pdist_output(1, -1.0);

    detail::compare_into_address(
        query, batch, Metric::Tanimoto(),
        static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(query_output.data())),
        query_output.size());
    detail::cdist_into_address(
        batch, batch, Metric::Tanimoto(),
        static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(cdist_output.data())),
        cdist_output.size());
    detail::pdist_into_address(
        batch, Metric::Tanimoto(),
        static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(pdist_output.data())),
        pdist_output.size());

    EXPECT_DOUBLE_EQ(query_output[0], 1.0);
    EXPECT_DOUBLE_EQ(query_output[1], 0.5);
    EXPECT_DOUBLE_EQ(cdist_output[0], 1.0);
    EXPECT_DOUBLE_EQ(cdist_output[1], 0.5);
    EXPECT_DOUBLE_EQ(cdist_output[2], 0.5);
    EXPECT_DOUBLE_EQ(cdist_output[3], 1.0);
    EXPECT_DOUBLE_EQ(pdist_output[0], 0.5);
}

} // namespace vallis::chem::similarity::test
