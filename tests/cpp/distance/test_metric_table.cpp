#include <gtest/gtest.h>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include "distance/metric_table.h"
#include "vallis/chem/distance/error.h"

using namespace vallis::chem::distance;
namespace similarity = vallis::chem::similarity;

// The 17 metrics as oecluster's fingerprint library reported them, unchanged in
// the similarity module. These rows are the oracle: if a
// metric changes a capability, this test must fail loudly rather than let the gate
// silently start admitting or refusing different matrices.
TEST(MetricTableTest, FingerprintCapabilityTableIsUnchanged) {
    const std::vector<double> variances{1.0, 2.0, 3.0};
    const std::vector<double> inverse_covariance{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};

    struct Row {
        const char* label;
        similarity::Metric metric;
        bool zero_self;
        bool triangle;
    };

    const std::vector<Row> rows{
        {"jaccard", similarity::Metric::Jaccard(), true, true},
        {"tanimoto", similarity::Metric::Tanimoto(), false, false},
        {"dice", similarity::Metric::Dice(), true, false},
        {"manhattan", similarity::Metric::Manhattan(), true, true},
        {"euclidean", similarity::Metric::Euclidean(), true, true},
        {"bray_curtis", similarity::Metric::BrayCurtis(), true, false},
        {"canberra", similarity::Metric::Canberra(), true, true},
        {"hamming", similarity::Metric::Hamming(), true, true},
        {"sokal_sneath", similarity::Metric::SokalSneath(), true, true},
        {"matching", similarity::Metric::Matching(), true, true},
        {"rogers_tanimoto", similarity::Metric::RogersTanimoto(), true, true},
        {"russell_rao", similarity::Metric::RussellRao(), false, true},
        {"kulsinski", similarity::Metric::Kulsinski(), false, true},
        {"sokal_michener", similarity::Metric::SokalMichener(), true, true},
        {"seuclidean", similarity::Metric::StandardizedEuclidean(variances), true, true},
        {"mahalanobis", similarity::Metric::Mahalanobis(inverse_covariance), true, true},
        {"chebyshev", similarity::Metric::Chebyshev(), true, true},
    };

    ASSERT_EQ(rows.size(), 17u);
    for (const Row& row : rows) {
        EXPECT_EQ(row.metric.HasZeroSelfDistance(), row.zero_self) << row.label;
        EXPECT_EQ(row.metric.SatisfiesTriangleInequality(), row.triangle) << row.label;
    }
}

TEST(MetricTableTest, DefaultFingerprintPathResolvesToJaccard) {
    MetricParams params;
    const similarity::Metric metric =
        resolve_metric("tanimoto", false, params, MetricSurface::Fingerprint);
    EXPECT_EQ(metric.Name(), similarity::MetricName::JACCARD);
    EXPECT_TRUE(metric.HasZeroSelfDistance());
    EXPECT_TRUE(metric.SatisfiesTriangleInequality());
}

TEST(MetricTableTest, TanimotoSimilarityResolvesToTanimoto) {
    MetricParams params;
    const similarity::Metric metric =
        resolve_metric("tanimoto", true, params, MetricSurface::Fingerprint);
    EXPECT_EQ(metric.Name(), similarity::MetricName::TANIMOTO);
}

// Only ASCII case is folded. Camel case such as "BrayCurtis" is not a
// supported spelling and resolves as an unknown metric.
TEST(MetricTableTest, UpperCaseSnakeNameIsAccepted) {
    MetricParams params;
    EXPECT_EQ(resolve_metric("BRAY_CURTIS", false, params, MetricSurface::Fingerprint).Name(),
              similarity::MetricName::BRAY_CURTIS);
}

TEST(MetricTableTest, EuclideanIsNowSupportedOnFingerprints) {
    MetricParams params;
    EXPECT_NO_THROW(resolve_metric("euclidean", false, params, MetricSurface::Fingerprint));
}

TEST(MetricTableTest, EveryTableRowResolvesToItsOwnMetric) {
    // One shared params object with every field populated to a valid value, so a
    // single params satisfies all 28 rows.
    MetricParams params;
    params.p = 2.0;
    params.tversky_alpha = 0.5;
    params.tversky_beta = 0.5;
    params.variances = {1.0, 2.0};
    params.inverse_covariance = {1.0, 0.0, 0.0, 1.0};

    struct Row {
        const char* name;
        MetricSurface surface;
        bool similarity;
        similarity::MetricName expected;
    };

    const std::vector<Row> rows{
        // Fingerprint surface, similarity=false (16 rows). tversky is absent:
        // it is similarity-only, and TverskyHasNoDistanceForm covers its refusal.
        {"jaccard", MetricSurface::Fingerprint, false, similarity::MetricName::JACCARD},
        {"tanimoto", MetricSurface::Fingerprint, false, similarity::MetricName::JACCARD},
        {"dice", MetricSurface::Fingerprint, false, similarity::MetricName::DICE},
        {"sokal_sneath", MetricSurface::Fingerprint, false, similarity::MetricName::SOKAL_SNEATH},
        {"matching", MetricSurface::Fingerprint, false, similarity::MetricName::MATCHING},
        {"rogers_tanimoto", MetricSurface::Fingerprint, false,
         similarity::MetricName::ROGERS_TANIMOTO},
        {"russell_rao", MetricSurface::Fingerprint, false, similarity::MetricName::RUSSELL_RAO},
        {"kulsinski", MetricSurface::Fingerprint, false, similarity::MetricName::KULSINSKI},
        {"sokal_michener", MetricSurface::Fingerprint, false,
         similarity::MetricName::SOKAL_MICHENER},
        {"euclidean", MetricSurface::Fingerprint, false, similarity::MetricName::EUCLIDEAN},
        {"manhattan", MetricSurface::Fingerprint, false, similarity::MetricName::MANHATTAN},
        {"chebyshev", MetricSurface::Fingerprint, false, similarity::MetricName::CHEBYSHEV},
        {"hamming", MetricSurface::Fingerprint, false, similarity::MetricName::HAMMING},
        {"canberra", MetricSurface::Fingerprint, false, similarity::MetricName::CANBERRA},
        {"bray_curtis", MetricSurface::Fingerprint, false, similarity::MetricName::BRAY_CURTIS},
        {"minkowski", MetricSurface::Fingerprint, false, similarity::MetricName::MINKOWSKI},
        // Fingerprint surface, similarity=true (2 rows)
        {"tanimoto", MetricSurface::Fingerprint, true, similarity::MetricName::TANIMOTO},
        {"tversky", MetricSurface::Fingerprint, true, similarity::MetricName::TVERSKY},
        // Descriptor surface, similarity=false (10 rows)
        {"euclidean", MetricSurface::Descriptor, false, similarity::MetricName::EUCLIDEAN},
        {"manhattan", MetricSurface::Descriptor, false, similarity::MetricName::MANHATTAN},
        {"chebyshev", MetricSurface::Descriptor, false, similarity::MetricName::CHEBYSHEV},
        {"hamming", MetricSurface::Descriptor, false, similarity::MetricName::HAMMING},
        {"canberra", MetricSurface::Descriptor, false, similarity::MetricName::CANBERRA},
        {"bray_curtis", MetricSurface::Descriptor, false, similarity::MetricName::BRAY_CURTIS},
        {"minkowski", MetricSurface::Descriptor, false, similarity::MetricName::MINKOWSKI},
        {"standardized_euclidean", MetricSurface::Descriptor, false,
         similarity::MetricName::STANDARDIZED_EUCLIDEAN},
        {"seuclidean", MetricSurface::Descriptor, false,
         similarity::MetricName::STANDARDIZED_EUCLIDEAN},
        {"mahalanobis", MetricSurface::Descriptor, false, similarity::MetricName::MAHALANOBIS},
    };

    ASSERT_EQ(rows.size(), 28u);
    for (const Row& row : rows) {
        SCOPED_TRACE(std::string(row.name) + " on " +
                     (row.surface == MetricSurface::Fingerprint ? "Fingerprint" : "Descriptor"));
        const similarity::Metric metric =
            resolve_metric(row.name, row.similarity, params, row.surface);
        EXPECT_EQ(metric.Name(), row.expected);
    }
}

TEST(MetricTableTest, MinkowskiUsesTheSuppliedExponent) {
    MetricParams params;
    params.p = 0.5;
    const similarity::Metric metric =
        resolve_metric("minkowski", false, params, MetricSurface::Descriptor);
    EXPECT_EQ(metric.Name(), similarity::MetricName::MINKOWSKI);
    EXPECT_DOUBLE_EQ(metric.P(), 0.5);
    EXPECT_FALSE(metric.SatisfiesTriangleInequality());
}

TEST(MetricTableTest, MinkowskiAboveOneSatisfiesTheTriangleInequality) {
    MetricParams params;
    params.p = 3.0;
    const similarity::Metric metric =
        resolve_metric("minkowski", false, params, MetricSurface::Descriptor);
    EXPECT_DOUBLE_EQ(metric.P(), 3.0);
    EXPECT_TRUE(metric.SatisfiesTriangleInequality());
}

TEST(MetricTableTest, MinkowskiRejectsNonPositiveOrNaNExponent) {
    const std::vector<double> invalid_exponents{
        0.0,
        -1.0,
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
    };

    for (double p : invalid_exponents) {
        SCOPED_TRACE(p);
        MetricParams params;
        params.p = p;
        EXPECT_THROW(resolve_metric("minkowski", false, params, MetricSurface::Descriptor),
                     ComparisonError);
    }
}

TEST(MetricTableTest, TverskyIsNotAMetricSpace) {
    MetricParams params;
    params.tversky_alpha = 0.3;
    params.tversky_beta = 0.7;
    const similarity::Metric metric =
        resolve_metric("tversky", true, params, MetricSurface::Fingerprint);
    EXPECT_EQ(metric.Name(), similarity::MetricName::TVERSKY);
    EXPECT_FALSE(metric.HasZeroSelfDistance());
    // Tversky is asymmetric. Swapping the weights changes which side of the
    // comparison is penalised while leaving every capability flag identical,
    // so the flags alone cannot pin the forwarding.
    EXPECT_DOUBLE_EQ(metric.Alpha(), 0.3);
    EXPECT_DOUBLE_EQ(metric.Beta(), 0.7);
}

TEST(MetricTableTest, TverskyRejectsWeightsOutsideTheUnitInterval) {
    const std::vector<std::pair<double, double>> rejected{
        {-1.0, 0.5},
        {0.5, -1.0},
        {1.5, 0.5},
        {0.5, 42.0},
        {std::numeric_limits<double>::quiet_NaN(), 0.5},
        {0.5, std::numeric_limits<double>::quiet_NaN()},
    };

    for (const auto& weights : rejected) {
        MetricParams params;
        params.tversky_alpha = weights.first;
        params.tversky_beta = weights.second;
        EXPECT_THROW(resolve_metric("tversky", true, params, MetricSurface::Fingerprint),
                     ComparisonError)
            << "alpha=" << weights.first << " beta=" << weights.second;
    }

    // The bounds are closed, so both endpoints must still resolve.
    MetricParams bounds;
    bounds.tversky_alpha = 0.0;
    bounds.tversky_beta = 1.0;
    EXPECT_NO_THROW(resolve_metric("tversky", true, bounds, MetricSurface::Fingerprint));
}

TEST(MetricTableTest, SeuclideanIsAnAliasOfStandardizedEuclidean) {
    MetricParams params;
    params.variances = {1.0, 2.0};
    const similarity::Metric alias =
        resolve_metric("seuclidean", false, params, MetricSurface::Descriptor);
    const similarity::Metric canonical =
        resolve_metric("standardized_euclidean", false, params, MetricSurface::Descriptor);
    EXPECT_EQ(alias.Name(), canonical.Name());
    // Name() is StandardizedEuclidean whatever was forwarded, so the variances
    // are the only thing that actually pins the alias to the same construction.
    EXPECT_EQ(alias.Variances(), params.variances);
    EXPECT_EQ(canonical.Variances(), params.variances);
}

TEST(MetricTableTest, MahalanobisForwardsTheInverseCovariance) {
    // variances is deliberately populated and different: the mahalanobis row
    // sits directly beneath two rows that forward params.variances, and
    // forwarding the wrong member is otherwise invisible.
    MetricParams params;
    params.variances = {9.0, 9.0};
    params.inverse_covariance = {1.0, 0.0, 0.0, 1.0};
    const similarity::Metric metric =
        resolve_metric("mahalanobis", false, params, MetricSurface::Descriptor);
    EXPECT_EQ(metric.Name(), similarity::MetricName::MAHALANOBIS);
    EXPECT_EQ(metric.InverseCovariance(), params.inverse_covariance);
    EXPECT_TRUE(metric.Variances().empty());
}

TEST(MetricTableTest, DescriptorMetricOnFingerprintSurfaceIsRejected) {
    MetricParams params;
    params.variances = {1.0};
    try {
        resolve_metric("mahalanobis", false, params, MetricSurface::Fingerprint);
        FAIL() << "expected ComparisonError";
    } catch (const ComparisonError& error) {
        EXPECT_NE(std::string(error.what()).find("comparison=\"descriptor\""), std::string::npos);
    }
}

TEST(MetricTableTest, BitSetMetricOnDescriptorSurfaceIsRejected) {
    MetricParams params;
    try {
        resolve_metric("jaccard", false, params, MetricSurface::Descriptor);
        FAIL() << "expected ComparisonError";
    } catch (const ComparisonError& error) {
        EXPECT_NE(std::string(error.what()).find("comparison=\"fingerprint\""), std::string::npos);
    }
}

TEST(MetricTableTest, SimilarityOnAMetricWithoutASimilarityFormIsRejected) {
    MetricParams params;
    try {
        resolve_metric("dice", true, params, MetricSurface::Fingerprint);
        FAIL() << "expected ComparisonError";
    } catch (const ComparisonError& error) {
        const std::string message(error.what());
        // Both special metrics are named, and each with what it actually
        // supports. Naming them as a pair -- "only 'tanimoto' and 'tversky'
        // support similarity=True" -- reads as an invitation to try tversky
        // either way, which is the one thing tversky does not allow.
        EXPECT_NE(message.find("similarity=False"), std::string::npos) << message;
        EXPECT_NE(message.find("'tanimoto', which has both forms"), std::string::npos) << message;
        EXPECT_NE(message.find("'tversky' has a similarity form only"), std::string::npos)
            << message;
    }
}

TEST(MetricTableTest, TverskyHasNoDistanceForm) {
    // The mirror of the rule above. Before this, similarity=False resolved to
    // the same similarity::Metric as similarity=True and the flag vanished: the
    // matrix was a similarity either way, and only the stamp knew.
    MetricParams params;
    try {
        resolve_metric("tversky", false, params, MetricSurface::Fingerprint);
        FAIL() << "expected ComparisonError";
    } catch (const ComparisonError& error) {
        const std::string message(error.what());
        EXPECT_NE(message.find("no distance form"), std::string::npos) << message;
        EXPECT_NE(message.find("similarity=True"), std::string::npos) << message;
    }

    // The form check precedes the weight check, so an invalid alpha does not
    // change which refusal a distance request gets.
    MetricParams bad_weights;
    bad_weights.tversky_alpha = 42.0;
    try {
        resolve_metric("tversky", false, bad_weights, MetricSurface::Fingerprint);
        FAIL() << "expected ComparisonError";
    } catch (const ComparisonError& error) {
        EXPECT_NE(std::string(error.what()).find("no distance form"), std::string::npos);
    }

    EXPECT_NO_THROW(resolve_metric("tversky", true, params, MetricSurface::Fingerprint));
}

TEST(MetricTableTest, HaversineIsRejectedWithItsOwnRationale) {
    MetricParams params;
    for (MetricSurface surface : {MetricSurface::Fingerprint, MetricSurface::Descriptor}) {
        try {
            resolve_metric("haversine", false, params, surface);
            FAIL() << "expected ComparisonError";
        } catch (const ComparisonError& error) {
            EXPECT_NE(std::string(error.what()).find("latitude"), std::string::npos);
        }
    }
}

TEST(MetricTableTest, UnknownMetricListsTheSupportedNames) {
    MetricParams params;
    try {
        resolve_metric("cosine", false, params, MetricSurface::Fingerprint);
        FAIL() << "expected ComparisonError";
    } catch (const ComparisonError& error) {
        const std::string message(error.what());
        EXPECT_NE(message.find("cosine"), std::string::npos);
        EXPECT_NE(message.find(supported_metric_names(MetricSurface::Fingerprint)),
                  std::string::npos);
    }
}

// Pinned in full rather than by sampled needles. A single flipped surface flag
// routes a metric to a similarity path that refuses it with a bare
// std::invalid_argument, bypassing this layer's ComparisonError contract. A
// later task adding a metric is expected to update this expectation
// deliberately.
TEST(MetricTableTest, SupportedNamesAreTheFullPerSurfaceAcceptSets) {
    EXPECT_EQ(supported_metric_names(MetricSurface::Fingerprint),
              "jaccard, tanimoto, dice, sokal_sneath, matching, rogers_tanimoto, russell_rao, "
              "kulsinski, sokal_michener, euclidean, manhattan, chebyshev, hamming, canberra, "
              "bray_curtis, minkowski, tversky");
    EXPECT_EQ(supported_metric_names(MetricSurface::Descriptor),
              "euclidean, manhattan, chebyshev, hamming, canberra, bray_curtis, minkowski, "
              "standardized_euclidean, seuclidean, mahalanobis");
}
