#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "cluster/cluster_metrics.h"
#include "cluster/cluster_report_tuned.h"
#include "diversity_test_support.h"
#include "report_test_support.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/cluster/representative.h"
#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/storage.h"

using namespace vallis::chem::distance;
using namespace vallis::chem::cluster;
namespace cluster = vallis::chem::cluster;
using diversity_test::Condensed;
using diversity_test::Hashed;
using diversity_test::MakeStorage;
using diversity_test::Quantized;
using report_test::SameDouble;
using report_test::SameReport;

namespace {

constexpr std::size_t UNBOUNDED = std::numeric_limits<std::size_t>::max();

Result MakeResult(std::vector<Label> labels) {
    Clusters members = labels_to_clusters(labels);
    return {std::move(labels), std::move(members)};
}

// 24 samples with members interleaved: cluster 0 has 12 members (66 pairs),
// cluster 1 has 5 (10 pairs), cluster 2 has 3 (3 pairs), cluster 3 is a
// singleton, and 6, 15 and 22 are noise. Budgets 0, 1 and 5 push clusters 0
// and 1 (and the 79-pair global median) onto the radix route while cluster 2
// stays direct at budget 5.
std::vector<Label> MixedLabels() {
    return {0, 0, 1, 0, 2, 0, -1, 0, 0, 1, 0, 3, 0, 1, 0, -1, 0, 2, 0, 1, 0, 2, -1, 1};
}

// Hashed has no zeros; the shifted copy spans negative and positive values,
// which the radix key transform must order correctly.
std::vector<std::vector<double>> Fixtures(std::size_t n) {
    std::vector<double> shifted = Hashed(n);
    for (double& distance : shifted) {
        distance -= 0.5;
    }
    return {Hashed(n), shifted};
}

Report Tuned(const Result& result, const StorageBackend& storage, const ReportOptions& options,
             std::size_t budget) {
    cluster::detail::ReportTuning tuning;
    tuning.median_direct_budget = budget;
    return cluster::detail::cluster_report_tuned(result, storage, options, tuning);
}

constexpr std::array METHODS{
    RepresentativeMethod::MEDOID,
    RepresentativeMethod::MINIMAX,
    RepresentativeMethod::WEIGHTED_MEDOID,
};

} // namespace

TEST(ReportEngineTest, SmallMedianBudgetsMatchTheDirectRoute) {
    const Result result = MakeResult(MixedLabels());
    const std::size_t n = result.Labels().size();
    for (const std::vector<double>& condensed : Fixtures(n)) {
        const DenseStorage storage = MakeStorage(n, condensed);
        for (const RepresentativeMethod method : METHODS) {
            ReportOptions options;
            options.representative_method = method;
            options.compute_per_cluster_records = true;
            const Report direct = Tuned(result, storage, options, UNBOUNDED);
            EXPECT_TRUE(SameReport(direct, cluster::report(result, storage, options)));
            for (const std::size_t budget : {std::size_t{0}, std::size_t{1}, std::size_t{5}}) {
                EXPECT_TRUE(SameReport(direct, Tuned(result, storage, options, budget)))
                    << "method " << static_cast<int>(method) << " budget " << budget;
            }
        }
    }
}

TEST(ReportEngineTest, InlineSelectionMatchesRepresentative) {
    const Result result = MakeResult(MixedLabels());
    const std::size_t n = result.Labels().size();
    std::vector<std::vector<double>> fixtures = Fixtures(n);
    // Four distance levels give exact ties in both the means and the maxima.
    for (const unsigned seed : {1u, 2u, 3u}) {
        fixtures.push_back(Quantized(n, seed, 3));
    }
    for (const std::vector<double>& condensed : fixtures) {
        const DenseStorage storage = MakeStorage(n, condensed);
        for (const RepresentativeMethod method : METHODS) {
            ReportOptions options;
            options.representative_method = method;
            options.compute_per_cluster_records = true;
            const Report report = cluster::report(result, storage, options);
            ASSERT_EQ(report.records.size(), result.Members().size());
            for (std::size_t k = 0; k < result.Members().size(); ++k) {
                EXPECT_EQ(report.records[k].representative,
                          cluster::representative(result.Members()[k], storage, method))
                    << "method " << static_cast<int>(method) << " cluster " << k;
            }
        }
    }
}

TEST(ReportEngineTest, MedoidIndicesIgnoreTheConfiguredMethod) {
    const Result result = MakeResult(MixedLabels());
    const std::size_t n = result.Labels().size();
    for (const std::vector<double>& condensed : Fixtures(n)) {
        const DenseStorage storage = MakeStorage(n, condensed);
        ReportOptions medoid_options;
        ReportOptions minimax_options;
        minimax_options.representative_method = RepresentativeMethod::MINIMAX;
        const Report medoid = cluster::report(result, storage, medoid_options);
        const Report minimax = cluster::report(result, storage, minimax_options);
        EXPECT_TRUE(SameDouble(medoid.calinski_harabasz_medoid, minimax.calinski_harabasz_medoid));
        EXPECT_TRUE(SameDouble(medoid.davies_bouldin_medoid, minimax.davies_bouldin_medoid));
        EXPECT_TRUE(SameDouble(medoid.dunn_medoid_separation_medoid_spread,
                               minimax.dunn_medoid_separation_medoid_spread));
    }
}

TEST(ReportEngineTest, MediansEqualMedianDistanceOfTheIntraPairs) {
    const Result result = MakeResult(MixedLabels());
    const std::size_t n = result.Labels().size();
    const Clusters& members = result.Members();
    for (const std::vector<double>& condensed : Fixtures(n)) {
        const DenseStorage storage = MakeStorage(n, condensed);
        ReportOptions options;
        options.compute_per_cluster_records = true;
        for (const std::size_t budget : {std::size_t{0}, UNBOUNDED}) {
            const Report report = Tuned(result, storage, options, budget);
            std::vector<double> all;
            for (std::size_t k = 0; k < members.size(); ++k) {
                std::vector<double> mine;
                for (std::size_t i = 0; i < members[k].size(); ++i) {
                    for (std::size_t j = i + 1; j < members[k].size(); ++j) {
                        mine.push_back(storage.Get(members[k][i], members[k][j]));
                    }
                }
                all.insert(all.end(), mine.begin(), mine.end());
                if (mine.empty()) {
                    EXPECT_TRUE(std::isnan(report.records[k].median_intra_distance));
                } else {
                    EXPECT_EQ(report.records[k].median_intra_distance,
                              cluster::detail::median_distance(mine))
                        << "cluster " << k << " budget " << budget;
                }
            }
            EXPECT_EQ(report.median_intra_distance, cluster::detail::median_distance(all))
                << "budget " << budget;
        }
    }
}

TEST(ReportEngineTest, ZeroMedianIsPositiveZero) {
    const Result result = MakeResult({0, 0, 0, 1, 1});
    const DenseStorage storage = MakeStorage(5, Condensed(5, [](std::size_t i, std::size_t j) {
                                                 return (i < 3) == (j < 3) ? -0.0 : 1.0;
                                             }));
    ReportOptions options;
    options.compute_per_cluster_records = true;
    for (const std::size_t budget : {std::size_t{0}, UNBOUNDED}) {
        const Report report = Tuned(result, storage, options, budget);
        EXPECT_EQ(report.median_intra_distance, 0.0);
        EXPECT_FALSE(std::signbit(report.median_intra_distance)) << "budget " << budget;
        EXPECT_FALSE(std::signbit(report.records[0].median_intra_distance));
        EXPECT_FALSE(std::signbit(report.records[1].median_intra_distance));
    }
}

TEST(ReportEngineTest, PairRankUsesEveryPairAtAnyBudget) {
    const Result result = MakeResult(MixedLabels());
    const std::size_t n = result.Labels().size();
    const DenseStorage storage = MakeStorage(n, Hashed(n));
    ReportOptions options;
    options.compute_pair_rank_indices = true;
    options.compute_per_cluster_records = true;
    const Report direct = Tuned(result, storage, options, UNBOUNDED);
    const Report tight = Tuned(result, storage, options, 0);
    EXPECT_TRUE(SameReport(direct, tight));
    EXPECT_TRUE(std::isfinite(tight.c_index));
}
