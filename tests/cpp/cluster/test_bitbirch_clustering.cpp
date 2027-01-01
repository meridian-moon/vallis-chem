#include <bit>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "cluster/bitbirch_tree.h"
#include "vallis/chem/cluster/bitbirch.h"
#include "vallis/chem/cluster/isim_report.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/distance/storage.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/fingerprint.h"

namespace vallis::chem::cluster::detail {
std::size_t partition_count(std::size_t n);
} // namespace vallis::chem::cluster::detail

namespace cluster = vallis::chem::cluster;
namespace distance = vallis::chem::distance;
namespace fingerprint = vallis::chem::fingerprint;

namespace {

fingerprint::Fingerprint make_fp(const std::size_t size_bits,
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

fingerprint::Batch make_batch(std::initializer_list<fingerprint::Fingerprint> fps) {
    return fingerprint::Batch::FromFingerprints(std::vector<fingerprint::Fingerprint>(fps));
}

fingerprint::Batch make_random_batch(const std::size_t rows, const std::size_t bits) {
    std::vector<fingerprint::Fingerprint> fps;
    fps.reserve(rows);
    uint64_t state = 88172645463325252ull; // fixed seed, xorshift64
    auto next = [&state]() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        return state;
    };
    for (std::size_t i = 0; i < rows; ++i) {
        fingerprint::Spec spec;
        spec.size_bits = bits;
        spec.value_type = fingerprint::ValueType::BINARY;
        spec.source_name = "test";
        fingerprint::Fingerprint fp(spec);
        for (std::size_t b = 0; b < bits; ++b) {
            if ((next() & 7u) == 0u) fp.SetBit(b); // ~12.5% density
        }
        fp.SetBit(i % bits); // guarantee at least one bit
        fps.push_back(fp);
    }
    return fingerprint::Batch::FromFingerprints(fps);
}

distance::DenseStorage tanimoto_storage(const fingerprint::Batch& batch) {
    const std::size_t n = batch.Size();
    const std::size_t words = batch.WordsPerFingerprint();
    distance::DenseStorage storage(n);
    for (std::size_t i = 0; i < n; ++i) {
        const uint64_t* wi = batch.RowWords(i);
        const uint32_t pi = batch.PopCount(i);
        for (std::size_t j = i + 1; j < n; ++j) {
            const uint64_t* wj = batch.RowWords(j);
            uint32_t inter = 0;
            for (std::size_t w = 0; w < words; ++w) {
                inter += static_cast<uint32_t>(std::popcount(wi[w] & wj[w]));
            }
            const uint32_t uni = pi + batch.PopCount(j) - inter;
            const double sim =
                uni == 0u ? 1.0 : static_cast<double>(inter) / static_cast<double>(uni);
            storage.Set(i, j, 1.0 - sim);
        }
    }
    return storage;
}

} // namespace

TEST(BitBirchClusteringTest, ClustersDuplicateBlocksWithDiameterCriterion) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
        make_fp(4, {2, 3}),
    });
    cluster::BitBirchOptions options;
    options.threshold = 0.75;
    options.branching_factor = 2;
    options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;

    const auto result = cluster::bitbirch(batch, options);

    EXPECT_EQ(result.Labels(), (std::vector<cluster::Label>{0, 0, 1, 1}));
    ASSERT_EQ(result.Members().size(), 2u);
    EXPECT_EQ(result.Members()[0], (cluster::Cluster{0, 1}));
    EXPECT_EQ(result.Members()[1], (cluster::Cluster{2, 3}));
    EXPECT_EQ(result.ClusterSizes(), (std::vector<std::size_t>{2, 2}));
    ASSERT_EQ(result.Centroids().Size(), 2u);
    EXPECT_EQ(result.Centroids().PopCount(0), 2u);
    EXPECT_EQ(result.Centroids().PopCount(1), 2u);
}

TEST(BitBirchClusteringTest, PreservesReferenceSplitTieOrdering) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
        make_fp(4, {2, 3}),
        make_fp(4, {0, 2}),
        make_fp(4, {0, 2}),
    });
    cluster::BitBirchOptions options;
    options.threshold = 0.75;
    options.branching_factor = 2;
    options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;

    const auto result = cluster::bitbirch(batch, options);

    ASSERT_EQ(result.Members().size(), 4u);
    EXPECT_EQ(result.Members()[0], (cluster::Cluster{0, 1}));
    EXPECT_EQ(result.Members()[1], (cluster::Cluster{2, 3}));
    EXPECT_EQ(result.Members()[2], (cluster::Cluster{5}));
    EXPECT_EQ(result.Members()[3], (cluster::Cluster{4}));
    EXPECT_EQ(result.Labels(), (std::vector<cluster::Label>{0, 0, 1, 1, 3, 2}));
}

TEST(BitBirchClusteringTest, RejectsInvalidOptions) {
    const auto batch = make_batch({make_fp(4, {0})});
    cluster::BitBirchOptions options;

    options.threshold = -0.1;
    EXPECT_THROW(cluster::bitbirch(batch, options), std::invalid_argument);

    options.threshold = 0.65;
    options.branching_factor = 0;
    EXPECT_THROW(cluster::bitbirch(batch, options), std::invalid_argument);

    options.branching_factor = 1;
    options.tolerance = -0.1;
    EXPECT_THROW(cluster::bitbirch(batch, options), std::invalid_argument);
}

TEST(BitBirchClusteringTest, RefinePruneRequiresParentPointers) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
    });
    cluster::BitBirchRefinementOptions options;
    options.fit_options.singly = true;
    options.redistribute_largest_cluster = true;

    EXPECT_THROW(cluster::bitbirch_refine(batch, options), std::invalid_argument);
}

TEST(BitBirchClusteringTest, RefinePruneRedistributesLargestCluster) {
    const auto batch = make_batch({
        make_fp(8, {2, 4}),
        make_fp(8, {1, 4, 6}),
        make_fp(8, {0, 2, 3, 5}),
        make_fp(8, {3, 4, 7}),
        make_fp(8, {4, 7}),
        make_fp(8, {3}),
        make_fp(8, {0, 4, 6, 7}),
        make_fp(8, {4, 5}),
        make_fp(8, {1, 2, 6}),
        make_fp(8, {3}),
        make_fp(8, {1, 3, 5, 7}),
        make_fp(8, {1, 3, 5, 6}),
    });
    cluster::BitBirchRefinementOptions options;
    options.fit_options.threshold = 0.65;
    options.fit_options.branching_factor = 2;
    options.fit_options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;
    options.fit_options.singly = false;
    options.redistribute_largest_cluster = true;

    const auto result = cluster::bitbirch_refine(batch, options);

    EXPECT_EQ(result.Labels().size(), 12u);
    for (const cluster::Label label : result.Labels()) {
        EXPECT_GE(label, 0);
    }
    std::size_t assigned = 0;
    for (const auto& cluster : result.Members()) {
        assigned += cluster.size();
    }
    EXPECT_EQ(assigned, 12u);
}

// The reference implementation reports the leaf subcluster prune emptied as a
// fifth, empty cluster; dropping it is a deliberate divergence. The member
// lists are sorted size-descending, so the empty one is trailing and dropping
// it moves no label, which the labels below pin.
TEST(BitBirchClusteringTest, RefinePruneDropsTheSubclusterItEmptied) {
    const auto batch = make_batch({
        make_fp(3, {0, 1, 2}),
        make_fp(3, {1, 2}),
        make_fp(3, {0}),
        make_fp(3, {0, 1}),
    });
    cluster::BitBirchRefinementOptions options;
    options.fit_options.threshold = 0.8;
    options.fit_options.branching_factor = 2;
    options.fit_options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;
    options.fit_options.singly = false;
    options.redistribute_largest_cluster = true;

    const auto result = cluster::bitbirch_refine(batch, options);

    EXPECT_EQ(result.Labels(), (std::vector<cluster::Label>{2, 1, 0, 3}));
    ASSERT_EQ(result.Members().size(), 4u);
    EXPECT_EQ(result.Members()[0], (cluster::Cluster{2}));
    EXPECT_EQ(result.Members()[1], (cluster::Cluster{1}));
    EXPECT_EQ(result.Members()[2], (cluster::Cluster{0}));
    EXPECT_EQ(result.Members()[3], (cluster::Cluster{3}));
    EXPECT_EQ(result.ClusterSizes(), (std::vector<std::size_t>{1, 1, 1, 1}));
    EXPECT_EQ(result.Centroids().Size(), 4u);
}

TEST(BitBirchFastTest, PartitionCountIsDeterministicInNAlone) {
    using cluster::detail::partition_count;
    EXPECT_EQ(partition_count(0u), 1u);
    EXPECT_EQ(partition_count(1u), 1u);
    EXPECT_EQ(partition_count(2048u), 1u); // at target -> single partition
    EXPECT_EQ(partition_count(2049u), 2u); // just over target -> two
    EXPECT_EQ(partition_count(4096u), 2u);
    EXPECT_EQ(partition_count(4097u), 3u);
    // Capped at BITBIRCH_FAST_MAX_CHUNKS (64).
    EXPECT_EQ(partition_count(std::size_t{64} * 2048u * 4u), 64u);
}

TEST(BitBirchFastTest, FitRangeOverFullRangeMatchesFitAll) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
        make_fp(4, {2, 3}),
    });
    cluster::BitBirchOptions options;
    options.threshold = 0.75;
    options.branching_factor = 2;
    options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;

    cluster::detail::BitBirchTree tree_all(options);
    tree_all.Fit(batch);
    const auto result_all = tree_all.Result(batch.Spec(), batch.Size());

    cluster::detail::BitBirchTree tree_range(options);
    tree_range.Fit(batch, 0, batch.Size());
    const auto result_range = tree_range.Result(batch.Spec(), batch.Size());

    EXPECT_EQ(result_all.Labels(), result_range.Labels());
    EXPECT_EQ(result_all.Members(), result_range.Members());
}

TEST(BitBirchFastTest, BuildFastTreeSinglePartitionMatchesStrict) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
        make_fp(4, {2, 3}),
        make_fp(4, {0, 2}),
        make_fp(4, {0, 2}),
    });
    cluster::BitBirchOptions options;
    options.threshold = 0.75;
    options.branching_factor = 2;
    options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;

    cluster::detail::BitBirchTree strict_tree(options);
    strict_tree.Fit(batch);
    const auto strict = strict_tree.Result(batch.Spec(), batch.Size());

    cluster::detail::BitBirchTree fast_tree(options);
    cluster::detail::BitBirchTree::BuildFastTree(batch, options, fast_tree);
    const auto fast = fast_tree.Result(batch.Spec(), batch.Size());

    EXPECT_EQ(strict.Labels(), fast.Labels());
    EXPECT_EQ(strict.Members(), fast.Members());
    EXPECT_EQ(strict.ClusterSizes(), fast.ClusterSizes());
}

TEST(BitBirchFastTest, FastResultIsDeterministicAcrossThreadCounts) {
    const auto batch = make_random_batch(5000, 64);

    cluster::BitBirchOptions base;
    base.threshold = 0.5;
    base.branching_factor = 50;
    base.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;

    auto run = [&](std::size_t threads) {
        cluster::BitBirchOptions opts = base;
        opts.num_threads = threads;
        cluster::detail::BitBirchTree tree(opts);
        cluster::detail::BitBirchTree::BuildFastTree(batch, opts, tree);
        return tree.Result(batch.Spec(), batch.Size());
    };

    const auto r1 = run(1);
    for (const std::size_t threads : {std::size_t{2}, std::size_t{4}, std::size_t{0}}) {
        const auto r = run(threads);
        EXPECT_EQ(r1.Labels(), r.Labels()) << "threads=" << threads;
        EXPECT_EQ(r1.Members(), r.Members()) << "threads=" << threads;
    }
}

TEST(BitBirchFastTest, BitBirchClusterFastSmallNMatchesStrict) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
        make_fp(4, {2, 3}),
    });
    cluster::BitBirchOptions strict_opts;
    strict_opts.threshold = 0.75;
    strict_opts.branching_factor = 2;
    strict_opts.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;
    strict_opts.mode = cluster::BitBirchMode::STRICT_PARITY;

    cluster::BitBirchOptions fast_opts = strict_opts;
    fast_opts.mode = cluster::BitBirchMode::FAST;

    const auto strict = cluster::bitbirch(batch, strict_opts);
    const auto fast = cluster::bitbirch(batch, fast_opts);

    EXPECT_EQ(strict.Labels(), fast.Labels());
    EXPECT_EQ(strict.Members(), fast.Members());
}

TEST(BitBirchFastTest, BitBirchClusterFastRoutesThroughEngine) {
    const auto batch = make_random_batch(5000, 64);
    cluster::BitBirchOptions opts;
    opts.threshold = 0.5;
    opts.branching_factor = 50;
    opts.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;
    opts.mode = cluster::BitBirchMode::FAST;

    const auto via_api = cluster::bitbirch(batch, opts);

    cluster::detail::BitBirchTree tree(opts);
    cluster::detail::BitBirchTree::BuildFastTree(batch, opts, tree);
    const auto via_engine = tree.Result(batch.Spec(), batch.Size());

    EXPECT_EQ(via_api.Labels(), via_engine.Labels());
    EXPECT_EQ(via_api.Members(), via_engine.Members());
}

TEST(BitBirchFastTest, BitBirchClusterFastQualityEquivalentToStrict) {
    const auto batch = make_random_batch(3000, 64); // > chunk target -> P >= 2
    const auto storage = tanimoto_storage(batch);

    cluster::BitBirchOptions strict_opts;
    strict_opts.threshold = 0.5;
    strict_opts.branching_factor = 50;
    strict_opts.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;
    cluster::BitBirchOptions fast_opts = strict_opts;
    fast_opts.mode = cluster::BitBirchMode::FAST;

    const auto strict = cluster::bitbirch(batch, strict_opts);
    const auto fast = cluster::bitbirch(batch, fast_opts);

    const auto rs = cluster::report(strict, storage, cluster::ReportOptions());
    const auto rf = cluster::report(fast, storage, cluster::ReportOptions());

    // Non-degenerate in both modes.
    ASSERT_GE(rs.num_clusters, 2u);
    ASSERT_GE(rf.num_clusters, 2u);
    ASSERT_FALSE(std::isnan(rs.silhouette));
    ASSERT_FALSE(std::isnan(rf.silhouette));

    // Fast must be quality-equivalent: tighter-or-equal intra distance and
    // not-much-lower silhouette, cluster count within 15%. Tolerances mirror
    // the Python FAST_QUALITY_TOL constants; keep the two in sync.
    EXPECT_LE(rf.mean_intra_distance, rs.mean_intra_distance + 0.05);
    EXPECT_GE(rf.silhouette, rs.silhouette - 0.05);
    EXPECT_LE(std::abs(static_cast<double>(rf.num_clusters) - static_cast<double>(rs.num_clusters)),
              0.15 * static_cast<double>(rs.num_clusters));
}

TEST(BitBirchFastTest, ReclusterFastSmallNMatchesStrict) {
    const auto batch = make_batch({
        make_fp(4, {0, 1}),
        make_fp(4, {0, 1}),
        make_fp(4, {2, 3}),
        make_fp(4, {2, 3}),
        make_fp(4, {0, 2}),
        make_fp(4, {0, 2}),
    });
    cluster::BitBirchReclusteringOptions strict_opts;
    strict_opts.initial_threshold = 0.5;
    strict_opts.second_threshold = 0.5;
    strict_opts.branching_factor = 2;
    strict_opts.mode = cluster::BitBirchMode::STRICT_PARITY;

    cluster::BitBirchReclusteringOptions fast_opts = strict_opts;
    fast_opts.mode = cluster::BitBirchMode::FAST;

    const auto strict = cluster::bitbirch_recluster(batch, strict_opts);
    const auto fast = cluster::bitbirch_recluster(batch, fast_opts);

    EXPECT_EQ(strict.Labels(), fast.Labels());
    EXPECT_EQ(strict.Members(), fast.Members());
}

TEST(BitBirchFastTest, ReclusterFastDeterministicAcrossThreadCounts) {
    const auto batch = make_random_batch(5000, 64);
    cluster::BitBirchReclusteringOptions opts;
    opts.initial_threshold = 0.5;
    opts.second_threshold = 0.5;
    opts.branching_factor = 50;
    opts.mode = cluster::BitBirchMode::FAST;

    auto run = [&](std::size_t threads) {
        auto o = opts;
        o.num_threads = threads;
        return cluster::bitbirch_recluster(batch, o);
    };
    const auto r1 = run(1);
    for (const std::size_t threads : {std::size_t{2}, std::size_t{4}, std::size_t{0}}) {
        const auto r = run(threads);
        EXPECT_EQ(r1.Labels(), r.Labels()) << "threads=" << threads;
        EXPECT_EQ(r1.Members(), r.Members()) << "threads=" << threads;
    }
}

TEST(BitBirchFastTest, RefineIgnoresFastModeAndStaysStrict) {
    const auto batch = make_random_batch(5000, 64);
    cluster::BitBirchRefinementOptions strict_opts;
    strict_opts.fit_options.threshold = 0.5;
    strict_opts.fit_options.branching_factor = 50;
    strict_opts.fit_options.singly = false;
    strict_opts.fit_options.mode = cluster::BitBirchMode::STRICT_PARITY;
    strict_opts.reassign_top_clusters = 2;

    cluster::BitBirchRefinementOptions fast_opts = strict_opts;
    fast_opts.fit_options.mode = cluster::BitBirchMode::FAST;

    const auto strict = cluster::bitbirch_refine(batch, strict_opts);
    const auto fast = cluster::bitbirch_refine(batch, fast_opts);

    EXPECT_EQ(strict.Labels(), fast.Labels());
    EXPECT_EQ(strict.Members(), fast.Members());
}

// BitBirch is fingerprint-native, so its arm of the cluster_report test lives
// here, where the batch helpers are.
TEST(BitBirchClusteringTest, ReportAcceptsBitBirchOutput) {
    const auto batch = make_random_batch(64, 128);
    const auto storage = tanimoto_storage(batch);

    cluster::BitBirchOptions options;
    options.threshold = 0.5;
    options.branching_factor = 50;
    options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;

    const auto result = cluster::bitbirch(batch, options);
    ASSERT_GE(result.NumClusters(), 2u);
    EXPECT_NO_THROW(cluster::report(result, storage, cluster::ReportOptions()));
}

// The disagreement this used to pin: cluster::report's long-standing
// validate_cluster_members refuses an empty member list, and refinement could
// hand it one, so a supported pipeline raised. BitBirch now drops the
// subclusters refinement empties -- see RefinePruneDropsTheSubclusterItEmptied
// above -- so both scorecards accept the result. Their empty-cluster refusals
// are unchanged and still fire on a hand-built result; test_cluster_report.cpp
// and test_isim_report.cpp cover them.
TEST(BitBirchClusteringTest, BothScorecardsAcceptARefinementThatEmptiedASubcluster) {
    const auto batch = make_batch({
        make_fp(3, {0, 1, 2}),
        make_fp(3, {1, 2}),
        make_fp(3, {0}),
        make_fp(3, {0, 1}),
    });
    const auto storage = tanimoto_storage(batch);

    cluster::BitBirchRefinementOptions options;
    options.fit_options.threshold = 0.8;
    options.fit_options.branching_factor = 2;
    options.fit_options.merge_criterion = cluster::BitBirchMergeCriterion::DIAMETER;
    options.fit_options.singly = false;
    options.redistribute_largest_cluster = true;

    const auto result = cluster::bitbirch_refine(batch, options);
    ASSERT_EQ(result.Members().size(), 4u);
    for (const auto& cluster : result.Members()) {
        EXPECT_FALSE(cluster.empty());
    }

    EXPECT_NO_THROW(cluster::report(result, storage, cluster::ReportOptions()));
    EXPECT_NO_THROW(cluster::isim_report(result, batch, cluster::ISimReportOptions()));
}
