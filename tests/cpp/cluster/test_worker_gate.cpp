/**
 * @file test_worker_gate.cpp
 * @brief The clusterings that score a comparison honour the pool-mode gate.
 *
 * Under an unsafe memory-pool mode, a comparison that runs OpenEye code must
 * be scored by one thread at a time. The measure is the peak number of Compare
 * calls in flight, as in the distance module's test of the same name: a gated
 * call can legitimately compare on a worker thread in one phase and inline on
 * the calling thread in another.
 */

#include <gtest/gtest.h>

#include <oesystem.h>

#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "cluster/streaming_core_distances.h"
#include "vallis/chem/cluster/agglomerative.h"
#include "vallis/chem/cluster/butina.h"
#include "vallis/chem/cluster/dbscan.h"
#include "vallis/chem/cluster/diversity_selection.h"
#include "vallis/chem/cluster/hdbscan.h"
#include "vallis/chem/cluster/jarvis_patrick.h"
#include "vallis/chem/cluster/k_medoids.h"
#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/leiden.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/cluster/sar_coherence.h"
#include "vallis/chem/cluster/set_diversity.h"
#include "vallis/chem/cluster/sphere_exclusion.h"
#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/detail/pool_mode.h"

namespace cluster = vallis::chem::cluster;
namespace distance = vallis::chem::distance;
using distance::detail::CallerPoolModeScope;

namespace {

const unsigned int SAFE = OESystem::OEMemPoolMode::Default;
const unsigned int UNSAFE = OESystem::OEMemPoolMode::UnboundedCache;

struct Overlap {
    std::atomic<int> in_flight{0};
    std::atomic<int> peak{0};
};

/// Distances |i - j|, a metric with zero self-distance. Compare counts the
/// calls in flight across every clone and keeps the peak, and sleeps briefly
/// so that workers which run at all run at once.
class OverlapComparison : public distance::Comparison {
public:
    explicit OverlapComparison(std::size_t n) : n_(n), overlap_(std::make_shared<Overlap>()) {}

    double Compare(std::size_t i, std::size_t j) override {
        const int now = overlap_->in_flight.fetch_add(1) + 1;
        int seen = overlap_->peak.load();
        while (now > seen && !overlap_->peak.compare_exchange_weak(seen, now)) {
        }
        std::this_thread::sleep_for(std::chrono::microseconds(500));
        overlap_->in_flight.fetch_sub(1);
        return static_cast<double>(i > j ? i - j : j - i);
    }

    distance::Facts Facts() const override {
        distance::Facts facts;
        facts.is_distance = distance::Capability::YES;
        facts.zero_self = distance::Capability::YES;
        facts.triangle = distance::Capability::YES;
        return facts;
    }

    bool RunsOpenEyeCode() const override { return true; }

    std::unique_ptr<distance::Comparison> Clone() const override {
        return std::make_unique<OverlapComparison>(*this);
    }

    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "overlap"; }
    bool IsRepeatable() const override { return true; }
    int Peak() const { return overlap_->peak.load(); }

private:
    std::size_t n_;
    std::shared_ptr<Overlap> overlap_;
};

constexpr std::size_t N = 16;
constexpr std::size_t THREADS = 4;
// Small enough that every pass has several chunks to share out.
constexpr std::size_t CHUNK = 4;

/// The peak overlap of one run under a caller-reported mode.
int peak(unsigned int mode, const std::function<void(OverlapComparison&)>& run, std::size_t n = N) {
    const CallerPoolModeScope scope(mode);
    OverlapComparison comparison(n);
    run(comparison);
    return comparison.Peak();
}

/// Single linkage from a comparison: Prim's team, with no other pass before it.
int prim_peak(unsigned int mode) {
    return peak(
        mode,
        [](OverlapComparison& comparison) {
            cluster::AgglomerativeOptions options;
            options.linkage = cluster::AgglomerativeLinkageMethod::SINGLE;
            options.n_clusters = 2;
            options.num_threads = 4;
            cluster::agglomerative(comparison, options);
        },
        48);
}

/// MaxMin selection from a comparison: ChunkedComparisons and nothing else.
int maxmin_peak(unsigned int mode) {
    return peak(
        mode,
        [](OverlapComparison& comparison) {
            cluster::MaxMinOptions options;
            options.count = 4;
            options.num_threads = 4;
            options.chunk_size = 4;
            cluster::maxmin_select(comparison, options);
        },
        24);
}

/// Every entry point of this module that scores a comparison on workers.
std::vector<std::pair<std::string, std::function<void(OverlapComparison&)>>> Runs() {
    return {
        {"butina",
         [](OverlapComparison& comparison) {
             cluster::ButinaOptions options;
             options.distance_threshold = 2.0;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::butina(comparison, options);
         }},
        {"dbscan",
         [](OverlapComparison& comparison) {
             cluster::DBSCANOptions options;
             options.eps = 2.0;
             options.min_samples = 2;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::dbscan(comparison, options);
         }},
        {"sphere_exclusion",
         [](OverlapComparison& comparison) {
             cluster::SphereExclusionOptions options;
             options.distance_threshold = 2.0;
             options.assignment = cluster::SphereAssignment::NEAREST;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::sphere_exclusion(comparison, options);
         }},
        {"knn_graph",
         [](OverlapComparison& comparison) {
             cluster::KNNGraphOptions options;
             options.k = 3;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::knn_graph(comparison, options);
         }},
        {"jarvis_patrick",
         [](OverlapComparison& comparison) {
             cluster::JarvisPatrickOptions options;
             options.k = 3;
             options.kmin = 2;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::jarvis_patrick(comparison, options);
         }},
        {"leiden",
         [](OverlapComparison& comparison) {
             cluster::LeidenOptions options;
             options.k = 3;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::leiden(comparison, options);
         }},
        {"streaming_core_distances",
         [](OverlapComparison& comparison) {
             cluster::detail::streaming_core_distances(comparison, 3, THREADS, "test");
         }},
    };
}

/// The other entry points that score a comparison on their own worker teams:
/// HDBSCAN's core-distance pass and pruned Prim pass, and k-medoids' passes.
std::vector<std::pair<std::string, std::function<void(OverlapComparison&)>>> TeamRuns() {
    return {
        {"hdbscan",
         [](OverlapComparison& comparison) {
             cluster::HDBSCANOptions options;
             options.min_cluster_size = 3;
             options.num_threads = THREADS;
             cluster::hdbscan(comparison, options);
         }},
        {"k_medoids",
         [](OverlapComparison& comparison) {
             cluster::KMedoidsOptions options;
             options.n_clusters = 2;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::k_medoids(comparison, options);
         }},
    };
}

/// The scorecards and selections that read a comparison on workers: the
/// report's fill, modelability's sweep, both circles methods and both set
/// diversities. activity_landscape is left out: it shares modelability's
/// sweep, and its units are at least 64 rows, so this fixture would give it
/// one worker whatever the pool mode.
std::vector<std::pair<std::string, std::function<void(OverlapComparison&)>>> ScoreRuns() {
    return {
        {"report",
         [](OverlapComparison& comparison) {
             std::vector<cluster::Label> labels(N, 0);
             for (std::size_t i = N / 2; i < N; ++i) {
                 labels[i] = 1;
             }
             const cluster::Result result(labels, cluster::labels_to_clusters(labels));
             cluster::ReportOptions options;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::report(result, comparison, options);
         }},
        {"modelability",
         [](OverlapComparison& comparison) {
             std::vector<std::string> classes(N, "a");
             for (std::size_t i = N / 2; i < N; ++i) {
                 classes[i] = "b";
             }
             cluster::ModelabilityOptions options;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::modelability(comparison, classes, options);
         }},
        {"circles max-min",
         [](OverlapComparison& comparison) {
             cluster::CirclesOptions options;
             options.method = cluster::CirclesMethod::MAX_MIN;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::circles(comparison, 2.0, options);
         }},
        {"circles sequential",
         [](OverlapComparison& comparison) {
             cluster::CirclesOptions options;
             options.method = cluster::CirclesMethod::SEQUENTIAL;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::circles(comparison, 2.0, options);
         }},
        {"vendi_score",
         [](OverlapComparison& comparison) {
             cluster::VendiOptions options;
             options.kernel = cluster::DiversityKernel::LAPLACIAN;
             options.bandwidth = 4.0;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::vendi_score(comparison, options);
         }},
        {"logdet_diversity",
         [](OverlapComparison& comparison) {
             cluster::LogDetOptions options;
             options.kernel = cluster::DiversityKernel::LAPLACIAN;
             options.bandwidth = 4.0;
             options.num_threads = THREADS;
             options.chunk_size = CHUNK;
             cluster::logdet_diversity(comparison, options);
         }},
    };
}

} // namespace

TEST(WorkerGateTest, ChunkedComparisonsCompareOneAtATimeUnderAnUnsafePool) {
    EXPECT_EQ(maxmin_peak(UNSAFE), 1);
    EXPECT_GT(maxmin_peak(SAFE), 1);
}

TEST(WorkerGateTest, PrimComparesOneAtATimeUnderAnUnsafePool) {
    EXPECT_EQ(prim_peak(UNSAFE), 1);
    EXPECT_GT(prim_peak(SAFE), 1);
}

TEST(WorkerGateTest, HierarchicalAndMedoidClusteringsCompareOneAtATimeUnderAnUnsafePool) {
    for (const auto& [name, run] : TeamRuns()) {
        SCOPED_TRACE(name);
        EXPECT_EQ(peak(UNSAFE, run), 1);
        EXPECT_GT(peak(SAFE, run), 1);
    }
}

TEST(WorkerGateTest, NeighborClusteringsCompareOneAtATimeUnderAnUnsafePool) {
    for (const auto& [name, run] : Runs()) {
        SCOPED_TRACE(name);
        EXPECT_EQ(peak(UNSAFE, run), 1);
        EXPECT_GT(peak(SAFE, run), 1);
    }
}

TEST(WorkerGateTest, ScorecardsAndSelectionsCompareOneAtATimeUnderAnUnsafePool) {
    for (const auto& [name, run] : ScoreRuns()) {
        SCOPED_TRACE(name);
        EXPECT_EQ(peak(UNSAFE, run), 1);
        EXPECT_GT(peak(SAFE, run), 1);
    }
}
