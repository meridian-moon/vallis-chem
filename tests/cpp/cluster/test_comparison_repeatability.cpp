/**
 * @file test_comparison_repeatability.cpp
 * @brief Threshold graphs built from each built-in comparison family equal the
 * graph of its values, whatever the thread schedule.
 *
 * The comparison-built threshold graph scores every pair twice, once to size
 * each row and once to fill it, on whichever clone the scheduler hands the
 * chunk. Its exactness rests on Compare being repeatable across differing
 * clone histories, which Comparison does not promise.
 * tests/cpp/distance/test_comparison_repeatability.cpp measures that property
 * family by family, on single clones and through pdist; this file is the
 * cluster module's half of oecluster's file: it builds the graphs themselves,
 * and checks that a comparison which does not declare IsRepeatable() is
 * refused on every path that depends on it. The fixtures both halves score are
 * in repeatability_test_support.h.
 */

#include <gtest/gtest-spi.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <oechem.h>

#include "cluster/threshold_graph.h"
#include "vallis/chem/cluster/agglomerative.h"
#include "vallis/chem/cluster/butina.h"
#include "vallis/chem/cluster/hdbscan.h"
#include "vallis/chem/cluster/k_medoids.h"
#include "vallis/chem/distance/descriptor_comparison.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/fingerprint_comparison.h"
#include "vallis/chem/distance/mcs_comparison.h"
#include "vallis/chem/distance/rmsd_comparison.h"
#include "vallis/chem/distance/storage.h"

#include "../distance/repeatability_test_support.h"
#include "streaming_test_support.h"

using namespace vallis::chem::distance;
using namespace vallis::chem::cluster;
namespace cluster = vallis::chem::cluster;
using namespace repeatability_test;
using namespace streaming_test;

namespace {

// Part (c) of the instrument the distance half describes, in oecluster's
// form: whole graphs built under several thread and chunk settings, where the
// scheduler decides which clone scores which chunk on each pass, equal the
// graph of the values a fresh clone gives in condensed order.
void ExpectRepeatableGraphs(Comparison& prototype, std::span<const std::size_t> thread_counts,
                            std::span<const std::size_t> chunk_sizes) {
    const std::size_t n = prototype.Size();
    ASSERT_GE(n, 2u);
    // Measuring the property is half of certifying it; the comparison must
    // also declare it, or the builders refuse it.
    EXPECT_TRUE(prototype.IsRepeatable())
        << prototype.ComparisonName() << " does not declare IsRepeatable()";
    const std::vector<Pair> pairs = AllPairs(n);
    std::unique_ptr<Comparison> fresh = prototype.Clone();
    const std::vector<double> baseline = Score(*fresh, n, pairs);

    DenseStorage storage(n);
    for (std::size_t k = 0; k < pairs.size(); ++k) {
        storage.Set(pairs[k].i, pairs[k].j, baseline[k]);
    }
    // The median admits about half the pairs, so the graph is neither empty
    // nor complete; clamped because the builder refuses a negative threshold.
    std::vector<double> sorted = baseline;
    std::sort(sorted.begin(), sorted.end());
    ThresholdGraphOptions options;
    options.threshold = std::max(0.0, sorted[sorted.size() / 2]);
    options.num_threads = 1;
    const auto expected = Rows(BuildThresholdNeighborGraph(storage, options));
    for (const std::size_t threads : thread_counts) {
        for (const std::size_t chunk : chunk_sizes) {
            SCOPED_TRACE(::testing::Message() << "threads " << threads << ", chunk " << chunk);
            options.num_threads = threads;
            options.chunk_size = chunk;
            // A pass mismatch is the builder's own net for this defect, and a
            // refusal is the declaration missing; both are reported as
            // failures so every family still runs.
            try {
                EXPECT_EQ(Rows(BuildThresholdNeighborGraph(prototype, options)), expected);
            } catch (const std::logic_error& error) {
                ADD_FAILURE() << error.what();
            } catch (const ComparisonError& error) {
                ADD_FAILURE() << error.what();
            }
        }
    }
}

// Declares the repeatability it breaks, so that nothing refuses it up front
// and only the graph check can catch it.
class DeclaredHistoryComparison : public HistoryComparison {
public:
    using HistoryComparison::HistoryComparison;

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<DeclaredHistoryComparison>(Size());
    }
    bool IsRepeatable() const override { return true; }
};

} // namespace

// Without this, a harness that compared nothing would pass every family.
TEST(ComparisonRepeatabilityTest, ThresholdGraphsCatchAHistoryDependentComparison) {
    DeclaredHistoryComparison drifting(4);
    ::testing::TestPartResultArray failures;
    {
        ::testing::ScopedFakeTestPartResultReporter reporter(
            ::testing::ScopedFakeTestPartResultReporter::INTERCEPT_ONLY_CURRENT_THREAD, &failures);
        constexpr std::array<std::size_t, 1> ONE_THREAD{1};
        constexpr std::array<std::size_t, 1> ONE_CHUNK{4096};
        ExpectRepeatableGraphs(drifting, ONE_THREAD, ONE_CHUNK);
    }
    EXPECT_GT(failures.size(), 0);
}

// The precondition is declared, not inferred, and a comparison that says
// nothing is refused on every path that depends on it, before a pair is
// scored. HistoryComparison is the defect itself, so accepting it anywhere
// would hand back a clustering that depends on the thread schedule.
TEST(ComparisonRepeatabilityTest, AnUndeclaredComparisonIsRefusedOnEveryPath) {
    HistoryComparison drifting(6);
    ASSERT_FALSE(drifting.IsRepeatable());
    const auto expect_refused = [](const std::function<void()>& call, const std::string& caller) {
        SCOPED_TRACE(caller);
        try {
            call();
            ADD_FAILURE() << caller << " accepted an undeclared comparison";
        } catch (const ComparisonError& error) {
            const std::string message = error.what();
            EXPECT_EQ(message.rfind(caller + " cannot ", 0), 0u) << message;
            EXPECT_NE(message.find("'history' comparison: it does not declare "
                                   "repeatable scoring"),
                      std::string::npos)
                << message;
            EXPECT_NE(message.find("pdist()"), std::string::npos) << message;
        }
    };

    ThresholdGraphOptions graph;
    graph.threshold = 1.5;
    expect_refused([&] { BuildThresholdNeighborGraph(drifting, graph); }, "threshold_graph");

    ButinaOptions butina;
    butina.distance_threshold = 1.5;
    expect_refused([&] { cluster::butina(drifting, butina); }, "butina");

    HDBSCANOptions hdbscan;
    hdbscan.min_cluster_size = 2;
    hdbscan.min_samples = 2;
    expect_refused([&] { cluster::hdbscan(drifting, hdbscan); }, "hdbscan");

    AgglomerativeOptions single;
    single.linkage = AgglomerativeLinkageMethod::SINGLE;
    expect_refused([&] { cluster::agglomerative(drifting, single); }, "agglomerative");

    KMedoidsOptions kmedoids;
    kmedoids.n_clusters = 2;
    expect_refused([&] { cluster::k_medoids(drifting, kmedoids); }, "k_medoids");
}

TEST(ComparisonRepeatabilityTest, FingerprintThresholdGraphs) {
    std::vector<OEChem::OEGraphMol> mols = GraphMols(FINGERPRINT_SMILES);
    FingerprintComparison comparison(Pointers(mols));
    ExpectRepeatableGraphs(comparison, THREADS, CHUNKS);
}

TEST(ComparisonRepeatabilityTest, DescriptorThresholdGraphs) {
    std::vector<OEChem::OEGraphMol> mols = GraphMols(FINGERPRINT_SMILES);
    DescriptorComparison comparison(Pointers(mols));
    ExpectRepeatableGraphs(comparison, THREADS, CHUNKS);
}

TEST(ComparisonRepeatabilityTest, RMSDInFrameAndOverlaidThresholdGraphs) {
    const std::vector<std::shared_ptr<OEChem::OEMol>> poses = Poses("CCCCCCOc1ccccc1", 6);
    ASSERT_GE(poses.size(), 3u);
    RMSDComparison in_frame(poses);
    ExpectRepeatableGraphs(in_frame, THREADS, CHUNKS);
    RMSDOptions overlay;
    overlay.overlay = true;
    RMSDComparison overlaid(poses, overlay);
    ExpectRepeatableGraphs(overlaid, THREADS, CHUNKS);
}

TEST(ComparisonRepeatabilityTest, MCSThresholdGraphs) {
    MCSComparison comparison(Topological(MCS_SMILES));
    ExpectRepeatableGraphs(comparison, THREADS, CHUNKS);
}
