/**
 * @file test_umbrella_header.cpp
 * @brief The umbrella header must reach every public surface it advertises.
 *
 * One symbol is named per header included by ``include/vallis/chem/cluster.h``,
 * always in a form that needs the definition rather than a declaration. The
 * limit of the technique is transitive reach: a header dropped from the
 * umbrella that some remaining umbrella header includes on its own -- types.h
 * through butina.h, for one -- still arrives, and nothing here notices. What
 * is caught is a surface that becomes unreachable through the umbrella
 * entirely.
 *
 * The distance module's umbrella has its own copy of this test, in
 * tests/cpp/distance/test_umbrella_header.cpp.
 */

#include <gtest/gtest.h>

#include <cstddef>
#include <vector>

#include <vallis/chem/cluster.h>

namespace {

namespace cluster = vallis::chem::cluster;
namespace distance = vallis::chem::distance;

/// Instantiate to force a complete type. A forward declaration does not satisfy
/// ``sizeof``, so this compiles only where the umbrella header carried the
/// definition in; the value it returns is incidental.
template <typename T>
std::size_t definition_size() {
    return sizeof(T);
}

} // namespace

// No other vallis-chem include: naming these types is the assertion, and it is
// made when this file compiles rather than when the tests run.
TEST(UmbrellaHeaderTest, ReachesTheClusteringHeaders) {
    EXPECT_NE(definition_size<cluster::ButinaOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::RepresentativeOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::DBSCANOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::HDBSCANOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::AgglomerativeOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::BitBirchOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::KMedoidsOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::MurckoOptions>(), 0u);
    EXPECT_NE(definition_size<cluster::MurckoResult>(), 0u);

    // types.h is reached through the free function rather than through
    // Result, which every header above would drag in anyway.
    EXPECT_TRUE(cluster::labels_to_clusters({}).empty());
}

// report.h was absent from oecluster's umbrella header until 5.3.0, so its
// entire public surface was unreachable through the entry point the
// documentation names. All three quality headers are covered here so the
// omission cannot recur for any of them.
TEST(UmbrellaHeaderTest, ReachesTheClusterQualityHeaders) {
    const cluster::ReportOptions report_options;
    EXPECT_TRUE(report_options.treat_noise_as_singletons);

    const cluster::PartitionAgreementOptions agreement_options;
    EXPECT_EQ(agreement_options.noise_handling, cluster::NoiseHandling::SINGLETONS);
    EXPECT_FALSE(agreement_options.compute_adjusted_mutual_information);

    const cluster::SARCoherenceOptions coherence_options;
    EXPECT_EQ(coherence_options.noise_handling, cluster::NoiseHandling::EXCLUDED);

    const cluster::ActivityLandscapeOptions landscape_options;
    EXPECT_DOUBLE_EQ(landscape_options.distance_threshold, 0.30);
    EXPECT_DOUBLE_EQ(landscape_options.activity_threshold, 1.0);
    EXPECT_DOUBLE_EQ(landscape_options.rmodi_delta, 0.625);

    const cluster::ModelabilityOptions model_options;
    EXPECT_EQ(model_options.num_threads, 0u);
}

// diversity_selection.h joined oecluster's umbrella in 5.8.0; naming both
// options structs keeps it from silently dropping out, as report.h once did.
TEST(UmbrellaHeaderTest, ReachesTheDiversitySelectionHeader) {
    const cluster::MaxMinOptions maxmin_options;
    EXPECT_EQ(maxmin_options.count, 0u);
    EXPECT_EQ(maxmin_options.seed_mode, cluster::MaxMinSeed::INDEX);
    EXPECT_EQ(maxmin_options.chunk_size, 256u);

    const cluster::CirclesOptions circles_options;
    EXPECT_EQ(circles_options.method, cluster::CirclesMethod::MAX_MIN);
}

// set_diversity.h joined oecluster's umbrella in 5.9.0; naming both options
// structs keeps it from silently dropping out, as report.h once did.
TEST(UmbrellaHeaderTest, ReachesTheSetDiversityHeader) {
    const cluster::VendiOptions vendi_options;
    EXPECT_EQ(vendi_options.order, 1u);
    EXPECT_EQ(vendi_options.kernel, cluster::DiversityKernel::COMPLEMENT);
    EXPECT_EQ(vendi_options.max_exact, 2048u);

    const cluster::LogDetOptions logdet_options;
    EXPECT_DOUBLE_EQ(logdet_options.ridge, 0.0);
}

// sphere_exclusion.h joined oecluster's umbrella in 5.10.0.
TEST(UmbrellaHeaderTest, ReachesTheSphereExclusionHeader) {
    const cluster::SphereExclusionOptions options;
    EXPECT_EQ(options.order, cluster::SphereOrder::INPUT);
    EXPECT_EQ(options.assignment, cluster::SphereAssignment::FIRST);
    EXPECT_EQ(options.chunk_size, 4096u);
    EXPECT_EQ(cluster::SphereExclusionResult().Method(), "sphere_exclusion");
}

// knn_graph.h joined oecluster's umbrella in 5.11.0.
TEST(UmbrellaHeaderTest, ReachesTheKNNGraphHeader) {
    const cluster::KNNGraphOptions options;
    EXPECT_EQ(options.k, 0u);
    EXPECT_EQ(options.num_threads, 0u);
    EXPECT_EQ(options.chunk_size, 4096u);
    EXPECT_EQ(cluster::KNNGraph().NumItems(), 0u);
}

// jarvis_patrick.h joined oecluster's umbrella in 5.11.0.
TEST(UmbrellaHeaderTest, ReachesTheJarvisPatrickHeader) {
    const cluster::JarvisPatrickOptions options;
    EXPECT_EQ(options.k, 0u);
    EXPECT_EQ(options.kmin, 0u);
    EXPECT_EQ(options.chunk_size, 4096u);
    EXPECT_EQ(cluster::JarvisPatrickResult().Method(), "jarvis_patrick");
}

// leiden.h joined oecluster's umbrella in 5.12.0.
TEST(UmbrellaHeaderTest, ReachesTheLeidenHeader) {
    const cluster::LeidenOptions options;
    EXPECT_EQ(options.k, 0u);
    EXPECT_TRUE(options.objective == cluster::LeidenObjective::MODULARITY);
    EXPECT_EQ(options.resolution, 1.0);
    EXPECT_EQ(options.n_iterations, -1);
    EXPECT_EQ(options.seed, 0u);
    EXPECT_EQ(options.chunk_size, 4096u);
    EXPECT_EQ(cluster::LeidenResult().Method(), "leiden");
}

// isim_report.h joined oecluster's umbrella in 5.14.0; naming its options
// structs keeps it from silently dropping out, as report.h once did.
TEST(UmbrellaHeaderTest, ReachesTheISimReportHeader) {
    const cluster::ISimOptions isim_options;
    EXPECT_EQ(isim_options.metric, "tanimoto");
    const cluster::ISimReportOptions report_options;
    EXPECT_FALSE(report_options.compute_centroid_indices);
    EXPECT_NE(definition_size<cluster::ISimReport>(), 0u);
}

// consensus.h joined oecluster's umbrella in 5.17.0; all three kernels are
// called so the definitions, not only the declarations, must be reachable.
TEST(UmbrellaHeaderTest, ReachesTheConsensusHeader) {
    distance::DenseStorage destination(2);
    const cluster::ConsensusMatrixSummary summary =
        cluster::coassociation_distances(2, {0, 2}, {0, 1}, {0, 0}, destination);
    EXPECT_EQ(summary.num_partitions, 1u);
    EXPECT_DOUBLE_EQ(destination.Get(0, 1), 0.0);

    const std::vector<int> labels = cluster::consensus_components(destination, 0.5);
    EXPECT_EQ(labels, (std::vector<int>{0, 0}));

    const cluster::ConsensusStrength strength = cluster::consensus_strength(destination, labels);
    EXPECT_DOUBLE_EQ(strength.item_consensus[0], 1.0);
}
