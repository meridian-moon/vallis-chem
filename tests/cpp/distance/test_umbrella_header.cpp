/**
 * @file test_umbrella_header.cpp
 * @brief The umbrella header must reach every public surface it advertises.
 *
 * One symbol is named per header included by ``include/vallis/chem/distance.h``,
 * always in a form that needs the definition rather than a declaration. The
 * limit of the technique is transitive reach: a header dropped from the
 * umbrella that some remaining umbrella header includes on its own -- facts.h
 * through comparison.h, for one -- still arrives, and nothing here notices.
 * What is caught is a surface that becomes unreachable through the umbrella
 * entirely.
 */

#include <gtest/gtest.h>

#include <vallis/chem/distance.h>

namespace {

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
TEST(UmbrellaHeaderTest, ReachesTheCoreHeaders) {
    EXPECT_NE(definition_size<distance::ComparisonError>(), 0u);
    EXPECT_NE(definition_size<distance::Facts>(), 0u);
    EXPECT_NE(definition_size<distance::Comparison>(), 0u);
    EXPECT_NE(definition_size<distance::DenseStorage>(), 0u);
    EXPECT_NE(definition_size<distance::PDistOptions>(), 0u);
    EXPECT_NE(definition_size<distance::CDistOptions>(), 0u);
    EXPECT_NE(definition_size<distance::Matrix>(), 0u);
    EXPECT_NE(definition_size<distance::CrossMatrix>(), 0u);

    // condensed_index.h publishes free functions rather than a type, so calling
    // one is what needs the header.
    EXPECT_EQ(distance::pair_to_condensed(0, 1, 3), 0u);
}

// The gather is called so the definition, not only the declaration, must be
// reachable.
TEST(UmbrellaHeaderTest, ReachesTheSubsetHeader) {
    distance::DenseStorage source(2);
    source.Set(0, 1, 0.25);
    distance::DenseStorage destination(2);
    distance::take_pairs(source, {1, 0}, destination);
    EXPECT_DOUBLE_EQ(destination.Get(0, 1), 0.25);
}

TEST(UmbrellaHeaderTest, ReachesDescriptorStatistics) {
    const distance::DescriptorStatisticsOptions options;
    EXPECT_TRUE(options.sources.empty());
    EXPECT_FALSE(options.inverse_covariance);

    const distance::DescriptorStatisticsResult result;
    EXPECT_EQ(result.num_rows, 0u);
    EXPECT_TRUE(result.columns.empty());
}

TEST(UmbrellaHeaderTest, ReachesDescriptorComparison) {
    const distance::DescriptorOptions options;
    EXPECT_TRUE(options.sources.empty());
    EXPECT_EQ(options.metric, "standardized_euclidean");
    EXPECT_EQ(options.missing, "complete_case");

    // The type name is the assertion; cannot construct without molecules.
    const distance::DescriptorComparison* ptr = nullptr;
    EXPECT_EQ(ptr, nullptr);
}

TEST(UmbrellaHeaderTest, ReachesRMSDComparison) {
    const distance::RMSDOptions options;
    EXPECT_FALSE(options.overlay);
    EXPECT_TRUE(options.automorph);
    EXPECT_TRUE(options.heavy_only);

    // The type name is the assertion; cannot construct without molecules.
    const distance::RMSDComparison* ptr = nullptr;
    EXPECT_EQ(ptr, nullptr);
}

TEST(UmbrellaHeaderTest, ReachesMCSComparison) {
    const distance::MCSOptions options;
    EXPECT_EQ(options.search_mode, distance::MCSSearchMode::APPROXIMATE);
    EXPECT_EQ(options.match_level, distance::MCSMatchLevel::DEFAULT);
    EXPECT_EQ(options.max_matches, 1024u);
    EXPECT_FALSE(options.similarity);

    // The type name is the assertion; cannot construct without molecules.
    const distance::MCSComparison* ptr = nullptr;
    EXPECT_EQ(ptr, nullptr);
}

// oecluster's test also named the Superpose options, which moved to vallis-bio.
TEST(UmbrellaHeaderTest, ReachesTheRemainingComparisons) {
    EXPECT_NE(definition_size<distance::FingerprintOptions>(), 0u);
    EXPECT_NE(definition_size<distance::ROCSOptions>(), 0u);
}
