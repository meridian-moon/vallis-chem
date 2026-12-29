/**
 * @file test_unordered_seam.cpp
 * @brief The entry points that read the unordered-pair seam.
 *
 * ROCS is the only comparison in the library that overrides
 * ``Comparison::CompareUnordered``, and the ROCS tests elsewhere
 * assert to 1e-6 rather than to the bit, because OEShape promises no
 * bit-reproducibility. The double below stands in for it: a directional
 * ``Compare`` over an asymmetric table, and an override that keeps the
 * smaller of the two orientations, exactly as ROCS keeps the better overlay.
 * Routing a reader through the seam is then visible as a different number
 * rather than as a different call, which is what these tests assert --
 * against the storage overload over each of the two matrices, to the bit.
 *
 * Every test here is non-vacuous only because the two matrices disagree. Each
 * asserts that for its own reader, and ``UnorderedSeam.TheTwoMatricesDisagree``
 * in tests/cpp/distance/test_unordered_seam.cpp counts the pairs on which the
 * same table differs.
 *
 * This is the cluster module's half of oecluster's file; the distance module's
 * readers, pdist and cdist, are tested in the distance copy.
 *
 * ``activity_landscape`` and ``logdet_diversity`` are not tested here because
 * each shares its one read with an entry point that is: ``modelability``'s
 * ``ComparisonSweep`` and ``vendi_score``'s ``ComparisonPairs`` respectively.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "vallis/chem/cluster/diversity_selection.h"
#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/cluster/sar_coherence.h"
#include "vallis/chem/cluster/set_diversity.h"
#include "vallis/chem/cluster/sphere_exclusion.h"
#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/facts.h"
#include "vallis/chem/distance/storage.h"

using namespace vallis::chem::distance;
using namespace vallis::chem::cluster;
namespace cluster = vallis::chem::cluster;

namespace {

constexpr std::size_t N = 10;

/// An asymmetric table of distances in (0, 1). Both triangles are needed, so
/// this is the full n-by-n square; the diagonal is zero.
double Directed(std::size_t i, std::size_t j) {
    if (i == j) {
        return 0.0;
    }
    return static_cast<double>((i * 37 + j * 11 + i * j * 3) % 97 + 1) / 100.0;
}

/// What a caller reading Compare(min, max) sees: the upper triangle only.
double UpperTriangle(std::size_t i, std::size_t j) {
    return Directed(std::min(i, j), std::max(i, j));
}

/// What the seam reports: the better -- here the smaller -- of the two
/// orientations, as ROCS keeps the better overlay.
double Unordered(std::size_t i, std::size_t j) { return std::min(Directed(i, j), Directed(j, i)); }

DenseStorage MakeStorage(double (*value)(std::size_t, std::size_t)) {
    DenseStorage storage(N);
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            storage.Set(i, j, value(i, j));
        }
    }
    return storage;
}

/// Directional, and symmetrizing only through the seam. None of the readers
/// below refuses an unrepeatable comparison, so it declares nothing about
/// IsRepeatable().
class DirectionalComparison : public Comparison {
public:
    double Compare(std::size_t i, std::size_t j) override { return Directed(i, j); }

    vallis::chem::distance::Facts Facts() const override { return {}; }

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<DirectionalComparison>(*this);
    }

    std::size_t Size() const override { return N; }
    std::string ComparisonName() const override { return "directional"; }

protected:
    double CompareUnordered(std::size_t i, std::size_t j) override { return Unordered(i, j); }
};

Result TwoClusters() {
    std::vector<Label> labels(N, 0);
    for (std::size_t i = N / 2; i < N; ++i) {
        labels[i] = 1;
    }
    return Result(labels, labels_to_clusters(labels));
}

std::vector<std::string> TwoClasses() {
    std::vector<std::string> classes(N, "a");
    for (std::size_t i = N / 2; i < N; ++i) {
        classes[i] = "b";
    }
    return classes;
}

TEST(UnorderedSeam, ReportReadsTheSeam) {
    DirectionalComparison comparison;
    const Result result = TwoClusters();
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);

    const double lazy = cluster::report(result, comparison).silhouette;
    EXPECT_EQ(lazy, cluster::report(result, seam).silhouette);
    EXPECT_NE(lazy, cluster::report(result, direct).silhouette);
}

TEST(UnorderedSeam, ModelabilityReadsTheSeam) {
    DirectionalComparison comparison;
    const std::vector<std::string> classes = TwoClasses();
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);

    const double lazy = modelability(comparison, classes).modi;
    EXPECT_EQ(lazy, modelability(seam, classes).modi);
    EXPECT_NE(lazy, modelability(direct, classes).modi);
}

TEST(UnorderedSeam, MaxMinSelectionReadsTheSeam) {
    DirectionalComparison comparison;
    MaxMinOptions options;
    options.count = 4;
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);

    const std::vector<std::size_t> lazy = maxmin_select(comparison, options).indices;
    EXPECT_EQ(lazy, maxmin_select(seam, options).indices);
    EXPECT_NE(lazy, maxmin_select(direct, options).indices);
}

TEST(UnorderedSeam, CirclesReadsTheSeamUnderBothMethods) {
    DirectionalComparison comparison;
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);
    // Both methods, because they read through two different call sites.
    for (CirclesMethod method : {CirclesMethod::MAX_MIN, CirclesMethod::SEQUENTIAL}) {
        CirclesOptions options;
        options.method = method;
        const std::vector<std::size_t> lazy = circles(comparison, 0.5, options).members;
        EXPECT_EQ(lazy, circles(seam, 0.5, options).members) << static_cast<int>(method);
        EXPECT_NE(lazy, circles(direct, 0.5, options).members) << static_cast<int>(method);
    }
}

TEST(UnorderedSeam, KNNGraphReadsTheSeam) {
    DirectionalComparison comparison;
    KNNGraphOptions options;
    options.k = 3;
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);

    const std::vector<double> lazy = knn_graph(comparison, options).Distances();
    EXPECT_EQ(lazy, knn_graph(seam, options).Distances());
    EXPECT_NE(lazy, knn_graph(direct, options).Distances());
}

TEST(UnorderedSeam, SphereExclusionReadsTheSeamAwayFromTheNeighborOrder) {
    DirectionalComparison comparison;
    SphereExclusionOptions options;
    options.distance_threshold = 0.4;
    options.order = SphereOrder::INPUT;
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);

    const std::vector<Label> lazy = sphere_exclusion(comparison, options).Labels();
    EXPECT_EQ(lazy, sphere_exclusion(seam, options).Labels());
    EXPECT_NE(lazy, sphere_exclusion(direct, options).Labels());
}

TEST(UnorderedSeam, VendiScoreReadsTheSeam) {
    DirectionalComparison comparison;
    VendiOptions options;
    const DenseStorage seam = MakeStorage(&Unordered);
    const DenseStorage direct = MakeStorage(&UpperTriangle);

    const double lazy = vendi_score(comparison, options).score;
    EXPECT_EQ(lazy, vendi_score(seam, options).score);
    EXPECT_NE(lazy, vendi_score(direct, options).score);
}

} // namespace
