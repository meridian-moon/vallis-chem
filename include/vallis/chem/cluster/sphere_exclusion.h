/**
 * @file sphere_exclusion.h
 * @brief Sphere-exclusion clustering: leader, Butina and DISE orders.
 */

#ifndef VALLIS_CLUSTER_SPHERE_EXCLUSION_H
#define VALLIS_CLUSTER_SPHERE_EXCLUSION_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster {

/** @brief Order in which sphere exclusion takes centers. */
enum class SphereOrder {
    INPUT,       ///< Ascending item index (leader clustering).
    NEIGHBORS,   ///< Descending neighbor count (Butina).
    PERMUTATION, ///< SphereExclusionOptions::permutation (DISE).
};

/** @brief How non-center items are assigned to centers. */
enum class SphereAssignment {
    FIRST,   ///< The first sphere that reaches the item.
    NEAREST, ///< The nearest center; ties to the earlier center.
};

/** @brief Options for sphere_exclusion. */
struct SphereExclusionOptions {
    /// Items at or within this distance of a center join its sphere.
    double distance_threshold = 0.0;
    /// Order in which centers are taken.
    SphereOrder order = SphereOrder::INPUT;
    /// A complete permutation of the item indices; required with, and only
    /// with, SphereOrder::PERMUTATION.
    std::vector<std::size_t> permutation;
    /// Recompute unclaimed neighbor counts after each cluster, as Butina's
    /// reordering does; SphereOrder::NEIGHBORS only.
    bool reordering = false;
    /// How non-center items are assigned once the centers are fixed.
    SphereAssignment assignment = SphereAssignment::FIRST;
    /// Worker threads: the threshold graph under the neighbor order, and
    /// the comparisons on a comparison; 0 selects the hardware concurrency.
    std::size_t num_threads = 0;
    /// Pairs or items per work unit; at least one.
    std::size_t chunk_size = 4096;
    /// Comparison overload under SphereOrder::NEIGHBORS only: the most
    /// memory the threshold graph may take, in bytes. 0 applies the default
    /// limit, the larger of the condensed matrix the graph replaces and
    /// 1 GiB. Any other value is refused everywhere else.
    std::size_t max_graph_bytes = 0;
};

/**
 * @brief Sphere-exclusion result: labels, members and one center per cluster.
 *
 * Clusters are in center order and list their center first, then the other
 * members in ascending index. Every item is assigned, and an item's label is
 * its cluster's position.
 */
class SphereExclusionResult : public Result {
public:
    SphereExclusionResult() = default;
    SphereExclusionResult(std::vector<Label> labels, Clusters clusters,
                          std::vector<std::size_t> centers)
        : Result(std::move(labels), std::move(clusters)), centers_(std::move(centers)) {}

    /// One center per cluster, in cluster order; Centers()[i] is
    /// Members()[i][0].
    const std::vector<std::size_t>& Centers() const { return centers_; }
    std::string Method() const override { return "sphere_exclusion"; }

private:
    std::vector<std::size_t> centers_;
};

/**
 * @brief Sphere exclusion over a precomputed distance matrix.
 *
 * Takes centers in the configured order. Each center claims every unclaimed
 * item j with d(center, j) <= distance_threshold. Under
 * SphereOrder::NEIGHBORS with SphereAssignment::FIRST the result equals
 * butina() with the same threshold and reordering. Nearest
 * assignment then moves each non-center item to its nearest center, with
 * ties going to the earlier center; the centers do not change.
 *
 * :param storage: Complete dense or memory-mapped distance storage.
 * :param options: Threshold, order, assignment and threading options.
 * :returns: The clustering; empty for zero items.
 * :raises std::invalid_argument: On a non-finite or negative threshold, an
 *     unknown order or assignment, reordering without the neighbor order, a
 *     permutation that is not a complete permutation of the items (or is
 *     given with another order), a zero chunk_size, a non-zero
 *     max_graph_bytes, or sparse or data-less storage.
 * :raises std::runtime_error: If a distance read is NaN or infinite. Under
 *     the neighbor order every distance is read up front.
 */
SphereExclusionResult sphere_exclusion(const distance::StorageBackend& storage,
                                       const SphereExclusionOptions& options);

/**
 * @brief Sphere exclusion over a comparison, evaluated lazily.
 *
 * Under SphereOrder::INPUT and SphereOrder::PERMUTATION each center
 * compares against the still-unclaimed items in parallel chunks. Those
 * reads, and nearest assignment's, go through the unordered seam pdist()
 * fills through, which is Compare(min(i, j), max(i, j)) for every comparison
 * in this library but ROCS, the one that overrides the seam. Under
 * SphereOrder::NEIGHBORS the threshold graph is
 * built in two passes over every pair, one to count each item's neighbors
 * and one to record them, at 16 bytes per within-threshold pair plus 16 per
 * item on a 64-bit platform; its exact size is known before it is allocated,
 * so a graph above max_graph_bytes (or the default limit) is refused rather
 * than attempted. That order reads Compare(min(i, j), max(i, j)) itself, so a
 * Neighbors run with SphereAssignment::NEAREST takes its graph from Compare
 * and its assignment from the seam. No comparison in this library can see the
 * two differ: ROCS is the only one that overrides the seam, and the graph
 * builder refuses it before either read happens.
 * Nearest assignment compares every non-center item with every center. The
 * result equals the matrix overload's on the same distances, for every
 * num_threads and chunk_size.
 *
 * Precondition under SphereOrder::NEIGHBORS: Compare(i, j) returns a
 * bit-identical value for a pair on every call and every clone. A comparison
 * that changes a row's neighbor count between the passes is refused; one
 * that swaps neighbors while keeping every count is outside the contract.
 *
 * :param comparison: Distance comparison; cloned once per running chunk.
 * :param options: Threshold, order, assignment and threading options.
 * :returns: The clustering; empty for zero items.
 * :raises std::invalid_argument: On the matrix overload's option refusals
 *     other than max_graph_bytes, or a non-zero max_graph_bytes with an
 *     order other than SphereOrder::NEIGHBORS.
 * :raises ComparisonError: If the comparison's facts rule out ranking its
 *     distances; or, under SphereOrder::NEIGHBORS, if it does not declare
 *     Comparison::IsRepeatable(), as ROCS does not.
 * :raises std::runtime_error: If a comparison returns NaN or infinity.
 * :raises std::length_error: If the threshold graph would exceed its limit.
 * :raises std::logic_error: If the graph's two passes disagree on a row's
 *     size.
 */
SphereExclusionResult sphere_exclusion(distance::Comparison& comparison,
                                       const SphereExclusionOptions& options);

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_SPHERE_EXCLUSION_H
