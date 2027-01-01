/**
 * @file agglomerative.h
 * @brief Hierarchical agglomerative clustering over precomputed distances, or a
 *        comparison for single linkage.
 */

#ifndef VALLIS_CLUSTER_AGGLOMERATIVE_H
#define VALLIS_CLUSTER_AGGLOMERATIVE_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster {

/**
 * @brief Linkage update method for agglomerative clustering.
 */
enum class AgglomerativeLinkageMethod { SINGLE, COMPLETE, AVERAGE, WEIGHTED };

/**
 * @brief Options for hierarchical agglomerative clustering.
 */
struct AgglomerativeOptions {
    std::size_t n_clusters = 2; ///< Number of clusters to form; ignored if distance_threshold >= 0.
    double distance_threshold =
        -1.0; ///< Stop merging above this distance; negative means use n_clusters instead.
    AgglomerativeLinkageMethod linkage =
        AgglomerativeLinkageMethod::AVERAGE; ///< Linkage update method.
    bool compute_full_tree = true;           ///< Build full dendrogram even when stopping early.
    /// Worker threads; 0 asks for every core for the passes over the input and
    /// at most 8 for the step loop. A comparison that runs OpenEye code gets one
    /// worker under a memory-pool mode that is not thread-safe
    /// (vallis/chem/distance/detail/pool_mode.h).
    std::size_t num_threads = 0;
    std::size_t chunk_size = 4096; ///< Rows per chunk of the initial passes over the distances;
                                   ///< clamped to the row count.
};

/**
 * @brief Agglomerative clustering result with labels and merge tree metadata.
 */
class AgglomerativeResult : public Result {
public:
    AgglomerativeResult() = default;
    AgglomerativeResult(std::vector<Label> labels, Clusters members,
                        std::vector<std::size_t> children_left,
                        std::vector<std::size_t> children_right, std::vector<double> distances,
                        std::vector<std::size_t> cluster_sizes)
        : Result(std::move(labels), std::move(members)),
          children_left_(std::move(children_left)),
          children_right_(std::move(children_right)),
          distances_(std::move(distances)),
          cluster_sizes_(std::move(cluster_sizes)) {}

    /** @brief Left child node index per merge. */
    const std::vector<std::size_t>& ChildrenLeft() const { return children_left_; }
    /** @brief Right child node index per merge. */
    const std::vector<std::size_t>& ChildrenRight() const { return children_right_; }
    /** @brief Merge distance per merge. */
    const std::vector<double>& Distances() const { return distances_; }
    /** @brief Merged cluster size per merge. */
    const std::vector<std::size_t>& ClusterSizes() const { return cluster_sizes_; }

    std::string Method() const override { return "agglomerative"; }

private:
    std::vector<std::size_t> children_left_;
    std::vector<std::size_t> children_right_;
    std::vector<double> distances_;
    std::vector<std::size_t> cluster_sizes_;
};

/**
 * @brief Cluster a complete precomputed distance matrix with agglomerative clustering.
 *
 * Single linkage is built from the minimum spanning tree in O(N) memory beyond
 * the matrix; its merges at a tied height come in the tree's order. Complete,
 * average and weighted linkage are built from one condensed matrix over the
 * live clusters, about one copy of the input beyond it. Every linkage requires
 * finite input distances; for single linkage a zero is read as +0.0, while the
 * other three copy the input's zero through, so a -0.0 input can reach
 * Distances(). A derived cluster distance that overflows to +inf is clustered
 * normally, not refused.
 *
 * :param storage: Complete pairwise distance storage.
 * :param options: Agglomerative clustering options; single linkage does not
 *     read chunk_size.
 * :returns: Labels, clusters, and merge tree metadata.
 * :raises std::invalid_argument: If options are invalid or storage is incomplete.
 * :raises std::runtime_error: If a linkage reads a non-finite input distance,
 *     naming the pair.
 */
AgglomerativeResult agglomerative(const distance::StorageBackend& storage,
                                  const AgglomerativeOptions& options);

/**
 * @brief Cluster from a comparison with single linkage, holding no matrix.
 *
 * Prim's algorithm compares every pair exactly once and holds O(N), plus one
 * comparison clone per worker. The result equals the storage overload's over
 * a matrix filled through Compare(min(i, j), max(i, j)), for every
 * num_threads, provided the comparison is repeatable: Compare(i, j) returns a
 * bit-identical value on every call and every clone, whatever that clone
 * scored before. ROCS passes the clone-history half of that on the fixtures
 * that measure it, now that every search builds its own overlay, and is
 * refused all the same: OEShape promises no bit identity, so those fixtures
 * are a measurement rather than a guarantee, and the whole-graph half of the
 * evidence cannot be gathered while it is refused. See
 * src/cluster/diversity_validation.h.
 *
 * :param comparison: The comparison; cloned, never called itself.
 * :param options: Agglomerative clustering options; linkage must be SINGLE.
 * :returns: Labels, clusters, and merge tree metadata.
 * :raises std::invalid_argument: If options are invalid, linkage is not SINGLE,
 *     or n_clusters exceeds the item count without a distance_threshold.
 * :raises ComparisonError: If the comparison does not declare
 *     Comparison::IsRepeatable(), as ROCS does not, or reports
 *     similarities, a non-zero self-distance, or missing='propagate'.
 * :raises std::runtime_error: If a distance is non-finite, naming the pair.
 */
AgglomerativeResult agglomerative(distance::Comparison& comparison,
                                  const AgglomerativeOptions& options);

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_AGGLOMERATIVE_H
