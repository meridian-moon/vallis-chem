/**
 * @file jarvis_patrick.h
 * @brief Jarvis-Patrick shared-nearest-neighbor clustering.
 */

#ifndef VALLIS_CLUSTER_JARVIS_PATRICK_H
#define VALLIS_CLUSTER_JARVIS_PATRICK_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster {

/** @brief Options for jarvis_patrick over raw input. */
struct JarvisPatrickOptions {
    /// Neighbors per item for the graph; 1 <= k <= n - 1 for n >= 1 items.
    std::size_t k = 0;
    /// Shared neighbors required to link a mutual pair; kmin < k.
    std::size_t kmin = 0;
    /// Worker threads for the graph; 0 selects the hardware concurrency.
    std::size_t num_threads = 0;
    /// Pairwise distances per work unit for the graph; at least one.
    std::size_t chunk_size = 4096;
};

/**
 * @brief Jarvis-Patrick result: labels, members, and the k and kmin used.
 *
 * Clusters are ordered by their smallest member and list members in
 * ascending index. Every item is assigned; an unlinked item is a singleton.
 */
class JarvisPatrickResult : public Result {
public:
    JarvisPatrickResult() = default;
    JarvisPatrickResult(std::vector<Label> labels, Clusters clusters, std::size_t k,
                        std::size_t kmin)
        : Result(std::move(labels), std::move(clusters)), k_(k), kmin_(kmin) {}

    /// Neighbors per item in the graph; 0 on a default-constructed result.
    std::size_t K() const { return k_; }
    /// Shared neighbors required to link; 0 on a default-constructed result.
    std::size_t KMin() const { return kmin_; }
    std::string Method() const override { return "jarvis_patrick"; }

private:
    std::size_t k_ = 0;
    std::size_t kmin_ = 0;
};

/**
 * @brief Jarvis-Patrick clustering over a prebuilt k-nearest-neighbor graph.
 *
 * Items i and j are linked iff each is in the other's row and the two rows
 * share at least kmin items. Clusters are the connected components of the
 * links. Rows exclude their own item, so a self-inclusive formulation's k is
 * this k + 1 and its kmin for a mutual pair is this kmin + 2.
 *
 * :param graph: The neighbor graph.
 * :param kmin: Shared neighbors required to link a mutual pair.
 * :returns: The clustering; empty for a zero-item graph whatever kmin is.
 * :raises std::invalid_argument: If kmin >= graph.K() on a non-empty graph.
 */
JarvisPatrickResult jarvis_patrick(const KNNGraph& graph, std::size_t kmin);

/**
 * @brief Jarvis-Patrick clustering over a precomputed distance matrix.
 *
 * Checks kmin < k before building the graph, then builds it as knn_graph()
 * does and clusters it as the graph overload does.
 *
 * :param storage: Dense, memory-mapped or finalized sparse storage.
 * :param options: k, kmin and threading options.
 * :returns: The clustering; empty for zero items.
 * :raises std::invalid_argument: On knn_graph()'s refusals, or kmin >= k.
 * :raises std::runtime_error: If a distance read is NaN or infinite.
 */
JarvisPatrickResult jarvis_patrick(const distance::StorageBackend& storage,
                                   const JarvisPatrickOptions& options);

/**
 * @brief Jarvis-Patrick clustering over a comparison, evaluated lazily.
 *
 * :param comparison: Distance comparison; cloned once per running unit.
 * :param options: k, kmin and threading options.
 * :returns: The clustering; empty for zero items.
 * :raises std::invalid_argument: On knn_graph()'s refusals, or kmin >= k;
 *     both are checked before any comparison runs.
 * :raises ComparisonError: If the comparison's facts rule out ranking.
 * :raises std::runtime_error: If a comparison returns NaN or infinity.
 */
JarvisPatrickResult jarvis_patrick(distance::Comparison& comparison,
                                   const JarvisPatrickOptions& options);

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_JARVIS_PATRICK_H
