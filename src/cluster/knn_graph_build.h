/**
 * @file knn_graph_build.h
 * @brief knn_graph builders shared with jarvis_patrick, parameterized by the
 * public entry point's name so that each caller's messages name itself.
 */

#ifndef VALLIS_CLUSTER_SRC_KNN_GRAPH_BUILD_H
#define VALLIS_CLUSTER_SRC_KNN_GRAPH_BUILD_H

#include <cstddef>
#include <stdexcept>
#include <string>

#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster::detail {

// For n >= 1. One item has no other item to be near, so no k fits it.
inline void validate_knn_k(std::size_t n, std::size_t k, const std::string& caller) {
    if (n == 1) {
        throw std::invalid_argument(caller +
                                    " needs at least two items: a single item has no neighbors");
    }
    if (k == 0 || k > n - 1) {
        throw std::invalid_argument(caller + " k must be between 1 and " + std::to_string(n - 1) +
                                    " for " + std::to_string(n) + " items, got " +
                                    std::to_string(k));
    }
}

KNNGraph build_knn_graph(const distance::StorageBackend& storage, const KNNGraphOptions& options,
                         const std::string& caller);

KNNGraph build_knn_graph(distance::Comparison& comparison, const KNNGraphOptions& options,
                         const std::string& caller);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_KNN_GRAPH_BUILD_H
