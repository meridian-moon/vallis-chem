/**
 * @file hdbscan_tree.h
 * @brief Internal condensed-tree utilities for HDBSCAN.
 */

#ifndef VALLIS_CLUSTER_SRC_HDBSCAN_TREE_H
#define VALLIS_CLUSTER_SRC_HDBSCAN_TREE_H

#include <cstddef>
#include <vector>

#include "hdbscan_linkage.h"
#include "vallis/chem/cluster/hdbscan.h"
#include "vallis/chem/cluster/types.h"

namespace vallis::chem::cluster::detail {

struct CondensedNode {
    std::size_t parent = 0;
    std::size_t child = 0;
    double value = 0.0;
    std::size_t cluster_size = 0;
};

struct HDBSCANTreeSelection {
    std::vector<Label> labels;
    std::vector<double> probabilities;
};

std::vector<CondensedNode> condense_tree(const std::vector<HDBSCANLinkageNode>& hierarchy,
                                         std::size_t min_cluster_size);

HDBSCANTreeSelection select_clusters(const std::vector<CondensedNode>& condensed_tree,
                                     HDBSCANClusterSelectionMethod cluster_selection_method,
                                     bool allow_single_cluster, double cluster_selection_epsilon,
                                     std::size_t max_cluster_size);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_HDBSCAN_TREE_H
