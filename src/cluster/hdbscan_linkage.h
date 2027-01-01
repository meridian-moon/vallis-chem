/**
 * @file hdbscan_linkage.h
 * @brief Internal MST and single-linkage utilities for HDBSCAN.
 */

#ifndef VALLIS_CLUSTER_SRC_HDBSCAN_LINKAGE_H
#define VALLIS_CLUSTER_SRC_HDBSCAN_LINKAGE_H

#include <cstddef>
#include <vector>

namespace vallis::chem::cluster::detail {

struct HDBSCANMSTEdge {
    std::size_t current_node = 0;
    std::size_t next_node = 0;
    double distance = 0.0;
};

struct HDBSCANLinkageNode {
    std::size_t left_node = 0;
    std::size_t right_node = 0;
    double value = 0.0;
    std::size_t cluster_size = 0;
};

std::vector<HDBSCANLinkageNode> make_hdbscan_single_linkage(std::vector<HDBSCANMSTEdge> mst,
                                                            std::size_t n_samples);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_HDBSCAN_LINKAGE_H
