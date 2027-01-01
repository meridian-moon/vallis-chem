/**
 * @file hdbscan_linkage.cpp
 * @brief Internal MST and single-linkage utilities for HDBSCAN.
 */

#include "hdbscan_linkage.h"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace vallis::chem::cluster::detail {

namespace {

class HDBSCANLinkageUnionFind {
public:
    explicit HDBSCANLinkageUnionFind(std::size_t n_samples)
        : parent_(2 * n_samples - 1, kInvalid),
          size_(2 * n_samples - 1, 0),
          next_label_(n_samples) {
        for (std::size_t i = 0; i < n_samples; ++i) {
            size_[i] = 1;
        }
    }

    // Two-pass path compression flattens union-find trees to maintain O(α(n)) amortized time.
    std::size_t Find(std::size_t node) {
        std::size_t root = node;
        while (parent_[root] != kInvalid) {
            root = parent_[root];
        }
        while (parent_[node] != kInvalid && parent_[node] != root) {
            const std::size_t next = parent_[node];
            parent_[node] = root;
            node = next;
        }
        return root;
    }

    std::size_t Union(std::size_t left, std::size_t right) {
        const std::size_t label = next_label_++;
        parent_[left] = label;
        parent_[right] = label;
        size_[label] = size_[left] + size_[right];
        return label;
    }

    std::size_t Size(std::size_t node) const { return size_[node]; }

private:
    static constexpr std::size_t kInvalid = std::numeric_limits<std::size_t>::max();

    std::vector<std::size_t> parent_;
    std::vector<std::size_t> size_;
    std::size_t next_label_;
};

} // namespace

std::vector<HDBSCANLinkageNode> make_hdbscan_single_linkage(std::vector<HDBSCANMSTEdge> mst,
                                                            std::size_t n_samples) {
    if (n_samples == 0) {
        return {};
    }
    if (mst.size() + 1 != n_samples) {
        throw std::invalid_argument("MST edge count must be n_samples - 1");
    }

    std::sort(mst.begin(), mst.end(), [](const HDBSCANMSTEdge& lhs, const HDBSCANMSTEdge& rhs) {
        if (lhs.distance != rhs.distance) {
            return lhs.distance < rhs.distance;
        }
        if (lhs.current_node != rhs.current_node) {
            return lhs.current_node < rhs.current_node;
        }
        return lhs.next_node < rhs.next_node;
    });

    HDBSCANLinkageUnionFind union_find(n_samples);
    std::vector<HDBSCANLinkageNode> linkage;
    linkage.reserve(mst.size());

    for (const HDBSCANMSTEdge& edge : mst) {
        const std::size_t left = union_find.Find(edge.current_node);
        const std::size_t right = union_find.Find(edge.next_node);
        const std::size_t cluster_size = union_find.Size(left) + union_find.Size(right);
        linkage.push_back(HDBSCANLinkageNode{left, right, edge.distance, cluster_size});
        union_find.Union(left, right);
    }

    return linkage;
}

} // namespace vallis::chem::cluster::detail
