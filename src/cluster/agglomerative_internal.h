/**
 * @file agglomerative_internal.h
 * @brief Dendrogram helpers shared by the linkage kernel and its test oracle.
 *
 * `labels_from_cut` cuts a merge tree into labels. Both the production path and
 * the frozen 5.20.0 oracle must cut with the same code: two copies would let a
 * divergence between them read as a kernel defect.
 */

#ifndef VALLIS_CLUSTER_SRC_AGGLOMERATIVE_INTERNAL_H
#define VALLIS_CLUSTER_SRC_AGGLOMERATIVE_INTERNAL_H

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <utility>
#include <vector>

#include "../detail/interruption.h"
#include "vallis/chem/cluster/agglomerative.h"

namespace vallis::chem::cluster::detail {

class LeafUnionFind {
public:
    explicit LeafUnionFind(std::size_t n) : parent_(n), rank_(n, 0) {
        for (std::size_t i = 0; i < n; ++i) {
            parent_[i] = i;
        }
    }

    std::size_t Find(std::size_t node) {
        std::size_t root = node;
        while (parent_[root] != root) {
            root = parent_[root];
        }
        while (parent_[node] != root) {
            const std::size_t next = parent_[node];
            parent_[node] = root;
            node = next;
        }
        return root;
    }

    std::size_t Union(std::size_t left, std::size_t right) {
        std::size_t left_root = Find(left);
        std::size_t right_root = Find(right);
        if (left_root == right_root) {
            return left_root;
        }
        if (rank_[left_root] < rank_[right_root]) {
            std::swap(left_root, right_root);
        }
        parent_[right_root] = left_root;
        if (rank_[left_root] == rank_[right_root]) {
            ++rank_[left_root];
        }
        return left_root;
    }

private:
    std::vector<std::size_t> parent_;
    std::vector<std::size_t> rank_;
};

/// The dendrogram's node count: n leaves plus n-1 internal nodes.
inline std::size_t max_node_count(std::size_t n_samples) {
    return n_samples == 0 ? 0 : (2 * n_samples - 1);
}

inline std::vector<Label> labels_from_cut(const std::vector<std::size_t>& children_left,
                                          const std::vector<std::size_t>& children_right,
                                          const std::vector<double>& distances,
                                          std::size_t n_samples,
                                          const AgglomerativeOptions& options) {
    if (n_samples == 0) {
        return {};
    }

    LeafUnionFind union_find(n_samples);
    std::vector<std::size_t> representatives(max_node_count(n_samples), 0);
    for (std::size_t i = 0; i < n_samples; ++i) {
        representatives[i] = i;
    }

    const bool cut_by_threshold = options.distance_threshold >= 0.0;
    const std::size_t merges_to_apply =
        cut_by_threshold ? distances.size() : n_samples - options.n_clusters;

    for (std::size_t merge = 0; merge < distances.size(); ++merge) {
        if (merge >= merges_to_apply) {
            break;
        }
        if (cut_by_threshold && distances[merge] > options.distance_threshold) {
            break;
        }

        const std::size_t left = children_left[merge];
        const std::size_t right = children_right[merge];
        const std::size_t root = union_find.Union(representatives[left], representatives[right]);
        representatives[n_samples + merge] = union_find.Find(root);
    }

    std::vector<Label> labels(n_samples, NOISE_LABEL);
    std::vector<std::size_t> roots;
    roots.reserve(n_samples);
    // Every item searches the roots found so far.
    chem::detail::InterruptionPoint interruption;
    for (std::size_t i = 0; i < n_samples; ++i) {
        interruption.Check();
        const std::size_t root = union_find.Find(i);
        auto iter = std::find(roots.begin(), roots.end(), root);
        if (iter == roots.end()) {
            roots.push_back(root);
            labels[i] = static_cast<Label>(roots.size() - 1);
        } else {
            labels[i] =
                static_cast<Label>(static_cast<std::size_t>(std::distance(roots.begin(), iter)));
        }
    }

    return labels;
}

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_AGGLOMERATIVE_INTERNAL_H
