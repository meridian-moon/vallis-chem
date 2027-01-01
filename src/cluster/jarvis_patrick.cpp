/**
 * @file jarvis_patrick.cpp
 * @brief Jarvis-Patrick clustering over a KNNGraph and over raw input.
 */

#include "vallis/chem/cluster/jarvis_patrick.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../detail/interruption.h"
#include "diversity_validation.h"
#include "knn_graph_build.h"

namespace vallis::chem::cluster {

namespace {

constexpr const char* JARVIS_PATRICK_NAME = "jarvis_patrick";

class JarvisPatrickUnionFind {
public:
    explicit JarvisPatrickUnionFind(std::size_t n) : parent_(n) {
        std::iota(parent_.begin(), parent_.end(), std::size_t{0});
    }

    std::size_t Find(std::size_t x) {
        while (parent_[x] != x) {
            parent_[x] = parent_[parent_[x]];
            x = parent_[x];
        }
        return x;
    }

    void Union(std::size_t a, std::size_t b) {
        const std::size_t root_a = Find(a);
        const std::size_t root_b = Find(b);
        if (root_a != root_b) {
            parent_[std::max(root_a, root_b)] = std::min(root_a, root_b);
        }
    }

private:
    std::vector<std::size_t> parent_;
};

void validate_kmin(std::size_t kmin, std::size_t k) {
    if (kmin >= k) {
        throw std::invalid_argument(
            std::string(JARVIS_PATRICK_NAME) + " kmin must be less than k = " + std::to_string(k) +
            ", got " + std::to_string(kmin) + "; a mutual pair shares at most k - 1 neighbors");
    }
}

// Raw-input validation in the shared order: chunk_size, zero items, k, then
// kmin, so a bad kmin costs no comparison. Returns false for zero items.
bool validate_raw(std::size_t n, const JarvisPatrickOptions& options) {
    detail::validate_chunk_size(options.chunk_size, JARVIS_PATRICK_NAME);
    if (n == 0) {
        return false;
    }
    detail::validate_knn_k(n, options.k, JARVIS_PATRICK_NAME);
    validate_kmin(options.kmin, options.k);
    return true;
}

KNNGraphOptions graph_options(const JarvisPatrickOptions& options) {
    KNNGraphOptions graph;
    graph.k = options.k;
    graph.num_threads = options.num_threads;
    graph.chunk_size = options.chunk_size;
    return graph;
}

} // namespace

JarvisPatrickResult jarvis_patrick(const KNNGraph& graph, std::size_t kmin) {
    const std::size_t n = graph.NumItems();
    const std::size_t k = graph.K();
    if (n == 0) {
        return {{}, {}, k, kmin};
    }
    validate_kmin(kmin, k);

    // Rows are stored by (distance, index); membership tests and the
    // intersection need them by index.
    std::vector<std::size_t> sorted = graph.Indices();
    const auto width = static_cast<std::ptrdiff_t>(k);
    const auto row = [&sorted, width](std::size_t i) {
        return sorted.begin() + static_cast<std::ptrdiff_t>(i) * width;
    };
    for (std::size_t i = 0; i < n; ++i) {
        std::sort(row(i), row(i) + width);
    }

    JarvisPatrickUnionFind sets(n);
    chem::detail::InterruptionPoint interruption;
    for (std::size_t i = 0; i < n; ++i) {
        interruption.Check();
        const auto row_i = row(i);
        for (auto slot = row_i; slot != row_i + width; ++slot) {
            const std::size_t j = *slot;
            // A link needs both directions, so j < i is decided from j's row.
            if (j < i) {
                continue;
            }
            const auto row_j = row(j);
            if (!std::binary_search(row_j, row_j + width, i)) {
                continue;
            }
            std::size_t shared = 0;
            auto a = row_i;
            auto b = row_j;
            while (a != row_i + width && b != row_j + width) {
                if (*a < *b) {
                    ++a;
                } else if (*b < *a) {
                    ++b;
                } else {
                    ++shared;
                    ++a;
                    ++b;
                }
            }
            if (shared >= kmin) {
                sets.Union(i, j);
            }
        }
    }

    // Ascending items meet each component first at its smallest member, which
    // orders clusters by smallest member and lists members ascending.
    const std::size_t unassigned = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> label_of_root(n, unassigned);
    std::vector<Label> labels(n);
    Clusters clusters;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t root = sets.Find(i);
        if (label_of_root[root] == unassigned) {
            label_of_root[root] = clusters.size();
            clusters.emplace_back();
        }
        labels[i] = static_cast<Label>(label_of_root[root]);
        clusters[label_of_root[root]].push_back(i);
    }
    return {std::move(labels), std::move(clusters), k, kmin};
}

JarvisPatrickResult jarvis_patrick(const distance::StorageBackend& storage,
                                   const JarvisPatrickOptions& options) {
    if (!validate_raw(storage.NumSamples(), options)) {
        return {{}, {}, options.k, options.kmin};
    }
    return jarvis_patrick(
        detail::build_knn_graph(storage, graph_options(options), JARVIS_PATRICK_NAME),
        options.kmin);
}

JarvisPatrickResult jarvis_patrick(distance::Comparison& comparison,
                                   const JarvisPatrickOptions& options) {
    if (!validate_raw(comparison.Size(), options)) {
        return {{}, {}, options.k, options.kmin};
    }
    return jarvis_patrick(
        detail::build_knn_graph(comparison, graph_options(options), JARVIS_PATRICK_NAME),
        options.kmin);
}

} // namespace vallis::chem::cluster
