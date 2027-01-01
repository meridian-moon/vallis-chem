/**
 * @file sphere_exclusion.cpp
 * @brief Sphere exclusion (leader, Butina and DISE orders) over distance
 * matrices and comparisons.
 */

#include "vallis/chem/cluster/sphere_exclusion.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../detail/interruption.h"
#include "../distance/compare_unordered.h"
#include "chunked_comparisons.h"
#include "distance_access.h"
#include "diversity_validation.h"
#include "sphere_exclusion_engine.h"
#include "threshold_graph.h"

namespace vallis::chem::cluster::detail {

namespace {

using Candidate = std::pair<std::size_t, std::size_t>; // (neighbor_count, index)

std::vector<Candidate> make_sorted_candidates(const ThresholdNeighborGraph& graph) {
    std::vector<Candidate> candidates;
    candidates.reserve(graph.Size());
    for (std::size_t i = 0; i < graph.Size(); ++i) {
        candidates.emplace_back(graph.Neighbors(i).size(), i);
    }
    std::sort(candidates.begin(), candidates.end(), std::greater<>());
    return candidates;
}

// After forming a cluster, recompute unseen-neighbor counts for affected
// candidates to prioritize high-connectivity nodes in remaining items. Only
// the range from the cursor on is live: the consumed prefix is never read
// again, so updating and sorting just that range gives the order the old
// erase-then-sort-everything loop gave, without its quadratic cost.
void reorder_unseen_candidates(std::vector<Candidate>& candidates, std::size_t cursor,
                               const ThresholdNeighborGraph& graph, const std::vector<bool>& seen,
                               const Cluster& new_cluster) {
    std::vector<bool> affected(graph.Size(), false);
    for (const std::size_t member : new_cluster) {
        for (const std::size_t neighbor : graph.Neighbors(member)) {
            if (!seen[neighbor]) {
                affected[neighbor] = true;
            }
        }
    }

    const auto live = candidates.begin() + static_cast<std::ptrdiff_t>(cursor);
    for (auto it = live; it != candidates.end(); ++it) {
        const std::size_t idx = it->second;
        if (!affected[idx]) {
            continue;
        }
        std::size_t unseen_neighbors = 0;
        for (const std::size_t neighbor : graph.Neighbors(idx)) {
            if (!seen[neighbor]) {
                ++unseen_neighbors;
            }
        }
        it->first = unseen_neighbors;
    }
    std::sort(live, candidates.end(), std::greater<>());
}

} // namespace

SphereEngineResult sphere_neighbors_first(const ThresholdNeighborGraph& graph, bool reordering) {
    std::vector<Candidate> candidates = make_sorted_candidates(graph);
    std::vector<bool> seen(graph.Size(), false);
    Clusters clusters;
    clusters.reserve(graph.Size());

    // Reordering sorts the live candidates after every cluster.
    chem::detail::InterruptionPoint interruption;
    std::size_t cursor = 0;
    while (cursor < candidates.size() && candidates[cursor].first > 1) {
        interruption.Check();
        const std::size_t idx = candidates[cursor].second;
        ++cursor;
        if (seen[idx]) {
            continue;
        }

        Cluster cluster;
        cluster.reserve(graph.Neighbors(idx).size());
        cluster.push_back(idx);
        seen[idx] = true;

        for (const std::size_t neighbor : graph.Neighbors(idx)) {
            if (!seen[neighbor]) {
                cluster.push_back(neighbor);
                seen[neighbor] = true;
            }
        }
        clusters.push_back(cluster);

        if (reordering) {
            reorder_unseen_candidates(candidates, cursor, graph, seen, cluster);
        }
    }

    for (; cursor < candidates.size(); ++cursor) {
        const std::size_t idx = candidates[cursor].second;
        if (!seen[idx]) {
            clusters.push_back(Cluster{idx});
            seen[idx] = true;
        }
    }

    return sphere_result_from_clusters(graph.Size(), std::move(clusters));
}

} // namespace vallis::chem::cluster::detail

namespace vallis::chem::cluster {

namespace {

constexpr const char* SPHERE_NAME = "sphere_exclusion";

// Reads a complete condensed matrix serially.
class MatrixSphereSource {
public:
    MatrixSphereSource(const double* data, std::size_t n) : data_(data), n_(n) {}

    void Row(std::size_t center, const std::vector<std::size_t>& targets,
             std::vector<double>& distances) const {
        distances.resize(targets.size());
        for (std::size_t p = 0; p < targets.size(); ++p) {
            distances[p] = detail::dense_distance(data_, n_, center, targets[p]);
        }
    }

    void Nearest(const std::vector<std::size_t>& items, const std::vector<std::size_t>& centers,
                 std::vector<std::size_t>& best, std::vector<double>& best_distance) const {
        best.resize(items.size());
        best_distance.resize(items.size());
        const auto read = [this](std::size_t a, std::size_t b) {
            return detail::dense_distance(data_, n_, a, b);
        };
        chem::detail::InterruptionPoint interruption;
        for (std::size_t p = 0; p < items.size(); ++p) {
            interruption.Check();
            detail::nearest_center(items[p], centers, read, best[p], best_distance[p]);
        }
    }

private:
    const double* data_;
    std::size_t n_;
};

// Runs a comparison in parallel chunks. Each chunk writes only its own slots
// of the output vectors, which are sized before Run() starts; the engine
// reads them, and commits claims, on the caller thread after Run() returns.
class ComparisonSphereSource {
public:
    explicit ComparisonSphereSource(detail::ChunkedComparisons& work) : work_(work) {}

    void Row(std::size_t center, const std::vector<std::size_t>& targets,
             std::vector<double>& distances) {
        distances.resize(targets.size());
        work_.Run(targets.size(),
                  [&](distance::Comparison& local, std::size_t begin, std::size_t end) {
                      chem::detail::InterruptionPoint interruption;
                      for (std::size_t p = begin; p < end; ++p) {
                          interruption.Check();
                          const std::size_t item = targets[p];
                          distances[p] = distance::detail::compare_unordered(local, center, item);
                      }
                  });
    }

    void Nearest(const std::vector<std::size_t>& items, const std::vector<std::size_t>& centers,
                 std::vector<std::size_t>& best, std::vector<double>& best_distance) {
        best.resize(items.size());
        best_distance.resize(items.size());
        work_.Run(
            items.size(), [&](distance::Comparison& local, std::size_t begin, std::size_t end) {
                chem::detail::InterruptionPoint interruption;
                const auto read = [&local, &interruption](std::size_t a, std::size_t b) {
                    interruption.Check();
                    return distance::detail::compare_unordered(local, a, b);
                };
                for (std::size_t p = begin; p < end; ++p) {
                    detail::nearest_center(items[p], centers, read, best[p], best_distance[p]);
                }
            });
    }

private:
    detail::ChunkedComparisons& work_;
};

void validate_sphere_options(const SphereExclusionOptions& options) {
    if (!std::isfinite(options.distance_threshold)) {
        throw std::invalid_argument("sphere_exclusion distance_threshold must be finite");
    }
    if (options.distance_threshold < 0.0) {
        throw std::invalid_argument("sphere_exclusion distance_threshold must be non-negative");
    }
    switch (options.order) {
        case SphereOrder::INPUT:
        case SphereOrder::NEIGHBORS:
        case SphereOrder::PERMUTATION:
            break;
        default:
            throw std::invalid_argument("Unknown sphere_exclusion order");
    }
    switch (options.assignment) {
        case SphereAssignment::FIRST:
        case SphereAssignment::NEAREST:
            break;
        default:
            throw std::invalid_argument("Unknown sphere_exclusion assignment");
    }
    if (options.reordering && options.order != SphereOrder::NEIGHBORS) {
        throw std::invalid_argument("sphere_exclusion reordering requires the Neighbors order");
    }
    if (!options.permutation.empty() && options.order != SphereOrder::PERMUTATION) {
        throw std::invalid_argument("sphere_exclusion permutation requires the Permutation order");
    }
    detail::validate_chunk_size(options.chunk_size, SPHERE_NAME);
}

void validate_sphere_permutation(const SphereExclusionOptions& options, std::size_t n) {
    if (options.order != SphereOrder::PERMUTATION) {
        return;
    }
    if (options.permutation.size() != n) {
        throw std::invalid_argument("sphere_exclusion permutation has " +
                                    std::to_string(options.permutation.size()) + " entries for " +
                                    std::to_string(n) + " items");
    }
    std::vector<bool> used(n, false);
    for (const std::size_t index : options.permutation) {
        if (index >= n) {
            throw std::invalid_argument("sphere_exclusion permutation entry " +
                                        std::to_string(index) + " is outside the item range");
        }
        if (used[index]) {
            throw std::invalid_argument("sphere_exclusion permutation repeats item " +
                                        std::to_string(index));
        }
        used[index] = true;
    }
}

// The clustering convention (butina, dbscan): no items give an empty result,
// and one item is its own center.
SphereExclusionResult small_sphere_result(std::size_t n) {
    if (n == 1) {
        return SphereExclusionResult(std::vector<Label>{0}, Clusters{Cluster{0}},
                                     std::vector<std::size_t>{0});
    }
    return {};
}

SphereExclusionResult to_public_result(detail::SphereEngineResult result) {
    return {std::move(result.labels), std::move(result.clusters), std::move(result.centers)};
}

ThresholdGraphOptions neighbor_graph_options(const SphereExclusionOptions& options) {
    ThresholdGraphOptions graph_options;
    graph_options.threshold = options.distance_threshold;
    graph_options.num_threads = options.num_threads;
    graph_options.chunk_size = options.chunk_size;
    graph_options.max_graph_bytes = options.max_graph_bytes;
    graph_options.caller = SPHERE_NAME;
    return graph_options;
}

const std::vector<std::size_t>* permutation_or_null(const SphereExclusionOptions& options) {
    return options.order == SphereOrder::PERMUTATION ? &options.permutation : nullptr;
}

} // namespace

SphereExclusionResult sphere_exclusion(const distance::StorageBackend& storage,
                                       const SphereExclusionOptions& options) {
    validate_sphere_options(options);
    // Refused rather than ignored: a budget the matrix path never reads would
    // read as protection that is not there.
    if (options.max_graph_bytes != 0) {
        throw std::invalid_argument(
            "sphere_exclusion max_graph_bytes applies only when clustering from "
            "a comparison");
    }
    detail::validate_complete_distance_storage(storage, SPHERE_NAME);
    const std::size_t n = storage.NumSamples();
    validate_sphere_permutation(options, n);
    if (n < 2) {
        return small_sphere_result(n);
    }

    const double* data = storage.Data();
    const MatrixSphereSource source(data, n);
    detail::SphereEngineResult result;
    if (options.order == SphereOrder::NEIGHBORS) {
        // The graph would read a NaN as "not a neighbor" and carry on, while
        // the ordered sources raise on the same matrix; scanning first makes
        // every order refuse it.
        chem::detail::InterruptionPoint interruption;
        std::size_t k = 0;
        for (std::size_t i = 0; i < n; ++i) {
            interruption.Check();
            for (std::size_t j = i + 1; j < n; ++j, ++k) {
                if (!std::isfinite(data[k])) {
                    throw detail::non_finite_distance_error(SPHERE_NAME, i, j);
                }
            }
        }
        ThresholdGraphOptions graph_options;
        graph_options.threshold = options.distance_threshold;
        // Capped at the item count, as ChunkedComparisons caps its own: the
        // graph builder parallelizes over pairs, so a huge request could
        // otherwise launch pair-count-scale workers.
        graph_options.num_threads = detail::capped_threads(options.num_threads, n);
        graph_options.chunk_size = options.chunk_size;
        result = detail::sphere_neighbors_first(BuildThresholdNeighborGraph(storage, graph_options),
                                                options.reordering);
    } else {
        result = detail::sphere_ordered_first(source, n, permutation_or_null(options),
                                              options.distance_threshold);
    }
    if (options.assignment == SphereAssignment::NEAREST) {
        detail::sphere_assign_nearest(source, n, result);
    }
    return to_public_result(std::move(result));
}

SphereExclusionResult sphere_exclusion(distance::Comparison& comparison,
                                       const SphereExclusionOptions& options) {
    validate_sphere_options(options);
    detail::validate_comparison_facts(comparison, SPHERE_NAME);
    // Only the Neighbors order builds a graph, so a budget on any other
    // would be read by nothing.
    if (options.max_graph_bytes != 0 && options.order != SphereOrder::NEIGHBORS) {
        throw std::invalid_argument(
            "sphere_exclusion max_graph_bytes requires the Neighbors order");
    }
    const std::size_t n = comparison.Size();
    validate_sphere_permutation(options, n);
    if (n < 2) {
        // Nothing to cluster, but the neighbor order's trivial graph still
        // answers to an explicit budget.
        if (options.order == SphereOrder::NEIGHBORS) {
            BuildThresholdNeighborGraph(comparison, neighbor_graph_options(options));
        }
        return small_sphere_result(n);
    }

    detail::SphereEngineResult result;
    if (options.order == SphereOrder::NEIGHBORS) {
        result = detail::sphere_neighbors_first(
            BuildThresholdNeighborGraph(comparison, neighbor_graph_options(options)),
            options.reordering);
    }
    detail::ChunkedComparisons work(comparison, n, options.num_threads, options.chunk_size);
    ComparisonSphereSource source(work);
    if (options.order != SphereOrder::NEIGHBORS) {
        result = detail::sphere_ordered_first(source, n, permutation_or_null(options),
                                              options.distance_threshold);
    }
    if (options.assignment == SphereAssignment::NEAREST) {
        detail::sphere_assign_nearest(source, n, result);
    }
    return to_public_result(std::move(result));
}

} // namespace vallis::chem::cluster
