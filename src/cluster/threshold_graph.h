/**
 * @file threshold_graph.h
 * @brief Internal threshold-neighbor graph utilities for clustering algorithms.
 */

#ifndef VALLIS_CLUSTER_SRC_THRESHOLD_GRAPH_H
#define VALLIS_CLUSTER_SRC_THRESHOLD_GRAPH_H

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster {

struct ThresholdGraphOptions {
    double threshold = 0.0;
    std::size_t num_threads = 0;
    std::size_t chunk_size = 4096;
    // Comparison builds only: the most memory the graph may take, in bytes;
    // 0 applies detail::default_threshold_graph_limit.
    std::size_t max_graph_bytes = 0;
    // Comparison builds only: the entry point the diagnostics name.
    const char* caller = "threshold_graph";
};

class NeighborRange {
public:
    NeighborRange(const std::size_t* begin, const std::size_t* end);

    const std::size_t* begin() const;
    const std::size_t* end() const;
    std::size_t size() const;
    bool empty() const;

private:
    const std::size_t* begin_;
    const std::size_t* end_;
};

class ThresholdNeighborGraph {
public:
    explicit ThresholdNeighborGraph(std::vector<std::vector<std::size_t>> neighbors);
    ThresholdNeighborGraph(std::vector<std::size_t> offsets, std::vector<std::size_t> indices);

    std::size_t Size() const;
    NeighborRange Neighbors(std::size_t index) const;

private:
    std::vector<std::size_t> offsets_;
    std::vector<std::size_t> indices_;
};

ThresholdNeighborGraph BuildThresholdNeighborGraph(const distance::StorageBackend& storage,
                                                   const ThresholdGraphOptions& options);

// The storage overload's graph over a matrix filled through Compare(i, j),
// built without the matrix: every pair is compared once to size each row and
// once more to fill it. Both passes must therefore see the same value for a
// pair, so Compare must be repeatable on every call and every clone; a row
// whose passes disagree in size throws std::logic_error. A non-finite
// distance throws std::runtime_error, and a graph larger than its limit
// throws std::length_error before it is allocated.
ThresholdNeighborGraph BuildThresholdNeighborGraph(distance::Comparison& comparison,
                                                   const ThresholdGraphOptions& options);

namespace detail {

// Bytes of the graph over n items with `edges` within-threshold pairs i < j:
// n + 1 offsets and n + 2 * edges indices. Throws std::length_error when the
// size does not fit a size_t.
std::size_t threshold_graph_bytes(std::size_t n, std::size_t edges);

// The larger of the condensed matrix the graph replaces and 1 GiB. Throws
// std::length_error when the matrix size does not fit a size_t.
std::size_t default_threshold_graph_limit(std::size_t n);

// The limit a comparison build enforces: max_graph_bytes when it is non-zero,
// the default otherwise. The builder calls this rather than choosing itself.
std::size_t threshold_graph_limit(std::size_t n, std::size_t max_graph_bytes);

inline std::runtime_error non_finite_distance_error(const std::string& caller, std::size_t a,
                                                    std::size_t b) {
    return std::runtime_error(caller + " read a non-finite distance between items " +
                              std::to_string(a) + " and " + std::to_string(b));
}

// HDBSCAN's core distance treats an item's own distance as 0, which a negative
// distance would undercut; the streaming core pass has no such zero to compare.
inline std::runtime_error negative_distance_error(const std::string& caller, std::size_t a,
                                                  std::size_t b) {
    return std::runtime_error(caller + " read a negative distance between items " +
                              std::to_string(a) + " and " + std::to_string(b));
}

} // namespace detail

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_SRC_THRESHOLD_GRAPH_H
