/**
 * @file diversity_selection.h
 * @brief Farthest-first subset selection and the #Circles coverage measure.
 *
 * Both entry points run on one deterministic kernel and take either a
 * precomputed distance matrix or a comparison evaluated lazily, so a library
 * too large for a full matrix can still be subset. Neither is a clustering:
 * each result names a subset, not a partition.
 */

#ifndef VALLIS_CLUSTER_DIVERSITY_SELECTION_H
#define VALLIS_CLUSTER_DIVERSITY_SELECTION_H

#include <cstddef>
#include <limits>
#include <vector>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster {

/** @brief Where maxmin_select starts when no initial selection is given. */
enum class MaxMinSeed {
    INDEX,    ///< MaxMinOptions::seed.
    MEDOID,   ///< The global medoid; the distance-matrix overload only.
    FARTHEST, ///< The item farthest from item 0, ties to the smaller index.
};

/** @brief Why maxmin_select stopped. */
enum class MaxMinStop {
    COUNT,     ///< The selection reached MaxMinOptions::count.
    THRESHOLD, ///< The best remaining candidate was at or within the threshold.
    EXHAUSTED, ///< No unselected item remained.
};

/** @brief How circles builds its packing. */
enum class CirclesMethod {
    MAX_MIN,    ///< Farthest-first from item 0.
    SEQUENTIAL, ///< The reference greedy pass over input order.
};

/** @brief Options for maxmin_select. */
struct MaxMinOptions {
    /// Total selection size, initial entries included; 0 means no count limit.
    std::size_t count = 0;
    /// Stop before a candidate at or within this distance of the selection.
    /// NaN means unset; at least one of count and threshold is required.
    double threshold = std::numeric_limits<double>::quiet_NaN();
    /// Where to start when initial is empty.
    MaxMinSeed seed_mode = MaxMinSeed::INDEX;
    /// The starting item; read only when seed_mode is Index.
    std::size_t seed = 0;
    /// An existing selection to extend. Non-empty only with the default seed.
    std::vector<std::size_t> initial;
    /// Worker threads for the comparison overload; 0 auto-detects hardware
    /// concurrency. An explicit value is capped at the item count.
    std::size_t num_threads = 0;
    /// Items per work unit, with the same scope as num_threads; at least one.
    std::size_t chunk_size = 256;
};

/** @brief The result of maxmin_select. */
struct MaxMinSelection {
    /// Selected items in selection order, initial entries first.
    std::vector<std::size_t> indices;
    /// Each pick's distance to the earlier selection when it was picked; NaN
    /// for the seed and every initial entry. Never increases after them.
    std::vector<double> pick_distances;
    /// Why the selection stopped.
    MaxMinStop stop = MaxMinStop::EXHAUSTED;
};

/** @brief Options for circles. */
struct CirclesOptions {
    /// Packing construction.
    CirclesMethod method = CirclesMethod::MAX_MIN;
    /// Worker threads for the comparison overload; 0 auto-detects hardware
    /// concurrency. An explicit value is capped at the item count.
    std::size_t num_threads = 0;
    /// Items per work unit, with the same scope as num_threads; at least one.
    std::size_t chunk_size = 256;
};

/**
 * @brief The result of circles: a packing whose members are pairwise more
 * than the threshold apart.
 *
 * Any valid packing is a lower bound on the packing number, so count is a
 * lower bound under either method, and the two methods can disagree.
 */
struct CirclesResult {
    /// Number of members; the #Circles value.
    std::size_t count = 0;
    /// Members in pick order (MaxMin) or input order (Sequential).
    std::vector<std::size_t> members;
    /// The threshold the packing was built at.
    double threshold = std::numeric_limits<double>::quiet_NaN();
    /// The method that built it.
    CirclesMethod method = CirclesMethod::MAX_MIN;
};

/**
 * @brief Farthest-first (MaxMin) selection over a precomputed distance matrix.
 *
 * :param storage: Complete dense or memory-mapped distances.
 * :param options: Stop conditions, seed and threading.
 * :returns: The selection, its pick distances and the stop reason.
 * :raises std::invalid_argument: On an out-of-range enum, incomplete storage,
 *     no items, a zero chunk_size, an invalid count, threshold, seed or
 *     initial set, a non-finite distance read, or, with the Medoid seed, any
 *     non-finite entry or a row sum that overflows.
 */
MaxMinSelection maxmin_select(const distance::StorageBackend& storage,
                              const MaxMinOptions& options);

/**
 * @brief Farthest-first (MaxMin) selection over a lazily evaluated comparison.
 *
 * Only the pairs the selection needs are compared, each through the
 * unordered seam ``pdist()`` fills through, and never a self-pair. That is
 * ``Compare(min(i, j), max(i, j))`` for every comparison in this library but
 * ROCS, the one that overrides the seam.
 *
 * :param comparison: Distances to select over; cloned once per worker.
 * :param options: Stop conditions, seed and threading. The Medoid seed is
 *     refused.
 * :returns: The selection, its pick distances and the stop reason.
 * :raises ComparisonError: If the comparison's facts report a similarity, a
 *     nonzero self-distance, NaN-present data or subset-scored data.
 * :raises std::invalid_argument: As the matrix overload, except that the
 *     Medoid seed is refused outright.
 */
MaxMinSelection maxmin_select(distance::Comparison& comparison, const MaxMinOptions& options);

/**
 * @brief The #Circles packing of a precomputed distance matrix.
 *
 * :param storage: Complete dense or memory-mapped distances.
 * :param threshold: Members are pairwise strictly farther apart than this.
 * :param options: Method and threading.
 * :returns: The packing.
 * :raises std::invalid_argument: On an out-of-range method, incomplete
 *     storage, no items, a zero chunk_size, a NaN, infinite or negative
 *     threshold, or a non-finite distance read.
 */
CirclesResult circles(const distance::StorageBackend& storage, double threshold,
                      const CirclesOptions& options);

/**
 * @brief The #Circles packing of a lazily evaluated comparison.
 *
 * :param comparison: Distances to pack; cloned once per worker.
 * :param threshold: Members are pairwise strictly farther apart than this.
 * :param options: Method and threading.
 * :returns: The packing.
 * :raises ComparisonError: As maxmin_select's comparison overload.
 * :raises std::invalid_argument: As the matrix overload.
 */
CirclesResult circles(distance::Comparison& comparison, double threshold,
                      const CirclesOptions& options);

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_DIVERSITY_SELECTION_H
