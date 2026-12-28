/**
 * @file cdist.h
 * @brief Cross-distance computation engine.
 */

#ifndef VALLIS_DISTANCE_CDIST_H
#define VALLIS_DISTANCE_CDIST_H

#include <cstddef>
#include <functional>

namespace vallis::chem::distance {

class Comparison;

/**
 * @brief Options for controlling cross-distance computation.
 */
struct CDistOptions {
    std::size_t num_threads = 0;  ///< Number of threads (0 = auto-detect)
    std::size_t chunk_size = 256; ///< Number of pairs per work unit
    /// Distance cutoff: when positive, values above it are written as 0.0.
    /// 0.0 means no cutoff. Refused for a comparison that reports similarities.
    double cutoff = 0.0;

    /// Progress callback: (completed_pairs, total_pairs)
    std::function<void(std::size_t completed, std::size_t total)> progress;
};

/**
 * @brief Compute cross-distances between two item sets packed in one comparison.
 *
 * The comparison must have been constructed with items [set_a..., set_b...].
 * n_a items from set A, comparison.Size() - n_a items from set B.
 * Output is a flat array of size n_a * n_b in row-major order.
 *
 * A positive ``options.cutoff`` zeroes values above it, which for a similarity
 * would discard the highest values, so it is refused for a comparison whose
 * ``Facts().is_distance`` is ``Capability::NO``. ``Capability::UNKNOWN`` is
 * accepted.
 *
 * :param comparison: Pairwise comparison constructed with concatenated items.
 * :param n_a: Number of items in set A (first n_a items in comparison), at
 *     most ``comparison.Size()``.
 * :param output: Pre-allocated array of size n_a * (comparison.Size() - n_a).
 * :param options: Threading, chunking, cutoff, and progress options.
 * :raises ComparisonError: If ``n_a`` is larger than ``comparison.Size()``, or
 *     if ``options.cutoff > 0`` and the comparison reports similarities.
 * :raises std::overflow_error: If n_a * (comparison.Size() - n_a) exceeds what
 *     size_t can represent; the message names both counts.
 *
 * Each of these is refused before the bulk hook, any progress call, or any
 * write to ``output``.
 */
void cdist(Comparison& comparison, std::size_t n_a, double* output,
           const CDistOptions& options = {});

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_CDIST_H
