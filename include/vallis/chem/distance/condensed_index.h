/**
 * @file condensed_index.h
 * @brief Index arithmetic for the condensed upper-triangle pairwise layout.
 */

#ifndef VALLIS_DISTANCE_CONDENSED_INDEX_H
#define VALLIS_DISTANCE_CONDENSED_INDEX_H

#include <cstddef>

#include "vallis/chem/distance/error.h"

namespace vallis::chem::distance {

/**
 * @brief Map a row-major upper-triangle pair to its condensed offset.
 *
 * The two indices may be given in either order.
 *
 * :param i: First item index.
 * :param j: Second item index, distinct from ``i``.
 * :param n: Number of items.
 * :returns: The offset of the pair within the condensed vector.
 * :raises ComparisonError: When the indices are identical or either is not less than ``n``.
 */
inline std::size_t pair_to_condensed(std::size_t i, std::size_t j, std::size_t n) {
    if (i == j) {
        throw ComparisonError("Condensed pair indices must be distinct");
    }
    const std::size_t lo = i < j ? i : j;
    const std::size_t hi = i < j ? j : i;
    if (hi >= n) {
        throw ComparisonError("Condensed pair index is out of range");
    }
    return n * lo + hi - ((lo + 2) * (lo + 1)) / 2;
}

/**
 * @brief Recover the pair of item indices addressed by a condensed offset.
 *
 * :param index: Offset within the condensed vector.
 * :param n: Number of items.
 * :param i: Receives the lower item index.
 * :param j: Receives the higher item index.
 * :raises ComparisonError: When ``index`` is not a valid condensed offset for ``n``.
 */
inline void condensed_to_pair(std::size_t index, std::size_t n, std::size_t& i, std::size_t& j) {
    if (n < 2 || index >= n * (n - 1) / 2) {
        throw ComparisonError("Condensed pair index is out of range");
    }

    // The number of pairs above row r rises monotonically with r, so the row
    // owning an offset is the largest r whose row_start does not exceed it.
    // Integer-only on purpose: a floating-point quadratic solve is O(1) but
    // its rounding is a correctness risk at large n that no test can cheaply
    // pin. r * (2n - r - 1) is always even, so the division is exact.
    auto row_start = [n](std::size_t row) { return row * (2 * n - row - 1) / 2; };

    std::size_t low = 0;
    std::size_t high = n - 2;
    while (low < high) {
        const std::size_t mid = low + (high - low + 1) / 2;
        if (row_start(mid) <= index) {
            low = mid;
        } else {
            high = mid - 1;
        }
    }

    i = low;
    j = low + 1 + (index - row_start(low));
}

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_CONDENSED_INDEX_H
