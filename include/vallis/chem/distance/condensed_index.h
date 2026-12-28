/**
 * @file condensed_index.h
 * @brief Index arithmetic for the condensed upper-triangle pairwise layout.
 */

#ifndef VALLIS_DISTANCE_CONDENSED_INDEX_H
#define VALLIS_DISTANCE_CONDENSED_INDEX_H

#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

#include "vallis/chem/distance/error.h"

namespace vallis::chem::distance {

namespace detail {

/**
 * @brief Number of pairs among n items, n * (n - 1) / 2, when it fits size_t.
 *
 * Exactly one of n and n - 1 is even, so that one is halved before the
 * multiplication: the product formed is the pair count itself, and testing it
 * needs no wider type. The storage backends size their buffers from this too.
 *
 * :param n: Number of items.
 * :returns: The pair count, 0 for fewer than two items, or ``std::nullopt``
 *     when it exceeds what size_t can represent.
 */
inline std::optional<std::size_t> condensed_pair_count(std::size_t n) noexcept {
    if (n < 2) {
        return 0;
    }
    const bool n_even = n % 2 == 0;
    const std::size_t a = n_even ? n / 2 : n;
    const std::size_t b = n_even ? n - 1 : (n - 1) / 2;
    if (a > std::numeric_limits<std::size_t>::max() / b) {
        return std::nullopt;
    }
    return a * b;
}

/**
 * @brief Pair count of a condensed domain, refusing one size_t cannot represent.
 *
 * :param n: Number of items.
 * :returns: n * (n - 1) / 2.
 * :raises std::overflow_error: When that count exceeds what size_t can represent.
 */
inline std::size_t checked_condensed_pair_count(std::size_t n) {
    const std::optional<std::size_t> pairs = condensed_pair_count(n);
    if (!pairs) {
        throw std::overflow_error("Condensed index: item count " + std::to_string(n) +
                                  " has more pairs than size_t can hold");
    }
    return *pairs;
}

/**
 * @brief Offset of the first pair of a row, row * (2n - row - 1) / 2.
 *
 * Valid for row < n in a domain whose pair count fits size_t. The two factors
 * sum to the odd 2n - 1, so exactly one is even and is halved first; the
 * product formed is then the result, which is at most the pair count, and 2n
 * fits because such an n is below 2^33.
 *
 * :param row: Lower item index of the pair.
 * :param n: Number of items.
 * :returns: The number of pairs in the rows above ``row``.
 */
inline std::size_t condensed_row_start(std::size_t row, std::size_t n) noexcept {
    const std::size_t rest = 2 * n - row - 1;
    return row % 2 == 0 ? (row / 2) * rest : row * (rest / 2);
}

} // namespace detail

/**
 * @brief Map a row-major upper-triangle pair to its condensed offset.
 *
 * The two indices may be given in either order.
 *
 * :param i: First item index.
 * :param j: Second item index, distinct from ``i``.
 * :param n: Number of items.
 * :returns: The offset of the pair within the condensed vector.
 * :raises std::overflow_error: When n * (n - 1) / 2 exceeds what size_t can
 *     represent, whatever the indices: such a domain has no offsets to give.
 * :raises ComparisonError: When the indices are identical or either is not less than ``n``.
 */
inline std::size_t pair_to_condensed(std::size_t i, std::size_t j, std::size_t n) {
    detail::checked_condensed_pair_count(n);
    if (i == j) {
        throw ComparisonError("Condensed pair indices must be distinct");
    }
    const std::size_t lo = i < j ? i : j;
    const std::size_t hi = i < j ? j : i;
    if (hi >= n) {
        throw ComparisonError("Condensed pair index is out of range");
    }
    return detail::condensed_row_start(lo, n) + (hi - lo - 1);
}

/**
 * @brief Recover the pair of item indices addressed by a condensed offset.
 *
 * :param index: Offset within the condensed vector.
 * :param n: Number of items.
 * :param i: Receives the lower item index.
 * :param j: Receives the higher item index.
 * :raises std::overflow_error: When n * (n - 1) / 2 exceeds what size_t can
 *     represent, whatever the offset: such a domain has no offsets to give.
 * :raises ComparisonError: When ``index`` is not a valid condensed offset for ``n``.
 */
inline void condensed_to_pair(std::size_t index, std::size_t n, std::size_t& i, std::size_t& j) {
    if (index >= detail::checked_condensed_pair_count(n)) {
        throw ComparisonError("Condensed pair index is out of range");
    }

    // The number of pairs above row r rises monotonically with r, so the row
    // owning an offset is the largest r whose row_start does not exceed it.
    // Integer-only on purpose: a floating-point quadratic solve is O(1) but
    // its rounding is a correctness risk at large n that no test can cheaply
    // pin.
    std::size_t low = 0;
    std::size_t high = n - 2;
    while (low < high) {
        const std::size_t mid = low + (high - low + 1) / 2;
        if (detail::condensed_row_start(mid, n) <= index) {
            low = mid;
        } else {
            high = mid - 1;
        }
    }

    i = low;
    j = low + 1 + (index - detail::condensed_row_start(low, n));
}

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_CONDENSED_INDEX_H
