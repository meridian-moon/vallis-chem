/**
 * @file condensed_index.h
 * @brief Index arithmetic for the condensed upper-triangle pairwise layout.
 */

#ifndef VALLIS_DISTANCE_CONDENSED_INDEX_H
#define VALLIS_DISTANCE_CONDENSED_INDEX_H

#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

#include "vallis/chem/distance/error.h"

// The throw paths of the checked helpers are kept out of line and marked cold,
// so the helpers stay small enough to inline into a caller's loop. Undefined
// at the end of this header.
#if defined(_MSC_VER) && !defined(__clang__)
#define VALLIS_DISTANCE_COLD_PATH __declspec(noinline)
#else
#define VALLIS_DISTANCE_COLD_PATH [[gnu::cold, gnu::noinline]]
#endif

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
constexpr std::optional<std::size_t> condensed_pair_count(std::size_t n) noexcept {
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
 * @brief Largest item count whose pair count fits size_t.
 *
 * The pair count rises with n, so a domain is valid exactly when n is at most
 * this. Found at compile time from condensed_pair_count, so the two cannot
 * disagree, and a domain check costs one comparison instead of a division.
 */
inline constexpr std::size_t MAX_CONDENSED_ITEMS = [] {
    std::size_t low = 1;
    std::size_t high = std::numeric_limits<std::size_t>::max();
    while (low < high) {
        const std::size_t mid = low + (high - low + 1) / 2;
        if (condensed_pair_count(mid)) {
            low = mid;
        } else {
            high = mid - 1;
        }
    }
    return low;
}();

/// Throws the std::overflow_error of a domain whose pair count does not fit.
[[noreturn]] VALLIS_DISTANCE_COLD_PATH inline void throw_condensed_domain_overflow(std::size_t n) {
    throw std::overflow_error("Condensed index: item count " + std::to_string(n) +
                              " has more pairs than size_t can hold");
}

/// Throws a ComparisonError for an index the domain does not have.
[[noreturn]] VALLIS_DISTANCE_COLD_PATH inline void throw_condensed_index_error(
    const char* message) {
    throw ComparisonError(message);
}

/**
 * @brief Offset of the first pair of a row, row * (2n - row - 1) / 2.
 *
 * Valid for row < n in a domain whose pair count fits size_t. Rearranged so
 * that nothing is halved after a multiplication: (2n - row - 1) / 2 rounds
 * down to n - 1 - row / 2, and the half it drops when row is even comes back
 * as row / 2. Each term is at most the result, which is at most the pair
 * count, so nothing wraps, and the step costs one multiply-add inside
 * condensed_to_pair's search.
 *
 * :param row: Lower item index of the pair.
 * :param n: Number of items.
 * :returns: The number of pairs in the rows above ``row``.
 */
inline std::size_t condensed_row_start(std::size_t row, std::size_t n) noexcept {
    const std::size_t half = row / 2;
    return row * (n - 1 - half) + (row % 2 == 0 ? half : 0);
}

/**
 * @brief Pair count of a domain already known to be valid.
 *
 * :param n: Number of items, at most MAX_CONDENSED_ITEMS.
 * :returns: n * (n - 1) / 2.
 */
inline std::size_t condensed_pair_count_unchecked(std::size_t n) noexcept {
    assert(n <= MAX_CONDENSED_ITEMS);
    // Every pair lies in a row above row n - 1.
    return n == 0 ? 0 : condensed_row_start(n - 1, n);
}

/**
 * @brief Pair count of a condensed domain, refusing one size_t cannot represent.
 *
 * :param n: Number of items.
 * :returns: n * (n - 1) / 2.
 * :raises std::overflow_error: When that count exceeds what size_t can represent.
 */
inline std::size_t checked_condensed_pair_count(std::size_t n) {
    if (n > MAX_CONDENSED_ITEMS) [[unlikely]] {
        throw_condensed_domain_overflow(n);
    }
    return condensed_pair_count_unchecked(n);
}

/**
 * @brief pair_to_condensed for arguments already known to be valid.
 *
 * For a loop whose n was validated once, by checked_condensed_pair_count or a
 * storage backend's constructor: it performs no check, so it inlines into the
 * loop and costs only the arithmetic.
 *
 * :param i: First item index, less than ``n``.
 * :param j: Second item index, less than ``n`` and distinct from ``i``.
 * :param n: Number of items, at most MAX_CONDENSED_ITEMS.
 * :returns: The offset of the pair within the condensed vector.
 */
inline std::size_t pair_to_condensed_unchecked(std::size_t i, std::size_t j,
                                               std::size_t n) noexcept {
    assert(n <= MAX_CONDENSED_ITEMS && i != j && i < n && j < n);
    const std::size_t lo = i < j ? i : j;
    const std::size_t hi = i < j ? j : i;
    return condensed_row_start(lo, n) + (hi - lo - 1);
}

/**
 * @brief condensed_to_pair for arguments already known to be valid.
 *
 * For a loop whose n was validated once, as for pair_to_condensed_unchecked.
 *
 * :param index: Offset within the condensed vector, less than n * (n - 1) / 2.
 * :param n: Number of items, at most MAX_CONDENSED_ITEMS.
 * :param i: Receives the lower item index.
 * :param j: Receives the higher item index.
 */
inline void condensed_to_pair_unchecked(std::size_t index, std::size_t n, std::size_t& i,
                                        std::size_t& j) noexcept {
    assert(n <= MAX_CONDENSED_ITEMS && index < condensed_pair_count_unchecked(n));

    // The number of pairs above row r rises monotonically with r, so the row
    // owning an offset is the largest r whose row_start does not exceed it.
    // Integer-only on purpose: a floating-point quadratic solve is O(1) but
    // its rounding is a correctness risk at large n that no test can cheaply
    // pin.
    std::size_t low = 0;
    std::size_t high = n - 2;
    while (low < high) {
        const std::size_t mid = low + (high - low + 1) / 2;
        if (condensed_row_start(mid, n) <= index) {
            low = mid;
        } else {
            high = mid - 1;
        }
    }

    i = low;
    j = low + 1 + (index - condensed_row_start(low, n));
}

} // namespace detail

/**
 * @brief Map a row-major upper-triangle pair to its condensed offset.
 *
 * The two indices may be given in either order. A loop over one domain may
 * validate n once and call detail::pair_to_condensed_unchecked instead.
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
    if (i == j) [[unlikely]] {
        detail::throw_condensed_index_error("Condensed pair indices must be distinct");
    }
    if (i >= n || j >= n) [[unlikely]] {
        detail::throw_condensed_index_error("Condensed pair index is out of range");
    }
    return detail::pair_to_condensed_unchecked(i, j, n);
}

/**
 * @brief Recover the pair of item indices addressed by a condensed offset.
 *
 * A loop over one domain may validate n once and call
 * detail::condensed_to_pair_unchecked instead.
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
    if (index >= detail::checked_condensed_pair_count(n)) [[unlikely]] {
        detail::throw_condensed_index_error("Condensed pair index is out of range");
    }
    detail::condensed_to_pair_unchecked(index, n, i, j);
}

} // namespace vallis::chem::distance

#undef VALLIS_DISTANCE_COLD_PATH

#endif // VALLIS_DISTANCE_CONDENSED_INDEX_H
