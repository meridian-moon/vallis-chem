#ifndef VALLIS_CHEM_SRC_DETAIL_GROWTH_H
#define VALLIS_CHEM_SRC_DETAIL_GROWTH_H

#include <algorithm>
#include <cstddef>

namespace vallis::chem::detail {

/// \brief Make room for \p required elements in \p values, growing geometrically.
///
/// Appends reserve before they write, so that a failed allocation leaves a batch as it
/// was. \c reserve allocates exactly what it is asked for (libc++ and libstdc++ both do),
/// so reserving one more row on every append would reallocate every time and make
/// building a batch quadratic. This at least doubles the capacity whenever it has to
/// grow, which keeps each append amortized constant time.
///
/// \throws std::length_error: When \p required exceeds \c values.max_size(); \p values is
///         unchanged.
/// \throws std::bad_alloc: When the allocation fails; \p values is unchanged.
template <typename Container>
void reserve_for_append(Container& values, std::size_t required) {
    const std::size_t capacity = values.capacity();
    if (required <= capacity) {
        return;
    }
    const std::size_t max_size = values.max_size();
    const std::size_t doubled = capacity > max_size / 2 ? max_size : 2 * capacity;
    values.reserve(std::max(required, doubled));
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_GROWTH_H
