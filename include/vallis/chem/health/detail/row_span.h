#ifndef VALLIS_HEALTH_DETAIL_ROW_SPAN_H
#define VALLIS_HEALTH_DETAIL_ROW_SPAN_H

#include <cstddef>

namespace vallis::chem::health::data {

/// \brief A read-only view of one generated table.
template <typename Row>
struct RowSpan {
    const Row* first;
    std::size_t count;

    const Row* begin() const { return first; }
    const Row* end() const { return first + count; }
    std::size_t size() const { return count; }
};

} // namespace vallis::chem::health::data

#endif // VALLIS_HEALTH_DETAIL_ROW_SPAN_H
