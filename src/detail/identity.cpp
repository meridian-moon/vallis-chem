#include "vallis/chem/detail/identity.h"

#include "growth.h"

#include <limits>
#include <stdexcept>

namespace vallis::chem::detail {

void IdentityColumns::Append(std::string_view title, std::uint64_t record_index) {
    const std::size_t data_size = title_data.size();
    if (title.size() >
        static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()) - data_size) {
        throw std::length_error("Batch title data exceeds the int64 offset range.");
    }
    // Reserving first means every later step cannot throw, so a failed allocation leaves
    // the three columns as they were. The reservations grow geometrically: an exact
    // reserve of one more row would reallocate on every append.
    reserve_for_append(title_offsets, title_offsets.size() + 1);
    reserve_for_append(record_indices, record_indices.size() + 1);
    title_data.append(title);
    title_offsets.push_back(static_cast<std::int64_t>(title_data.size()));
    record_indices.push_back(record_index);
}

void IdentityColumns::Reserve(std::size_t rows) {
    title_offsets.reserve(rows + 1);
    record_indices.reserve(rows);
}

std::size_t IdentityColumns::Size() const { return record_indices.size(); }

std::string_view IdentityColumns::Title(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Batch title row index is out of range.");
    }
    const auto begin = static_cast<std::size_t>(title_offsets[row]);
    const auto end = static_cast<std::size_t>(title_offsets[row + 1]);
    return std::string_view(title_data).substr(begin, end - begin);
}

std::vector<std::string> IdentityColumns::Titles() const {
    std::vector<std::string> titles;
    titles.reserve(Size());
    for (std::size_t row = 0; row < Size(); ++row) {
        titles.emplace_back(Title(row));
    }
    return titles;
}

void IdentityColumns::Truncate(std::size_t rows) {
    if (rows >= Size()) {
        return;
    }
    record_indices.resize(rows);
    title_offsets.resize(rows + 1);
    title_data.resize(static_cast<std::size_t>(title_offsets.back()));
}

bool operator==(const IdentityColumns& lhs, const IdentityColumns& rhs) {
    return lhs.record_indices == rhs.record_indices && lhs.title_offsets == rhs.title_offsets &&
           lhs.title_data == rhs.title_data;
}

bool operator!=(const IdentityColumns& lhs, const IdentityColumns& rhs) { return !(lhs == rhs); }

} // namespace vallis::chem::detail
