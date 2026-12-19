#ifndef VALLIS_CHEM_DETAIL_IDENTITY_H
#define VALLIS_CHEM_DETAIL_IDENTITY_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

/// \file
/// The per-row identity every batch type stores beside its data.
///
/// Batches expose identity through their own \c Titles(), \c RecordIndices() and
/// \c Identity() accessors; this storage type is shared by them and is not a stable API.

namespace vallis::chem::detail {

/// \brief Titles and record indices of a batch's rows, one entry per row.
///
/// Titles use Arrow's \c large_string layout, so they export without copying:
/// \c title_offsets holds one more entry than there are rows, starting at 0, and row
/// \c i's title is \c title_data[title_offsets[i], title_offsets[i + 1]). An empty title
/// is an empty range, never a missing value, and repeated titles are stored as given.
/// \c record_indices is one contiguous \c uint64 array.
class IdentityColumns {
public:
    std::vector<std::int64_t> title_offsets{0};
    std::string title_data;
    std::vector<std::uint64_t> record_indices;

    /// \brief Append one row's title and record index.
    ///
    /// Either both are appended or, when an allocation fails, neither is.
    ///
    /// \throws std::length_error: When the title data would exceed the int64 offset range.
    void Append(std::string_view title, std::uint64_t record_index);

    /// \brief Make room for \p rows rows in total without reallocating the offsets or
    /// record indices.
    ///
    /// Title characters are not reserved, since their length is not known in advance.
    /// Does nothing when the columns already have room for \p rows rows.
    void Reserve(std::size_t rows);

    /// \brief Return the number of rows.
    std::size_t Size() const;

    /// \brief Return one row's title, viewing \c title_data.
    ///
    /// The view is invalidated by the next \c Append or \c Truncate.
    ///
    /// \throws std::out_of_range: When \p row is not smaller than \c Size().
    std::string_view Title(std::size_t row) const;

    /// \brief Return every title as an owned string, in row order.
    std::vector<std::string> Titles() const;

    /// \brief Drop rows from the end so that \p rows remain.
    ///
    /// Batches call this to undo an \c Append when appending the row's data fails.
    /// Does nothing when \p rows is not smaller than \c Size().
    void Truncate(std::size_t rows);
};

/// \brief Return whether two identity columns hold the same titles and record indices.
bool operator==(const IdentityColumns& lhs, const IdentityColumns& rhs);

/// \brief Return whether two identity columns differ.
bool operator!=(const IdentityColumns& lhs, const IdentityColumns& rhs);

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_DETAIL_IDENTITY_H
