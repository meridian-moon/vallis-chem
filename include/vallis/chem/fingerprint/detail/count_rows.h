#ifndef VALLIS_FINGERPRINT_DETAIL_COUNT_ROWS_H
#define VALLIS_FINGERPRINT_DETAIL_COUNT_ROWS_H

#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/count.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string_view>
#include <type_traits>
#include <vector>

/// \file
/// The rows behind \c CountBatch and \c CountBatch64. Not a stable API: it ships only
/// because both classes hold it as a member.

namespace vallis::chem::fingerprint::detail {

/// \brief The spec, CSR rows and identity columns of a count batch with \p Index indices.
///
/// \c CountBatch and \c CountBatch64 document the behaviour; each forwards to this. The
/// members are defined in src/fingerprint/count_rows.cpp, which instantiates the template
/// for \c std::uint32_t and \c std::uint64_t. Only the library calls them, so code that
/// links to it needs none of their symbols.
template <typename Index>
class CountRows {
    static_assert(std::is_same_v<Index, std::uint32_t> || std::is_same_v<Index, std::uint64_t>);

public:
    /// \brief The fingerprint type whose indices are \p Index values.
    using Fingerprint = std::conditional_t<std::is_same_v<Index, std::uint32_t>, CountFingerprint,
                                           CountFingerprint64>;

    /// \brief The row data, shared copy-on-write between copies of a batch, its numpy
    /// views and its Arrow exports.
    struct Storage {
        std::vector<Index> indices;
        std::vector<std::uint32_t> counts;
        std::vector<std::uint64_t> row_offsets{0u};
    };

    CountRows() = default;

    /// \param batch_type The public class's name, for the message.
    /// \throws std::invalid_argument: When spec.value_type is not Counted.
    CountRows(fingerprint::Spec spec, const char* batch_type);

    void Append(const Fingerprint& fp, std::string_view title, std::uint64_t record_index);

    /// \brief Append every fingerprint, untitled and numbered by position, reserving room
    /// for all of them first.
    ///
    /// When one is rejected, those before it stay appended.
    void AppendAll(const std::vector<Fingerprint>& fingerprints);

    const fingerprint::Spec& Spec() const;
    std::size_t Size() const;
    std::uint64_t RowOffset(std::size_t row) const;
    std::size_t RowEntryCount(std::size_t row) const;
    const Index* RowIndices(std::size_t row) const;
    const std::uint32_t* RowCounts(std::size_t row) const;
    const Index* IndexData() const;
    const std::uint32_t* CountData() const;
    const std::uint64_t* RowOffsetData() const;
    std::uint64_t IndexDataAddress() const;
    std::uint64_t CountDataAddress() const;
    std::uint64_t RowOffsetDataAddress() const;

    /// \brief Return the row data, or empty storage for a moved-from batch.
    const Storage& Data() const;

    /// \brief Return the identity columns, or empty ones for a moved-from batch.
    const chem::detail::IdentityColumns& Identity() const;

    /// \brief Return the owners of \c Data() and \c Identity().
    ///
    /// Whoever holds them may read both after the batch is destroyed, and sees no later
    /// change to the batch, which copies shared storage before writing.
    std::vector<std::shared_ptr<const void>> Owners() const;

    /// \brief Return whether the specs, rows and identity columns are all equal.
    bool Equals(const CountRows& other) const;

private:
    fingerprint::Spec spec_;
    // Never changed in place while another owner holds them (see detach in
    // src/detail/copy_on_write.h); null only in a moved-from batch, which reads as empty.
    std::shared_ptr<Storage> storage_ = std::make_shared<Storage>();
    std::shared_ptr<chem::detail::IdentityColumns> identity_ =
        std::make_shared<chem::detail::IdentityColumns>();

    void ValidateFingerprint(const Fingerprint& fp) const;
    void CheckRowIndex(std::size_t row) const;
    void CheckOffsetIndex(std::size_t row) const;
};

} // namespace vallis::chem::fingerprint::detail

#endif // VALLIS_FINGERPRINT_DETAIL_COUNT_ROWS_H
