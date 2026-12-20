#ifndef VALLIS_FINGERPRINT_COUNT_BATCH_H
#define VALLIS_FINGERPRINT_COUNT_BATCH_H

#include "vallis/chem/build.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/count.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace vallis::chem::io {
class Reader;
} // namespace vallis::chem::io

namespace vallis::chem::fingerprint {

class Generator;

/// \brief Contiguous sparse counted fingerprint batch.
///
/// Rows are stored in CSR-like form. ``row_offsets_[row]`` and
/// ``row_offsets_[row + 1]`` bound each row in the flattened index and count
/// arrays.
class CountBatch {
public:
    CountBatch() = default;

    /// \brief Construct an empty counted batch with an explicit spec.
    ///
    /// \param spec Shared counted fingerprint metadata.
    /// \throws std::invalid_argument: When spec.value_type is not Counted.
    explicit CountBatch(fingerprint::Spec spec);

    /// \brief Build a counted batch from compatible counted fingerprints.
    ///
    /// \throws std::invalid_argument: When fingerprints have mismatched specs.
    static CountBatch FromFingerprints(const std::vector<CountFingerprint>& fingerprints);

    /// \brief Build a batch from every molecule \p reader reads, in parallel.
    ///
    /// Each row is \c generator.Count(mol), titled with the molecule's title and
    /// indexed with the reader's record index, so the indices of a reader that has
    /// already read some records continue from there. Rows are in input order whatever
    /// the thread count. An empty input gives an empty batch with
    /// \c generator.CountSpec().
    ///
    /// Under \c OnError::SKIP a record whose fingerprint throws, or that fails to parse
    /// in a source that can skip past it, is left out and leaves a gap in the record
    /// indices; a parse failure the source cannot skip past ends the input. Skipped
    /// records are reported in one \c OEThrow warning.
    ///
    /// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
    ///     index.
    /// \throws std::invalid_argument: When \c options.chunk_size is 0.
    static CountBatch FromReader(io::Reader&& reader, const Generator& generator,
                                 const BuildOptions& options = {});

    /// \brief Append one counted fingerprint row.
    ///
    /// \throws std::invalid_argument: When the fingerprint is incompatible.
    void Append(const CountFingerprint& fp);

    /// \brief Append one row with its title and record index.
    ///
    /// \c Append(fp) is this with an empty title and the row's position as its
    /// index. When the row is rejected, neither it nor its identity is appended.
    ///
    /// \throws std::invalid_argument: As \c Append(fp).
    void Append(const CountFingerprint& fp, std::string_view title, std::uint64_t record_index);

    /// \brief Return the shared fingerprint specification.
    const fingerprint::Spec& Spec() const;

    /// \brief Return the number of fingerprint rows.
    std::size_t Size() const;

    /// \brief Return the fixed folded fingerprint size.
    std::uint64_t SizeBits() const;

    /// \brief Return the total number of sparse entries.
    std::size_t EntryCount() const;

    /// \brief Return one row offset.
    ///
    /// ``row`` may equal ``Size()`` to access the sentinel final offset.
    ///
    /// \throws std::out_of_range: When row is greater than Size().
    std::uint64_t RowOffset(std::size_t row) const;

    /// \brief Return the number of entries in one row.
    ///
    /// \throws std::out_of_range: When row is greater than or equal to Size().
    std::size_t RowEntryCount(std::size_t row) const;

    /// \brief Return a pointer to one row's sparse indices.
    ///
    /// Returns nullptr for empty rows.
    const std::uint32_t* RowIndices(std::size_t row) const;

    /// \brief Return a pointer to one row's sparse counts.
    ///
    /// Returns nullptr for empty rows.
    const std::uint32_t* RowCounts(std::size_t row) const;

    /// \brief Return read-only access to flattened sparse indices.
    const std::vector<std::uint32_t>& Indices() const;

    /// \brief Return read-only access to flattened sparse counts.
    const std::vector<std::uint32_t>& Counts() const;

    /// \brief Return read-only access to row offsets.
    const std::vector<std::uint64_t>& RowOffsets() const;

    /// \brief Return a raw pointer to flattened sparse indices.
    const std::uint32_t* IndexData() const;

    /// \brief Return a raw pointer to flattened sparse counts.
    const std::uint32_t* CountData() const;

    /// \brief Return a raw pointer to row offsets.
    const std::uint64_t* RowOffsetData() const;

    /// \brief Return the index data pointer as an integer address.
    std::uint64_t IndexDataAddress() const;

    /// \brief Return the count data pointer as an integer address.
    std::uint64_t CountDataAddress() const;

    /// \brief Return the row-offset data pointer as an integer address.
    std::uint64_t RowOffsetDataAddress() const;

    /// \brief Return each row's title, in row order.
    ///
    /// A batch built from molecules holds each molecule's title; one built without
    /// molecules holds empty titles.
    std::vector<std::string> Titles() const;

    /// \brief Return each row's record index, in row order.
    ///
    /// A batch built from a list of molecules numbers them 0 to n-1, as \c Append
    /// without an index does.
    const std::vector<std::uint64_t>& RecordIndices() const;

    /// \brief Return the storage behind \c Titles() and \c RecordIndices().
    const chem::detail::IdentityColumns& Identity() const;

private:
    fingerprint::Spec spec_;
    std::vector<std::uint32_t> indices_;
    std::vector<std::uint32_t> counts_;
    std::vector<std::uint64_t> row_offsets_{0u};
    chem::detail::IdentityColumns identity_;

    void ValidateFingerprint(const CountFingerprint& fp) const;
    void CheckRowIndex(std::size_t row) const;
    void CheckOffsetIndex(std::size_t row) const;
};

bool operator==(const CountBatch& lhs, const CountBatch& rhs);
bool operator!=(const CountBatch& lhs, const CountBatch& rhs);

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_COUNT_BATCH_H
