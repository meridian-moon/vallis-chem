#ifndef VALLIS_FINGERPRINT_COUNT_BATCH_H
#define VALLIS_FINGERPRINT_COUNT_BATCH_H

#include "vallis/chem/build.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/io/arrow_stream.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace vallis::chem::io {
class Reader;
} // namespace vallis::chem::io

namespace vallis::chem::fingerprint {

class Generator;

/// \brief Which count fingerprint of a \c Generator a batch build computes.
enum class CountForm {
    /// \c Generator::Count, folded to the generator's size.
    FOLDED,
    /// \c Generator::SparseCount, with the method's own 32-bit feature identifiers as
    /// indices. \c CountBatch64 holds the 64-bit ones.
    UNFOLDED,
};

/// \brief Contiguous sparse counted fingerprint batch.
///
/// Rows are stored in CSR-like form. ``RowOffsets()[row]`` and
/// ``RowOffsets()[row + 1]`` bound each row in the flattened index and count
/// arrays.
///
/// Copies share their row storage until one of them changes (copy-on-write), so copying
/// a batch costs two reference counts, and a change while the storage is shared copies
/// it first. Distinct batch objects that share storage may be used from different
/// threads; one batch object needs external synchronization, as a standard container
/// does.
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
    /// Each row is \c generator.Count(mol), or \c generator.SparseCount(mol) when \p form
    /// is \c CountForm::UNFOLDED, titled with the molecule's title and indexed with the
    /// reader's record index, so the indices of a reader that has already read some
    /// records continue from there. Rows are in input order whatever the thread count.
    /// The batch's spec is \c generator.CountSpec() or \c generator.SparseCountSpec(),
    /// taken before the first record is read, and an empty input gives an empty batch
    /// with it.
    ///
    /// Under \c OnError::SKIP a record whose fingerprint throws, or that fails to parse
    /// in a source that can skip past it, is left out and leaves a gap in the record
    /// indices; a parse failure the source cannot skip past ends the input. Skipped
    /// records are reported in one \c OEThrow warning.
    ///
    /// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
    ///     index.
    /// \throws std::invalid_argument: When \c options.chunk_size is 0, or the generator's
    ///     options rule out the count form, before anything is read.
    /// \throws std::logic_error: When \p form is \c CountForm::UNFOLDED and the generator
    ///     has no 32-bit unfolded count form, before anything is read.
    ///     \c CountBatch64::FromReader builds the 64-bit one.
    static CountBatch FromReader(io::Reader&& reader, const Generator& generator,
                                 const BuildOptions& options = {},
                                 CountForm form = CountForm::FOLDED);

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

    /// \brief Export the batch as an Arrow C stream, without copying.
    ///
    /// The stream holds one record batch with the columns \c record_index (uint64),
    /// \c title (large_string) and \c indices and \c counts, two \c large_list<uint32>
    /// columns whose offsets are both \c RowOffsets(). Its buffers point into this
    /// batch's storage: the stream, and every array it hands out, holds that storage,
    /// so it stays valid after the batch is destroyed, and the batch copies its storage
    /// before the next change while it is shared, so the export keeps the rows as they
    /// were. The schema metadata holds \c vallis.format_version ("1") and
    /// \c vallis.fingerprint_spec_json (the spec as JSON).
    ///
    /// \throws std::invalid_argument: When a spec string is not valid UTF-8, which the
    ///     JSON cannot hold without changing it; the message names the field.
    io::ArrowStream ToArrow() const;

    /// \brief Build a batch from an Arrow C stream laid out as \c ToArrow writes it.
    ///
    /// The rows are copied and validated; the stream is consumed on every path. Columns
    /// are found by name, so others may sit beside them, and the stream may hold any
    /// number of record batches.
    ///
    /// A producer whose buffers or metadata lengths are shorter than they claim is
    /// undefined behaviour, as in Arrow's C Data Interface: the stream carries no buffer
    /// sizes to check against (see io/arrow_stream.h).
    ///
    /// \throws std::invalid_argument: When the stream is invalid, its schema has no
    ///     \c vallis.fingerprint_spec_json metadata ("missing vallis.fingerprint_spec_json
    ///     metadata"), another \c vallis.format_version, a spec that does not parse or
    ///     does not suit this batch type, a column missing, repeated, dictionary-encoded
    ///     or of another type (at any level of a list), a null value, a malformed array
    ///     (a missing buffer, child or validity bitmap, a buffer or child count, in the
    ///     array or its schema, that does not suit its type, or a length or offset that
    ///     is negative or out of range), or a row the batch rejects.
    /// \throws std::runtime_error: When the stream's producer reports an error.
    static CountBatch FromArrow(io::ArrowStream&& stream);

private:
    /// \brief The row data, shared copy-on-write between copies of a batch, its numpy
    /// views and its Arrow exports.
    struct Storage {
        std::vector<std::uint32_t> indices;
        std::vector<std::uint32_t> counts;
        std::vector<std::uint64_t> row_offsets{0u};
    };

    fingerprint::Spec spec_;
    // Never changed in place while another owner holds them (see detach in
    // src/detail/copy_on_write.h); null only in a moved-from batch, which reads as empty.
    std::shared_ptr<Storage> storage_ = std::make_shared<Storage>();
    std::shared_ptr<chem::detail::IdentityColumns> identity_ =
        std::make_shared<chem::detail::IdentityColumns>();

    const Storage& Data() const;

    void ValidateFingerprint(const CountFingerprint& fp) const;
    void CheckRowIndex(std::size_t row) const;
    void CheckOffsetIndex(std::size_t row) const;
};

bool operator==(const CountBatch& lhs, const CountBatch& rhs);
bool operator!=(const CountBatch& lhs, const CountBatch& rhs);

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_COUNT_BATCH_H
