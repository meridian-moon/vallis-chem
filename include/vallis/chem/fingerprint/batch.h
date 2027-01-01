#ifndef VALLIS_FINGERPRINT_BATCH_H
#define VALLIS_FINGERPRINT_BATCH_H

#include "vallis/chem/build.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/fingerprint.h"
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

/// \brief Contiguous row-major storage for dense binary fingerprints.
///
/// Copies share their row storage until one of them changes (copy-on-write), so copying
/// a batch costs two reference counts, and a change while the storage is shared copies
/// it first. Distinct batch objects that share storage may be used from different
/// threads; one batch object needs external synchronization, as a standard container
/// does.
class Batch {
public:
    Batch() = default;

    /// \brief Construct an empty batch with a known fingerprint specification.
    ///
    /// Zero-bit specifications are allowed for empty batches, but appending
    /// zero-width fingerprints is rejected.
    ///
    /// \throws std::invalid_argument: When spec.value_type is not Binary.
    explicit Batch(fingerprint::Spec spec);

    /// \brief Build a batch by copying fingerprints into contiguous rows.
    ///
    /// Returns a default empty batch when fingerprints is empty.
    ///
    /// \throws std::invalid_argument: When any fingerprint has an incompatible
    ///     spec or zero-width storage.
    static Batch FromFingerprints(const std::vector<fingerprint::Fingerprint>& fingerprints);

    /// \brief Build a batch from every molecule \p reader reads, in parallel.
    ///
    /// Each row is \c generator.Fingerprint(mol), titled with the molecule's title and
    /// indexed with the reader's record index, so the indices of a reader that has
    /// already read some records continue from there. Rows are in input order whatever
    /// the thread count. An empty input gives an empty batch with
    /// \c generator.BinarySpec().
    ///
    /// Under \c OnError::SKIP a record whose fingerprint throws, or that fails to parse
    /// in a source that can skip past it, is left out and leaves a gap in the record
    /// indices; a parse failure the source cannot skip past ends the input. Skipped
    /// records are reported in one \c OEThrow warning.
    ///
    /// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
    ///     index.
    /// \throws std::invalid_argument: When \c options.chunk_size is 0.
    static Batch FromReader(io::Reader&& reader, const Generator& generator,
                            const BuildOptions& options = {});

    /// \brief Append one fingerprint row.
    ///
    /// The fingerprint spec must exactly match the batch spec. Zero-width
    /// fingerprints are rejected so row pointers always identify real storage.
    ///
    /// \throws std::invalid_argument: When the fingerprint spec is incompatible
    ///     or has zero-width storage.
    void Append(const fingerprint::Fingerprint& fp);

    /// \brief Append one row with its title and record index.
    ///
    /// \c Append(fp) is this with an empty title and the row's position as its
    /// index. When the row is rejected, neither it nor its identity is appended.
    ///
    /// \throws std::invalid_argument: As \c Append(fp).
    void Append(const fingerprint::Fingerprint& fp, std::string_view title,
                std::uint64_t record_index);

    /// \brief Return a batch of the chosen rows, with their titles and record indices.
    ///
    /// The rows come in the order of \p indices, which may repeat one or be empty. The
    /// result has this batch's spec and storage of its own.
    ///
    /// \param indices Row positions, each smaller than \c Size().
    /// \throws std::out_of_range: When an index is not smaller than \c Size(); the message
    ///     names the first one.
    Batch Take(const std::vector<std::size_t>& indices) const;

    /// \brief Return the shared fingerprint specification.
    const fingerprint::Spec& Spec() const;

    /// \brief Return the number of stored fingerprint rows.
    std::size_t Size() const;

    /// \brief Return the fixed fingerprint size in bits.
    std::uint64_t SizeBits() const;

    /// \brief Return the number of uint64 words in each row.
    std::size_t WordsPerFingerprint() const;

    /// \brief Return the total number of stored uint64 words.
    std::size_t WordCount() const;

    /// \brief Return a pointer to one row in the row-major word storage.
    ///
    /// The returned pointer remains valid until the batch is modified or
    /// destroyed.
    ///
    /// \throws std::out_of_range: When row is greater than or equal to Size().
    const std::uint64_t* RowWords(std::size_t row) const;

    /// \brief Return read-only access to all row-major fingerprint words.
    const std::vector<std::uint64_t>& Words() const;

    /// \brief Return read-only access to one cached popcount per row.
    const std::vector<std::uint32_t>& PopCounts() const;

    /// \brief Return the cached popcount for one row.
    ///
    /// \throws std::out_of_range: When row is greater than or equal to Size().
    std::uint32_t PopCount(std::size_t row) const;

    /// \brief Return a raw pointer to the contiguous word storage.
    ///
    /// Returns nullptr for an empty batch. The pointer remains valid until the
    /// batch is modified or destroyed.
    const std::uint64_t* WordData() const;

    /// \brief Return a raw pointer to the contiguous popcount storage.
    ///
    /// Returns nullptr for an empty batch. The pointer remains valid until the
    /// batch is modified or destroyed.
    const std::uint32_t* PopCountData() const;

    /// \brief Return the word data pointer as an integer address.
    std::uint64_t WordDataAddress() const;

    /// \brief Return the popcount data pointer as an integer address.
    std::uint64_t PopCountDataAddress() const;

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
    /// \c title (large_string) and \c fingerprint, a \c fixed_size_list<uint64> of
    /// \c WordsPerFingerprint() words per row. Its buffers point into this batch's
    /// storage: the stream, and every array it hands out, holds that storage, so it
    /// stays valid after the batch is destroyed, and the batch copies its storage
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
    ///     \c vallis.fingerprint_spec_json metadata
    ///     ("missing vallis.fingerprint_spec_json metadata"), another \c vallis.format_version, a
    ///     spec that does not parse or does not suit this batch type, a column missing, repeated,
    ///     dictionary-encoded or of another type (at any level of a list), a null value, a
    ///     malformed array (a missing buffer, child or validity bitmap, a buffer or child count, in
    ///     the array or its schema, that does not suit its type, or a length or offset that is
    ///     negative or out of range), or a row the batch rejects.
    /// \throws std::runtime_error: When the stream's producer reports an error.
    static Batch FromArrow(io::ArrowStream&& stream);

private:
    /// \brief The row data, shared copy-on-write between copies of a batch, its numpy
    /// views and its Arrow exports.
    struct Storage {
        std::vector<std::uint64_t> words;
        std::vector<std::uint32_t> popcounts;
    };

    fingerprint::Spec spec_;
    std::size_t words_per_fingerprint_ = 0;
    // Never changed in place while another owner holds them (see detach in
    // src/detail/copy_on_write.h); null only in a moved-from batch, which reads as empty.
    std::shared_ptr<Storage> storage_ = std::make_shared<Storage>();
    std::shared_ptr<chem::detail::IdentityColumns> identity_ =
        std::make_shared<chem::detail::IdentityColumns>();

    const Storage& Data() const;
    void ReserveRows(std::size_t row_count);
    void ValidateFingerprint(const fingerprint::Fingerprint& fp) const;
    void CheckRowIndex(std::size_t row) const;
};

/// \brief Return whether two batches hold the same spec, rows and row identities.
bool operator==(const Batch& lhs, const Batch& rhs);

/// \brief Return whether two batches differ.
bool operator!=(const Batch& lhs, const Batch& rhs);

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_BATCH_H
