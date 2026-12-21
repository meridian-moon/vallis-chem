#ifndef VALLIS_CHEM_SRC_DETAIL_ARROW_EXPORT_H
#define VALLIS_CHEM_SRC_DETAIL_ARROW_EXPORT_H

/// \file
/// Batches to and from Arrow C streams, through the C data interface alone.
///
/// No Arrow C++ header is included, so this code builds with the library's default
/// visibility beside the batches it serves, and nothing of Arrow's is compiled into it.
/// Exports point into the batch's own storage; imports read any producer's arrays,
/// honouring their offsets, and the caller copies what it needs. Not installed.

#include "vallis/chem/detail/identity.h"
#include "vallis/chem/io/arrow_stream.h"

#include <cstddef>
#include <cstdint>
#include <exception>
#include <map>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::detail {

// ============================================================================
// Export
// ============================================================================

/// \brief One array of an exported table and its children, described for the C data
/// interface.
///
/// \c buffers is the array's buffer list in the interface's order; the first entry is
/// the validity bitmap, null when no value is null. Every other buffer must be non-null,
/// even for an empty array: \c non_null_buffer supplies a placeholder. \c null_count is
/// the number of null values, which a non-null bitmap marks, and \c nullable sets the
/// field's \c ARROW_FLAG_NULLABLE.
struct ArrowExportNode {
    std::string name;
    std::string format;
    std::int64_t length = 0;
    std::vector<const void*> buffers;
    std::vector<ArrowExportNode> children;
    std::int64_t null_count = 0;
    bool nullable = false;
};

/// \brief Return \p data, or a placeholder when it is null (an empty vector's data()).
///
/// The placeholder is 64 zero bytes, so it also serves as an offsets buffer that holds a
/// single 0.
const void* non_null_buffer(const void* data);

/// \brief Encode schema metadata in the C data interface's binary layout.
std::string encode_arrow_metadata(const std::vector<std::pair<std::string, std::string>>& entries);

/// \brief Throw std::invalid_argument when \p value is not valid UTF-8.
///
/// JSON and Arrow strings are UTF-8, and any lossy or custom encoding would break the
/// promise that \c FromArrow returns what \c ToArrow was given, so such a value is
/// refused instead.
///
/// \param value The string to check.
/// \param description What the string is, for the message, e.g. "fingerprint spec
///     field 'source_name'".
/// \throws std::invalid_argument: "<description> is not valid UTF-8, so it cannot be
///     exported to Arrow".
void require_arrow_utf8(const std::string& value, const std::string& description);

/// \brief The \c record_index (uint64) and \c title (large_string) columns every batch
/// type exports first, over \p identity's storage.
std::vector<ArrowExportNode> arrow_identity_columns(const IdentityColumns& identity,
                                                    std::int64_t rows);

/// \brief Export columns as a stream of one record batch (a struct array of \p rows rows).
///
/// Every array the stream hands out holds \p owners, and so does the stream itself, so
/// the buffers stay valid until the last of them is released, whatever happens to the
/// object that owned them. The callers' storage is copy-on-write, so holding it is also
/// what keeps the export unchanged.
///
/// \param columns The top-level fields, in order.
/// \param rows The number of rows; every column has this length.
/// \param metadata Encoded schema metadata (see \c encode_arrow_metadata).
/// \param owners What keeps the buffers alive.
io::ArrowStream export_arrow_stream(std::vector<ArrowExportNode> columns, std::int64_t rows,
                                    std::string metadata,
                                    std::vector<std::shared_ptr<const void>> owners);

// ============================================================================
// Import
// ============================================================================

/// \brief Decode schema metadata in the C data interface's binary layout.
///
/// \throws std::invalid_argument: When the metadata is malformed.
std::map<std::string, std::string> decode_arrow_metadata(const char* metadata);

/// \brief Owns an ArrowSchema and releases it.
class ArrowSchemaHolder {
public:
    ArrowSchemaHolder() = default;
    ArrowSchemaHolder(const ArrowSchemaHolder&) = delete;
    ArrowSchemaHolder& operator=(const ArrowSchemaHolder&) = delete;
    ArrowSchemaHolder(ArrowSchemaHolder&&) = delete;
    ArrowSchemaHolder& operator=(ArrowSchemaHolder&&) = delete;
    ~ArrowSchemaHolder();

    ArrowSchema schema{};
};

/// \brief Owns an ArrowArray and releases it.
class ArrowArrayHolder {
public:
    ArrowArrayHolder() = default;
    ArrowArrayHolder(const ArrowArrayHolder&) = delete;
    ArrowArrayHolder& operator=(const ArrowArrayHolder&) = delete;
    ArrowArrayHolder(ArrowArrayHolder&&) = delete;
    ArrowArrayHolder& operator=(ArrowArrayHolder&&) = delete;
    ~ArrowArrayHolder();

    /// \brief Release the array held, if any.
    void Reset();

    ArrowArray array{};
};

/// \brief Reads a stream's schema and then its record batches.
class ArrowStreamReader {
public:
    /// \brief Take \p stream and read its schema, which must be a struct.
    ///
    /// \throws std::invalid_argument: When the stream is invalid or has no get_schema or
    ///     get_next callback, or its schema is not a struct, is dictionary-encoded or has a
    ///     missing or null field.
    /// \throws std::runtime_error: When the producer fails.
    explicit ArrowStreamReader(io::ArrowStream&& stream);

    /// \brief The stream's schema.
    const ArrowSchema& Schema() const;

    /// \brief The stream's schema metadata, decoded.
    const std::map<std::string, std::string>& Metadata() const;

    /// \brief Read the next record batch into \p out, releasing what it held.
    ///
    /// \returns False at the end of the stream.
    /// \throws std::invalid_argument: When the batch is not a well-formed struct array
    ///     (one buffer, a child table of the schema's field count with no null child, no
    ///     dictionary, a non-negative length and offset, a null count its bitmap
    ///     supports) or holds a null row.
    /// \throws std::runtime_error: When the producer fails.
    bool Next(ArrowArrayHolder& out);

private:
    io::ArrowStream stream_;
    ArrowSchemaHolder schema_;
    std::map<std::string, std::string> metadata_;
};

/// \brief A column that \c FromArrow reads, and the exact Arrow type it must have.
struct ArrowColumnSpec {
    std::string name;
    /// The column's format, compared whole, so that a list size or an offset or value
    /// width cannot differ.
    std::string format;
    /// A list column's value format; empty for a column that is not a list.
    std::string value_format;
};

/// \brief One top-level column of a record batch: its field, its array and the rows of
/// that array the batch's rows are.
struct ArrowColumn {
    std::string name;
    const ArrowSchema* field = nullptr;
    const ArrowArray* array = nullptr;
    /// Index into \c array of the batch's first row (the struct's and the array's
    /// offsets together).
    std::int64_t offset = 0;
    std::int64_t length = 0;
};

/// \brief The columns a reader needs, checked against a stream's schema once, before any
/// record batch is read.
///
/// The schema is checked here and not per record batch because a stream may hold no
/// record batch at all: an empty table must still be the table its schema says it is.
/// Every record batch shares the schema, so what each needs checked is only that its
/// arrays have the layout the schema's types give them, which the accessors below do.
///
/// A column "has another type" when its format, or a list's value format, differs in any
/// character, when the column or a list's value child is dictionary-encoded in its
/// schema, or when a schema's child count is not the type's (none for a primitive or
/// string, one for a list). Field names other than the columns', the nullable flag and
/// metadata do not change the bytes, so they are not checked, and other columns are
/// ignored.
class ArrowColumns {
public:
    /// \brief Check \p reader's schema for the identity columns (\c record_index, uint64,
    /// and \c title, large_string) and for \p columns.
    ///
    /// \throws std::invalid_argument: When two of the columns share a name (as a
    ///     definition named like an identity or index column would), or when a column
    ///     is missing, appears more than once or has another type.
    ArrowColumns(const ArrowStreamReader& reader, const std::vector<ArrowColumnSpec>& columns);

    /// \brief Find column \p name, one of the checked columns, in \p batch, a record batch
    /// of the reader's stream.
    ///
    /// Only the column's length and offset are checked here; the accessors below check
    /// its layout and nulls before reading it.
    ///
    /// \throws std::invalid_argument: When the column has a negative or overflowing length
    ///     or offset or is shorter than the batch.
    /// \throws std::logic_error: When \p name is not a checked column.
    ArrowColumn Find(const ArrowArray& batch, std::string_view name) const;

private:
    const ArrowSchema* schema_ = nullptr;
    /// Each checked column's name and index in the schema.
    std::vector<std::pair<std::string, std::int64_t>> fields_;
};

// The accessors below read a column that \c ArrowColumns found, so its type is already
// known to be the one its spec gave; they check that its array has that type's layout
// (and is not dictionary-encoded) before reading it.

/// \brief Which entries of an array are present.
///
/// An entry is valid when there is no bitmap or its bit is set.
struct ArrowValidity {
    /// The array's validity bitmap, or null when no entry is null.
    const void* bitmap = nullptr;
    /// The bitmap index of entry 0.
    std::int64_t offset = 0;

    /// \brief Whether entry \p index is present.
    bool IsValid(std::int64_t index) const;
};

/// \brief A column of fixed-width values, nulls allowed.
struct ArrowNullableValues {
    /// The data buffer; entry \c i is element \c offset + \c i (a bit, for "b").
    const void* data = nullptr;
    std::int64_t offset = 0;
    ArrowValidity validity;

    /// \brief Entry \p index of a \c double, \c int64 or other \p T column.
    template <typename T>
    T Value(std::int64_t index) const {
        return static_cast<const T*>(data)[offset + index];
    }

    /// \brief Entry \p index of a \c bool column (bit-packed).
    bool Bit(std::int64_t index) const;
};

/// \brief Read a column of fixed-width values ("g", "l" or "b"), which may hold nulls.
///
/// \throws std::invalid_argument: When the column has a malformed layout.
ArrowNullableValues arrow_nullable_values(const ArrowColumn& column);

/// \brief Return the values of a \c uint64 column ("L"), starting at its first row.
///
/// \throws std::invalid_argument: When the column has a malformed layout or a null value.
const std::uint64_t* arrow_uint64_values(const ArrowColumn& column);

/// \brief A \c large_string column ("U").
struct ArrowLargeStrings {
    const std::int64_t* offsets = nullptr;
    const char* data = nullptr;

    /// \brief Row \p row of the column.
    std::string_view Value(std::int64_t row) const;
};

/// \brief Read a \c large_string column, checking its offsets.
///
/// \param column The column.
/// \param validity When given, null values are allowed and this receives the column's
///     validity, indexed by row; otherwise a null value is an error.
/// \throws std::invalid_argument: When the column has a malformed layout, bad offsets
///     or a null value that \p validity does not allow.
ArrowLargeStrings arrow_large_strings(const ArrowColumn& column, ArrowValidity* validity = nullptr);

/// \brief The values of a list column, row by row.
struct ArrowListValues {
    /// One more entry than there are rows; row \c r is values \c [offsets[r], offsets[r+1]).
    const std::int64_t* offsets = nullptr;
    /// For a fixed-size list, the list size; \c offsets is then null.
    std::int64_t list_size = 0;
    /// The values, starting at the value that offset 0 names.
    const void* values = nullptr;

    /// \brief The first value index of row \p row.
    std::int64_t Begin(std::int64_t row) const;
    /// \brief One past the last value index of row \p row.
    std::int64_t End(std::int64_t row) const;
};

/// \brief Read a \c large_list column ("+L") of primitive values whose elements are
/// \p value_size bytes, checking its offsets and that no list is null.
///
/// \param value_validity When given, null values inside the lists are allowed and this
///     receives their validity, indexed as \c ArrowListValues indexes the values;
///     otherwise a null value is an error.
/// \throws std::invalid_argument: When the column has a malformed layout, bad offsets, a
///     null list or a null value that \p value_validity does not allow.
ArrowListValues arrow_large_list(const ArrowColumn& column, std::size_t value_size,
                                 ArrowValidity* value_validity = nullptr);

/// \brief Read a \c fixed_size_list column ("+w:<list_size>") of primitive values whose
/// elements are \p value_size bytes.
///
/// \param list_size The list size its spec's format gave.
/// \throws std::invalid_argument: When the column has a malformed layout, too few values
///     or a null value.
ArrowListValues arrow_fixed_size_list(const ArrowColumn& column, std::size_t value_size,
                                      std::int64_t list_size);

/// \brief One record batch's identity columns.
struct ArrowIdentity {
    const std::uint64_t* record_indices = nullptr;
    ArrowLargeStrings titles;
};

/// \brief Read the \c record_index and \c title columns of a record batch.
///
/// \throws std::invalid_argument: As \c arrow_uint64_values and \c arrow_large_strings.
ArrowIdentity read_arrow_identity(const ArrowColumns& columns, const ArrowArray& batch);

/// \brief Call \p append_rows for every record batch of \p reader with the batch, its
/// identity columns and the number of rows before it.
///
/// \param columns The columns checked against \p reader's schema, which must be built
///     before this is called so that a stream of no record batch is checked as well.
template <typename AppendRows>
void read_arrow_batches(ArrowStreamReader& reader, const ArrowColumns& columns,
                        AppendRows&& append_rows) {
    ArrowArrayHolder holder;
    std::uint64_t rows_before = 0;
    while (reader.Next(holder)) {
        const ArrowArray& array = holder.array;
        const ArrowIdentity identity = read_arrow_identity(columns, array);
        append_rows(array, identity, rows_before);
        rows_before += static_cast<std::uint64_t>(array.length);
    }
}

/// \brief Run \p append for row \p row_number of a stream, naming the row in any error.
///
/// An exception from a row becomes std::invalid_argument("Arrow row N: ..."), since it
/// comes from bad data, not from the batch; running out of memory stays std::bad_alloc.
template <typename Append>
void append_arrow_row(std::uint64_t row_number, Append&& append) {
    try {
        append();
    } catch (const std::bad_alloc&) {
        throw;
    } catch (const std::exception& error) {
        throw std::invalid_argument("Arrow row " + std::to_string(row_number) + ": " +
                                    error.what());
    }
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_ARROW_EXPORT_H
