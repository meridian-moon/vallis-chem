#ifndef VALLIS_CHEM_SRC_DETAIL_ARROW_EXPORT_H
#define VALLIS_CHEM_SRC_DETAIL_ARROW_EXPORT_H

/// \file
/// Batches to and from Arrow C streams, through the C data interface alone.
///
/// No Arrow C++ header is included, so this code builds with the library's default
/// visibility beside the batches it serves, and nothing of Arrow's is compiled into it.
/// Exports point into the batch's own storage; imports read any producer's arrays,
/// honouring their offsets, and the caller copies what it needs. Not installed.

#include "vallis/chem/io/arrow_stream.h"

#include <cstdint>
#include <map>
#include <memory>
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
/// the validity bitmap, which exports leave null (no value is ever null). Every other
/// buffer must be non-null, even for an empty array: \c non_null_buffer supplies a
/// placeholder.
struct ArrowExportNode {
    std::string name;
    std::string format;
    std::int64_t length = 0;
    std::vector<const void*> buffers;
    std::vector<ArrowExportNode> children;
};

/// \brief Return \p data, or a placeholder when it is null (an empty vector's data()).
///
/// The placeholder is 64 zero bytes, so it also serves as an offsets buffer that holds a
/// single 0.
const void* non_null_buffer(const void* data);

/// \brief Encode schema metadata in the C data interface's binary layout.
std::string encode_arrow_metadata(const std::vector<std::pair<std::string, std::string>>& entries);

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

/// \brief Find the column named \p name in a record batch of \p reader's schema.
///
/// Only the column's length and offset are checked here; the accessors below check its
/// layout and nulls before reading it.
///
/// \throws std::invalid_argument: When no field or more than one field has that name, or
///     the column has a negative or overflowing length or offset or is shorter than the
///     batch.
ArrowColumn find_arrow_column(const ArrowSchema& schema, const ArrowArray& batch,
                              std::string_view name);

// In the accessors below a column "has another type" when its format, or a list's value
// format, differs in any character, when the column or a list's value child is
// dictionary-encoded in its schema or its array, or when a schema's child count is not
// the type's (none for a primitive or string, one for a list).

/// \brief Return the values of a \c uint64 column ("L"), starting at its first row.
///
/// \throws std::invalid_argument: When the column has another type, a malformed layout
///     or a null value.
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
/// \throws std::invalid_argument: When the column has another type, a malformed layout,
///     bad offsets or a null value.
ArrowLargeStrings arrow_large_strings(const ArrowColumn& column);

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

/// \brief Read a \c large_list column ("+L") of \p value_format values whose elements are
/// \p value_size bytes, checking its offsets and that no value is null.
///
/// \throws std::invalid_argument: When the column has another type, a malformed layout,
///     bad offsets or a null value.
ArrowListValues arrow_large_list(const ArrowColumn& column, std::string_view value_format,
                                 std::size_t value_size);

/// \brief Read a \c fixed_size_list column ("+w:<list_size>") of \p value_format values
/// whose elements are \p value_size bytes.
///
/// \throws std::invalid_argument: When the column has another type or list size, a
///     malformed layout, too few values or a null value.
ArrowListValues arrow_fixed_size_list(const ArrowColumn& column, std::string_view value_format,
                                      std::size_t value_size, std::int64_t list_size);

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_ARROW_EXPORT_H
