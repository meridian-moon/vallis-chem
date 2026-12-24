#ifndef VALLIS_DESCRIPTOR_BATCH_H
#define VALLIS_DESCRIPTOR_BATCH_H

#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/selection.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/lazy_cache.h"
#include "vallis/chem/io/arrow_stream.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace vallis::chem::descriptor {

namespace detail {
struct BatchStorage;
struct ExportCache;
} // namespace detail

/// \brief Dense row-major numeric view of selected scalar descriptor columns.
///
/// \c values and \c validity are both \c rows * \c columns entries in row-major order.
/// A validity entry of ``1`` marks a present value; the matching \c values entry is
/// meaningless when validity is ``0``.
struct NumericMatrix {
    std::vector<double> values;
    std::vector<std::uint8_t> validity;
    std::vector<std::string> names;
    std::size_t rows = 0;
    std::size_t columns = 0;
};

/// \brief Contiguous descriptor batch storage.
///
/// A schema-backed batch stores one typed column per definition. A legacy counted-key
/// batch stores its rows in CSR-like form: ``RowOffsets()[row]`` and
/// ``RowOffsets()[row + 1]`` bound each row in the flattened active key vector and count
/// array. Copies of a batch share its storage until one of them is changed
/// (copy-on-write), so a copy, a numpy view or an Arrow export costs no data copy and
/// keeps the rows it was made from.
class Batch {
public:
    Batch() = default;

    /// \brief Construct an empty descriptor batch with an explicit spec.
    explicit Batch(descriptor::Spec spec);

    /// \brief Build a descriptor batch from compatible descriptor sets.
    ///
    /// \throws std::invalid_argument: When descriptor sets have mismatched specs.
    static Batch FromDescriptorSets(const std::vector<Row>& descriptors);

    /// \brief Construct an empty schema-backed descriptor batch.
    ///
    /// \param schema Shared scalar descriptor schema.
    /// \returns Empty descriptor batch that preserves the supplied schema.
    /// \throws std::invalid_argument: When the schema is null or contains non-scalar columns.
    static Batch Empty(std::shared_ptr<const descriptor::Schema> schema);

    /// \brief Append one descriptor row.
    ///
    /// \throws std::invalid_argument: When the descriptor set is incompatible.
    void Append(const Row& descriptors);

    /// \brief Append one row with its title and record index.
    ///
    /// \c Append(descriptors) is this with an empty title and the row's position as its
    /// index. When the row is rejected, neither it nor its identity is appended.
    ///
    /// \throws std::invalid_argument: As \c Append(descriptors).
    void Append(const Row& descriptors, std::string_view title, std::uint64_t record_index);

    /// \brief Return the shared descriptor specification.
    const descriptor::Spec& Spec() const;

    /// \brief Return the shared descriptor value type.
    descriptor::ValueType ValueType() const;

    /// \brief Return the shared descriptor schema for schema-backed batches.
    const descriptor::Schema& Schema() const;

    /// \brief Return the number of descriptor rows.
    std::size_t Size() const;

    /// \brief Return row identifiers for schema-backed batches.
    const std::vector<std::string>& RowIds() const;

    /// \brief Return a copied float descriptor column.
    ///
    /// Missing values are returned as the zero-filled raw storage, not as NaN; consult
    /// \c ColumnValidity to tell a real zero from an absent value. The Python accessor
    /// substitutes NaN instead.
    std::vector<double> FloatColumn(const std::string& name) const;

    /// \brief Return a copied integer descriptor column.
    std::vector<std::int64_t> IntColumn(const std::string& name) const;

    /// \brief Return a copied boolean descriptor column.
    std::vector<std::uint8_t> BoolColumn(const std::string& name) const;

    /// \brief Return a copied string descriptor column.
    std::vector<std::string> StringColumn(const std::string& name) const;

    /// \brief Return copied scalar column validity flags.
    ///
    /// ``1`` marks a present value and ``0`` marks a missing value.
    std::vector<std::uint8_t> ColumnValidity(const std::string& name) const;

    /// \brief Return one row's values in schema column order.
    ///
    /// Costs one value per column, independent of the number of rows.
    ///
    /// \param row Row index.
    /// \returns One entry per column, empty where the value is missing.
    /// \throws std::invalid_argument: When the batch is not schema-backed.
    /// \throws std::out_of_range: When row is greater than or equal to Size().
    std::vector<std::optional<descriptor::Value>> RowValues(std::size_t row) const;

    /// \brief Return a column subset in selection order.
    Batch Subset(const Selection& selection) const;

    /// \brief Materialize selected scalar columns as a dense row-major numeric matrix.
    ///
    /// \c Bool columns map to ``0.0``/``1.0`` and \c Int columns widen to \c double.
    /// Present \c Int values whose magnitude exceeds 2^53 are rejected.
    ///
    /// An empty selection is accepted and yields a ``rows x 0`` matrix. The Python wrapper
    /// \c Batch.to_numeric_matrix is deliberately stricter and rejects it.
    ///
    /// \param selection Columns to materialize, in the order they are resolved.
    /// \return The values, the validity mask, the resolved names, and the extents.
    /// \throws std::invalid_argument: When the batch is not schema-backed, a selected
    ///         column is not \c Bool, \c Int, or \c Float, the matrix extents overflow,
    ///         a column's buffer holds fewer values than the batch has rows, or a present
    ///         \c Int value has magnitude strictly greater than 2^53.
    /// \throws std::out_of_range: When the selection contains an unresolvable column
    ///         name or an index past the schema's column count.
    NumericMatrix ToNumericMatrix(const Selection& selection) const;

    /// \brief Return the total number of flattened descriptor entries.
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

    /// \brief Return read-only access to flattened string keys.
    const std::vector<std::string>& StringKeys() const;

    /// \brief Return read-only access to flattened integer keys.
    const std::vector<std::int64_t>& IntegerKeys() const;

    /// \brief Return read-only access to flattened float keys.
    const std::vector<double>& FloatKeys() const;

    /// \brief Return read-only access to flattened descriptor counts.
    const std::vector<std::uint32_t>& Counts() const;

    /// \brief Return read-only access to row offsets.
    const std::vector<std::uint64_t>& RowOffsets() const;

    /// \brief Return read-only access to flattened descriptor counts.
    const std::uint32_t* CountData() const;
    std::uint64_t CountDataAddress() const;

    /// \brief Return read-only access to row offsets.
    const std::uint64_t* RowOffsetData() const;
    std::uint64_t RowOffsetDataAddress() const;

    /// \brief Return read-only access to flattened integer keys.
    const std::int64_t* IntegerKeyData() const;
    std::uint64_t IntegerKeyDataAddress() const;

    /// \brief Return read-only access to flattened float keys.
    const double* FloatKeyData() const;
    std::uint64_t FloatKeyDataAddress() const;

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

    /// \brief Export a schema-backed batch as an Arrow C stream.
    ///
    /// The stream holds one record batch with the columns \c record_index (uint64),
    /// \c title (large_string) and one column per definition, in schema order: \c Float
    /// as float64, \c Int as int64, \c Bool as bool and \c String as large_string, with
    /// missing values as nulls in a validity bitmap. The float and int values, the record
    /// indices and the titles point into this batch's storage, which the stream and every
    /// array it hands out hold, so the export stays valid after the batch is destroyed
    /// and keeps the rows as they were when a later \c Append copies the storage. Row
    /// identifiers (\c RowIds()) are not exported. The schema metadata holds
    /// \c vallis.format_version ("1"), \c vallis.schema_id and
    /// \c vallis.descriptor_schema_json (the definitions as a JSON array).
    ///
    /// The bitmaps, bool bits and strings are packed by the first export and kept with the
    /// batch, so that later exports share them, until an \c Append. That memory is one bit
    /// per row for each column with a missing value and for each \c Bool column, and for
    /// each \c String column 8 bytes per row plus its characters. A 100,000-row batch of
    /// 1,826 float columns holds 1.6 GB and its bitmaps at most 23 MB. The schema likewise
    /// keeps its JSON. Several threads may export one batch at once.
    ///
    /// \throws std::invalid_argument: For a legacy counted-key batch, which has no Arrow
    ///     layout; when a definition is named \c record_index or \c title; or when a
    ///     schema string is not valid UTF-8 (the message names the field).
    io::ArrowStream ToArrow() const;

    /// \brief Build a schema-backed batch from an Arrow C stream laid out as \c ToArrow
    /// writes it.
    ///
    /// The rows are copied and validated; the stream is consumed on every path. Columns
    /// are found by name, so others may sit beside them or in another order, and the
    /// stream may hold any number of record batches. Row identifiers are empty.
    ///
    /// A producer whose buffers or metadata lengths are shorter than they claim is
    /// undefined behaviour, as in Arrow's C Data Interface: the stream carries no buffer
    /// sizes to check against (see io/arrow_stream.h).
    ///
    /// \throws std::invalid_argument: When the stream is invalid; its schema has no
    ///     \c vallis.descriptor_schema_json metadata ("missing
    ///     vallis.descriptor_schema_json metadata"), no or another
    ///     \c vallis.format_version, no \c vallis.schema_id or one that does not match
    ///     the definitions, or definitions that do not parse or are not scalar; or a
    ///     column is missing, repeated, dictionary-encoded, of another type or malformed,
    ///     or an identity column holds a null.
    /// \throws std::runtime_error: When the stream's producer reports an error.
    static Batch FromArrow(io::ArrowStream&& stream);

private:
    struct DescriptorColumnBlock {
        ValueKind value_kind = ValueKind::FLOAT;
        std::vector<std::uint8_t> validity;
        std::vector<std::int64_t> int_values;
        std::vector<double> float_values;
        std::vector<std::uint8_t> bool_values;
        std::vector<std::string> string_values;
    };

    /// \brief The row data, shared copy-on-write between copies of a batch, its numpy
    /// views and its Arrow exports.
    struct Storage {
        std::vector<std::string> string_keys;
        std::vector<std::int64_t> integer_keys;
        std::vector<double> float_keys;
        std::vector<std::uint32_t> counts;
        std::vector<std::uint64_t> row_offsets{0u};
        std::vector<std::string> row_ids;
        std::vector<DescriptorColumnBlock> columns;
        // What ToArrow packed from the columns above; every write clears it.
        chem::detail::LazyCache<detail::ExportCache> export_cache;
    };

    descriptor::Spec spec_;
    bool has_spec_ = false;
    std::shared_ptr<const descriptor::Schema> schema_;
    // Never changed in place while another owner holds them (see detach in
    // src/detail/copy_on_write.h); null only in a moved-from batch, which reads as empty.
    std::shared_ptr<Storage> storage_ = std::make_shared<Storage>();
    std::shared_ptr<chem::detail::IdentityColumns> identity_ =
        std::make_shared<chem::detail::IdentityColumns>();

    const Storage& Data() const;
    /// The storage to write to: this batch's alone, with its export cache cleared.
    Storage& MutableData();

    void ReserveRowsAndEntries(std::size_t row_count, std::size_t entry_count);
    void AppendActiveKeys(const Row& descriptors);
    void AppendTypedRow(const Row& descriptors);
    void InitializeColumns(std::shared_ptr<const descriptor::Schema> schema);
    void ValidateDescriptorSet(const Row& descriptors) const;
    void ValidateTypedDescriptorSet(const Row& descriptors) const;
    void CheckRowIndex(std::size_t row) const;
    void CheckOffsetIndex(std::size_t row) const;
    void RequireLegacyStorage() const;
    const DescriptorColumnBlock& Column(const std::string& name, ValueKind kind) const;

    friend bool operator==(const Batch& lhs, const Batch& rhs);
    // Lets the column accessors in detail/batch_columns.h read the column blocks in
    // place for the numpy views.
    friend struct detail::BatchStorage;
};

bool operator==(const Batch& lhs, const Batch& rhs);
bool operator!=(const Batch& lhs, const Batch& rhs);

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_BATCH_H
