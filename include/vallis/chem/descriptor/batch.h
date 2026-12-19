#ifndef VALLIS_DESCRIPTOR_BATCH_H
#define VALLIS_DESCRIPTOR_BATCH_H

#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/selection.h"
#include "vallis/chem/detail/identity.h"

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
/// Rows are stored in CSR-like form. ``row_offsets_[row]`` and
/// ``row_offsets_[row + 1]`` bound each descriptor row in the flattened active
/// key vector and count array.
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

private:
    struct DescriptorColumnBlock {
        ValueKind value_kind = ValueKind::FLOAT;
        std::vector<std::uint8_t> validity;
        std::vector<std::int64_t> int_values;
        std::vector<double> float_values;
        std::vector<std::uint8_t> bool_values;
        std::vector<std::string> string_values;
    };

    descriptor::Spec spec_;
    std::vector<std::string> string_keys_;
    std::vector<std::int64_t> integer_keys_;
    std::vector<double> float_keys_;
    std::vector<std::uint32_t> counts_;
    std::vector<std::uint64_t> row_offsets_{0u};
    bool has_spec_ = false;
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::string> row_ids_;
    std::vector<DescriptorColumnBlock> columns_;
    chem::detail::IdentityColumns identity_;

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
    // Lets the SWIG layer's column address accessors (detail/batch_addresses.h) read the
    // column blocks in place, so raw storage addresses stay out of the public API.
    friend struct detail::BatchStorage;
};

bool operator==(const Batch& lhs, const Batch& rhs);
bool operator!=(const Batch& lhs, const Batch& rhs);

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_BATCH_H
