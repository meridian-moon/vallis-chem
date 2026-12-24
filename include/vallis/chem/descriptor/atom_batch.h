#ifndef VALLIS_DESCRIPTOR_ATOM_BATCH_H
#define VALLIS_DESCRIPTOR_ATOM_BATCH_H

#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/lazy_cache.h"
#include "vallis/chem/io/arrow_stream.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor {

namespace detail {
struct ExportCache;
} // namespace detail

/// \brief Per-atom descriptor values for one molecule.
///
/// Stores one row per atom with a uint32 atom index. Values may be missing
/// (NaN or skipped). Empty sets represent skipped molecules.
class AtomRow {
public:
    /// \brief Construct a descriptor set for atoms.
    ///
    /// \param schema Descriptor schema shared across all sets.
    /// \param atom_indices Atom index for each row.
    /// \param columns Per-column values in [column][atom] order.
    /// \throws std::invalid_argument: When column count mismatches schema.
    AtomRow(std::shared_ptr<const descriptor::Schema> schema,
            std::vector<std::uint32_t> atom_indices,
            std::vector<std::vector<std::optional<double>>> columns);

    /// \brief Construct an empty set for a skipped molecule.
    ///
    /// \param schema Descriptor schema.
    static AtomRow Empty(std::shared_ptr<const descriptor::Schema> schema);

    /// \brief Return the descriptor schema.
    const descriptor::Schema& Schema() const;

    /// \brief Return the number of atoms.
    std::size_t AtomCount() const;

    /// \brief Return atom indices.
    const std::vector<std::uint32_t>& AtomIndices() const;

    /// \brief Return one value by atom index and column name.
    ///
    /// \param atom Atom index (0-based row index, not the atom_indices value).
    /// \param name Column name.
    /// \throws std::out_of_range: When atom or column index is out of range.
    std::optional<double> Value(std::size_t atom, const std::string& name) const;

    /// \brief Return one value by atom index and column index.
    ///
    /// \param atom Atom index (0-based row index).
    /// \param column Column index.
    /// \throws std::out_of_range: When atom or column index is out of range.
    std::optional<double> Value(std::size_t atom, std::size_t column) const;

private:
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::uint32_t> atom_indices_;
    std::vector<std::vector<std::optional<double>>> columns_;
};

/// \brief Per-bond descriptor values for one molecule.
///
/// Stores one row per bond with a (begin, end) uint32 endpoint pair.
class BondRow {
public:
    /// \brief Construct a descriptor set for bonds.
    ///
    /// \param schema Descriptor schema shared across all sets.
    /// \param bond_endpoints Bond endpoint pairs for each row.
    /// \param columns Per-column values in [column][bond] order.
    /// \throws std::invalid_argument: When column count mismatches schema.
    BondRow(std::shared_ptr<const descriptor::Schema> schema,
            std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints,
            std::vector<std::vector<std::optional<double>>> columns);

    /// \brief Construct an empty set for a skipped molecule.
    ///
    /// \param schema Descriptor schema.
    static BondRow Empty(std::shared_ptr<const descriptor::Schema> schema);

    /// \brief Return the descriptor schema.
    const descriptor::Schema& Schema() const;

    /// \brief Return the number of bonds.
    std::size_t BondCount() const;

    /// \brief Return bond endpoint pairs.
    const std::vector<std::pair<std::uint32_t, std::uint32_t>>& BondEndpoints() const;

    /// \brief Return one value by bond index and column name.
    ///
    /// \param bond Bond index (0-based row index).
    /// \param name Column name.
    /// \throws std::out_of_range: When bond or column index is out of range.
    std::optional<double> Value(std::size_t bond, const std::string& name) const;

    /// \brief Return one value by bond index and column index.
    ///
    /// \param bond Bond index (0-based row index).
    /// \param column Column index.
    /// \throws std::out_of_range: When bond or column index is out of range.
    std::optional<double> Value(std::size_t bond, std::size_t column) const;

private:
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints_;
    std::vector<std::vector<std::optional<double>>> columns_;
};

/// \brief Flattened CSR batch of per-atom descriptors across molecules.
///
/// Each molecule contributes one segment (may be empty for skipped molecules).
/// Per-column storage uses flattened double value arrays + a parallel per-entry
/// validity array (1=present, 0=missing).
class AtomBatch {
public:
    /// \brief Construct an empty batch.
    ///
    /// \param schema Descriptor schema.
    static AtomBatch Empty(std::shared_ptr<const descriptor::Schema> schema);

    /// \brief Append one atom descriptor set.
    ///
    /// Empty sets produce zero-length segments but still increment Size().
    ///
    /// \param set Descriptor set to append.
    void Append(const AtomRow& set);

    /// \brief Append one molecule's atoms with its title and record index.
    ///
    /// \c Append(set) is this with an empty title and the molecule's position as its
    /// index. When the set is rejected, neither it nor its identity is appended.
    ///
    /// \throws std::invalid_argument: As \c Append(set).
    void Append(const AtomRow& set, std::string_view title, std::uint64_t record_index);

    /// \brief Return the descriptor schema.
    const descriptor::Schema& Schema() const;

    /// \brief Return the number of molecule segments.
    std::size_t Size() const;

    /// \brief Return the total number of atoms across all segments.
    std::size_t AtomCount() const;

    /// \brief Return the number of atoms in one molecule segment.
    ///
    /// \param molecule Molecule index.
    /// \throws std::out_of_range: When molecule index is out of range.
    std::size_t SegmentAtomCount(std::size_t molecule) const;

    /// \brief Return the row offset data pointer as an integer address.
    std::uint64_t RowOffsetDataAddress() const;

    /// \brief Return the flattened atom index data pointer as an integer address.
    std::uint64_t AtomIndexDataAddress() const;

    /// \brief Return one column's value data pointer as an integer address.
    ///
    /// \param column Column index.
    /// \throws std::out_of_range: When column index is out of range.
    std::uint64_t ColumnDataAddress(std::size_t column) const;

    /// \brief Return one column's validity data pointer as an integer address.
    ///
    /// \param column Column index.
    /// \throws std::out_of_range: When column index is out of range.
    std::uint64_t ColumnValidityAddress(std::size_t column) const;

    /// \brief Return each molecule's title, in molecule order.
    ///
    /// One entry per molecule segment, including molecules with no atoms. A batch
    /// built from molecules holds their titles; one built without molecules holds empty
    /// titles.
    std::vector<std::string> Titles() const;

    /// \brief Return each molecule's record index, in molecule order.
    ///
    /// A batch built from a list of molecules numbers them 0 to n-1, as \c Append
    /// without an index does.
    const std::vector<std::uint64_t>& RecordIndices() const;

    /// \brief Return the storage behind \c Titles() and \c RecordIndices().
    const chem::detail::IdentityColumns& Identity() const;

    /// \brief Return the segment offsets: one more entry than there are molecules,
    /// starting at 0; molecule \c m's atoms are entries \c [RowOffsets()[m],
    /// RowOffsets()[m + 1]) of every per-atom array.
    const std::vector<std::uint64_t>& RowOffsets() const;

    /// \brief Return the OpenEye atom index (GetIdx) of every atom of every segment.
    const std::vector<std::uint32_t>& AtomIndices() const;

    /// \brief Return one column's values, one per atom of every segment.
    ///
    /// A missing value holds the placeholder 0.0; \c ColumnValidity marks the present
    /// ones.
    ///
    /// \throws std::out_of_range: When column index is out of range.
    const std::vector<double>& ColumnValues(std::size_t column) const;

    /// \brief Return one column's validity flags: ``1`` for a present value, ``0`` for a
    /// missing one.
    ///
    /// \throws std::out_of_range: When column index is out of range.
    const std::vector<std::uint8_t>& ColumnValidity(std::size_t column) const;

    /// \brief Export the batch as an Arrow C stream, one row per molecule.
    ///
    /// The columns are \c record_index (uint64), \c title (large_string), \c atom_index (\c
    /// large_list<uint32>), and one
    /// \c large_list<float64> per descriptor, with missing values as nulls inside the
    /// lists. Every list column uses the segment offsets as its offsets. The offsets, the
    /// indices and the values point into this batch's copy-on-write storage, which the
    /// export holds, so it stays valid after the batch is destroyed and keeps the rows as
    /// they were. The validity bitmaps are packed by the first export and kept with the
    /// batch for the next ones until an \c Append: one bit per atom for each descriptor
    /// with a missing value, against 9 bytes per atom for its values and flags. Several
    /// threads may export one batch at once. The schema metadata
    /// holds \c vallis.format_version ("1"), \c vallis.schema_id and
    /// \c vallis.descriptor_schema_json.
    ///
    /// \throws std::invalid_argument: When a descriptor shares a name with one of the
    ///     columns above, a schema string is not valid UTF-8, or the batch was moved from.
    io::ArrowStream ToArrow() const;

    /// \brief Build a batch from an Arrow C stream laid out as \c ToArrow writes it.
    ///
    /// The rows are copied and validated; the stream is consumed on every path. Columns
    /// are found by name and the stream may hold any number of record batches.
    ///
    /// A producer whose buffers or metadata lengths are shorter than they claim is
    /// undefined behaviour, as in Arrow's C Data Interface: the stream carries no buffer
    /// sizes to check against (see io/arrow_stream.h).
    ///
    /// \throws std::invalid_argument: As \c Batch::FromArrow, and when a row's lists
    ///     differ in length or a list is null.
    /// \throws std::runtime_error: When the stream's producer reports an error.
    static AtomBatch FromArrow(io::ArrowStream&& stream);

private:
    /// \brief The per-atom data, shared copy-on-write between copies of a batch, its
    /// numpy views and its Arrow exports.
    struct Storage {
        std::vector<std::uint64_t> row_offsets{0u};
        std::vector<std::uint32_t> atom_indices;
        std::vector<std::vector<double>> column_values;
        std::vector<std::vector<std::uint8_t>> column_validity;
        // What ToArrow packed from the validity above; every write clears it.
        chem::detail::LazyCache<detail::ExportCache> export_cache;
    };

    std::shared_ptr<const descriptor::Schema> schema_;
    // Never changed in place while another owner holds them (see detach in
    // src/detail/copy_on_write.h); null only in a moved-from batch, which reads as empty.
    std::shared_ptr<Storage> storage_ = std::make_shared<Storage>();
    std::shared_ptr<chem::detail::IdentityColumns> identity_ =
        std::make_shared<chem::detail::IdentityColumns>();

    const Storage& Data() const;
    /// The storage to write to: this batch's alone, with its export cache cleared.
    Storage& MutableData();
};

/// \brief Return whether two batches hold the same schema, segments, values and row
/// identities.
bool operator==(const AtomBatch& lhs, const AtomBatch& rhs);

/// \brief Return whether two batches differ.
bool operator!=(const AtomBatch& lhs, const AtomBatch& rhs);

/// \brief Flattened CSR batch of per-bond descriptors across molecules.
///
/// Each molecule contributes one segment (may be empty). Per-column storage uses
/// flattened double value arrays + a parallel per-entry validity array.
class BondBatch {
public:
    /// \brief Construct an empty batch.
    ///
    /// \param schema Descriptor schema.
    static BondBatch Empty(std::shared_ptr<const descriptor::Schema> schema);

    /// \brief Append one bond descriptor set.
    ///
    /// Empty sets produce zero-length segments but still increment Size().
    ///
    /// \param set Descriptor set to append.
    void Append(const BondRow& set);

    /// \brief Append one molecule's bonds with its title and record index.
    ///
    /// \c Append(set) is this with an empty title and the molecule's position as its
    /// index. When the set is rejected, neither it nor its identity is appended.
    ///
    /// \throws std::invalid_argument: As \c Append(set).
    void Append(const BondRow& set, std::string_view title, std::uint64_t record_index);

    /// \brief Return the descriptor schema.
    const descriptor::Schema& Schema() const;

    /// \brief Return the number of molecule segments.
    std::size_t Size() const;

    /// \brief Return the total number of bonds across all segments.
    std::size_t BondCount() const;

    /// \brief Return the number of bonds in one molecule segment.
    ///
    /// \param molecule Molecule index.
    /// \throws std::out_of_range: When molecule index is out of range.
    std::size_t SegmentBondCount(std::size_t molecule) const;

    /// \brief Return the row offset data pointer as an integer address.
    std::uint64_t RowOffsetDataAddress() const;

    /// \brief Return the flattened bond begin index data pointer as an integer address.
    std::uint64_t BondBeginDataAddress() const;

    /// \brief Return the flattened bond end index data pointer as an integer address.
    std::uint64_t BondEndDataAddress() const;

    /// \brief Return one column's value data pointer as an integer address.
    ///
    /// \param column Column index.
    /// \throws std::out_of_range: When column index is out of range.
    std::uint64_t ColumnDataAddress(std::size_t column) const;

    /// \brief Return one column's validity data pointer as an integer address.
    ///
    /// \param column Column index.
    /// \throws std::out_of_range: When column index is out of range.
    std::uint64_t ColumnValidityAddress(std::size_t column) const;

    /// \brief Return each molecule's title, in molecule order.
    ///
    /// One entry per molecule segment, including molecules with no bonds. A batch
    /// built from molecules holds their titles; one built without molecules holds empty
    /// titles.
    std::vector<std::string> Titles() const;

    /// \brief Return each molecule's record index, in molecule order.
    ///
    /// A batch built from a list of molecules numbers them 0 to n-1, as \c Append
    /// without an index does.
    const std::vector<std::uint64_t>& RecordIndices() const;

    /// \brief Return the storage behind \c Titles() and \c RecordIndices().
    const chem::detail::IdentityColumns& Identity() const;

    /// \brief Return the segment offsets: one more entry than there are molecules,
    /// starting at 0; molecule \c m's bonds are entries \c [RowOffsets()[m],
    /// RowOffsets()[m + 1]) of every per-bond array.
    const std::vector<std::uint64_t>& RowOffsets() const;

    /// \brief Return the begin atom index (GetIdx) of every bond of every segment.
    const std::vector<std::uint32_t>& BondBegin() const;

    /// \brief Return the end atom index (GetIdx) of every bond of every segment.
    const std::vector<std::uint32_t>& BondEnd() const;

    /// \brief Return one column's values, one per bond of every segment.
    ///
    /// A missing value holds the placeholder 0.0; \c ColumnValidity marks the present
    /// ones.
    ///
    /// \throws std::out_of_range: When column index is out of range.
    const std::vector<double>& ColumnValues(std::size_t column) const;

    /// \brief Return one column's validity flags: ``1`` for a present value, ``0`` for a
    /// missing one.
    ///
    /// \throws std::out_of_range: When column index is out of range.
    const std::vector<std::uint8_t>& ColumnValidity(std::size_t column) const;

    /// \brief Export the batch as an Arrow C stream, one row per molecule.
    ///
    /// The columns are \c record_index (uint64), \c title (large_string), \c begin and \c end (each
    /// \c large_list<uint32>), and one
    /// \c large_list<float64> per descriptor, with missing values as nulls inside the
    /// lists. Every list column uses the segment offsets as its offsets. The offsets, the
    /// indices and the values point into this batch's copy-on-write storage, which the
    /// export holds, so it stays valid after the batch is destroyed and keeps the rows as
    /// they were. The validity bitmaps are packed by the first export and kept with the
    /// batch for the next ones until an \c Append: one bit per bond for each descriptor
    /// with a missing value, against 9 bytes per bond for its values and flags. Several
    /// threads may export one batch at once. The schema metadata
    /// holds \c vallis.format_version ("1"), \c vallis.schema_id and
    /// \c vallis.descriptor_schema_json.
    ///
    /// \throws std::invalid_argument: When a descriptor shares a name with one of the
    ///     columns above, a schema string is not valid UTF-8, or the batch was moved from.
    io::ArrowStream ToArrow() const;

    /// \brief Build a batch from an Arrow C stream laid out as \c ToArrow writes it.
    ///
    /// The rows are copied and validated; the stream is consumed on every path. Columns
    /// are found by name and the stream may hold any number of record batches.
    ///
    /// A producer whose buffers or metadata lengths are shorter than they claim is
    /// undefined behaviour, as in Arrow's C Data Interface: the stream carries no buffer
    /// sizes to check against (see io/arrow_stream.h).
    ///
    /// \throws std::invalid_argument: As \c Batch::FromArrow, and when a row's lists
    ///     differ in length or a list is null.
    /// \throws std::runtime_error: When the stream's producer reports an error.
    static BondBatch FromArrow(io::ArrowStream&& stream);

private:
    /// \brief The per-bond data, shared copy-on-write as in \c AtomBatch.
    struct Storage {
        std::vector<std::uint64_t> row_offsets{0u};
        std::vector<std::uint32_t> bond_begin;
        std::vector<std::uint32_t> bond_end;
        std::vector<std::vector<double>> column_values;
        std::vector<std::vector<std::uint8_t>> column_validity;
        // What ToArrow packed from the validity above; every write clears it.
        chem::detail::LazyCache<detail::ExportCache> export_cache;
    };

    std::shared_ptr<const descriptor::Schema> schema_;
    std::shared_ptr<Storage> storage_ = std::make_shared<Storage>();
    std::shared_ptr<chem::detail::IdentityColumns> identity_ =
        std::make_shared<chem::detail::IdentityColumns>();

    const Storage& Data() const;
    /// The storage to write to: this batch's alone, with its export cache cleared.
    Storage& MutableData();
};

/// \brief Return whether two batches hold the same schema, segments, values and row
/// identities.
bool operator==(const BondBatch& lhs, const BondBatch& rhs);

/// \brief Return whether two batches differ.
bool operator!=(const BondBatch& lhs, const BondBatch& rhs);

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_ATOM_BATCH_H
