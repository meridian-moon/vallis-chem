#ifndef VALLIS_DESCRIPTOR_ATOM_BATCH_H
#define VALLIS_DESCRIPTOR_ATOM_BATCH_H

#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/detail/identity.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor {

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

private:
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::uint64_t> row_offsets_{0u};
    std::vector<std::uint32_t> atom_indices_;
    std::vector<std::vector<double>> column_values_;
    std::vector<std::vector<std::uint8_t>> column_validity_;
    chem::detail::IdentityColumns identity_;
};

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

private:
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::uint64_t> row_offsets_{0u};
    std::vector<std::uint32_t> bond_begin_;
    std::vector<std::uint32_t> bond_end_;
    std::vector<std::vector<double>> column_values_;
    std::vector<std::vector<std::uint8_t>> column_validity_;
    chem::detail::IdentityColumns identity_;
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_ATOM_BATCH_H
