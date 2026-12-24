#include "vallis/chem/descriptor/atom_batch.h"

#include "copy_on_write.h"
#include "growth.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace vallis::chem::descriptor {
namespace {

std::uint64_t pointer_address(const void* data) {
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

void validate_column_count(std::size_t column_count, std::size_t schema_size) {
    if (column_count != schema_size) {
        throw std::invalid_argument("Column count does not match descriptor schema size.");
    }
}

void check_atom_index(std::size_t atom, std::size_t atom_count) {
    if (atom >= atom_count) {
        throw std::out_of_range("Atom index is out of range.");
    }
}

void check_bond_index(std::size_t bond, std::size_t bond_count) {
    if (bond >= bond_count) {
        throw std::out_of_range("Bond index is out of range.");
    }
}

void check_column_index(std::size_t column, std::size_t column_count) {
    if (column >= column_count) {
        throw std::out_of_range("Column index is out of range.");
    }
}

void check_molecule_index(std::size_t molecule, std::size_t molecule_count) {
    if (molecule >= molecule_count) {
        throw std::out_of_range("Molecule index is out of range.");
    }
}

void require_schema(const std::shared_ptr<const descriptor::Schema>& schema) {
    if (!schema) {
        throw std::invalid_argument("Descriptor schema must not be null.");
    }
}

void validate_schema_match(const std::shared_ptr<const descriptor::Schema>& batch_schema,
                           const descriptor::Schema& set_schema) {
    require_schema(batch_schema);
    if (batch_schema->SchemaId() != set_schema.SchemaId()) {
        throw std::invalid_argument("Descriptor set schema does not match batch schema.");
    }
}

/// Whether two segment batches of the same schema hold the same values and validity.
template <typename SegmentBatch>
bool same_columns(const SegmentBatch& lhs, const SegmentBatch& rhs) {
    for (std::size_t column = 0; column < lhs.Schema().Size(); ++column) {
        if (lhs.ColumnValues(column) != rhs.ColumnValues(column) ||
            lhs.ColumnValidity(column) != rhs.ColumnValidity(column)) {
            return false;
        }
    }
    return true;
}

} // namespace

// AtomRow implementation

AtomRow::AtomRow(std::shared_ptr<const descriptor::Schema> schema,
                 std::vector<std::uint32_t> atom_indices,
                 std::vector<std::vector<std::optional<double>>> columns)
    : schema_(std::move(schema)),
      atom_indices_(std::move(atom_indices)),
      columns_(std::move(columns)) {
    if (!schema_) {
        throw std::invalid_argument("Descriptor schema must not be null.");
    }
    validate_column_count(columns_.size(), schema_->Size());
    const auto expected_rows = atom_indices_.size();
    for (const auto& column : columns_) {
        if (column.size() != expected_rows) {
            throw std::invalid_argument("Column length does not match atom count.");
        }
    }
}

AtomRow AtomRow::Empty(std::shared_ptr<const descriptor::Schema> schema) {
    require_schema(schema);
    std::vector<std::vector<std::optional<double>>> empty_columns(schema->Size());
    return {std::move(schema), {}, std::move(empty_columns)};
}

const descriptor::Schema& AtomRow::Schema() const { return *schema_; }

std::size_t AtomRow::AtomCount() const { return atom_indices_.size(); }

const std::vector<std::uint32_t>& AtomRow::AtomIndices() const { return atom_indices_; }

std::optional<double> AtomRow::Value(std::size_t atom, const std::string& name) const {
    const auto column = schema_->IndexOf(name);
    return Value(atom, column);
}

std::optional<double> AtomRow::Value(std::size_t atom, std::size_t column) const {
    check_atom_index(atom, AtomCount());
    check_column_index(column, schema_->Size());
    return columns_[column][atom];
}

// BondRow implementation

BondRow::BondRow(std::shared_ptr<const descriptor::Schema> schema,
                 std::vector<std::pair<std::uint32_t, std::uint32_t>> bond_endpoints,
                 std::vector<std::vector<std::optional<double>>> columns)
    : schema_(std::move(schema)),
      bond_endpoints_(std::move(bond_endpoints)),
      columns_(std::move(columns)) {
    if (!schema_) {
        throw std::invalid_argument("Descriptor schema must not be null.");
    }
    validate_column_count(columns_.size(), schema_->Size());
    const auto expected_rows = bond_endpoints_.size();
    for (const auto& column : columns_) {
        if (column.size() != expected_rows) {
            throw std::invalid_argument("Column length does not match bond count.");
        }
    }
}

BondRow BondRow::Empty(std::shared_ptr<const descriptor::Schema> schema) {
    require_schema(schema);
    std::vector<std::vector<std::optional<double>>> empty_columns(schema->Size());
    return {std::move(schema), {}, std::move(empty_columns)};
}

const descriptor::Schema& BondRow::Schema() const { return *schema_; }

std::size_t BondRow::BondCount() const { return bond_endpoints_.size(); }

const std::vector<std::pair<std::uint32_t, std::uint32_t>>& BondRow::BondEndpoints() const {
    return bond_endpoints_;
}

std::optional<double> BondRow::Value(std::size_t bond, const std::string& name) const {
    const auto column = schema_->IndexOf(name);
    return Value(bond, column);
}

std::optional<double> BondRow::Value(std::size_t bond, std::size_t column) const {
    check_bond_index(bond, BondCount());
    check_column_index(column, schema_->Size());
    return columns_[column][bond];
}

// AtomBatch implementation

AtomBatch AtomBatch::Empty(std::shared_ptr<const descriptor::Schema> schema) {
    require_schema(schema);
    AtomBatch batch;
    batch.schema_ = std::move(schema);
    Storage& storage = *batch.storage_;
    storage.column_values.resize(batch.schema_->Size());
    storage.column_validity.resize(batch.schema_->Size());
    return batch;
}

void AtomBatch::Append(const AtomRow& set) { Append(set, {}, Size()); }

void AtomBatch::Append(const AtomRow& set, std::string_view title, std::uint64_t record_index) {
    validate_schema_match(schema_, set.Schema());

    const auto atom_count = set.AtomCount();
    const auto& indices = set.AtomIndices();

    // Detaching from shared storage copies it without changing its values, so a failure
    // there leaves the batch as it was. After it, the strong exception guarantee comes by
    // rollback: append in place, and on a throw cut every column back to the sizes it
    // had, which frees nothing and cannot throw. Copying the whole batch to append into
    // the copy, as this once did, made building a batch one molecule at a time quadratic.
    // Every column holds one entry per atom, so the atom count before the append is each
    // column's size before it too.
    Storage& storage = MutableData();
    chem::detail::IdentityColumns& identity = chem::detail::detach(identity_);
    const std::size_t old_atoms = storage.atom_indices.size();
    const std::size_t old_offsets = storage.row_offsets.size();
    const std::size_t old_identity = identity.Size();
    try {
        chem::detail::reserve_for_append(storage.atom_indices, old_atoms + atom_count);
        storage.atom_indices.insert(storage.atom_indices.end(), indices.begin(), indices.end());
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            auto& values = storage.column_values[col];
            auto& validity = storage.column_validity[col];
            chem::detail::reserve_for_append(values, old_atoms + atom_count);
            chem::detail::reserve_for_append(validity, old_atoms + atom_count);
            for (std::size_t atom = 0; atom < atom_count; ++atom) {
                const auto value = set.Value(atom, col);
                values.push_back(value.value_or(0.0)); // 0.0 is a placeholder when missing
                validity.push_back(value.has_value() ? 1u : 0u);
            }
        }
        chem::detail::reserve_for_append(storage.row_offsets, old_offsets + 1);
        storage.row_offsets.push_back(static_cast<std::uint64_t>(storage.atom_indices.size()));
        identity.Append(title, record_index);
    } catch (...) {
        storage.atom_indices.resize(old_atoms);
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            auto& values = storage.column_values[col];
            auto& validity = storage.column_validity[col];
            values.resize(std::min(values.size(), old_atoms));
            validity.resize(std::min(validity.size(), old_atoms));
        }
        storage.row_offsets.resize(old_offsets);
        identity.Truncate(old_identity);
        throw;
    }
}

const descriptor::Schema& AtomBatch::Schema() const { return *schema_; }

std::vector<std::string> AtomBatch::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& AtomBatch::RecordIndices() const {
    return Identity().record_indices;
}

const chem::detail::IdentityColumns& AtomBatch::Identity() const {
    static const chem::detail::IdentityColumns empty;
    return identity_ ? *identity_ : empty;
}

const AtomBatch::Storage& AtomBatch::Data() const {
    static const Storage empty;
    return storage_ ? *storage_ : empty;
}

AtomBatch::Storage& AtomBatch::MutableData() {
    Storage& storage = chem::detail::detach(storage_);
    storage.export_cache.Clear();
    return storage;
}

std::size_t AtomBatch::Size() const {
    const auto& row_offsets = Data().row_offsets;
    return row_offsets.empty() ? 0u : row_offsets.size() - 1u;
}

std::size_t AtomBatch::AtomCount() const { return Data().atom_indices.size(); }

std::size_t AtomBatch::SegmentAtomCount(std::size_t molecule) const {
    check_molecule_index(molecule, Size());
    const auto& row_offsets = Data().row_offsets;
    return static_cast<std::size_t>(row_offsets[molecule + 1u] - row_offsets[molecule]);
}

const std::vector<std::uint64_t>& AtomBatch::RowOffsets() const { return Data().row_offsets; }

const std::vector<std::uint32_t>& AtomBatch::AtomIndices() const { return Data().atom_indices; }

const std::vector<double>& AtomBatch::ColumnValues(std::size_t column) const {
    const auto& columns = Data().column_values;
    check_column_index(column, columns.size());
    return columns[column];
}

const std::vector<std::uint8_t>& AtomBatch::ColumnValidity(std::size_t column) const {
    const auto& columns = Data().column_validity;
    check_column_index(column, columns.size());
    return columns[column];
}

std::uint64_t AtomBatch::RowOffsetDataAddress() const {
    const auto& values = RowOffsets();
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t AtomBatch::AtomIndexDataAddress() const {
    const auto& values = AtomIndices();
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t AtomBatch::ColumnDataAddress(std::size_t column) const {
    const auto& values = ColumnValues(column);
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t AtomBatch::ColumnValidityAddress(std::size_t column) const {
    const auto& values = ColumnValidity(column);
    return pointer_address(values.empty() ? nullptr : values.data());
}

bool operator==(const AtomBatch& lhs, const AtomBatch& rhs) {
    return lhs.Schema().SchemaId() == rhs.Schema().SchemaId() &&
           lhs.RowOffsets() == rhs.RowOffsets() && lhs.AtomIndices() == rhs.AtomIndices() &&
           lhs.Identity() == rhs.Identity() && same_columns(lhs, rhs);
}

bool operator!=(const AtomBatch& lhs, const AtomBatch& rhs) { return !(lhs == rhs); }

// BondBatch implementation

BondBatch BondBatch::Empty(std::shared_ptr<const descriptor::Schema> schema) {
    require_schema(schema);
    BondBatch batch;
    batch.schema_ = std::move(schema);
    Storage& storage = *batch.storage_;
    storage.column_values.resize(batch.schema_->Size());
    storage.column_validity.resize(batch.schema_->Size());
    return batch;
}

void BondBatch::Append(const BondRow& set) { Append(set, {}, Size()); }

void BondBatch::Append(const BondRow& set, std::string_view title, std::uint64_t record_index) {
    validate_schema_match(schema_, set.Schema());

    const auto bond_count = set.BondCount();
    const auto& endpoints = set.BondEndpoints();

    // Detach, then the strong exception guarantee by rollback, as in AtomBatch::Append.
    Storage& storage = MutableData();
    chem::detail::IdentityColumns& identity = chem::detail::detach(identity_);
    const std::size_t old_bonds = storage.bond_begin.size();
    const std::size_t old_offsets = storage.row_offsets.size();
    const std::size_t old_identity = identity.Size();
    try {
        chem::detail::reserve_for_append(storage.bond_begin, old_bonds + bond_count);
        chem::detail::reserve_for_append(storage.bond_end, old_bonds + bond_count);
        for (const auto& [begin, end] : endpoints) {
            storage.bond_begin.push_back(begin);
            storage.bond_end.push_back(end);
        }
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            auto& values = storage.column_values[col];
            auto& validity = storage.column_validity[col];
            chem::detail::reserve_for_append(values, old_bonds + bond_count);
            chem::detail::reserve_for_append(validity, old_bonds + bond_count);
            for (std::size_t bond = 0; bond < bond_count; ++bond) {
                const auto value = set.Value(bond, col);
                values.push_back(value.value_or(0.0)); // 0.0 is a placeholder when missing
                validity.push_back(value.has_value() ? 1u : 0u);
            }
        }
        chem::detail::reserve_for_append(storage.row_offsets, old_offsets + 1);
        storage.row_offsets.push_back(static_cast<std::uint64_t>(storage.bond_begin.size()));
        identity.Append(title, record_index);
    } catch (...) {
        storage.bond_begin.resize(old_bonds);
        storage.bond_end.resize(old_bonds);
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            auto& values = storage.column_values[col];
            auto& validity = storage.column_validity[col];
            values.resize(std::min(values.size(), old_bonds));
            validity.resize(std::min(validity.size(), old_bonds));
        }
        storage.row_offsets.resize(old_offsets);
        identity.Truncate(old_identity);
        throw;
    }
}

const descriptor::Schema& BondBatch::Schema() const { return *schema_; }

std::vector<std::string> BondBatch::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& BondBatch::RecordIndices() const {
    return Identity().record_indices;
}

const chem::detail::IdentityColumns& BondBatch::Identity() const {
    static const chem::detail::IdentityColumns empty;
    return identity_ ? *identity_ : empty;
}

const BondBatch::Storage& BondBatch::Data() const {
    static const Storage empty;
    return storage_ ? *storage_ : empty;
}

BondBatch::Storage& BondBatch::MutableData() {
    Storage& storage = chem::detail::detach(storage_);
    storage.export_cache.Clear();
    return storage;
}

std::size_t BondBatch::Size() const {
    const auto& row_offsets = Data().row_offsets;
    return row_offsets.empty() ? 0u : row_offsets.size() - 1u;
}

std::size_t BondBatch::BondCount() const { return Data().bond_begin.size(); }

std::size_t BondBatch::SegmentBondCount(std::size_t molecule) const {
    check_molecule_index(molecule, Size());
    const auto& row_offsets = Data().row_offsets;
    return static_cast<std::size_t>(row_offsets[molecule + 1u] - row_offsets[molecule]);
}

const std::vector<std::uint64_t>& BondBatch::RowOffsets() const { return Data().row_offsets; }

const std::vector<std::uint32_t>& BondBatch::BondBegin() const { return Data().bond_begin; }

const std::vector<std::uint32_t>& BondBatch::BondEnd() const { return Data().bond_end; }

const std::vector<double>& BondBatch::ColumnValues(std::size_t column) const {
    const auto& columns = Data().column_values;
    check_column_index(column, columns.size());
    return columns[column];
}

const std::vector<std::uint8_t>& BondBatch::ColumnValidity(std::size_t column) const {
    const auto& columns = Data().column_validity;
    check_column_index(column, columns.size());
    return columns[column];
}

std::uint64_t BondBatch::RowOffsetDataAddress() const {
    const auto& values = RowOffsets();
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t BondBatch::BondBeginDataAddress() const {
    const auto& values = BondBegin();
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t BondBatch::BondEndDataAddress() const {
    const auto& values = BondEnd();
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t BondBatch::ColumnDataAddress(std::size_t column) const {
    const auto& values = ColumnValues(column);
    return pointer_address(values.empty() ? nullptr : values.data());
}

std::uint64_t BondBatch::ColumnValidityAddress(std::size_t column) const {
    const auto& values = ColumnValidity(column);
    return pointer_address(values.empty() ? nullptr : values.data());
}

bool operator==(const BondBatch& lhs, const BondBatch& rhs) {
    return lhs.Schema().SchemaId() == rhs.Schema().SchemaId() &&
           lhs.RowOffsets() == rhs.RowOffsets() && lhs.BondBegin() == rhs.BondBegin() &&
           lhs.BondEnd() == rhs.BondEnd() && lhs.Identity() == rhs.Identity() &&
           same_columns(lhs, rhs);
}

bool operator!=(const BondBatch& lhs, const BondBatch& rhs) { return !(lhs == rhs); }

} // namespace vallis::chem::descriptor
