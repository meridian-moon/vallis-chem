#include "vallis/chem/descriptor/atom_batch.h"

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

void validate_schema_match(const std::shared_ptr<const descriptor::Schema>& batch_schema,
                           const descriptor::Schema& set_schema) {
    if (!batch_schema) {
        throw std::invalid_argument("Descriptor schema must not be null.");
    }
    if (batch_schema->SchemaId() != set_schema.SchemaId()) {
        throw std::invalid_argument("Descriptor set schema does not match batch schema.");
    }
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
    AtomBatch batch;
    batch.schema_ = std::move(schema);
    batch.column_values_.resize(batch.schema_->Size());
    batch.column_validity_.resize(batch.schema_->Size());
    return batch;
}

void AtomBatch::Append(const AtomRow& set) { Append(set, {}, Size()); }

void AtomBatch::Append(const AtomRow& set, std::string_view title, std::uint64_t record_index) {
    validate_schema_match(schema_, set.Schema());

    const auto atom_count = set.AtomCount();
    const auto& indices = set.AtomIndices();

    // Strong exception guarantee by rollback: append in place, and on a throw cut every
    // column back to the sizes it had, which frees nothing and cannot throw. Copying the
    // whole batch to append into the copy, as this once did, made building a batch one
    // molecule at a time quadratic. Every column holds one entry per atom, so the atom
    // count before the append is each column's size before it too.
    const std::size_t old_atoms = atom_indices_.size();
    const std::size_t old_offsets = row_offsets_.size();
    const std::size_t old_identity = identity_.Size();
    try {
        chem::detail::reserve_for_append(atom_indices_, old_atoms + atom_count);
        atom_indices_.insert(atom_indices_.end(), indices.begin(), indices.end());
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            auto& values = column_values_[col];
            auto& validity = column_validity_[col];
            chem::detail::reserve_for_append(values, old_atoms + atom_count);
            chem::detail::reserve_for_append(validity, old_atoms + atom_count);
            for (std::size_t atom = 0; atom < atom_count; ++atom) {
                const auto value = set.Value(atom, col);
                values.push_back(value.value_or(0.0)); // 0.0 is a placeholder when missing
                validity.push_back(value.has_value() ? 1u : 0u);
            }
        }
        chem::detail::reserve_for_append(row_offsets_, old_offsets + 1);
        row_offsets_.push_back(static_cast<std::uint64_t>(atom_indices_.size()));
        identity_.Append(title, record_index);
    } catch (...) {
        atom_indices_.resize(old_atoms);
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            column_values_[col].resize(std::min(column_values_[col].size(), old_atoms));
            column_validity_[col].resize(std::min(column_validity_[col].size(), old_atoms));
        }
        row_offsets_.resize(old_offsets);
        identity_.Truncate(old_identity);
        throw;
    }
}

const descriptor::Schema& AtomBatch::Schema() const { return *schema_; }

std::vector<std::string> AtomBatch::Titles() const { return identity_.Titles(); }

const std::vector<std::uint64_t>& AtomBatch::RecordIndices() const {
    return identity_.record_indices;
}

const chem::detail::IdentityColumns& AtomBatch::Identity() const { return identity_; }

std::size_t AtomBatch::Size() const { return row_offsets_.empty() ? 0u : row_offsets_.size() - 1u; }

std::size_t AtomBatch::AtomCount() const { return atom_indices_.size(); }

std::size_t AtomBatch::SegmentAtomCount(std::size_t molecule) const {
    check_molecule_index(molecule, Size());
    return static_cast<std::size_t>(row_offsets_[molecule + 1u] - row_offsets_[molecule]);
}

std::uint64_t AtomBatch::RowOffsetDataAddress() const {
    return pointer_address(row_offsets_.empty() ? nullptr : row_offsets_.data());
}

std::uint64_t AtomBatch::AtomIndexDataAddress() const {
    return pointer_address(atom_indices_.empty() ? nullptr : atom_indices_.data());
}

std::uint64_t AtomBatch::ColumnDataAddress(std::size_t column) const {
    check_column_index(column, schema_->Size());
    return pointer_address(column_values_[column].empty() ? nullptr
                                                          : column_values_[column].data());
}

std::uint64_t AtomBatch::ColumnValidityAddress(std::size_t column) const {
    check_column_index(column, schema_->Size());
    return pointer_address(column_validity_[column].empty() ? nullptr
                                                            : column_validity_[column].data());
}

// BondBatch implementation

BondBatch BondBatch::Empty(std::shared_ptr<const descriptor::Schema> schema) {
    BondBatch batch;
    batch.schema_ = std::move(schema);
    batch.column_values_.resize(batch.schema_->Size());
    batch.column_validity_.resize(batch.schema_->Size());
    return batch;
}

void BondBatch::Append(const BondRow& set) { Append(set, {}, Size()); }

void BondBatch::Append(const BondRow& set, std::string_view title, std::uint64_t record_index) {
    validate_schema_match(schema_, set.Schema());

    const auto bond_count = set.BondCount();
    const auto& endpoints = set.BondEndpoints();

    // Strong exception guarantee by rollback, as in AtomBatch::Append.
    const std::size_t old_bonds = bond_begin_.size();
    const std::size_t old_offsets = row_offsets_.size();
    const std::size_t old_identity = identity_.Size();
    try {
        chem::detail::reserve_for_append(bond_begin_, old_bonds + bond_count);
        chem::detail::reserve_for_append(bond_end_, old_bonds + bond_count);
        for (const auto& [begin, end] : endpoints) {
            bond_begin_.push_back(begin);
            bond_end_.push_back(end);
        }
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            auto& values = column_values_[col];
            auto& validity = column_validity_[col];
            chem::detail::reserve_for_append(values, old_bonds + bond_count);
            chem::detail::reserve_for_append(validity, old_bonds + bond_count);
            for (std::size_t bond = 0; bond < bond_count; ++bond) {
                const auto value = set.Value(bond, col);
                values.push_back(value.value_or(0.0)); // 0.0 is a placeholder when missing
                validity.push_back(value.has_value() ? 1u : 0u);
            }
        }
        chem::detail::reserve_for_append(row_offsets_, old_offsets + 1);
        row_offsets_.push_back(static_cast<std::uint64_t>(bond_begin_.size()));
        identity_.Append(title, record_index);
    } catch (...) {
        bond_begin_.resize(old_bonds);
        bond_end_.resize(old_bonds);
        for (std::size_t col = 0; col < schema_->Size(); ++col) {
            column_values_[col].resize(std::min(column_values_[col].size(), old_bonds));
            column_validity_[col].resize(std::min(column_validity_[col].size(), old_bonds));
        }
        row_offsets_.resize(old_offsets);
        identity_.Truncate(old_identity);
        throw;
    }
}

const descriptor::Schema& BondBatch::Schema() const { return *schema_; }

std::vector<std::string> BondBatch::Titles() const { return identity_.Titles(); }

const std::vector<std::uint64_t>& BondBatch::RecordIndices() const {
    return identity_.record_indices;
}

const chem::detail::IdentityColumns& BondBatch::Identity() const { return identity_; }

std::size_t BondBatch::Size() const { return row_offsets_.empty() ? 0u : row_offsets_.size() - 1u; }

std::size_t BondBatch::BondCount() const { return bond_begin_.size(); }

std::size_t BondBatch::SegmentBondCount(std::size_t molecule) const {
    check_molecule_index(molecule, Size());
    return static_cast<std::size_t>(row_offsets_[molecule + 1u] - row_offsets_[molecule]);
}

std::uint64_t BondBatch::RowOffsetDataAddress() const {
    return pointer_address(row_offsets_.empty() ? nullptr : row_offsets_.data());
}

std::uint64_t BondBatch::BondBeginDataAddress() const {
    return pointer_address(bond_begin_.empty() ? nullptr : bond_begin_.data());
}

std::uint64_t BondBatch::BondEndDataAddress() const {
    return pointer_address(bond_end_.empty() ? nullptr : bond_end_.data());
}

std::uint64_t BondBatch::ColumnDataAddress(std::size_t column) const {
    check_column_index(column, schema_->Size());
    return pointer_address(column_values_[column].empty() ? nullptr
                                                          : column_values_[column].data());
}

std::uint64_t BondBatch::ColumnValidityAddress(std::size_t column) const {
    check_column_index(column, schema_->Size());
    return pointer_address(column_validity_[column].empty() ? nullptr
                                                            : column_validity_[column].data());
}

} // namespace vallis::chem::descriptor
