#include "vallis/chem/descriptor/batch.h"

#include "copy_on_write.h"
#include "growth.h"
#include "vallis/chem/descriptor/detail/batch_columns.h"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace vallis::chem::descriptor {
namespace {

std::size_t total_entry_count(const std::vector<Row>& descriptors) {
    std::size_t entry_count = 0u;
    for (const auto& descriptor_set : descriptors) {
        entry_count += descriptor_set.Size();
    }
    return entry_count;
}

bool is_scalar_kind(ValueKind kind) {
    switch (kind) {
        case ValueKind::BOOL:
        case ValueKind::INT:
        case ValueKind::FLOAT:
        case ValueKind::STRING:
            return true;
        case ValueKind::FLOAT_VECTOR:
        case ValueKind::INT_VECTOR:
        case ValueKind::FLOAT_MATRIX:
        case ValueKind::INT_MATRIX:
        case ValueKind::COUNTED_STRING_KEYS:
        case ValueKind::COUNTED_INTEGER_KEYS:
        case ValueKind::COUNTED_FLOAT_KEYS:
        case ValueKind::DENSE_BINARY_FINGERPRINT:
        case ValueKind::SPARSE_BINARY_FINGERPRINT:
        case ValueKind::DENSE_COUNT_FINGERPRINT:
        case ValueKind::SPARSE_COUNT_FINGERPRINT:
            return false;
    }
    throw std::invalid_argument("Descriptor value kind is invalid.");
}

bool exposes_legacy_descriptor_storage(const Row& descriptors) {
    try {
        static_cast<void>(descriptors.Spec());
        static_cast<void>(descriptors.ValueType());
        static_cast<void>(descriptors.Counts());
    } catch (const std::invalid_argument&) {
        return false;
    }
    return true;
}

} // namespace

Batch::Batch(descriptor::Spec spec) : spec_(std::move(spec)), has_spec_(true) {}

Batch Batch::FromDescriptorSets(const std::vector<Row>& descriptors) {
    if (descriptors.empty()) {
        return {};
    }

    if (descriptors.front().SchemaPtr() != nullptr &&
        !exposes_legacy_descriptor_storage(descriptors.front())) {
        Batch batch;
        batch.InitializeColumns(descriptors.front().SchemaPtr());
        chem::detail::detach(batch.identity_).Reserve(descriptors.size());
        for (const auto& descriptor_set : descriptors) {
            batch.Append(descriptor_set);
        }
        return batch;
    }

    Batch batch(descriptors.front().Spec());
    batch.ReserveRowsAndEntries(descriptors.size(), total_entry_count(descriptors));
    for (const auto& descriptor_set : descriptors) {
        batch.Append(descriptor_set);
    }
    return batch;
}

Batch Batch::Empty(std::shared_ptr<const descriptor::Schema> schema) {
    Batch batch;
    batch.InitializeColumns(std::move(schema));
    return batch;
}

void Batch::Append(const Row& descriptors) { Append(descriptors, {}, Size()); }

void Batch::Append(const Row& descriptors, std::string_view title, std::uint64_t record_index) {
    // Detaching from shared storage copies it without changing its values, so a failure
    // here leaves the batch as it was. The identity goes in first and comes out again when
    // the row is rejected, so it never holds an entry for a row the batch does not have.
    MutableData();
    chem::detail::IdentityColumns& identity = chem::detail::detach(identity_);
    const std::size_t identity_size = identity.Size();
    identity.Append(title, record_index);
    try {
        if (descriptors.SchemaPtr() != nullptr && !exposes_legacy_descriptor_storage(descriptors)) {
            AppendTypedRow(descriptors);
            return;
        }

        if (schema_ != nullptr) {
            throw std::invalid_argument(
                "Cannot append legacy descriptor rows to a schema-backed batch.");
        }
        ValidateDescriptorSet(descriptors);

        if (!has_spec_) {
            spec_ = descriptors.Spec();
            has_spec_ = true;
        }

        // An allocation failure part way is rolled back to these sizes, so the keys,
        // counts and offsets always describe the same rows.
        Storage& storage = *storage_;
        const std::size_t entries = EntryCount();
        const std::size_t offsets = storage.row_offsets.size();
        try {
            AppendActiveKeys(descriptors);
            const auto& descriptor_counts = descriptors.Counts();
            chem::detail::reserve_for_append(storage.counts,
                                             storage.counts.size() + descriptor_counts.size());
            storage.counts.insert(storage.counts.end(), descriptor_counts.begin(),
                                  descriptor_counts.end());
            chem::detail::reserve_for_append(storage.row_offsets, offsets + 1u);
            storage.row_offsets.push_back(static_cast<std::uint64_t>(EntryCount()));
        } catch (...) {
            storage.integer_keys.resize(std::min(storage.integer_keys.size(), entries));
            storage.float_keys.resize(std::min(storage.float_keys.size(), entries));
            storage.string_keys.resize(std::min(storage.string_keys.size(), entries));
            storage.counts.resize(std::min(storage.counts.size(), entries));
            storage.row_offsets.resize(offsets);
            throw;
        }
    } catch (...) {
        identity.Truncate(identity_size);
        throw;
    }
}

std::vector<std::string> Batch::Titles() const { return Identity().Titles(); }

const std::vector<std::uint64_t>& Batch::RecordIndices() const { return Identity().record_indices; }

const chem::detail::IdentityColumns& Batch::Identity() const {
    static const chem::detail::IdentityColumns empty;
    return identity_ ? *identity_ : empty;
}

const Batch::Storage& Batch::Data() const {
    static const Storage empty;
    return storage_ ? *storage_ : empty;
}

Batch::Storage& Batch::MutableData() {
    Storage& storage = chem::detail::detach(storage_);
    storage.export_cache.Clear();
    return storage;
}

void Batch::ReserveRowsAndEntries(std::size_t row_count, std::size_t entry_count) {
    chem::detail::detach(identity_).Reserve(row_count);
    Storage& storage = MutableData();
    storage.row_offsets.reserve(row_count + 1u);
    storage.counts.reserve(entry_count);

    switch (ValueType()) {
        case descriptor::ValueType::INTEGER:
            storage.integer_keys.reserve(entry_count);
            break;
        case descriptor::ValueType::FLOAT:
            storage.float_keys.reserve(entry_count);
            break;
        case descriptor::ValueType::STRING:
            storage.string_keys.reserve(entry_count);
            break;
    }
}

void Batch::AppendActiveKeys(const Row& descriptors) {
    // The caller has detached the storage.
    Storage& storage = *storage_;
    switch (ValueType()) {
        case descriptor::ValueType::INTEGER: {
            const auto& keys = descriptors.IntegerKeys();
            chem::detail::reserve_for_append(storage.integer_keys,
                                             storage.integer_keys.size() + keys.size());
            storage.integer_keys.insert(storage.integer_keys.end(), keys.begin(), keys.end());
            break;
        }
        case descriptor::ValueType::FLOAT: {
            const auto& keys = descriptors.FloatKeys();
            chem::detail::reserve_for_append(storage.float_keys,
                                             storage.float_keys.size() + keys.size());
            storage.float_keys.insert(storage.float_keys.end(), keys.begin(), keys.end());
            break;
        }
        case descriptor::ValueType::STRING: {
            const auto& keys = descriptors.StringKeys();
            chem::detail::reserve_for_append(storage.string_keys,
                                             storage.string_keys.size() + keys.size());
            storage.string_keys.insert(storage.string_keys.end(), keys.begin(), keys.end());
            break;
        }
    }
}

void Batch::AppendTypedRow(const Row& descriptors) {
    if (has_spec_) {
        throw std::invalid_argument(
            "Cannot append schema-backed descriptor rows to a legacy batch.");
    }
    if (schema_ == nullptr) {
        InitializeColumns(descriptors.SchemaPtr());
    }
    ValidateTypedDescriptorSet(descriptors);

    // The caller has detached the storage.
    Storage& storage = *storage_;
    auto& row_ids = storage.row_ids;
    auto& columns = storage.columns;

    // Record initial sizes so we can roll back if a push_back throws (e.g., std::bad_alloc).
    const auto initial_row_ids_size = row_ids.size();
    std::vector<std::size_t> initial_column_sizes;
    initial_column_sizes.reserve(columns.size());
    for (const auto& column : columns) {
        initial_column_sizes.push_back(column.validity.size());
    }

    try {
        chem::detail::reserve_for_append(row_ids, row_ids.size() + 1u);
        row_ids.push_back(descriptors.RowId());
        const auto& values = descriptors.Values();
        for (std::size_t column_index = 0; column_index < columns.size(); ++column_index) {
            auto& column = columns[column_index];
            const auto& value = values[column_index];
            const auto has_value = value.has_value();
            // Geometric growth: building a batch one row at a time is the common case.
            chem::detail::reserve_for_append(column.validity, column.validity.size() + 1u);
            column.validity.push_back(has_value ? 1u : 0u);
            switch (column.value_kind) {
                case ValueKind::BOOL:
                    chem::detail::reserve_for_append(column.bool_values,
                                                     column.bool_values.size() + 1u);
                    column.bool_values.push_back(has_value && value->AsBool() ? 1u : 0u);
                    break;
                case ValueKind::INT:
                    chem::detail::reserve_for_append(column.int_values,
                                                     column.int_values.size() + 1u);
                    column.int_values.push_back(has_value ? value->AsInt() : 0);
                    break;
                case ValueKind::FLOAT:
                    chem::detail::reserve_for_append(column.float_values,
                                                     column.float_values.size() + 1u);
                    column.float_values.push_back(has_value ? value->AsFloat() : 0.0);
                    break;
                case ValueKind::STRING:
                    chem::detail::reserve_for_append(column.string_values,
                                                     column.string_values.size() + 1u);
                    column.string_values.push_back(has_value ? value->AsString() : "");
                    break;
                case ValueKind::FLOAT_VECTOR:
                case ValueKind::INT_VECTOR:
                case ValueKind::FLOAT_MATRIX:
                case ValueKind::INT_MATRIX:
                case ValueKind::COUNTED_STRING_KEYS:
                case ValueKind::COUNTED_INTEGER_KEYS:
                case ValueKind::COUNTED_FLOAT_KEYS:
                case ValueKind::DENSE_BINARY_FINGERPRINT:
                case ValueKind::SPARSE_BINARY_FINGERPRINT:
                case ValueKind::DENSE_COUNT_FINGERPRINT:
                case ValueKind::SPARSE_COUNT_FINGERPRINT:
                    throw std::invalid_argument("Descriptor batch column kind is not scalar.");
            }
        }
    } catch (...) {
        // Roll back: restore the row ids and all column buffers to their initial sizes.
        row_ids.resize(initial_row_ids_size);
        for (std::size_t column_index = 0; column_index < columns.size(); ++column_index) {
            auto& column = columns[column_index];
            column.validity.resize(initial_column_sizes[column_index]);
            switch (column.value_kind) {
                case ValueKind::BOOL:
                    column.bool_values.resize(initial_column_sizes[column_index]);
                    break;
                case ValueKind::INT:
                    column.int_values.resize(initial_column_sizes[column_index]);
                    break;
                case ValueKind::FLOAT:
                    column.float_values.resize(initial_column_sizes[column_index]);
                    break;
                case ValueKind::STRING:
                    column.string_values.resize(initial_column_sizes[column_index]);
                    break;
                default:
                    break;
            }
        }
        throw;
    }
}

void Batch::InitializeColumns(std::shared_ptr<const descriptor::Schema> schema) {
    if (schema == nullptr) {
        throw std::invalid_argument("Descriptor batch schema must not be null.");
    }

    // Build columns in a local vector and validate all definitions before committing anything,
    // so a failed call leaves the batch unchanged (schema_ still null for a default-constructed
    // batch).
    std::vector<DescriptorColumnBlock> new_columns;
    new_columns.reserve(schema->Size());
    for (const auto& definition : schema->Definitions()) {
        if (!is_scalar_kind(definition.value_kind)) {
            throw std::invalid_argument(
                "Descriptor batches currently support scalar columns only.");
        }
        DescriptorColumnBlock column;
        column.value_kind = definition.value_kind;
        new_columns.push_back(std::move(column));
    }

    // All validations passed; commit both schema and columns atomically.
    Storage& storage = MutableData();
    schema_ = std::move(schema);
    storage.columns = std::move(new_columns);
}

const descriptor::Spec& Batch::Spec() const {
    RequireLegacyStorage();
    return spec_;
}

descriptor::ValueType Batch::ValueType() const {
    RequireLegacyStorage();
    return spec_.value_type;
}

const descriptor::Schema& Batch::Schema() const {
    if (schema_ == nullptr) {
        throw std::invalid_argument("Descriptor batch does not have a schema.");
    }
    return *schema_;
}

std::size_t Batch::Size() const {
    const Storage& storage = Data();
    if (schema_ != nullptr) {
        return storage.row_ids.size();
    }
    return storage.row_offsets.empty() ? 0u : storage.row_offsets.size() - 1u;
}

const std::vector<std::string>& Batch::RowIds() const {
    if (schema_ == nullptr) {
        throw std::invalid_argument("Legacy descriptor batches do not expose row identifiers.");
    }
    return Data().row_ids;
}

std::vector<double> Batch::FloatColumn(const std::string& name) const {
    return Column(name, ValueKind::FLOAT).float_values;
}

std::vector<std::int64_t> Batch::IntColumn(const std::string& name) const {
    return Column(name, ValueKind::INT).int_values;
}

std::vector<std::uint8_t> Batch::BoolColumn(const std::string& name) const {
    return Column(name, ValueKind::BOOL).bool_values;
}

std::vector<std::string> Batch::StringColumn(const std::string& name) const {
    return Column(name, ValueKind::STRING).string_values;
}

std::vector<std::uint8_t> Batch::ColumnValidity(const std::string& name) const {
    const auto index = Schema().IndexOf(name);
    return Data().columns[index].validity;
}

std::vector<std::optional<Value>> Batch::RowValues(std::size_t row) const {
    (void)Schema(); // throws for legacy CSR batches
    CheckRowIndex(row);
    const auto& columns = Data().columns;
    std::vector<std::optional<Value>> values;
    values.reserve(columns.size());
    for (const auto& column : columns) {
        if (column.validity[row] == 0u) {
            values.emplace_back(std::nullopt);
            continue;
        }
        switch (column.value_kind) {
            case ValueKind::BOOL:
                values.emplace_back(Value::Bool(column.bool_values[row] != 0u));
                break;
            case ValueKind::INT:
                values.emplace_back(Value::Int(column.int_values[row]));
                break;
            case ValueKind::FLOAT:
                values.emplace_back(Value::Float(column.float_values[row]));
                break;
            case ValueKind::STRING:
                values.emplace_back(Value::String(column.string_values[row]));
                break;
            default:
                // InitializeColumns admits scalar kinds only.
                throw std::invalid_argument("Descriptor batch column kind is not scalar.");
        }
    }
    return values;
}

Batch Batch::Subset(const Selection& selection) const {
    const auto indices = selection.Resolve(Schema());
    std::vector<std::string> names;
    names.reserve(indices.size());
    for (const auto index : indices) {
        names.push_back(schema_->Definition(index).name);
    }

    const Storage& storage = Data();
    Batch subset;
    subset.InitializeColumns(schema_->Project(names));
    // The identity is shared, as it is between copies; the columns are copied.
    subset.identity_ = identity_;
    Storage& subset_storage = *subset.storage_;
    subset_storage.row_ids = storage.row_ids;
    for (std::size_t projected_index = 0; projected_index < indices.size(); ++projected_index) {
        subset_storage.columns[projected_index] = storage.columns[indices[projected_index]];
    }
    return subset;
}

NumericMatrix Batch::ToNumericMatrix(const Selection& selection) const {
    const auto& schema = Schema(); // throws for legacy CSR batches
    const auto indices = selection.Resolve(schema);
    const auto& columns = Data().columns;

    NumericMatrix matrix;
    matrix.rows = Size();
    matrix.columns = indices.size();
    matrix.names.reserve(indices.size());

    // Validate all selected columns before allocating the output matrix. This ensures that
    // an invalid selection throws immediately rather than after partial allocation, and that
    // column buffers hold enough values (a failed AppendTypedRow can desynchronize a column's
    // storage against the row ids, leaving validity or the typed vector shorter than Size()).
    for (const auto column_index : indices) {
        const auto& block = columns[column_index];
        const auto& definition = schema.Definition(column_index);
        matrix.names.push_back(definition.name);

        if (block.value_kind != ValueKind::FLOAT && block.value_kind != ValueKind::INT &&
            block.value_kind != ValueKind::BOOL) {
            throw std::invalid_argument("Descriptor column '" + definition.name +
                                        "' is not a numeric scalar column.");
        }

        std::size_t typed_count = 0u;
        switch (block.value_kind) {
            case ValueKind::FLOAT:
                typed_count = block.float_values.size();
                break;
            case ValueKind::INT:
                typed_count = block.int_values.size();
                break;
            case ValueKind::BOOL:
                typed_count = block.bool_values.size();
                break;
            default:
                break; // Already rejected above.
        }

        if (block.validity.size() < matrix.rows || typed_count < matrix.rows) {
            throw std::invalid_argument("Descriptor column '" + definition.name +
                                        "' holds fewer values than the batch has rows.");
        }
    }

    // The Int range scan is deliberately a second pass rather than part of the loop above.
    // The first pass applies O(1) checks to every selected column, so folding an O(rows) data
    // scan into it would let an over-range Int in an earlier selection slot preempt the
    // nonnumeric-column rejection for a later slot, changing which error a caller sees for no
    // benefit. This pass must also follow the first one, which is what establishes that
    // validity and int_values each hold at least matrix.rows entries; indexing here is safe
    // only because of that.
    for (const auto column_index : indices) {
        const auto& block = columns[column_index];
        if (block.value_kind != ValueKind::INT) {
            continue;
        }
        const auto& definition = schema.Definition(column_index);

        for (std::size_t row = 0u; row < matrix.rows; ++row) {
            // A missing Int slot holds a zero-filled placeholder that never reaches the cast,
            // so checking it would reject a batch over data that is not there.
            if (block.validity[row] == 0u) {
                continue;
            }
            const auto int_value = block.int_values[row];
            constexpr auto max_exact = static_cast<std::int64_t>(std::uint64_t{1} << 53U);
            if (int_value > max_exact || int_value < -max_exact) {
                throw std::invalid_argument(
                    "Descriptor column '" + definition.name +
                    "' contains an Int value whose magnitude exceeds 2^53.");
            }
        }
    }

    // The product is formed before being passed to assign(), so an unchecked multiplication
    // would wrap and hand a too-small allocation to a loop that then indexes out of bounds:
    // rows = 2^32 and columns = 2 on a 64-bit size_t makes rows * columns wrap to zero,
    // assign() succeeds with a zero-length vector, and the row loop writes past the end.
    if (matrix.columns != 0u &&
        matrix.rows > std::numeric_limits<std::size_t>::max() / matrix.columns) {
        throw std::invalid_argument("Matrix dimension product is too large to index.");
    }
    const std::size_t entry_count = matrix.rows * matrix.columns;

    matrix.values.assign(entry_count, 0.0);
    matrix.validity.assign(entry_count, 0u);

    for (std::size_t column = 0u; column < indices.size(); ++column) {
        const auto& block = columns[indices[column]];

        for (std::size_t row = 0u; row < matrix.rows; ++row) {
            const auto slot = row * matrix.columns + column;
            matrix.validity[slot] = block.validity[row];
            switch (block.value_kind) {
                case ValueKind::FLOAT:
                    matrix.values[slot] = block.float_values[row];
                    break;
                case ValueKind::INT:
                    matrix.values[slot] = static_cast<double>(block.int_values[row]);
                    break;
                case ValueKind::BOOL:
                    matrix.values[slot] = block.bool_values[row] != 0u ? 1.0 : 0.0;
                    break;
                default:
                    // Unreachable: the prepass validated all selected columns are numeric.
                    throw std::invalid_argument(
                        "Descriptor column is not a numeric scalar column.");
            }
        }
    }

    return matrix;
}

std::size_t Batch::EntryCount() const {
    RequireLegacyStorage();
    const Storage& storage = Data();
    switch (ValueType()) {
        case descriptor::ValueType::INTEGER:
            return storage.integer_keys.size();
        case descriptor::ValueType::FLOAT:
            return storage.float_keys.size();
        case descriptor::ValueType::STRING:
            return storage.string_keys.size();
    }
    return 0u;
}

std::uint64_t Batch::RowOffset(std::size_t row) const {
    RequireLegacyStorage();
    CheckOffsetIndex(row);
    return Data().row_offsets[row];
}

std::size_t Batch::RowEntryCount(std::size_t row) const {
    RequireLegacyStorage();
    CheckRowIndex(row);
    const auto& row_offsets = Data().row_offsets;
    return static_cast<std::size_t>(row_offsets[row + 1u] - row_offsets[row]);
}

const std::vector<std::string>& Batch::StringKeys() const {
    RequireLegacyStorage();
    return Data().string_keys;
}

const std::vector<std::int64_t>& Batch::IntegerKeys() const {
    RequireLegacyStorage();
    return Data().integer_keys;
}

const std::vector<double>& Batch::FloatKeys() const {
    RequireLegacyStorage();
    return Data().float_keys;
}

const std::vector<std::uint32_t>& Batch::Counts() const {
    RequireLegacyStorage();
    return Data().counts;
}

const std::vector<std::uint64_t>& Batch::RowOffsets() const {
    RequireLegacyStorage();
    return Data().row_offsets;
}

const std::uint32_t* Batch::CountData() const {
    RequireLegacyStorage();
    const auto& values = Data().counts;
    if (values.empty()) {
        return nullptr;
    }
    return values.data();
}

std::uint64_t Batch::CountDataAddress() const {
    const auto* data = CountData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

const std::uint64_t* Batch::RowOffsetData() const {
    RequireLegacyStorage();
    const auto& values = Data().row_offsets;
    if (values.empty()) {
        return nullptr;
    }
    return values.data();
}

std::uint64_t Batch::RowOffsetDataAddress() const {
    const auto* data = RowOffsetData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

const std::int64_t* Batch::IntegerKeyData() const {
    RequireLegacyStorage();
    const auto& values = Data().integer_keys;
    if (values.empty()) {
        return nullptr;
    }
    return values.data();
}

std::uint64_t Batch::IntegerKeyDataAddress() const {
    const auto* data = IntegerKeyData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

const double* Batch::FloatKeyData() const {
    RequireLegacyStorage();
    const auto& values = Data().float_keys;
    if (values.empty()) {
        return nullptr;
    }
    return values.data();
}

std::uint64_t Batch::FloatKeyDataAddress() const {
    const auto* data = FloatKeyData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

void Batch::ValidateDescriptorSet(const Row& descriptors) const {
    if (has_spec_ && descriptors.Spec() != spec_) {
        throw std::invalid_argument("Descriptor set spec does not match batch spec.");
    }
}

void Batch::ValidateTypedDescriptorSet(const Row& descriptors) const {
    const auto row_schema = descriptors.SchemaPtr();
    if (row_schema == nullptr) {
        throw std::invalid_argument("Descriptor set is not schema-backed.");
    }
    if (schema_ == nullptr || row_schema->SchemaId() != schema_->SchemaId()) {
        throw std::invalid_argument("Descriptor set schema does not match batch schema.");
    }
}

void Batch::CheckRowIndex(std::size_t row) const {
    if (row >= Size()) {
        throw std::out_of_range("Descriptor batch row index is out of range.");
    }
}

void Batch::CheckOffsetIndex(std::size_t row) const {
    if (row > Size()) {
        throw std::out_of_range("Descriptor batch row offset index is out of range.");
    }
}

void Batch::RequireLegacyStorage() const {
    if (schema_ != nullptr) {
        throw std::invalid_argument(
            "Schema-backed descriptor batches do not expose legacy CSR storage.");
    }
}

const Batch::DescriptorColumnBlock& Batch::Column(const std::string& name, ValueKind kind) const {
    const auto index = Schema().IndexOf(name);
    const auto& column = Data().columns[index];
    if (column.value_kind != kind) {
        throw std::invalid_argument("Descriptor column kind does not match requested type.");
    }
    return column;
}

bool operator==(const Batch& lhs, const Batch& rhs) {
    if (lhs.schema_ != nullptr || rhs.schema_ != nullptr) {
        if (lhs.schema_ == nullptr || rhs.schema_ == nullptr) {
            return false;
        }
        const auto& lhs_columns = lhs.Data().columns;
        const auto& rhs_columns = rhs.Data().columns;
        if (lhs.schema_->SchemaId() != rhs.schema_->SchemaId() ||
            lhs.Data().row_ids != rhs.Data().row_ids || lhs.Identity() != rhs.Identity() ||
            lhs_columns.size() != rhs_columns.size()) {
            return false;
        }
        for (std::size_t index = 0; index < lhs_columns.size(); ++index) {
            const auto& lhs_column = lhs_columns[index];
            const auto& rhs_column = rhs_columns[index];
            if (lhs_column.value_kind != rhs_column.value_kind ||
                lhs_column.validity != rhs_column.validity ||
                lhs_column.int_values != rhs_column.int_values ||
                lhs_column.float_values != rhs_column.float_values ||
                lhs_column.bool_values != rhs_column.bool_values ||
                lhs_column.string_values != rhs_column.string_values) {
                return false;
            }
        }
        return true;
    }
    return lhs.has_spec_ == rhs.has_spec_ && lhs.Spec() == rhs.Spec() &&
           lhs.StringKeys() == rhs.StringKeys() && lhs.IntegerKeys() == rhs.IntegerKeys() &&
           lhs.FloatKeys() == rhs.FloatKeys() && lhs.Counts() == rhs.Counts() &&
           lhs.RowOffsets() == rhs.RowOffsets() && lhs.Identity() == rhs.Identity();
}

bool operator!=(const Batch& lhs, const Batch& rhs) { return !(lhs == rhs); }

namespace detail {

// Defined only in this file: batch.h befriends it, and no other translation unit can
// complete the type, so the column blocks stay reachable only through the functions below.
struct BatchStorage {
    static const std::vector<double>& FloatValues(const Batch& batch, const std::string& name) {
        return batch.Column(name, ValueKind::FLOAT).float_values;
    }

    static const std::vector<std::int64_t>& IntValues(const Batch& batch, const std::string& name) {
        return batch.Column(name, ValueKind::INT).int_values;
    }

    static const std::vector<std::uint8_t>& Validity(const Batch& batch, const std::string& name) {
        return batch.Data().columns[batch.Schema().IndexOf(name)].validity;
    }
};

const std::vector<double>& float_column_values(const Batch& batch, const std::string& name) {
    return BatchStorage::FloatValues(batch, name);
}

const std::vector<std::int64_t>& int_column_values(const Batch& batch, const std::string& name) {
    return BatchStorage::IntValues(batch, name);
}

const std::vector<std::uint8_t>& column_validity_values(const Batch& batch,
                                                        const std::string& name) {
    return BatchStorage::Validity(batch, name);
}

} // namespace detail

} // namespace vallis::chem::descriptor
