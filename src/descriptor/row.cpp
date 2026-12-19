#include "vallis/chem/descriptor/row.h"

#include "vallis/chem/descriptor/selection.h"

#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace vallis::chem::descriptor {
namespace {

struct CountedDescriptorView {
    descriptor::ValueType value_type = descriptor::ValueType::STRING;
    const descriptor::Definition* definition = nullptr;
    const std::vector<std::string>* string_keys = nullptr;
    const std::vector<std::int64_t>* integer_keys = nullptr;
    const std::vector<std::uint32_t>* counts = nullptr;
};

std::optional<CountedDescriptorView> counted_descriptor_view(
    const std::shared_ptr<const descriptor::Schema>& schema,
    const std::vector<std::optional<descriptor::Value>>& values) {
    if (schema == nullptr || schema->Size() != 1u || values.size() != 1u) {
        return std::nullopt;
    }
    const auto& first = values[0];
    if (!first.has_value()) {
        return std::nullopt;
    }

    const auto& definition = schema->Definition(0);
    const auto& value = *first;
    if (definition.value_kind != value.Kind()) {
        return std::nullopt;
    }

    CountedDescriptorView view;
    view.definition = &definition;
    switch (value.Kind()) {
        case ValueKind::COUNTED_STRING_KEYS: {
            const auto& counted = value.CountedStringKeys();
            view.value_type = descriptor::ValueType::STRING;
            view.string_keys = &counted.keys;
            view.counts = &counted.counts;
            return view;
        }
        case ValueKind::COUNTED_INTEGER_KEYS: {
            const auto& counted = value.CountedIntegerKeys();
            view.value_type = descriptor::ValueType::INTEGER;
            view.integer_keys = &counted.keys;
            view.counts = &counted.counts;
            return view;
        }
        case ValueKind::BOOL:
        case ValueKind::INT:
        case ValueKind::FLOAT:
        case ValueKind::STRING:
        case ValueKind::FLOAT_VECTOR:
        case ValueKind::INT_VECTOR:
        case ValueKind::FLOAT_MATRIX:
        case ValueKind::INT_MATRIX:
        case ValueKind::COUNTED_FLOAT_KEYS:
        case ValueKind::DENSE_BINARY_FINGERPRINT:
        case ValueKind::SPARSE_BINARY_FINGERPRINT:
        case ValueKind::DENSE_COUNT_FINGERPRINT:
        case ValueKind::SPARSE_COUNT_FINGERPRINT:
            return std::nullopt;
    }
    throw std::invalid_argument("Descriptor value kind is invalid.");
}

descriptor::Spec spec_from_counted_view(const CountedDescriptorView& view) {
    descriptor::Spec spec;
    spec.value_type = view.value_type;
    spec.source_name = view.definition->source_name;
    spec.source_type = view.definition->source_type;
    spec.source_version = view.definition->source_version;
    spec.parameters = view.definition->parameters;
    return spec;
}

template <typename Key>
void validate_key_counts(const std::vector<Key>& keys, const std::vector<std::uint32_t>& counts,
                         const char* key_name) {
    if (keys.size() != counts.size()) {
        throw std::invalid_argument("Descriptor keys and counts must have the same length.");
    }
    for (std::size_t row = 0; row < keys.size(); ++row) {
        if (counts[row] == 0u) {
            throw std::invalid_argument("Descriptor counts must be positive.");
        }
        if (row > 0 && !(keys[row - 1] < keys[row])) {
            throw std::invalid_argument(std::string("Descriptor ") + key_name +
                                        " keys must be strictly increasing.");
        }
    }
}

void validate_float_keys(const std::vector<double>& keys) {
    for (const auto key : keys) {
        if (!std::isfinite(key)) {
            throw std::invalid_argument("Descriptor float keys must be finite.");
        }
    }
}

void validate_value_type(descriptor::ValueType actual, descriptor::ValueType expected,
                         const char* key_name) {
    if (actual != expected) {
        throw std::invalid_argument(std::string("Descriptor ") + key_name +
                                    " constructor requires matching value_type.");
    }
}

void validate_descriptor_value_kind(ValueKind actual, ValueKind expected, const std::string& name) {
    if (actual != expected) {
        throw std::invalid_argument("Descriptor value kind does not match schema for " + name +
                                    ".");
    }
}

void validate_descriptor_value_shape(const descriptor::Value& value,
                                     const descriptor::Definition& definition) {
    if (!definition.shape.has_value()) {
        return;
    }
    if (value.Shape() != definition.shape->dimensions) {
        throw std::invalid_argument("Descriptor value shape does not match schema for " +
                                    definition.name + ".");
    }
}

template <typename Key>
std::pair<std::vector<Key>, std::vector<std::uint32_t>> aggregate_keys(
    const std::vector<Key>& keys) {
    // The ordered map gives duplicate aggregation and canonical key order together.
    std::map<Key, std::uint32_t> counts_by_key;
    for (const auto& key : keys) {
        auto& count = counts_by_key[key];
        if (count == std::numeric_limits<std::uint32_t>::max()) {
            throw std::overflow_error("Descriptor key count exceeds uint32 storage.");
        }
        ++count;
    }

    std::vector<Key> canonical_keys;
    std::vector<std::uint32_t> counts;
    canonical_keys.reserve(counts_by_key.size());
    counts.reserve(counts_by_key.size());
    for (const auto& [key, count] : counts_by_key) {
        canonical_keys.push_back(key);
        counts.push_back(count);
    }
    return {std::move(canonical_keys), std::move(counts)};
}

} // namespace

bool operator==(const descriptor::Spec& lhs, const descriptor::Spec& rhs) {
    return lhs.value_type == rhs.value_type && lhs.source_name == rhs.source_name &&
           lhs.source_type == rhs.source_type && lhs.source_version == rhs.source_version &&
           lhs.parameters == rhs.parameters;
}

bool operator!=(const descriptor::Spec& lhs, const descriptor::Spec& rhs) { return !(lhs == rhs); }

Row::Row(descriptor::Spec spec, std::vector<std::string> keys, std::vector<std::uint32_t> counts)
    : spec_(std::move(spec)), string_keys_(std::move(keys)), counts_(std::move(counts)) {
    validate_value_type(spec_.value_type, descriptor::ValueType::STRING, "string");
    ValidateStorage();
}

Row::Row(descriptor::Spec spec, std::vector<std::int64_t> keys, std::vector<std::uint32_t> counts)
    : spec_(std::move(spec)), integer_keys_(std::move(keys)), counts_(std::move(counts)) {
    validate_value_type(spec_.value_type, descriptor::ValueType::INTEGER, "integer");
    ValidateStorage();
}

Row::Row(descriptor::Spec spec, std::vector<double> keys, std::vector<std::uint32_t> counts)
    : spec_(std::move(spec)), float_keys_(std::move(keys)), counts_(std::move(counts)) {
    validate_value_type(spec_.value_type, descriptor::ValueType::FLOAT, "float");
    ValidateStorage();
}

Row::Row(std::shared_ptr<const descriptor::Schema> schema,
         std::vector<std::optional<descriptor::Value>> values, std::string row_id)
    : schema_(std::move(schema)), values_(std::move(values)), row_id_(std::move(row_id)) {
    ValidateTypedStorage();
    if (const auto view = counted_descriptor_view(schema_, values_)) {
        spec_ = spec_from_counted_view(*view);
    }
}

Row Row::FromStrings(descriptor::Spec spec, const std::vector<std::string>& keys) {
    auto [canonical_keys, counts] = aggregate_keys(keys);
    return {std::move(spec), std::move(canonical_keys), std::move(counts)};
}

Row Row::FromIntegers(descriptor::Spec spec, const std::vector<std::int64_t>& keys) {
    auto [canonical_keys, counts] = aggregate_keys(keys);
    return {std::move(spec), std::move(canonical_keys), std::move(counts)};
}

Row Row::FromFloats(descriptor::Spec spec, const std::vector<double>& keys) {
    validate_float_keys(keys);
    auto [canonical_keys, counts] = aggregate_keys(keys);
    return {std::move(spec), std::move(canonical_keys), std::move(counts)};
}

Row Row::FromStringCounts(descriptor::Spec spec, const std::vector<std::string>& keys,
                          const std::vector<std::uint32_t>& counts) {
    return {std::move(spec), keys, counts};
}

Row Row::FromIntegerCounts(descriptor::Spec spec, const std::vector<std::int64_t>& keys,
                           const std::vector<std::uint32_t>& counts) {
    return {std::move(spec), keys, counts};
}

Row Row::FromFloatCounts(descriptor::Spec spec, const std::vector<double>& keys,
                         const std::vector<std::uint32_t>& counts) {
    return {std::move(spec), keys, counts};
}

const descriptor::Spec& Row::Spec() const {
    if (schema_ != nullptr) {
        if (counted_descriptor_view(schema_, values_)) {
            return spec_;
        }
        throw std::invalid_argument("Schema-backed descriptor rows do not expose DescriptorSpec.");
    }
    return spec_;
}

descriptor::ValueType Row::ValueType() const {
    if (schema_ != nullptr) {
        if (const auto view = counted_descriptor_view(schema_, values_)) {
            return view->value_type;
        }
        throw std::invalid_argument(
            "Schema-backed descriptor rows do not expose DescriptorValueType.");
    }
    return spec_.value_type;
}

std::size_t Row::Size() const {
    if (schema_ != nullptr) {
        if (const auto view = counted_descriptor_view(schema_, values_)) {
            return view->counts->size();
        }
        return values_.size();
    }
    switch (spec_.value_type) {
        case descriptor::ValueType::INTEGER:
            return integer_keys_.size();
        case descriptor::ValueType::FLOAT:
            return float_keys_.size();
        case descriptor::ValueType::STRING:
            return string_keys_.size();
    }
    return 0;
}

std::uint64_t Row::TotalCount() const {
    if (schema_ != nullptr) {
        if (const auto view = counted_descriptor_view(schema_, values_)) {
            std::uint64_t total = 0;
            for (const auto count : *view->counts) {
                total += count;
            }
            return total;
        }
        throw std::invalid_argument("Schema-backed descriptor rows do not expose key counts.");
    }
    std::uint64_t total = 0;
    for (const auto count : counts_) {
        total += count;
    }
    return total;
}

const std::vector<std::string>& Row::StringKeys() const {
    if (schema_ != nullptr) {
        if (const auto view = counted_descriptor_view(schema_, values_)) {
            if (view->string_keys != nullptr) {
                return *view->string_keys;
            }
        }
        throw std::invalid_argument("Schema-backed descriptor rows do not expose string keys.");
    }
    return string_keys_;
}

const std::vector<std::int64_t>& Row::IntegerKeys() const {
    if (schema_ != nullptr) {
        if (const auto view = counted_descriptor_view(schema_, values_)) {
            if (view->integer_keys != nullptr) {
                return *view->integer_keys;
            }
        }
        throw std::invalid_argument("Schema-backed descriptor rows do not expose integer keys.");
    }
    return integer_keys_;
}

const std::vector<double>& Row::FloatKeys() const {
    if (schema_ != nullptr) {
        throw std::invalid_argument("Schema-backed descriptor rows do not expose float keys.");
    }
    return float_keys_;
}

const std::vector<std::uint32_t>& Row::Counts() const {
    if (schema_ != nullptr) {
        if (const auto view = counted_descriptor_view(schema_, values_)) {
            return *view->counts;
        }
        throw std::invalid_argument("Schema-backed descriptor rows do not expose key counts.");
    }
    return counts_;
}

const std::uint32_t* Row::CountData() const {
    const auto& counts = Counts();
    if (counts.empty()) {
        return nullptr;
    }
    return counts.data();
}

std::uint64_t Row::CountDataAddress() const {
    const auto* data = CountData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

const std::int64_t* Row::IntegerKeyData() const {
    const auto& keys = IntegerKeys();
    if (keys.empty()) {
        return nullptr;
    }
    return keys.data();
}

std::uint64_t Row::IntegerKeyDataAddress() const {
    const auto* data = IntegerKeyData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

const double* Row::FloatKeyData() const {
    if (schema_ != nullptr) {
        throw std::invalid_argument("Schema-backed descriptor rows do not expose float keys.");
    }
    if (float_keys_.empty()) {
        return nullptr;
    }
    return float_keys_.data();
}

std::uint64_t Row::FloatKeyDataAddress() const {
    const auto* data = FloatKeyData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

const descriptor::Schema& Row::Schema() const {
    if (schema_ == nullptr) {
        throw std::invalid_argument("Descriptor set does not have a schema.");
    }
    return *schema_;
}

std::shared_ptr<const descriptor::Schema> Row::SchemaPtr() const { return schema_; }

const std::string& Row::RowId() const { return row_id_; }

bool Row::Has(const std::string& name) const {
    if (schema_ == nullptr || !schema_->Contains(name)) {
        return false;
    }
    return Has(schema_->IndexOf(name));
}

bool Row::Has(std::size_t index) const {
    if (index >= values_.size()) {
        return false;
    }
    return values_[index].has_value();
}

const descriptor::Value& Row::Value(const std::string& name) const {
    return Value(Schema().IndexOf(name));
}

const descriptor::Value& Row::Value(std::size_t index) const {
    if (index >= values_.size()) {
        throw std::invalid_argument("Descriptor value is missing.");
    }
    const auto& value = values_[index];
    if (!value.has_value()) {
        throw std::invalid_argument("Descriptor value is missing.");
    }
    return *value;
}

const std::vector<std::optional<descriptor::Value>>& Row::Values() const { return values_; }

bool Row::Bool(const std::string& name) const { return Value(name).AsBool(); }

std::int64_t Row::Int(const std::string& name) const { return Value(name).AsInt(); }

double Row::Float(const std::string& name) const { return Value(name).AsFloat(); }

const std::string& Row::String(const std::string& name) const { return Value(name).AsString(); }

Row Row::Subset(const std::vector<std::string>& names) const {
    const auto projected_schema = Schema().Project(names);
    std::vector<std::optional<descriptor::Value>> projected_values;
    projected_values.reserve(names.size());
    for (const auto& name : names) {
        const auto index = schema_->IndexOf(name);
        projected_values.push_back(values_[index]);
    }
    return {projected_schema, std::move(projected_values), row_id_};
}

Row Row::Subset(const Selection& selection) const {
    const auto indices = selection.Resolve(Schema());
    std::vector<std::string> names;
    names.reserve(indices.size());
    for (const auto index : indices) {
        names.push_back(schema_->Definition(index).name);
    }
    return Subset(names);
}

void Row::ValidateStorage() const {
    switch (spec_.value_type) {
        case descriptor::ValueType::INTEGER:
            if (!string_keys_.empty() || !float_keys_.empty()) {
                throw std::invalid_argument("Integer descriptors cannot store non-integer keys.");
            }
            validate_key_counts(integer_keys_, counts_, "integer");
            break;
        case descriptor::ValueType::FLOAT:
            if (!string_keys_.empty() || !integer_keys_.empty()) {
                throw std::invalid_argument("Float descriptors cannot store non-float keys.");
            }
            validate_float_keys(float_keys_);
            validate_key_counts(float_keys_, counts_, "float");
            break;
        case descriptor::ValueType::STRING:
            if (!integer_keys_.empty() || !float_keys_.empty()) {
                throw std::invalid_argument("String descriptors cannot store non-string keys.");
            }
            validate_key_counts(string_keys_, counts_, "string");
            break;
    }
}

void Row::ValidateTypedStorage() const {
    if (schema_ == nullptr) {
        throw std::invalid_argument("Descriptor set schema must not be null.");
    }
    if (values_.size() != schema_->Size()) {
        throw std::invalid_argument("Descriptor set value count must match schema size.");
    }
    for (std::size_t index = 0; index < values_.size(); ++index) {
        const auto& value = values_[index];
        if (!value.has_value()) {
            continue;
        }
        const auto& definition = schema_->Definition(index);
        validate_descriptor_value_kind(value->Kind(), definition.value_kind, definition.name);
        validate_descriptor_value_shape(*value, definition);
    }
}

bool operator==(const Row& lhs, const Row& rhs) {
    if (lhs.SchemaPtr() != nullptr || rhs.SchemaPtr() != nullptr) {
        const auto lhs_schema = lhs.SchemaPtr();
        const auto rhs_schema = rhs.SchemaPtr();
        if (lhs_schema == nullptr || rhs_schema == nullptr) {
            return false;
        }
        return lhs_schema->SchemaId() == rhs_schema->SchemaId() && lhs.RowId() == rhs.RowId() &&
               lhs.Values() == rhs.Values();
    }
    return lhs.Spec() == rhs.Spec() && lhs.StringKeys() == rhs.StringKeys() &&
           lhs.IntegerKeys() == rhs.IntegerKeys() && lhs.FloatKeys() == rhs.FloatKeys() &&
           lhs.Counts() == rhs.Counts();
}

bool operator!=(const Row& lhs, const Row& rhs) { return !(lhs == rhs); }

RowBuilder::RowBuilder(std::shared_ptr<const descriptor::Schema> schema,
                       Prerequisites available_prerequisites)
    : schema_(std::move(schema)), available_prerequisites_(available_prerequisites) {
    if (schema_ == nullptr) {
        throw std::invalid_argument("Descriptor set builder schema must not be null.");
    }
    values_.resize(schema_->Size());
}

void RowBuilder::Set(const std::string& name, descriptor::Value value) {
    Set(schema_->IndexOf(name), std::move(value));
}

void RowBuilder::Set(std::size_t index, descriptor::Value value) {
    const auto& definition = schema_->Definition(index);
    if (!prerequisites_satisfied(definition.prerequisites, available_prerequisites_)) {
        return;
    }
    validate_descriptor_value_kind(value.Kind(), definition.value_kind, definition.name);
    validate_descriptor_value_shape(value, definition);
    values_[index] = std::move(value);
}

Prerequisites RowBuilder::AvailablePrerequisites() const { return available_prerequisites_; }

Row RowBuilder::Build(std::string row_id) const { return {schema_, values_, std::move(row_id)}; }

} // namespace vallis::chem::descriptor
