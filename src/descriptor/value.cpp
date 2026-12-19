#include "vallis/chem/descriptor/value.h"

#include <limits>
#include <stdexcept>
#include <utility>

namespace vallis::chem::descriptor {
namespace {

template <typename Key>
void validate_counted_keys(const std::vector<Key>& keys, const std::vector<std::uint32_t>& counts,
                           const char* name) {
    if (keys.size() != counts.size()) {
        throw std::invalid_argument(std::string(name) +
                                    " descriptor keys and counts must have the same length.");
    }
    for (std::size_t index = 0; index < keys.size(); ++index) {
        if (counts[index] == 0u) {
            throw std::invalid_argument(std::string(name) + " descriptor counts must be positive.");
        }
        if (index > 0 && !(keys[index - 1] < keys[index])) {
            throw std::invalid_argument(std::string(name) +
                                        " descriptor keys must be strictly increasing.");
        }
    }
}

std::uint64_t shape_size(const std::vector<std::uint64_t>& shape) {
    std::uint64_t size = 1;
    for (const auto dimension : shape) {
        if (dimension == 0u) {
            throw std::invalid_argument("Descriptor matrix dimensions must be positive.");
        }
        if (size > std::numeric_limits<std::uint64_t>::max() / dimension) {
            throw std::overflow_error("Descriptor matrix shape is too large.");
        }
        size *= dimension;
    }
    return size;
}

template <typename Value>
const Value& get_value(const detail::ScalarStorage& storage, ValueKind actual, ValueKind expected,
                       const char* name) {
    if (actual != expected) {
        throw std::invalid_argument(std::string("Descriptor value is not ") + name + ".");
    }
    return std::get<Value>(storage);
}

template <typename Value>
void validate_matrix_shape(const std::vector<std::uint64_t>& shape,
                           const std::vector<Value>& values) {
    if (shape.empty()) {
        throw std::invalid_argument("Descriptor matrix shape must not be empty.");
    }
    if (shape_size(shape) != values.size()) {
        throw std::invalid_argument("Descriptor matrix shape does not match value count.");
    }
}

} // namespace

std::size_t CountedStringKeys::size() const { return keys.size(); }

std::size_t CountedIntegerKeys::size() const { return keys.size(); }

bool operator==(const descriptor::CountedStringKeys& lhs,
                const descriptor::CountedStringKeys& rhs) {
    return lhs.keys == rhs.keys && lhs.counts == rhs.counts;
}

bool operator!=(const descriptor::CountedStringKeys& lhs,
                const descriptor::CountedStringKeys& rhs) {
    return !(lhs == rhs);
}

bool operator==(const descriptor::CountedIntegerKeys& lhs,
                const descriptor::CountedIntegerKeys& rhs) {
    return lhs.keys == rhs.keys && lhs.counts == rhs.counts;
}

bool operator!=(const descriptor::CountedIntegerKeys& lhs,
                const descriptor::CountedIntegerKeys& rhs) {
    return !(lhs == rhs);
}

Value::Value(ValueKind kind, detail::ScalarStorage storage, std::vector<std::uint64_t> shape)
    : kind_(kind), storage_(std::move(storage)), shape_(std::move(shape)) {}

descriptor::Value Value::Bool(bool value) { return descriptor::Value(ValueKind::Bool, value); }

descriptor::Value Value::Int(std::int64_t value) {
    return descriptor::Value(ValueKind::Int, value);
}

descriptor::Value Value::Float(double value) { return descriptor::Value(ValueKind::Float, value); }

descriptor::Value Value::String(std::string value) {
    return descriptor::Value(ValueKind::String, std::move(value));
}

descriptor::Value Value::IntVector(std::vector<std::int64_t> values) {
    return descriptor::Value(ValueKind::IntVector, std::move(values));
}

descriptor::Value Value::FloatVector(std::vector<double> values) {
    return descriptor::Value(ValueKind::FloatVector, std::move(values));
}

descriptor::Value Value::IntMatrix(std::vector<std::uint64_t> shape,
                                   std::vector<std::int64_t> values) {
    validate_matrix_shape(shape, values);
    return descriptor::Value(ValueKind::IntMatrix, std::move(values), std::move(shape));
}

descriptor::Value Value::FloatMatrix(std::vector<std::uint64_t> shape, std::vector<double> values) {
    validate_matrix_shape(shape, values);
    return descriptor::Value(ValueKind::FloatMatrix, std::move(values), std::move(shape));
}

descriptor::Value Value::CountedStringKeys(std::vector<std::string> keys,
                                           std::vector<std::uint32_t> counts) {
    validate_counted_keys(keys, counts, "String-key");
    return descriptor::Value(ValueKind::CountedStringKeys,
                             descriptor::CountedStringKeys{std::move(keys), std::move(counts)});
}

descriptor::Value Value::CountedIntegerKeys(std::vector<std::int64_t> keys,
                                            std::vector<std::uint32_t> counts) {
    validate_counted_keys(keys, counts, "Integer-key");
    return descriptor::Value(ValueKind::CountedIntegerKeys,
                             descriptor::CountedIntegerKeys{std::move(keys), std::move(counts)});
}

ValueKind Value::Kind() const { return kind_; }

const std::vector<std::uint64_t>& Value::Shape() const { return shape_; }

bool Value::AsBool() const { return get_value<bool>(storage_, kind_, ValueKind::Bool, "bool"); }

std::int64_t Value::AsInt() const {
    return get_value<std::int64_t>(storage_, kind_, ValueKind::Int, "int");
}

double Value::AsFloat() const {
    return get_value<double>(storage_, kind_, ValueKind::Float, "float");
}

const std::string& Value::AsString() const {
    return get_value<std::string>(storage_, kind_, ValueKind::String, "string");
}

const std::vector<std::int64_t>& Value::AsIntVector() const {
    if (kind_ != ValueKind::IntVector && kind_ != ValueKind::IntMatrix) {
        throw std::invalid_argument("Descriptor value is not an int vector or matrix.");
    }
    return std::get<std::vector<std::int64_t>>(storage_);
}

const std::vector<double>& Value::AsFloatVector() const {
    if (kind_ != ValueKind::FloatVector && kind_ != ValueKind::FloatMatrix) {
        throw std::invalid_argument("Descriptor value is not a float vector or matrix.");
    }
    return std::get<std::vector<double>>(storage_);
}

const descriptor::CountedStringKeys& Value::CountedStringKeys() const {
    return get_value<descriptor::CountedStringKeys>(storage_, kind_, ValueKind::CountedStringKeys,
                                                    "counted string keys");
}

const descriptor::CountedIntegerKeys& Value::CountedIntegerKeys() const {
    return get_value<descriptor::CountedIntegerKeys>(storage_, kind_, ValueKind::CountedIntegerKeys,
                                                     "counted integer keys");
}

bool descriptor::Value::operator==(const descriptor::Value& other) const {
    return kind_ == other.kind_ && shape_ == other.shape_ && storage_ == other.storage_;
}

bool descriptor::Value::operator!=(const descriptor::Value& other) const {
    return !(*this == other);
}

} // namespace vallis::chem::descriptor
