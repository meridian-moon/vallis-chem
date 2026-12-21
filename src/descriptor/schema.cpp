#include "vallis/chem/descriptor/schema.h"

#include <array>
#include <charconv>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace vallis::chem::descriptor {
namespace {

std::uint64_t stable_hash(const std::string& text) {
    std::uint64_t hash = 14695981039346656037ull;
    for (const auto ch : text) {
        hash ^= static_cast<unsigned char>(ch);
        hash *= 1099511628211ull;
    }
    return hash;
}

void append_uint(std::string& text, std::uint64_t value) {
    std::array<char, 32> buffer{};
    const auto [ptr, ec] = std::to_chars(buffer.data(), buffer.data() + buffer.size(), value);
    if (ec != std::errc()) {
        throw std::runtime_error("Could not serialize descriptor schema integer.");
    }
    text.append(buffer.data(), ptr);
}

void append_field(std::string& text, const std::string& value) {
    append_uint(text, value.size());
    text.push_back(':');
    text.append(value);
}

const char* value_kind_token(ValueKind value_kind) {
    switch (value_kind) {
        case ValueKind::BOOL:
            return "bool";
        case ValueKind::INT:
            return "int";
        case ValueKind::FLOAT:
            return "float";
        case ValueKind::STRING:
            return "string";
        case ValueKind::FLOAT_VECTOR:
            return "float_vector";
        case ValueKind::INT_VECTOR:
            return "int_vector";
        case ValueKind::FLOAT_MATRIX:
            return "float_matrix";
        case ValueKind::INT_MATRIX:
            return "int_matrix";
        case ValueKind::COUNTED_STRING_KEYS:
            return "counted_string_keys";
        case ValueKind::COUNTED_INTEGER_KEYS:
            return "counted_integer_keys";
        case ValueKind::COUNTED_FLOAT_KEYS:
            return "counted_float_keys";
        case ValueKind::DENSE_BINARY_FINGERPRINT:
            return "dense_binary_fingerprint";
        case ValueKind::SPARSE_BINARY_FINGERPRINT:
            return "sparse_binary_fingerprint";
        case ValueKind::DENSE_COUNT_FINGERPRINT:
            return "dense_count_fingerprint";
        case ValueKind::SPARSE_COUNT_FINGERPRINT:
            return "sparse_count_fingerprint";
    }
    throw std::invalid_argument("Descriptor value kind is invalid.");
}

void validate_shape(const std::optional<descriptor::Shape>& shape) {
    if (!shape.has_value()) {
        return;
    }
    if (shape->dimensions.empty()) {
        throw std::invalid_argument("Descriptor schema shape must not be empty.");
    }
    std::uint64_t size = 1;
    for (const auto dimension : shape->dimensions) {
        if (dimension == 0u) {
            throw std::invalid_argument("Descriptor schema shape dimensions must be positive.");
        }
        if (size > std::numeric_limits<std::uint64_t>::max() / dimension) {
            throw std::overflow_error("Descriptor schema shape is too large.");
        }
        size *= dimension;
    }
}

std::string schema_id_for(const std::vector<descriptor::Definition>& definitions) {
    std::string serialized = "vallis-descriptor-schema-v1\n";
    for (const auto& definition : definitions) {
        append_field(serialized, definition.name);
        serialized.push_back('|');
        serialized.append(value_kind_token(definition.value_kind));
        serialized.push_back('|');
        append_field(serialized, definition.group);
        serialized.push_back('|');
        append_field(serialized, definition.source_name);
        serialized.push_back('|');
        append_field(serialized, definition.source_type);
        serialized.push_back('|');
        append_field(serialized, definition.source_version);
        serialized.push_back('|');
        append_field(serialized, definition.parameters);
        serialized.push_back('|');
        append_field(serialized, definition.units);
        serialized.push_back('|');
        append_field(serialized, definition.description);
        serialized.push_back('|');
        append_field(serialized, definition.canonical_id);
        serialized.push_back('|');
        append_uint(serialized, definition.prerequisites);
        serialized.push_back('|');
        if (definition.shape.has_value()) {
            append_uint(serialized, definition.shape->dimensions.size());
            for (const auto dimension : definition.shape->dimensions) {
                serialized.push_back(':');
                append_uint(serialized, dimension);
            }
        } else {
            serialized.push_back('-');
        }
        serialized.push_back('\n');
    }

    std::string id(16, '0');
    std::uint64_t hash = stable_hash(serialized);
    constexpr std::string_view hex = "0123456789abcdef";
    for (char& digit : std::views::reverse(id)) {
        digit = hex[hash & 0xfu];
        hash >>= 4u;
    }
    return id;
}

} // namespace

Prerequisites missing_prerequisites(Prerequisites required, Prerequisites available) {
    return required & ~available;
}

bool prerequisites_satisfied(Prerequisites required, Prerequisites available) {
    return missing_prerequisites(required, available) == PREREQUISITE_NONE;
}

Schema::Schema(std::vector<descriptor::Definition> definitions)
    : definitions_(std::move(definitions)) {
    index_by_name_.reserve(definitions_.size());
    for (std::size_t index = 0; index < definitions_.size(); ++index) {
        const auto& definition = definitions_[index];
        if (definition.name.empty()) {
            throw std::invalid_argument("Descriptor schema names must be non-empty.");
        }
        static_cast<void>(value_kind_token(definition.value_kind));
        validate_shape(definition.shape);
        const auto [_, inserted] = index_by_name_.emplace(definition.name, index);
        if (!inserted) {
            throw std::invalid_argument("Descriptor schema names must be unique.");
        }
        if (!definition.group.empty()) {
            indices_by_group_[definition.group].push_back(index);
        }
    }
    schema_id_ = schema_id_for(definitions_);
}

std::size_t Schema::Size() const { return definitions_.size(); }

const std::string& Schema::SchemaId() const { return schema_id_; }

const descriptor::Definition& Schema::Definition(std::size_t index) const {
    if (index >= definitions_.size()) {
        throw std::out_of_range("Descriptor schema index is out of range.");
    }
    return definitions_[index];
}

std::size_t Schema::IndexOf(const std::string& name) const {
    const auto iter = index_by_name_.find(name);
    if (iter == index_by_name_.end()) {
        throw std::out_of_range("Descriptor schema name was not found.");
    }
    return iter->second;
}

bool Schema::Contains(const std::string& name) const {
    return index_by_name_.find(name) != index_by_name_.end();
}

std::vector<std::size_t> Schema::IndicesForGroup(const std::string& group) const {
    const auto iter = indices_by_group_.find(group);
    if (iter == indices_by_group_.end()) {
        return {};
    }
    return iter->second;
}

std::shared_ptr<const descriptor::Schema> Schema::Project(
    const std::vector<std::string>& names) const {
    std::vector<descriptor::Definition> projected;
    projected.reserve(names.size());
    for (const auto& name : names) {
        projected.push_back(Definition(IndexOf(name)));
    }
    return std::make_shared<const descriptor::Schema>(std::move(projected));
}

const std::vector<descriptor::Definition>& Schema::Definitions() const { return definitions_; }

void SchemaBuilder::Add(descriptor::Definition definition) {
    definitions_.push_back(std::move(definition));
}

std::shared_ptr<const descriptor::Schema> SchemaBuilder::Build() const {
    return std::make_shared<const descriptor::Schema>(definitions_);
}

} // namespace vallis::chem::descriptor
