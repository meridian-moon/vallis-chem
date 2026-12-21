/// \file arrow.cpp
/// \brief Arrow export and import of descriptor, atom and bond batches.
///
/// The export shares the batches' copy-on-write storage where the Arrow layout matches
/// it (fixed-width values, offsets, identity columns) and builds the rest (validity
/// bitmaps, bool bits, strings) into buffers the export owns; see arrow_export.h. The
/// import copies each row through the batch's own Append, so every row is validated as
/// an appended row is.

#include "arrow_export.h"
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/detail/batch_columns.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"

#include <nlohmann/json.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <exception>
#include <initializer_list>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor {
namespace {

using chem::detail::ArrowExportNode;

constexpr const char* FORMAT_VERSION_KEY = "vallis.format_version";
constexpr const char* FORMAT_VERSION = "1";
constexpr const char* SCHEMA_ID_KEY = "vallis.schema_id";
constexpr const char* SCHEMA_JSON_KEY = "vallis.descriptor_schema_json";

// ============================================================================
// The schema as JSON
// ============================================================================

constexpr std::array<std::pair<ValueKind, std::string_view>, 15> VALUE_KIND_TOKENS = {{
    {ValueKind::BOOL, "bool"},
    {ValueKind::INT, "int"},
    {ValueKind::FLOAT, "float"},
    {ValueKind::STRING, "string"},
    {ValueKind::FLOAT_VECTOR, "float_vector"},
    {ValueKind::INT_VECTOR, "int_vector"},
    {ValueKind::FLOAT_MATRIX, "float_matrix"},
    {ValueKind::INT_MATRIX, "int_matrix"},
    {ValueKind::COUNTED_STRING_KEYS, "counted_string_keys"},
    {ValueKind::COUNTED_INTEGER_KEYS, "counted_integer_keys"},
    {ValueKind::COUNTED_FLOAT_KEYS, "counted_float_keys"},
    {ValueKind::DENSE_BINARY_FINGERPRINT, "dense_binary_fingerprint"},
    {ValueKind::SPARSE_BINARY_FINGERPRINT, "sparse_binary_fingerprint"},
    {ValueKind::DENSE_COUNT_FINGERPRINT, "dense_count_fingerprint"},
    {ValueKind::SPARSE_COUNT_FINGERPRINT, "sparse_count_fingerprint"},
}};

std::string_view kind_token(ValueKind kind) {
    for (const auto& [value, token] : VALUE_KIND_TOKENS) {
        if (value == kind) {
            return token;
        }
    }
    throw std::invalid_argument("Descriptor value kind is invalid.");
}

std::string schema_to_json(const descriptor::Schema& schema) {
    nlohmann::ordered_json definitions = nlohmann::ordered_json::array();
    for (std::size_t index = 0; index < schema.Size(); ++index) {
        const auto& definition = schema.Definition(index);
        const std::string where = "descriptor definition " + std::to_string(index) + " field '";
        for (const auto& [field, value] :
             {std::pair<const char*, const std::string*>{"name", &definition.name},
              {"group", &definition.group},
              {"source_name", &definition.source_name},
              {"source_type", &definition.source_type},
              {"source_version", &definition.source_version},
              {"parameters", &definition.parameters},
              {"units", &definition.units},
              {"description", &definition.description},
              {"canonical_id", &definition.canonical_id}}) {
            chem::detail::require_arrow_utf8(*value, where + field + "'");
        }
        nlohmann::ordered_json shape = nullptr;
        if (definition.shape.has_value()) {
            shape = definition.shape->dimensions;
        }
        definitions.push_back({
            {"name", definition.name},
            {"value_kind", kind_token(definition.value_kind)},
            {"group", definition.group},
            {"source_name", definition.source_name},
            {"source_type", definition.source_type},
            {"source_version", definition.source_version},
            {"parameters", definition.parameters},
            {"units", definition.units},
            {"description", definition.description},
            {"prerequisites", definition.prerequisites},
            {"shape", std::move(shape)},
            {"canonical_id", definition.canonical_id},
        });
    }
    return definitions.dump();
}

std::invalid_argument json_error(const std::string& problem) {
    return std::invalid_argument(std::string(SCHEMA_JSON_KEY) + " " + problem);
}

std::string json_string(const nlohmann::json& object, const char* key) {
    const auto& value = object.at(key);
    if (!value.is_string()) {
        throw json_error(std::string("field '") + key + "' is not a string");
    }
    return value.get<std::string>();
}

std::uint64_t json_unsigned(const nlohmann::json& value, const char* key, std::uint64_t maximum) {
    if (!value.is_number_unsigned() &&
        !(value.is_number_integer() && value.get<std::int64_t>() >= 0)) {
        throw json_error(std::string("field '") + key + "' is not a non-negative integer");
    }
    const auto number = value.get<std::uint64_t>();
    if (number > maximum) {
        throw json_error(std::string("field '") + key + "' is out of range");
    }
    return number;
}

descriptor::Definition definition_from_json(const nlohmann::json& object) {
    if (!object.is_object()) {
        throw json_error("holds a definition that is not a JSON object");
    }
    descriptor::Definition definition;
    definition.name = json_string(object, "name");
    const std::string kind = json_string(object, "value_kind");
    bool known = false;
    for (const auto& [value, token] : VALUE_KIND_TOKENS) {
        if (token == kind) {
            definition.value_kind = value;
            known = true;
        }
    }
    if (!known) {
        throw json_error("value_kind '" + kind + "' is not a descriptor value kind");
    }
    definition.group = json_string(object, "group");
    definition.source_name = json_string(object, "source_name");
    definition.source_type = json_string(object, "source_type");
    definition.source_version = json_string(object, "source_version");
    definition.parameters = json_string(object, "parameters");
    definition.units = json_string(object, "units");
    definition.description = json_string(object, "description");
    definition.canonical_id = json_string(object, "canonical_id");
    definition.prerequisites = static_cast<Prerequisites>(json_unsigned(
        object.at("prerequisites"), "prerequisites", std::numeric_limits<Prerequisites>::max()));
    const auto& shape = object.at("shape");
    if (!shape.is_null()) {
        if (!shape.is_array()) {
            throw json_error("field 'shape' is neither null nor an array");
        }
        descriptor::Shape dimensions;
        for (const auto& dimension : shape) {
            dimensions.dimensions.push_back(
                json_unsigned(dimension, "shape", std::numeric_limits<std::uint64_t>::max()));
        }
        definition.shape = std::move(dimensions);
    }
    return definition;
}

std::shared_ptr<const descriptor::Schema> schema_from_json(const std::string& text) {
    nlohmann::json json;
    try {
        json = nlohmann::json::parse(text);
    } catch (const nlohmann::json::exception& error) {
        throw json_error(std::string("is not valid JSON: ") + error.what());
    }
    if (!json.is_array()) {
        throw json_error("is not a JSON array of definitions");
    }
    std::vector<descriptor::Definition> definitions;
    try {
        for (const auto& object : json) {
            definitions.push_back(definition_from_json(object));
        }
        return std::make_shared<const descriptor::Schema>(std::move(definitions));
    } catch (const std::bad_alloc&) {
        throw;
    } catch (const nlohmann::json::exception& error) {
        throw json_error(std::string("does not describe a descriptor schema: ") + error.what());
    } catch (const std::invalid_argument& error) {
        if (std::string_view(error.what()).find(SCHEMA_JSON_KEY) != std::string_view::npos) {
            throw;
        }
        // The Schema constructor's own checks (empty or repeated names, bad shapes).
        throw json_error(std::string("does not describe a valid schema: ") + error.what());
    } catch (const std::exception& error) {
        throw json_error(std::string("does not describe a valid schema: ") + error.what());
    }
}

/// The schema in a stream's metadata, after checking the format version and schema id.
std::shared_ptr<const descriptor::Schema> read_schema(
    const chem::detail::ArrowStreamReader& reader) {
    const auto& metadata = reader.Metadata();
    const auto json = metadata.find(SCHEMA_JSON_KEY);
    if (json == metadata.end()) {
        throw std::invalid_argument("missing vallis.descriptor_schema_json metadata");
    }
    const auto version = metadata.find(FORMAT_VERSION_KEY);
    if (version == metadata.end()) {
        throw std::invalid_argument("missing vallis.format_version metadata");
    }
    if (version->second != FORMAT_VERSION) {
        throw std::invalid_argument("unsupported vallis.format_version '" + version->second +
                                    "'; this build reads version " + FORMAT_VERSION);
    }
    const auto schema_id = metadata.find(SCHEMA_ID_KEY);
    if (schema_id == metadata.end()) {
        throw std::invalid_argument("missing vallis.schema_id metadata");
    }
    auto schema = schema_from_json(json->second);
    // The id hashes every definition field, so a mismatch means the definitions were
    // changed after the export (or the id was): which one is right cannot be told.
    if (schema->SchemaId() != schema_id->second) {
        throw std::invalid_argument("vallis.schema_id '" + schema_id->second +
                                    "' does not match the schema in "
                                    "vallis.descriptor_schema_json, whose id is '" +
                                    schema->SchemaId() + "'");
    }
    return schema;
}

std::string table_metadata(const descriptor::Schema& schema) {
    return chem::detail::encode_arrow_metadata({{FORMAT_VERSION_KEY, FORMAT_VERSION},
                                                {SCHEMA_ID_KEY, schema.SchemaId()},
                                                {SCHEMA_JSON_KEY, schema_to_json(schema)}});
}

/// Refuse a schema with a definition named like a column the export adds, which would
/// make the table's column names ambiguous.
void require_unreserved(const descriptor::Schema& schema,
                        std::initializer_list<const char*> reserved) {
    for (const char* name : reserved) {
        if (schema.Contains(name)) {
            throw std::invalid_argument(std::string("descriptor '") + name +
                                        "' has the name of a column the Arrow export adds; "
                                        "rename it to export the batch");
        }
    }
}

// ============================================================================
// Export
// ============================================================================

/// Buffers built for an export, which it holds as one of its owners. A deque never moves
/// its elements, so a buffer's address stays valid while more are added.
struct OwnedBuffers {
    std::deque<std::vector<std::uint8_t>> bytes;
    std::deque<std::vector<std::int64_t>> offsets;
    std::deque<std::vector<char>> characters;
};

/// A validity bitmap of \p validity's first \p length flags, or null with a null count of
/// 0 when every one is set.
std::pair<const void*, std::int64_t> pack_validity(const std::vector<std::uint8_t>& validity,
                                                   std::size_t length, OwnedBuffers& owned) {
    std::int64_t nulls = 0;
    for (std::size_t index = 0; index < length; ++index) {
        nulls += validity[index] == 0u ? 1 : 0;
    }
    if (nulls == 0) {
        return {nullptr, 0};
    }
    auto& bitmap = owned.bytes.emplace_back((length + 7u) / 8u, std::uint8_t{0});
    for (std::size_t index = 0; index < length; ++index) {
        if (validity[index] != 0u) {
            bitmap[index / 8u] |= static_cast<std::uint8_t>(1U << (index % 8U));
        }
    }
    return {bitmap.data(), nulls};
}

/// Arrow's bit-packed bools of \p values' first \p length entries.
const void* pack_bools(const std::vector<std::uint8_t>& values, std::size_t length,
                       OwnedBuffers& owned) {
    auto& bits = owned.bytes.emplace_back((length + 7u) / 8u, std::uint8_t{0});
    for (std::size_t index = 0; index < length; ++index) {
        if (values[index] != 0u) {
            bits[index / 8u] |= static_cast<std::uint8_t>(1U << (index % 8U));
        }
    }
    return chem::detail::non_null_buffer(bits.data());
}

/// Arrow's large_string offsets and characters of \p values' first \p length entries.
std::pair<const void*, const void*> pack_strings(const std::vector<std::string>& values,
                                                 std::size_t length, OwnedBuffers& owned) {
    auto& offsets = owned.offsets.emplace_back();
    auto& characters = owned.characters.emplace_back();
    offsets.reserve(length + 1u);
    offsets.push_back(0);
    for (std::size_t index = 0; index < length; ++index) {
        characters.insert(characters.end(), values[index].begin(), values[index].end());
        offsets.push_back(static_cast<std::int64_t>(characters.size()));
    }
    return {offsets.data(), chem::detail::non_null_buffer(characters.data())};
}

/// The column of a descriptor batch's definition \p index.
ArrowExportNode scalar_column(const Batch& batch, const descriptor::Definition& definition,
                              std::size_t rows, OwnedBuffers& owned) {
    const auto& validity = detail::column_validity_values(batch, definition.name);
    const auto [bitmap, nulls] = pack_validity(validity, rows, owned);
    ArrowExportNode node;
    node.name = definition.name;
    node.length = static_cast<std::int64_t>(rows);
    node.null_count = nulls;
    node.nullable = true;
    switch (definition.value_kind) {
        case ValueKind::FLOAT:
            node.format = "g";
            node.buffers = {bitmap,
                            chem::detail::non_null_buffer(
                                detail::float_column_values(batch, definition.name).data())};
            break;
        case ValueKind::INT:
            node.format = "l";
            node.buffers = {bitmap, chem::detail::non_null_buffer(
                                        detail::int_column_values(batch, definition.name).data())};
            break;
        case ValueKind::BOOL:
            node.format = "b";
            node.buffers = {bitmap, pack_bools(batch.BoolColumn(definition.name), rows, owned)};
            break;
        case ValueKind::STRING: {
            node.format = "U";
            const auto [offsets, characters] =
                pack_strings(batch.StringColumn(definition.name), rows, owned);
            node.buffers = {bitmap, offsets, characters};
            break;
        }
        default:
            throw std::invalid_argument("Descriptor batch column kind is not scalar.");
    }
    return node;
}

/// A \c large_list<uint32> column over \p values, with the batch's segment offsets.
ArrowExportNode uint32_list_column(const char* name, std::size_t rows,
                                   const std::vector<std::uint64_t>& row_offsets,
                                   const std::vector<std::uint32_t>& values) {
    // The uint64 offsets serve as Arrow's int64 offsets as they are: an offset never
    // exceeds the number of values, which a vector bounds far below 2^63.
    ArrowExportNode child;
    child.name = "item";
    child.format = "I";
    child.length = static_cast<std::int64_t>(values.size());
    child.buffers = {nullptr, chem::detail::non_null_buffer(values.data())};
    ArrowExportNode column;
    column.name = name;
    column.format = "+L";
    column.length = static_cast<std::int64_t>(rows);
    column.buffers = {nullptr, chem::detail::non_null_buffer(row_offsets.data())};
    column.children.push_back(std::move(child));
    return column;
}

/// A \c large_list<float64> column per descriptor of a segment batch, missing values
/// null inside the lists.
template <typename SegmentBatch>
void append_descriptor_lists(const SegmentBatch& batch, std::vector<ArrowExportNode>& columns,
                             OwnedBuffers& owned) {
    const auto& schema = batch.Schema();
    const auto& row_offsets = batch.RowOffsets();
    for (std::size_t column = 0; column < schema.Size(); ++column) {
        const auto& values = batch.ColumnValues(column);
        const auto [bitmap, nulls] =
            pack_validity(batch.ColumnValidity(column), values.size(), owned);
        ArrowExportNode child;
        child.name = "item";
        child.format = "g";
        child.length = static_cast<std::int64_t>(values.size());
        child.buffers = {bitmap, chem::detail::non_null_buffer(values.data())};
        child.null_count = nulls;
        child.nullable = true;
        ArrowExportNode list;
        list.name = schema.Definition(column).name;
        list.format = "+L";
        list.length = static_cast<std::int64_t>(batch.Size());
        list.buffers = {nullptr, chem::detail::non_null_buffer(row_offsets.data())};
        list.children.push_back(std::move(child));
        columns.push_back(std::move(list));
    }
}

// ============================================================================
// Import
// ============================================================================

/// One descriptor column of a record batch, read for its definition's kind.
struct ScalarColumn {
    ValueKind kind = ValueKind::FLOAT;
    chem::detail::ArrowNullableValues values;
    chem::detail::ArrowLargeStrings strings;
    chem::detail::ArrowValidity string_validity;

    bool IsValid(std::int64_t row) const {
        return kind == ValueKind::STRING ? string_validity.IsValid(row)
                                         : values.validity.IsValid(row);
    }

    descriptor::Value ValueAt(std::int64_t row) const {
        switch (kind) {
            case ValueKind::FLOAT:
                return descriptor::Value::Float(values.Value<double>(row));
            case ValueKind::INT:
                return descriptor::Value::Int(values.Value<std::int64_t>(row));
            case ValueKind::BOOL:
                return descriptor::Value::Bool(values.Bit(row));
            default:
                return descriptor::Value::String(std::string(strings.Value(row)));
        }
    }
};

/// The Arrow format of a descriptor batch column of kind \p kind.
std::string_view scalar_format(ValueKind kind) {
    switch (kind) {
        case ValueKind::FLOAT:
            return "g";
        case ValueKind::INT:
            return "l";
        case ValueKind::BOOL:
            return "b";
        case ValueKind::STRING:
            return "U";
        default:
            throw std::invalid_argument("Descriptor batch column kind is not scalar.");
    }
}

/// The descriptor columns of a descriptor batch's table, one per definition.
std::vector<chem::detail::ArrowColumnSpec> scalar_columns(const descriptor::Schema& descriptors) {
    std::vector<chem::detail::ArrowColumnSpec> columns;
    columns.reserve(descriptors.Size());
    for (const auto& definition : descriptors.Definitions()) {
        columns.push_back({definition.name, std::string(scalar_format(definition.value_kind)), ""});
    }
    return columns;
}

/// The column of \p definition in a record batch; \c scalar_columns gave its type.
ScalarColumn read_scalar_column(const chem::detail::ArrowColumns& columns, const ArrowArray& array,
                                const descriptor::Definition& definition) {
    const auto column = columns.Find(array, definition.name);
    ScalarColumn read;
    read.kind = definition.value_kind;
    if (definition.value_kind == ValueKind::STRING) {
        read.strings = chem::detail::arrow_large_strings(column, &read.string_validity);
    } else {
        read.values = chem::detail::arrow_nullable_values(column);
    }
    return read;
}

/// A list column's values and their validity.
struct DescriptorList {
    chem::detail::ArrowListValues list;
    chem::detail::ArrowValidity validity;
};

/// The columns of a segment batch's table: \p index_columns, each a \c large_list<uint32>,
/// then a \c large_list<float64> per descriptor.
std::vector<chem::detail::ArrowColumnSpec> segment_columns(
    std::initializer_list<const char*> index_columns, const descriptor::Schema& descriptors) {
    std::vector<chem::detail::ArrowColumnSpec> columns;
    columns.reserve(index_columns.size() + descriptors.Size());
    for (const char* name : index_columns) {
        columns.push_back({name, "+L", "I"});
    }
    for (const auto& definition : descriptors.Definitions()) {
        columns.push_back({definition.name, "+L", "g"});
    }
    return columns;
}

/// Every descriptor list column of a segment batch's record batch, in schema order.
std::vector<DescriptorList> read_descriptor_lists(const chem::detail::ArrowColumns& columns,
                                                  const ArrowArray& array,
                                                  const descriptor::Schema& descriptors) {
    std::vector<DescriptorList> lists(descriptors.Size());
    for (std::size_t column = 0; column < descriptors.Size(); ++column) {
        lists[column].list =
            chem::detail::arrow_large_list(columns.Find(array, descriptors.Definition(column).name),
                                           sizeof(double), &lists[column].validity);
    }
    return lists;
}

template <typename T>
std::vector<T> list_row(const chem::detail::ArrowListValues& list, std::int64_t row) {
    const auto* values = static_cast<const T*>(list.values);
    if (values == nullptr) {
        return {};
    }
    return std::vector<T>(values + list.Begin(row), values + list.End(row));
}

/// One row's values of every descriptor list, each of \p count values.
std::vector<std::vector<std::optional<double>>> descriptor_row(
    const std::vector<DescriptorList>& lists, const descriptor::Schema& descriptors,
    std::int64_t row, std::int64_t count, const char* unit) {
    std::vector<std::vector<std::optional<double>>> columns(lists.size());
    for (std::size_t column = 0; column < lists.size(); ++column) {
        const auto& [list, validity] = lists[column];
        const std::int64_t begin = list.Begin(row);
        const std::int64_t end = list.End(row);
        if (end - begin != count) {
            throw std::invalid_argument("column '" + descriptors.Definition(column).name +
                                        "' holds " + std::to_string(end - begin) + " values for " +
                                        std::to_string(count) + " " + unit + "s");
        }
        const auto* values = static_cast<const double*>(list.values);
        columns[column].reserve(static_cast<std::size_t>(count));
        for (std::int64_t index = begin; index < end; ++index) {
            columns[column].push_back(validity.IsValid(index) ? std::optional<double>(values[index])
                                                              : std::nullopt);
        }
    }
    return columns;
}

} // namespace

// ============================================================================
// descriptor::Batch
// ============================================================================

io::ArrowStream Batch::ToArrow() const {
    if (schema_ == nullptr) {
        throw std::invalid_argument(
            "A legacy counted-key descriptor batch has no Arrow layout; only schema-backed "
            "batches export to Arrow.");
    }
    require_unreserved(*schema_, {"record_index", "title"});
    std::string metadata = table_metadata(*schema_);
    const std::size_t rows = Size();
    std::vector<ArrowExportNode> columns =
        chem::detail::arrow_identity_columns(Identity(), static_cast<std::int64_t>(rows));
    auto owned = std::make_shared<OwnedBuffers>();
    for (const auto& definition : schema_->Definitions()) {
        columns.push_back(scalar_column(*this, definition, rows, *owned));
    }
    return chem::detail::export_arrow_stream(std::move(columns), static_cast<std::int64_t>(rows),
                                             std::move(metadata), {storage_, identity_, owned});
}

Batch Batch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const auto schema = read_schema(reader);
    Batch batch = Batch::Empty(schema);
    const chem::detail::ArrowColumns checked(reader, scalar_columns(*schema));
    chem::detail::read_arrow_batches(
        reader, checked,
        [&](const ArrowArray& array, const chem::detail::ArrowIdentity& identity,
            std::uint64_t rows_before) {
            std::vector<ScalarColumn> columns;
            columns.reserve(schema->Size());
            for (const auto& definition : schema->Definitions()) {
                columns.push_back(read_scalar_column(checked, array, definition));
            }
            for (std::int64_t row = 0; row < array.length; ++row) {
                chem::detail::append_arrow_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                    std::vector<std::optional<descriptor::Value>> values;
                    values.reserve(columns.size());
                    for (const auto& column : columns) {
                        if (column.IsValid(row)) {
                            values.emplace_back(column.ValueAt(row));
                        } else {
                            values.emplace_back(std::nullopt);
                        }
                    }
                    batch.Append(Row(schema, std::move(values)), identity.titles.Value(row),
                                 identity.record_indices[row]);
                });
            }
        });
    return batch;
}

// ============================================================================
// AtomBatch and BondBatch
// ============================================================================

io::ArrowStream AtomBatch::ToArrow() const {
    require_unreserved(Schema(), {"record_index", "title", "atom_index"});
    std::string metadata = table_metadata(Schema());
    const std::size_t rows = Size();
    std::vector<ArrowExportNode> columns =
        chem::detail::arrow_identity_columns(Identity(), static_cast<std::int64_t>(rows));
    columns.push_back(uint32_list_column("atom_index", rows, RowOffsets(), AtomIndices()));
    auto owned = std::make_shared<OwnedBuffers>();
    append_descriptor_lists(*this, columns, *owned);
    return chem::detail::export_arrow_stream(std::move(columns), static_cast<std::int64_t>(rows),
                                             std::move(metadata), {storage_, identity_, owned});
}

AtomBatch AtomBatch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const auto schema = read_schema(reader);
    AtomBatch batch = AtomBatch::Empty(schema);
    const chem::detail::ArrowColumns checked(reader, segment_columns({"atom_index"}, *schema));
    chem::detail::read_arrow_batches(
        reader, checked,
        [&](const ArrowArray& array, const chem::detail::ArrowIdentity& identity,
            std::uint64_t rows_before) {
            const auto atoms = chem::detail::arrow_large_list(checked.Find(array, "atom_index"),
                                                              sizeof(std::uint32_t));
            const auto lists = read_descriptor_lists(checked, array, *schema);
            for (std::int64_t row = 0; row < array.length; ++row) {
                chem::detail::append_arrow_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                    auto indices = list_row<std::uint32_t>(atoms, row);
                    auto columns = descriptor_row(
                        lists, *schema, row, static_cast<std::int64_t>(indices.size()), "atom");
                    batch.Append(AtomRow(schema, std::move(indices), std::move(columns)),
                                 identity.titles.Value(row), identity.record_indices[row]);
                });
            }
        });
    return batch;
}

io::ArrowStream BondBatch::ToArrow() const {
    require_unreserved(Schema(), {"record_index", "title", "begin", "end"});
    std::string metadata = table_metadata(Schema());
    const std::size_t rows = Size();
    std::vector<ArrowExportNode> columns =
        chem::detail::arrow_identity_columns(Identity(), static_cast<std::int64_t>(rows));
    columns.push_back(uint32_list_column("begin", rows, RowOffsets(), BondBegin()));
    columns.push_back(uint32_list_column("end", rows, RowOffsets(), BondEnd()));
    auto owned = std::make_shared<OwnedBuffers>();
    append_descriptor_lists(*this, columns, *owned);
    return chem::detail::export_arrow_stream(std::move(columns), static_cast<std::int64_t>(rows),
                                             std::move(metadata), {storage_, identity_, owned});
}

BondBatch BondBatch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const auto schema = read_schema(reader);
    BondBatch batch = BondBatch::Empty(schema);
    const chem::detail::ArrowColumns checked(reader, segment_columns({"begin", "end"}, *schema));
    chem::detail::read_arrow_batches(
        reader, checked,
        [&](const ArrowArray& array, const chem::detail::ArrowIdentity& identity,
            std::uint64_t rows_before) {
            const auto begins =
                chem::detail::arrow_large_list(checked.Find(array, "begin"), sizeof(std::uint32_t));
            const auto ends =
                chem::detail::arrow_large_list(checked.Find(array, "end"), sizeof(std::uint32_t));
            const auto lists = read_descriptor_lists(checked, array, *schema);
            for (std::int64_t row = 0; row < array.length; ++row) {
                chem::detail::append_arrow_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                    const auto begin = list_row<std::uint32_t>(begins, row);
                    const auto end = list_row<std::uint32_t>(ends, row);
                    if (begin.size() != end.size()) {
                        throw std::invalid_argument("column 'end' holds " +
                                                    std::to_string(end.size()) + " values for " +
                                                    std::to_string(begin.size()) + " bonds");
                    }
                    std::vector<std::pair<std::uint32_t, std::uint32_t>> endpoints;
                    endpoints.reserve(begin.size());
                    for (std::size_t bond = 0; bond < begin.size(); ++bond) {
                        endpoints.emplace_back(begin[bond], end[bond]);
                    }
                    auto columns = descriptor_row(
                        lists, *schema, row, static_cast<std::int64_t>(endpoints.size()), "bond");
                    batch.Append(BondRow(schema, std::move(endpoints), std::move(columns)),
                                 identity.titles.Value(row), identity.record_indices[row]);
                });
            }
        });
    return batch;
}

} // namespace vallis::chem::descriptor
