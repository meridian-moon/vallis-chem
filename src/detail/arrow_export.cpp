#include "arrow_export.h"

#include <array>
#include <cerrno>
#include <cstddef>
#include <cstring>
#include <exception>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>

namespace vallis::chem::detail {
namespace {

// ============================================================================
// Export
// ============================================================================

// Aligned so that it is a valid buffer of any primitive type.
alignas(64) constexpr std::array<unsigned char, 64> EMPTY_BUFFER = {};

/// Owns what an exported ArrowSchema points to: its strings and its children.
struct SchemaPrivate {
    std::string format;
    std::string name;
    std::string metadata;
    std::vector<std::unique_ptr<ArrowSchema>> children;
    std::vector<ArrowSchema*> child_pointers;

    SchemaPrivate() = default;
    SchemaPrivate(const SchemaPrivate&) = delete;
    SchemaPrivate& operator=(const SchemaPrivate&) = delete;
    SchemaPrivate(SchemaPrivate&&) = delete;
    SchemaPrivate& operator=(SchemaPrivate&&) = delete;

    // A consumer may have moved a child out, leaving its release null.
    ~SchemaPrivate() {
        for (const auto& child : children) {
            if (child->release != nullptr) {
                child->release(child.get());
            }
        }
    }
};

void release_schema(ArrowSchema* schema) {
    delete static_cast<SchemaPrivate*>(schema->private_data);
    schema->release = nullptr;
}

void fill_schema(ArrowSchema* out, const ArrowExportNode& node, const std::string* metadata) {
    auto owned = std::make_unique<SchemaPrivate>();
    owned->format = node.format;
    owned->name = node.name;
    if (metadata != nullptr) {
        owned->metadata = *metadata;
    }
    owned->children.reserve(node.children.size());
    owned->child_pointers.reserve(node.children.size());
    for (const auto& child : node.children) {
        owned->children.push_back(std::make_unique<ArrowSchema>());
        // A child left unfilled has a null release, which ~SchemaPrivate skips.
        *owned->children.back() = ArrowSchema{};
        fill_schema(owned->children.back().get(), child, nullptr);
        owned->child_pointers.push_back(owned->children.back().get());
    }

    out->format = owned->format.c_str();
    out->name = owned->name.c_str();
    out->metadata = metadata != nullptr ? owned->metadata.data() : nullptr;
    // No value is ever null, so no field is marked nullable.
    out->flags = 0;
    out->n_children = static_cast<std::int64_t>(owned->child_pointers.size());
    out->children = owned->child_pointers.empty() ? nullptr : owned->child_pointers.data();
    out->dictionary = nullptr;
    out->release = &release_schema;
    out->private_data = owned.release();
}

/// Owns what an exported ArrowArray points to, and holds the storage its buffers are in.
struct ArrayPrivate {
    std::vector<const void*> buffers;
    std::vector<std::unique_ptr<ArrowArray>> children;
    std::vector<ArrowArray*> child_pointers;
    std::vector<std::shared_ptr<const void>> owners;

    ArrayPrivate() = default;
    ArrayPrivate(const ArrayPrivate&) = delete;
    ArrayPrivate& operator=(const ArrayPrivate&) = delete;
    ArrayPrivate(ArrayPrivate&&) = delete;
    ArrayPrivate& operator=(ArrayPrivate&&) = delete;

    // A consumer may have moved a child out, leaving its release null; a child it
    // moved holds the owners itself, so its buffers outlive this parent.
    ~ArrayPrivate() {
        for (const auto& child : children) {
            if (child->release != nullptr) {
                child->release(child.get());
            }
        }
    }
};

void release_array(ArrowArray* array) {
    delete static_cast<ArrayPrivate*>(array->private_data);
    array->release = nullptr;
}

void fill_array(ArrowArray* out, const ArrowExportNode& node,
                const std::vector<std::shared_ptr<const void>>& owners) {
    auto owned = std::make_unique<ArrayPrivate>();
    owned->buffers = node.buffers;
    owned->owners = owners;
    owned->children.reserve(node.children.size());
    owned->child_pointers.reserve(node.children.size());
    for (const auto& child : node.children) {
        owned->children.push_back(std::make_unique<ArrowArray>());
        *owned->children.back() = ArrowArray{};
        fill_array(owned->children.back().get(), child, owners);
        owned->child_pointers.push_back(owned->children.back().get());
    }

    out->length = node.length;
    out->null_count = 0;
    out->offset = 0;
    out->n_buffers = static_cast<std::int64_t>(owned->buffers.size());
    out->n_children = static_cast<std::int64_t>(owned->child_pointers.size());
    out->buffers = owned->buffers.empty() ? nullptr : owned->buffers.data();
    out->children = owned->child_pointers.empty() ? nullptr : owned->child_pointers.data();
    out->dictionary = nullptr;
    out->release = &release_array;
    out->private_data = owned.release();
}

/// The stream's state: the table's description and what keeps its buffers alive.
struct StreamPrivate {
    ArrowExportNode root;
    std::string metadata;
    std::vector<std::shared_ptr<const void>> owners;
    bool done = false;
    std::string error;
};

/// Run \p fill, turning an exception into an errno code and the stream's last error.
template <typename Fill>
int guarded(ArrowArrayStream* stream, Fill&& fill) {
    auto* state = static_cast<StreamPrivate*>(stream->private_data);
    try {
        state->error.clear();
        fill(*state);
        return 0;
    } catch (const std::bad_alloc&) {
        state->error = "out of memory";
        return ENOMEM;
    } catch (const std::exception& error) {
        state->error = error.what();
        return EINVAL;
    }
}

int stream_get_schema(ArrowArrayStream* stream, ArrowSchema* out) {
    return guarded(stream,
                   [out](StreamPrivate& state) { fill_schema(out, state.root, &state.metadata); });
}

int stream_get_next(ArrowArrayStream* stream, ArrowArray* out) {
    return guarded(stream, [out](StreamPrivate& state) {
        if (state.done) {
            *out = ArrowArray{};
            return;
        }
        fill_array(out, state.root, state.owners);
        state.done = true;
    });
}

const char* stream_get_last_error(ArrowArrayStream* stream) {
    const auto* state = static_cast<const StreamPrivate*>(stream->private_data);
    return state->error.empty() ? nullptr : state->error.c_str();
}

void stream_release(ArrowArrayStream* stream) {
    delete static_cast<StreamPrivate*>(stream->private_data);
    stream->release = nullptr;
}

void append_int32(std::string& out, std::size_t value) {
    if (value > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
        throw std::length_error("Arrow metadata entry is too long.");
    }
    const auto narrowed = static_cast<std::int32_t>(value);
    std::array<char, sizeof(narrowed)> bytes{};
    std::memcpy(bytes.data(), &narrowed, sizeof(narrowed));
    out.append(bytes.data(), bytes.size());
}

// ============================================================================
// Import
// ============================================================================

std::string column_error(std::string_view column, std::string_view problem) {
    return "Arrow column '" + std::string(column) + "' " + std::string(problem);
}

bool bit_set(const void* bitmap, std::int64_t index) {
    const auto* bytes = static_cast<const std::uint8_t*>(bitmap);
    const auto byte = static_cast<unsigned>(bytes[index / 8]);
    const auto bit = static_cast<unsigned>(index % 8);
    return ((byte >> bit) & 1U) != 0U;
}

/// Throw when any of entries [offset, offset + length) of \p array is null.
void require_no_nulls(const ArrowArray& array, std::int64_t offset, std::int64_t length,
                      std::string_view column) {
    if (array.null_count == 0 || length == 0 || array.n_buffers < 1 ||
        array.buffers[0] == nullptr) {
        return;
    }
    for (std::int64_t index = offset; index < offset + length; ++index) {
        if (!bit_set(array.buffers[0], index)) {
            throw std::invalid_argument(column_error(column, "holds a null value"));
        }
    }
}

void require_format(const ArrowSchema& field, std::string_view format, std::string_view column) {
    if (field.format == nullptr || std::string_view(field.format) != format) {
        throw std::invalid_argument(column_error(
            column, "has Arrow format '" + std::string(field.format ? field.format : "") +
                        "', not '" + std::string(format) + "'"));
    }
}

const void* buffer(const ArrowArray& array, std::int64_t index, std::string_view column) {
    if (array.n_buffers <= index) {
        throw std::invalid_argument(column_error(column, "has too few buffers"));
    }
    return array.buffers[index];
}

/// The single child of a list column, checked against \p value_format.
const ArrowArray& list_child(const ArrowColumn& column, std::string_view value_format) {
    if (column.field->n_children != 1 || column.array->n_children != 1) {
        throw std::invalid_argument(column_error(column.name, "is not a list with one child"));
    }
    require_format(*column.field->children[0], value_format, column.name);
    return *column.array->children[0];
}

/// Check \p count + 1 offsets for a child of \p child_length values.
void check_offsets(const std::int64_t* offsets, std::int64_t count, std::int64_t child_length,
                   std::string_view column) {
    if (offsets[0] < 0) {
        throw std::invalid_argument(column_error(column, "has a negative offset"));
    }
    for (std::int64_t row = 0; row < count; ++row) {
        if (offsets[row + 1] < offsets[row]) {
            throw std::invalid_argument(column_error(column, "has decreasing offsets"));
        }
    }
    if (offsets[count] > child_length) {
        throw std::invalid_argument(column_error(column, "has offsets past its values"));
    }
}

} // namespace

const void* non_null_buffer(const void* data) {
    return data != nullptr ? data : static_cast<const void*>(EMPTY_BUFFER.data());
}

std::string encode_arrow_metadata(const std::vector<std::pair<std::string, std::string>>& entries) {
    std::string out;
    append_int32(out, entries.size());
    for (const auto& [key, value] : entries) {
        append_int32(out, key.size());
        out += key;
        append_int32(out, value.size());
        out += value;
    }
    return out;
}

io::ArrowStream export_arrow_stream(std::vector<ArrowExportNode> columns, std::int64_t rows,
                                    std::string metadata,
                                    std::vector<std::shared_ptr<const void>> owners) {
    auto state = std::make_unique<StreamPrivate>();
    state->root.format = "+s";
    state->root.length = rows;
    state->root.buffers = {nullptr};
    state->root.children = std::move(columns);
    state->metadata = std::move(metadata);
    state->owners = std::move(owners);

    // An empty stream's struct is the output parameter a producer fills.
    io::ArrowStream stream;
    ArrowArrayStream* raw = stream.Get();
    raw->get_schema = &stream_get_schema;
    raw->get_next = &stream_get_next;
    raw->get_last_error = &stream_get_last_error;
    raw->private_data = state.release();
    raw->release = &stream_release;
    return stream;
}

std::map<std::string, std::string> decode_arrow_metadata(const char* metadata) {
    std::map<std::string, std::string> entries;
    if (metadata == nullptr) {
        return entries;
    }
    auto read_length = [&metadata]() {
        std::int32_t value = 0;
        std::memcpy(&value, metadata, sizeof(value));
        metadata += sizeof(value);
        if (value < 0) {
            throw std::invalid_argument("Arrow schema metadata is malformed.");
        }
        return static_cast<std::size_t>(value);
    };
    const std::size_t count = read_length();
    for (std::size_t entry = 0; entry < count; ++entry) {
        const std::size_t key_length = read_length();
        std::string key(metadata, key_length);
        metadata += key_length;
        const std::size_t value_length = read_length();
        std::string value(metadata, value_length);
        metadata += value_length;
        entries.insert_or_assign(std::move(key), std::move(value));
    }
    return entries;
}

ArrowSchemaHolder::~ArrowSchemaHolder() {
    if (schema.release != nullptr) {
        schema.release(&schema);
    }
}

ArrowArrayHolder::~ArrowArrayHolder() { Reset(); }

void ArrowArrayHolder::Reset() {
    if (array.release != nullptr) {
        array.release(&array);
    }
    array = ArrowArray{};
}

ArrowStreamReader::ArrowStreamReader(io::ArrowStream&& stream) : stream_(std::move(stream)) {
    if (!stream_.Valid()) {
        throw std::invalid_argument("The Arrow stream is not valid (already consumed?).");
    }
    ArrowArrayStream* raw = stream_.Get();
    if (raw->get_schema(raw, &schema_.schema) != 0) {
        const char* error = raw->get_last_error(raw);
        throw std::runtime_error(std::string("Cannot read the Arrow stream's schema: ") +
                                 (error != nullptr ? error : "unknown error"));
    }
    if (schema_.schema.format == nullptr || std::string_view(schema_.schema.format) != "+s") {
        throw std::invalid_argument("The Arrow stream's schema is not a struct of columns.");
    }
    metadata_ = decode_arrow_metadata(schema_.schema.metadata);
}

const ArrowSchema& ArrowStreamReader::Schema() const { return schema_.schema; }

const std::map<std::string, std::string>& ArrowStreamReader::Metadata() const { return metadata_; }

bool ArrowStreamReader::Next(ArrowArrayHolder& out) {
    out.Reset();
    ArrowArrayStream* raw = stream_.Get();
    if (raw->get_next(raw, &out.array) != 0) {
        out.array = ArrowArray{};
        const char* error = raw->get_last_error(raw);
        throw std::runtime_error(std::string("Cannot read the Arrow stream: ") +
                                 (error != nullptr ? error : "unknown error"));
    }
    if (out.array.release == nullptr) {
        return false;
    }
    if (out.array.n_children != schema_.schema.n_children || out.array.length < 0 ||
        out.array.offset < 0) {
        throw std::invalid_argument("An Arrow record batch does not match its schema.");
    }
    require_no_nulls(out.array, out.array.offset, out.array.length, "(record batch)");
    return true;
}

ArrowColumn find_arrow_column(const ArrowSchema& schema, const ArrowArray& batch,
                              std::string_view name) {
    for (std::int64_t index = 0; index < schema.n_children; ++index) {
        const ArrowSchema* field = schema.children[index];
        if (field->name == nullptr || std::string_view(field->name) != name) {
            continue;
        }
        const ArrowArray* array = batch.children[index];
        ArrowColumn column{std::string(name), field, array, batch.offset + array->offset,
                           batch.length};
        if (array->length < batch.offset + batch.length) {
            throw std::invalid_argument(column_error(name, "is shorter than its record batch"));
        }
        require_no_nulls(*array, column.offset, column.length, name);
        return column;
    }
    throw std::invalid_argument("The Arrow table has no '" + std::string(name) + "' column.");
}

const std::uint64_t* arrow_uint64_values(const ArrowColumn& column) {
    require_format(*column.field, "L", column.name);
    const auto* values = static_cast<const std::uint64_t*>(buffer(*column.array, 1, column.name));
    if (column.length == 0) {
        return nullptr;
    }
    return values + column.offset;
}

std::string_view ArrowLargeStrings::Value(std::int64_t row) const {
    const auto begin = static_cast<std::size_t>(offsets[row]);
    const auto end = static_cast<std::size_t>(offsets[row + 1]);
    return {data + begin, end - begin};
}

ArrowLargeStrings arrow_large_strings(const ArrowColumn& column) {
    require_format(*column.field, "U", column.name);
    ArrowLargeStrings strings;
    if (column.length == 0) {
        return strings;
    }
    strings.offsets =
        static_cast<const std::int64_t*>(buffer(*column.array, 1, column.name)) + column.offset;
    strings.data = static_cast<const char*>(buffer(*column.array, 2, column.name));
    if (strings.offsets[0] < 0) {
        throw std::invalid_argument(column_error(column.name, "has a negative offset"));
    }
    for (std::int64_t row = 0; row < column.length; ++row) {
        if (strings.offsets[row + 1] < strings.offsets[row]) {
            throw std::invalid_argument(column_error(column.name, "has decreasing offsets"));
        }
    }
    if (strings.offsets[column.length] > strings.offsets[0] && strings.data == nullptr) {
        throw std::invalid_argument(column_error(column.name, "has no character data"));
    }
    return strings;
}

std::int64_t ArrowListValues::Begin(std::int64_t row) const {
    return offsets != nullptr ? offsets[row] : row * list_size;
}

std::int64_t ArrowListValues::End(std::int64_t row) const {
    return offsets != nullptr ? offsets[row + 1] : (row + 1) * list_size;
}

ArrowListValues arrow_large_list(const ArrowColumn& column, std::string_view value_format,
                                 std::size_t value_size) {
    require_format(*column.field, "+L", column.name);
    const ArrowArray& child = list_child(column, value_format);
    ArrowListValues list;
    if (column.length == 0) {
        return list;
    }
    list.offsets =
        static_cast<const std::int64_t*>(buffer(*column.array, 1, column.name)) + column.offset;
    check_offsets(list.offsets, column.length, child.length, column.name);
    const std::int64_t first = list.offsets[0];
    const std::int64_t count = list.offsets[column.length] - first;
    require_no_nulls(child, child.offset + first, count, column.name);
    const auto* values = static_cast<const unsigned char*>(buffer(child, 1, column.name));
    if (count > 0 && values == nullptr) {
        throw std::invalid_argument(column_error(column.name, "has no value data"));
    }
    list.values =
        values != nullptr ? values + static_cast<std::size_t>(child.offset) * value_size : nullptr;
    return list;
}

ArrowListValues arrow_fixed_size_list(const ArrowColumn& column, std::string_view value_format,
                                      std::size_t value_size, std::int64_t list_size) {
    require_format(*column.field, "+w:" + std::to_string(list_size), column.name);
    const ArrowArray& child = list_child(column, value_format);
    ArrowListValues list;
    list.list_size = list_size;
    if (column.length == 0 || list_size == 0) {
        return list;
    }
    const std::int64_t first = column.offset * list_size;
    const std::int64_t count = column.length * list_size;
    if (child.length < first + count) {
        throw std::invalid_argument(column_error(column.name, "has too few values"));
    }
    require_no_nulls(child, child.offset + first, count, column.name);
    const auto* values = static_cast<const unsigned char*>(buffer(child, 1, column.name));
    if (values == nullptr) {
        throw std::invalid_argument(column_error(column.name, "has no value data"));
    }
    list.values = values + static_cast<std::size_t>(child.offset + first) * value_size;
    return list;
}

} // namespace vallis::chem::detail
