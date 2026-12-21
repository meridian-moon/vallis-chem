#include "arrow_export.h"

#include <nlohmann/json.hpp>

#include <array>
#include <cerrno>
#include <cstddef>
#include <cstring>
#include <exception>
#include <limits>
#include <new>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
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
    out->flags = node.nullable ? ARROW_FLAG_NULLABLE : 0;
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
    out->null_count = node.null_count;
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

// The import reads arrays from any producer, so nothing in them is trusted: every
// pointer, count, length and offset is checked here before producer memory is read,
// and a malformed array is a std::invalid_argument naming its column, never a crash.
// Buffer sizes are not part of the C data interface, so what cannot be checked is that
// a well-formed array's buffers really are as long as its lengths and offsets say.

constexpr std::string_view RECORD_BATCH = "(record batch)";

std::string column_error(std::string_view column, std::string_view problem) {
    return "Arrow column '" + std::string(column) + "' " + std::string(problem);
}

/// \p a + \p b for non-negative values, or invalid_argument naming \p column on overflow.
std::int64_t checked_add(std::int64_t a, std::int64_t b, std::string_view column) {
    if (a > std::numeric_limits<std::int64_t>::max() - b) {
        throw std::invalid_argument(column_error(column, "has offsets or lengths that overflow"));
    }
    return a + b;
}

/// \p a * \p b for non-negative values, or invalid_argument naming \p column on overflow.
std::int64_t checked_multiply(std::int64_t a, std::int64_t b, std::string_view column) {
    if (b != 0 && a > std::numeric_limits<std::int64_t>::max() / b) {
        throw std::invalid_argument(column_error(column, "has offsets or lengths that overflow"));
    }
    return a * b;
}

/// Check that \p array's length and offset are non-negative and their sum fits.
void require_extent(const ArrowArray& array, std::string_view column) {
    if (array.length < 0) {
        throw std::invalid_argument(column_error(column, "has a negative length"));
    }
    if (array.offset < 0) {
        throw std::invalid_argument(column_error(column, "has a negative offset"));
    }
    (void)checked_add(array.offset, array.length, column);
}

/// Check the shape of an array whose type has \p n_buffers buffers (the validity bitmap
/// first) and \p n_children children, before any of its buffers or children is read.
void require_layout(const ArrowArray& array, std::int64_t n_buffers, std::int64_t n_children,
                    std::string_view column) {
    require_extent(array, column);
    if (array.n_buffers != n_buffers) {
        throw std::invalid_argument(column_error(column, "has " + std::to_string(array.n_buffers) +
                                                             " buffers, not " +
                                                             std::to_string(n_buffers)));
    }
    if (array.buffers == nullptr) {
        throw std::invalid_argument(column_error(column, "has no buffer table"));
    }
    // A dictionary-encoded array's format is its index type, so a dictionary is the only
    // sign that the buffers hold indices, not values.
    if (array.dictionary != nullptr) {
        throw std::invalid_argument(
            column_error(column, "has a dictionary array; only plain values can be read"));
    }
    if (array.n_children != n_children) {
        throw std::invalid_argument(column_error(column, "has " + std::to_string(array.n_children) +
                                                             " children, not " +
                                                             std::to_string(n_children)));
    }
    if (n_children > 0 && array.children == nullptr) {
        throw std::invalid_argument(column_error(column, "has no child table"));
    }
    for (std::int64_t index = 0; index < n_children; ++index) {
        if (array.children[index] == nullptr) {
            throw std::invalid_argument(column_error(column, "has a null child"));
        }
    }
    // A null count of -1 means "not computed"; without a bitmap there are then no
    // nulls. A positive count without a bitmap contradicts itself.
    if (array.null_count < -1) {
        throw std::invalid_argument(column_error(column, "has a negative null count"));
    }
    if (array.null_count > 0 && array.buffers[0] == nullptr) {
        throw std::invalid_argument(
            column_error(column, "reports null values but has no validity bitmap"));
    }
}

/// The data or offsets buffer \p index of \p array, which may be null only when the
/// array is empty (the C data interface's rule for a buffer of zero bytes).
const void* required_buffer(const ArrowArray& array, std::int64_t index, std::string_view column,
                            std::string_view what) {
    const void* data = array.buffers[index];
    if (data == nullptr && array.length > 0) {
        throw std::invalid_argument(
            column_error(column, "has no " + std::string(what) + " buffer"));
    }
    return data;
}

bool bit_set(const void* bitmap, std::int64_t index) {
    const auto* bytes = static_cast<const std::uint8_t*>(bitmap);
    const auto byte = static_cast<unsigned>(bytes[index / 8]);
    const auto bit = static_cast<unsigned>(index % 8);
    return ((byte >> bit) & 1U) != 0U;
}

/// Throw when any of entries [offset, offset + length) of \p array is null. The array's
/// layout must already have been checked with \c require_layout.
void require_no_nulls(const ArrowArray& array, std::int64_t offset, std::int64_t length,
                      std::string_view column) {
    if (array.null_count == 0 || length == 0 || array.buffers[0] == nullptr) {
        return;
    }
    for (std::int64_t index = offset; index < offset + length; ++index) {
        if (!bit_set(array.buffers[0], index)) {
            throw std::invalid_argument(column_error(column, "holds a null value"));
        }
    }
}

/// The validity of \p array's entries, with entry 0 at bitmap index \p offset. The
/// array's layout must already have been checked with \c require_layout.
ArrowValidity validity_of(const ArrowArray& array, std::int64_t offset) {
    ArrowValidity validity;
    // A null count of -1 ("not computed") still has a bitmap to read.
    if (array.null_count != 0 && array.buffers[0] != nullptr) {
        validity.bitmap = array.buffers[0];
        validity.offset = offset;
    }
    return validity;
}

/// Check that \p schema's child table is present and holds no null field.
void require_schema_children(const ArrowSchema& schema, std::string_view column) {
    if (schema.n_children < 0 || (schema.n_children > 0 && schema.children == nullptr)) {
        throw std::invalid_argument(column_error(column, "has no field table in its schema"));
    }
    for (std::int64_t index = 0; index < schema.n_children; ++index) {
        if (schema.children[index] == nullptr) {
            throw std::invalid_argument(column_error(column, "has a null field in its schema"));
        }
    }
}

/// Check that \p schema is not dictionary-encoded (see \c require_layout for why).
void require_plain_schema(const ArrowSchema& schema, std::string_view column) {
    if (schema.dictionary != nullptr) {
        throw std::invalid_argument(column_error(
            column, "is dictionary-encoded in its schema; only plain values can be read"));
    }
}

/// Check that \p field has exactly the type FromArrow reads: format \p format, compared
/// whole so that a list size or an offset or value width cannot differ, no dictionary,
/// and \p n_children child types, each present.
///
/// Field names, the nullable flag and metadata do not change the bytes, so they are not
/// checked.
void require_field(const ArrowSchema& field, std::string_view format, std::int64_t n_children,
                   std::string_view column) {
    // First, because a dictionary-encoded field's format names its index type, which
    // would make a format mismatch the less helpful error.
    require_plain_schema(field, column);
    if (field.format == nullptr || std::string_view(field.format) != format) {
        throw std::invalid_argument(column_error(
            column, "has Arrow format '" + std::string(field.format ? field.format : "") +
                        "', not '" + std::string(format) + "'"));
    }
    require_schema_children(field, column);
    if (field.n_children != n_children) {
        throw std::invalid_argument(column_error(column, "has " + std::to_string(field.n_children) +
                                                             " child types in its schema, not " +
                                                             std::to_string(n_children)));
    }
}

/// The single child of a list column whose own array has \p n_buffers buffers, with the
/// column's and the child's layouts checked; the child is primitive (a validity bitmap
/// and a data buffer). \c ArrowColumns has checked both types.
const ArrowArray& list_child(const ArrowColumn& column, std::int64_t n_buffers) {
    require_layout(*column.array, n_buffers, 1, column.name);
    const ArrowArray& child = *column.array->children[0];
    require_layout(child, 2, 0, column.name);
    return child;
}

/// Check \p count + 1 offsets: non-negative, never decreasing, and no greater than
/// \p limit (the number of values they index).
void check_offsets(const std::int64_t* offsets, std::int64_t count, std::int64_t limit,
                   std::string_view column) {
    if (offsets[0] < 0) {
        throw std::invalid_argument(column_error(column, "has a negative offset"));
    }
    for (std::int64_t row = 0; row < count; ++row) {
        if (offsets[row + 1] < offsets[row]) {
            throw std::invalid_argument(column_error(column, "has decreasing offsets"));
        }
    }
    if (offsets[count] > limit) {
        throw std::invalid_argument(column_error(column, "has offsets past its values"));
    }
}

} // namespace

void require_arrow_utf8(const std::string& value, const std::string& description) {
    try {
        // nlohmann's strict serialization validates UTF-8, overlong forms included.
        (void)nlohmann::json(value).dump();
    } catch (const nlohmann::json::type_error&) {
        throw std::invalid_argument(description +
                                    " is not valid UTF-8, so it cannot be exported to Arrow");
    }
}

std::vector<ArrowExportNode> arrow_identity_columns(const IdentityColumns& identity,
                                                    std::int64_t rows) {
    std::vector<ArrowExportNode> columns(2);
    columns[0].name = "record_index";
    columns[0].format = "L";
    columns[0].length = rows;
    columns[0].buffers = {nullptr, non_null_buffer(identity.record_indices.data())};
    columns[1].name = "title";
    columns[1].format = "U";
    columns[1].length = rows;
    columns[1].buffers = {nullptr, non_null_buffer(identity.title_offsets.data()),
                          non_null_buffer(identity.title_data.data())};
    return columns;
}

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

namespace {

/// The producer's error text, or a generic one when it gives none or has no
/// get_last_error callback.
const char* last_stream_error(ArrowArrayStream& stream) {
    const char* error = stream.get_last_error != nullptr ? stream.get_last_error(&stream) : nullptr;
    return error != nullptr ? error : "unknown error";
}

} // namespace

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
    // Validity only means the stream owns a release callback; a broken producer can
    // still leave the others null, and calling one would crash rather than throw.
    if (raw->get_schema == nullptr) {
        throw std::invalid_argument("The Arrow stream has no get_schema callback.");
    }
    if (raw->get_next == nullptr) {
        throw std::invalid_argument("The Arrow stream has no get_next callback.");
    }
    if (raw->get_schema(raw, &schema_.schema) != 0) {
        throw std::runtime_error(std::string("Cannot read the Arrow stream's schema: ") +
                                 last_stream_error(*raw));
    }
    if (schema_.schema.format == nullptr || std::string_view(schema_.schema.format) != "+s") {
        throw std::invalid_argument("The Arrow stream's schema is not a struct of columns.");
    }
    require_plain_schema(schema_.schema, RECORD_BATCH);
    require_schema_children(schema_.schema, RECORD_BATCH);
    metadata_ = decode_arrow_metadata(schema_.schema.metadata);
}

const ArrowSchema& ArrowStreamReader::Schema() const { return schema_.schema; }

const std::map<std::string, std::string>& ArrowStreamReader::Metadata() const { return metadata_; }

bool ArrowStreamReader::Next(ArrowArrayHolder& out) {
    out.Reset();
    ArrowArrayStream* raw = stream_.Get();
    if (raw->get_next(raw, &out.array) != 0) {
        out.array = ArrowArray{};
        throw std::runtime_error(std::string("Cannot read the Arrow stream: ") +
                                 last_stream_error(*raw));
    }
    if (out.array.release == nullptr) {
        return false;
    }
    // A struct array has the validity bitmap alone, and one child per schema field.
    require_layout(out.array, 1, schema_.schema.n_children, RECORD_BATCH);
    require_no_nulls(out.array, out.array.offset, out.array.length, RECORD_BATCH);
    return true;
}

ArrowColumns::ArrowColumns(const ArrowStreamReader& reader,
                           const std::vector<ArrowColumnSpec>& columns)
    : schema_(&reader.Schema()) {
    std::vector<ArrowColumnSpec> required = {{"record_index", "L", ""}, {"title", "U", ""}};
    required.insert(required.end(), columns.begin(), columns.end());
    // Two columns of one name would both resolve to the same field, so one would silently
    // read the other's values, as a descriptor named "title" would read the titles.
    std::set<std::string_view> names;
    for (const ArrowColumnSpec& spec : required) {
        if (!names.insert(spec.name).second) {
            throw std::invalid_argument(
                column_error(spec.name,
                             "is required twice: a definition has the name of a column the layout "
                             "reserves or of another definition"));
        }
    }
    // ArrowStreamReader has checked the schema's field table.
    auto is_named = [this](std::int64_t index, std::string_view name) {
        const char* field_name = schema_->children[index]->name;
        return field_name != nullptr && std::string_view(field_name) == name;
    };
    fields_.reserve(required.size());
    for (const ArrowColumnSpec& spec : required) {
        std::int64_t found = -1;
        for (std::int64_t index = 0; index < schema_->n_children; ++index) {
            if (!is_named(index, spec.name)) {
                continue;
            }
            // Arrow allows repeated field names, but then which one holds the data is a
            // guess.
            if (found >= 0) {
                throw std::invalid_argument(column_error(spec.name, "appears more than once"));
            }
            found = index;
        }
        if (found < 0) {
            throw std::invalid_argument("The Arrow table has no '" + spec.name + "' column.");
        }
        const ArrowSchema& field = *schema_->children[found];
        const bool is_list = !spec.value_format.empty();
        require_field(field, spec.format, is_list ? 1 : 0, spec.name);
        if (is_list) {
            require_field(*field.children[0], spec.value_format, 0, spec.name);
        }
        fields_.emplace_back(spec.name, found);
    }
}

ArrowColumn ArrowColumns::Find(const ArrowArray& batch, std::string_view name) const {
    for (const auto& [field_name, index] : fields_) {
        if (field_name != name) {
            continue;
        }
        // ArrowStreamReader::Next has checked that the batch has one child per field.
        const ArrowSchema* field = schema_->children[index];
        const ArrowArray* array = batch.children[index];
        require_extent(*array, name);
        if (array->length < batch.offset + batch.length) {
            throw std::invalid_argument(column_error(name, "is shorter than its record batch"));
        }
        // The column's checked length bounds the batch's rows, so this cannot overflow
        // once the sum of the two offsets fits.
        return ArrowColumn{std::string(name), field, array,
                           checked_add(batch.offset, array->offset, name), batch.length};
    }
    throw std::logic_error("Arrow column '" + std::string(name) +
                           "' was not among the columns checked against the schema.");
}

const std::uint64_t* arrow_uint64_values(const ArrowColumn& column) {
    require_layout(*column.array, 2, 0, column.name);
    const auto* values =
        static_cast<const std::uint64_t*>(required_buffer(*column.array, 1, column.name, "data"));
    require_no_nulls(*column.array, column.offset, column.length, column.name);
    if (column.length == 0) {
        return nullptr;
    }
    return values + column.offset;
}

bool ArrowValidity::IsValid(std::int64_t index) const {
    return bitmap == nullptr || bit_set(bitmap, offset + index);
}

bool ArrowNullableValues::Bit(std::int64_t index) const { return bit_set(data, offset + index); }

ArrowNullableValues arrow_nullable_values(const ArrowColumn& column) {
    require_layout(*column.array, 2, 0, column.name);
    ArrowNullableValues values;
    values.data = required_buffer(*column.array, 1, column.name, "data");
    values.offset = column.offset;
    values.validity = validity_of(*column.array, column.offset);
    return values;
}

std::string_view ArrowLargeStrings::Value(std::int64_t row) const {
    const auto begin = static_cast<std::size_t>(offsets[row]);
    const auto end = static_cast<std::size_t>(offsets[row + 1]);
    return {data + begin, end - begin};
}

ArrowLargeStrings arrow_large_strings(const ArrowColumn& column, ArrowValidity* validity) {
    require_layout(*column.array, 3, 0, column.name);
    const auto* offsets =
        static_cast<const std::int64_t*>(required_buffer(*column.array, 1, column.name, "offsets"));
    if (validity != nullptr) {
        *validity = validity_of(*column.array, column.offset);
    } else {
        require_no_nulls(*column.array, column.offset, column.length, column.name);
    }
    ArrowLargeStrings strings;
    if (column.length == 0) {
        return strings;
    }
    strings.offsets = offsets + column.offset;
    // Character data may be null whenever it is zero bytes long, as when every string
    // is empty. Its length is not in the interface, so the offsets bound nothing more.
    strings.data = static_cast<const char*>(column.array->buffers[2]);
    check_offsets(strings.offsets, column.length, std::numeric_limits<std::int64_t>::max(),
                  column.name);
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

ArrowListValues arrow_large_list(const ArrowColumn& column, std::size_t value_size,
                                 ArrowValidity* value_validity) {
    const ArrowArray& child = list_child(column, 2);
    const auto* offsets =
        static_cast<const std::int64_t*>(required_buffer(*column.array, 1, column.name, "offsets"));
    const auto* values =
        static_cast<const unsigned char*>(required_buffer(child, 1, column.name, "value data"));
    require_no_nulls(*column.array, column.offset, column.length, column.name);
    ArrowListValues list;
    if (column.length == 0) {
        return list;
    }
    list.offsets = offsets + column.offset;
    check_offsets(list.offsets, column.length, child.length, column.name);
    // The offsets lie within the child, whose offset and length were checked to fit.
    const std::int64_t first = list.offsets[0];
    const std::int64_t count = list.offsets[column.length] - first;
    if (value_validity != nullptr) {
        *value_validity = validity_of(child, child.offset);
    } else {
        require_no_nulls(child, child.offset + first, count, column.name);
    }
    list.values =
        values != nullptr ? values + static_cast<std::size_t>(child.offset) * value_size : nullptr;
    return list;
}

ArrowListValues arrow_fixed_size_list(const ArrowColumn& column, std::size_t value_size,
                                      std::int64_t list_size) {
    // A fixed-size list has no offsets: the validity bitmap is its only buffer.
    const ArrowArray& child = list_child(column, 1);
    const auto* values =
        static_cast<const unsigned char*>(required_buffer(child, 1, column.name, "value data"));
    require_no_nulls(*column.array, column.offset, column.length, column.name);
    ArrowListValues list;
    list.list_size = list_size;
    if (column.length == 0 || list_size == 0) {
        return list;
    }
    // List slot i holds child values [i * list_size, (i + 1) * list_size).
    const std::int64_t first = checked_multiply(column.offset, list_size, column.name);
    const std::int64_t count = checked_multiply(column.length, list_size, column.name);
    if (child.length < checked_add(first, count, column.name)) {
        throw std::invalid_argument(column_error(column.name, "has too few values"));
    }
    require_no_nulls(child, child.offset + first, count, column.name);
    list.values = values + static_cast<std::size_t>(child.offset + first) * value_size;
    return list;
}

ArrowIdentity read_arrow_identity(const ArrowColumns& columns, const ArrowArray& batch) {
    ArrowIdentity identity;
    identity.record_indices = arrow_uint64_values(columns.Find(batch, "record_index"));
    identity.titles = arrow_large_strings(columns.Find(batch, "title"));
    return identity;
}

} // namespace vallis::chem::detail
