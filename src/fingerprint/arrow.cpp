/// \file arrow.cpp
/// \brief Arrow export and import of the three fingerprint batch types.
///
/// The export shares the batches' copy-on-write storage (see arrow_export.h); the
/// import copies each row through the batch's own Append, so every row is validated as
/// an appended fingerprint is.

#include "arrow_export.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/sparse_batch.h"

#include <nlohmann/json.hpp>

#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint {
namespace {

using chem::detail::ArrowExportNode;

constexpr const char* FORMAT_VERSION_KEY = "vallis.format_version";
constexpr const char* FORMAT_VERSION = "1";
constexpr const char* SPEC_KEY = "vallis.fingerprint_spec_json";

/// Throw std::invalid_argument naming \p field when \p value is not valid UTF-8.
///
/// JSON text is UTF-8, and any lossy or custom encoding would break the promise that
/// FromArrow returns the spec ToArrow was given, so such a spec is refused instead.
void require_utf8(const std::string& value, const char* field) {
    try {
        // nlohmann's strict serialization validates UTF-8, overlong forms included.
        (void)nlohmann::json(value).dump();
    } catch (const nlohmann::json::type_error&) {
        throw std::invalid_argument(std::string("fingerprint spec field '") + field +
                                    "' is not valid UTF-8, so it cannot be exported to Arrow");
    }
}

std::string spec_to_json(const fingerprint::Spec& spec) {
    require_utf8(spec.source_name, "source_name");
    require_utf8(spec.source_type, "source_type");
    require_utf8(spec.source_version, "source_version");
    require_utf8(spec.parameters, "parameters");
    const nlohmann::ordered_json json = {
        {"size_bits", spec.size_bits},
        {"value_type", spec.value_type == ValueType::BINARY ? "binary" : "counted"},
        {"source_name", spec.source_name},
        {"source_type", spec.source_type},
        {"source_version", spec.source_version},
        {"parameters", spec.parameters},
        {"has_source_type_id", spec.has_source_type_id},
        {"source_type_id", spec.source_type_id},
    };
    return json.dump();
}

std::string spec_string(const nlohmann::json& json, const char* key) {
    const auto found = json.find(key);
    if (found == json.end()) {
        return {};
    }
    if (!found->is_string()) {
        throw std::invalid_argument(std::string("vallis.fingerprint_spec_json field '") + key +
                                    "' is not a string");
    }
    return found->get<std::string>();
}

std::uint64_t spec_unsigned(const nlohmann::json& json, const char* key, std::uint64_t maximum) {
    const auto& value = json.at(key);
    if (!value.is_number_unsigned() &&
        !(value.is_number_integer() && value.get<std::int64_t>() >= 0)) {
        throw std::invalid_argument(std::string("vallis.fingerprint_spec_json field '") + key +
                                    "' is not a non-negative integer");
    }
    const auto number = value.get<std::uint64_t>();
    if (number > maximum) {
        throw std::invalid_argument(std::string("vallis.fingerprint_spec_json field '") + key +
                                    "' is out of range");
    }
    return number;
}

fingerprint::Spec spec_from_json(const std::string& text) {
    nlohmann::json json;
    try {
        json = nlohmann::json::parse(text);
    } catch (const nlohmann::json::exception& error) {
        throw std::invalid_argument(
            std::string("vallis.fingerprint_spec_json is not valid JSON: ") + error.what());
    }
    if (!json.is_object()) {
        throw std::invalid_argument("vallis.fingerprint_spec_json is not a JSON object");
    }
    try {
        fingerprint::Spec spec;
        spec.size_bits =
            spec_unsigned(json, "size_bits", std::numeric_limits<std::uint64_t>::max());
        const std::string value_type = spec_string(json, "value_type");
        if (value_type == "binary") {
            spec.value_type = ValueType::BINARY;
        } else if (value_type == "counted") {
            spec.value_type = ValueType::COUNTED;
        } else {
            throw std::invalid_argument("vallis.fingerprint_spec_json value_type '" + value_type +
                                        "' is neither 'binary' nor 'counted'");
        }
        spec.source_name = spec_string(json, "source_name");
        spec.source_type = spec_string(json, "source_type");
        spec.source_version = spec_string(json, "source_version");
        spec.parameters = spec_string(json, "parameters");
        if (json.contains("has_source_type_id")) {
            const auto& has_id = json.at("has_source_type_id");
            if (!has_id.is_boolean()) {
                throw std::invalid_argument(
                    "vallis.fingerprint_spec_json field 'has_source_type_id' is not a boolean");
            }
            spec.has_source_type_id = has_id.get<bool>();
        }
        if (json.contains("source_type_id")) {
            spec.source_type_id = static_cast<std::uint32_t>(
                spec_unsigned(json, "source_type_id", std::numeric_limits<std::uint32_t>::max()));
        }
        return spec;
    } catch (const nlohmann::json::exception& error) {
        throw std::invalid_argument(
            std::string("vallis.fingerprint_spec_json does not describe a fingerprint spec: ") +
            error.what());
    }
}

std::string table_metadata(const fingerprint::Spec& spec) {
    return chem::detail::encode_arrow_metadata(
        {{FORMAT_VERSION_KEY, FORMAT_VERSION}, {SPEC_KEY, spec_to_json(spec)}});
}

/// The record_index and title columns, which every batch type exports first.
std::vector<ArrowExportNode> identity_columns(const chem::detail::IdentityColumns& identity,
                                              std::int64_t rows) {
    std::vector<ArrowExportNode> columns;
    columns.push_back({"record_index",
                       "L",
                       rows,
                       {nullptr, chem::detail::non_null_buffer(identity.record_indices.data())},
                       {}});
    columns.push_back({"title",
                       "U",
                       rows,
                       {nullptr, chem::detail::non_null_buffer(identity.title_offsets.data()),
                        chem::detail::non_null_buffer(identity.title_data.data())},
                       {}});
    return columns;
}

/// A \c large_list<uint32> column over \p values, with the batch's row offsets.
ArrowExportNode uint32_list_column(const char* name, std::int64_t rows,
                                   const std::vector<std::uint64_t>& row_offsets,
                                   const std::vector<std::uint32_t>& values) {
    // The uint64 offsets serve as Arrow's int64 offsets as they are: an offset never
    // exceeds the number of values, which a vector bounds far below 2^63.
    ArrowExportNode child{"item",
                          "I",
                          static_cast<std::int64_t>(values.size()),
                          {nullptr, chem::detail::non_null_buffer(values.data())},
                          {}};
    return {name,
            "+L",
            rows,
            {nullptr, chem::detail::non_null_buffer(row_offsets.data())},
            {std::move(child)}};
}

/// The spec in a stream's metadata, after checking the format version.
fingerprint::Spec read_spec(const chem::detail::ArrowStreamReader& reader) {
    const auto& metadata = reader.Metadata();
    const auto spec = metadata.find(SPEC_KEY);
    if (spec == metadata.end()) {
        throw std::invalid_argument("missing vallis.fingerprint_spec_json metadata");
    }
    const auto version = metadata.find(FORMAT_VERSION_KEY);
    if (version == metadata.end()) {
        throw std::invalid_argument("missing vallis.format_version metadata");
    }
    if (version->second != FORMAT_VERSION) {
        throw std::invalid_argument("unsupported vallis.format_version '" + version->second +
                                    "'; this build reads version " + FORMAT_VERSION);
    }
    return spec_from_json(spec->second);
}

/// One record batch's identity columns.
struct BatchIdentity {
    const std::uint64_t* record_indices = nullptr;
    chem::detail::ArrowLargeStrings titles;
};

/// Call \p append_rows for every record batch of \p reader with the batch, its identity
/// columns and the number of rows before it.
///
/// An exception from a row becomes std::invalid_argument naming the row, since it comes
/// from bad data, not from the batch.
template <typename AppendRows>
void read_batches(chem::detail::ArrowStreamReader& reader, AppendRows&& append_rows) {
    chem::detail::ArrowArrayHolder holder;
    std::uint64_t rows_before = 0;
    while (reader.Next(holder)) {
        const ArrowArray& array = holder.array;
        BatchIdentity identity;
        identity.record_indices = chem::detail::arrow_uint64_values(
            chem::detail::find_arrow_column(reader.Schema(), array, "record_index"));
        identity.titles = chem::detail::arrow_large_strings(
            chem::detail::find_arrow_column(reader.Schema(), array, "title"));
        append_rows(array, identity, rows_before);
        rows_before += static_cast<std::uint64_t>(array.length);
    }
}

/// Run \p append for row \p row_number, naming the row in any error.
template <typename Append>
void append_row(std::uint64_t row_number, Append&& append) {
    try {
        append();
    } catch (const std::bad_alloc&) {
        throw;
    } catch (const std::exception& error) {
        throw std::invalid_argument("Arrow row " + std::to_string(row_number) + ": " +
                                    error.what());
    }
}

template <typename T>
std::vector<T> list_row(const chem::detail::ArrowListValues& list, std::int64_t row) {
    const auto* values = static_cast<const T*>(list.values);
    if (values == nullptr) {
        return {};
    }
    return std::vector<T>(values + list.Begin(row), values + list.End(row));
}

} // namespace

io::ArrowStream Batch::ToArrow() const {
    const Storage& storage = Data();
    const auto rows = static_cast<std::int64_t>(Size());
    const auto words = static_cast<std::int64_t>(words_per_fingerprint_);
    std::vector<ArrowExportNode> columns = identity_columns(Identity(), rows);
    ArrowExportNode values{"item",
                           "L",
                           static_cast<std::int64_t>(storage.words.size()),
                           {nullptr, chem::detail::non_null_buffer(storage.words.data())},
                           {}};
    columns.push_back(
        {"fingerprint", "+w:" + std::to_string(words), rows, {nullptr}, {std::move(values)}});
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

Batch Batch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const fingerprint::Spec spec = read_spec(reader);
    Batch batch(spec);
    const auto words = static_cast<std::int64_t>(batch.words_per_fingerprint_);
    read_batches(reader, [&](const ArrowArray& array, const BatchIdentity& identity,
                             std::uint64_t rows_before) {
        const auto list = chem::detail::arrow_fixed_size_list(
            chem::detail::find_arrow_column(reader.Schema(), array, "fingerprint"), "L",
            sizeof(std::uint64_t), words);
        for (std::int64_t row = 0; row < array.length; ++row) {
            append_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                std::vector<std::uint64_t> row_words = list_row<std::uint64_t>(list, row);
                const fingerprint::Fingerprint fp(spec, row_words);
                // The constructor clears bits past size_bits; a row that sets them is
                // not one ToArrow wrote.
                if (fp.Words() != row_words) {
                    throw std::invalid_argument("the fingerprint sets bits past its size");
                }
                batch.Append(fp, identity.titles.Value(row), identity.record_indices[row]);
            });
        }
    });
    return batch;
}

io::ArrowStream SparseBatch::ToArrow() const {
    const Storage& storage = Data();
    const auto rows = static_cast<std::int64_t>(Size());
    std::vector<ArrowExportNode> columns = identity_columns(Identity(), rows);
    columns.push_back(uint32_list_column("indices", rows, storage.row_offsets, storage.indices));
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

SparseBatch SparseBatch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const fingerprint::Spec spec = read_spec(reader);
    SparseBatch batch(spec);
    read_batches(reader, [&](const ArrowArray& array, const BatchIdentity& identity,
                             std::uint64_t rows_before) {
        const auto indices = chem::detail::arrow_large_list(
            chem::detail::find_arrow_column(reader.Schema(), array, "indices"), "I",
            sizeof(std::uint32_t));
        for (std::int64_t row = 0; row < array.length; ++row) {
            append_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                batch.Append(SparseFingerprint(spec, list_row<std::uint32_t>(indices, row)),
                             identity.titles.Value(row), identity.record_indices[row]);
            });
        }
    });
    return batch;
}

io::ArrowStream CountBatch::ToArrow() const {
    const Storage& storage = Data();
    const auto rows = static_cast<std::int64_t>(Size());
    std::vector<ArrowExportNode> columns = identity_columns(Identity(), rows);
    columns.push_back(uint32_list_column("indices", rows, storage.row_offsets, storage.indices));
    columns.push_back(uint32_list_column("counts", rows, storage.row_offsets, storage.counts));
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

CountBatch CountBatch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const fingerprint::Spec spec = read_spec(reader);
    CountBatch batch(spec);
    read_batches(reader, [&](const ArrowArray& array, const BatchIdentity& identity,
                             std::uint64_t rows_before) {
        const auto indices = chem::detail::arrow_large_list(
            chem::detail::find_arrow_column(reader.Schema(), array, "indices"), "I",
            sizeof(std::uint32_t));
        const auto counts = chem::detail::arrow_large_list(
            chem::detail::find_arrow_column(reader.Schema(), array, "counts"), "I",
            sizeof(std::uint32_t));
        for (std::int64_t row = 0; row < array.length; ++row) {
            append_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                batch.Append(CountFingerprint(spec, list_row<std::uint32_t>(indices, row),
                                              list_row<std::uint32_t>(counts, row)),
                             identity.titles.Value(row), identity.record_indices[row]);
            });
        }
    });
    return batch;
}

} // namespace vallis::chem::fingerprint
