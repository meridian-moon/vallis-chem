/// \file arrow.cpp
/// \brief Arrow export and import of the fingerprint batch types.
///
/// The export shares the batches' copy-on-write storage (see arrow_export.h); the
/// import copies each row through the batch's own Append, so every row is validated as
/// an appended fingerprint is.

#include "arrow_export.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/count_batch64.h"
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
void require_utf8(const std::string& value, const char* field) {
    chem::detail::require_arrow_utf8(value, std::string("fingerprint spec field '") + field + "'");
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

constexpr const char* UINT32_FORMAT = "I";
constexpr const char* UINT64_FORMAT = "L";

/// A \c large_list column over \p values, with the batch's row offsets. \p format is the
/// Arrow format of \p T.
template <typename T>
ArrowExportNode list_column(const char* name, const char* format, std::int64_t rows,
                            const std::vector<std::uint64_t>& row_offsets,
                            const std::vector<T>& values) {
    // The uint64 offsets serve as Arrow's int64 offsets as they are: an offset never
    // exceeds the number of values, which a vector bounds far below 2^63.
    ArrowExportNode child;
    child.name = "item";
    child.format = format;
    child.length = static_cast<std::int64_t>(values.size());
    child.buffers = {nullptr, chem::detail::non_null_buffer(values.data())};
    ArrowExportNode column;
    column.name = name;
    column.format = "+L";
    column.length = rows;
    column.buffers = {nullptr, chem::detail::non_null_buffer(row_offsets.data())};
    column.children.push_back(std::move(child));
    return column;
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

template <typename T>
std::vector<T> list_row(const chem::detail::ArrowListValues& list, std::int64_t row) {
    const auto* values = static_cast<const T*>(list.values);
    if (values == nullptr) {
        return {};
    }
    return std::vector<T>(values + list.Begin(row), values + list.End(row));
}

/// Read a count batch whose \c indices are \p Index values, of Arrow format
/// \p index_format, and whose \c counts are uint32.
template <typename BatchType, typename FingerprintType, typename Index>
BatchType count_batch_from_arrow(io::ArrowStream&& stream, const char* index_format) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const fingerprint::Spec spec = read_spec(reader);
    BatchType batch(spec);
    const chem::detail::ArrowColumns columns(
        reader, {{"indices", "+L", index_format}, {"counts", "+L", UINT32_FORMAT}});
    chem::detail::read_arrow_batches(
        reader, columns,
        [&](const ArrowArray& array, const chem::detail::ArrowIdentity& identity,
            std::uint64_t rows_before) {
            const auto indices =
                chem::detail::arrow_large_list(columns.Find(array, "indices"), sizeof(Index));
            const auto counts = chem::detail::arrow_large_list(columns.Find(array, "counts"),
                                                               sizeof(std::uint32_t));
            for (std::int64_t row = 0; row < array.length; ++row) {
                chem::detail::append_arrow_row(rows_before + static_cast<std::uint64_t>(row), [&] {
                    batch.Append(FingerprintType(spec, list_row<Index>(indices, row),
                                                 list_row<std::uint32_t>(counts, row)),
                                 identity.titles.Value(row), identity.record_indices[row]);
                });
            }
        });
    return batch;
}

} // namespace

io::ArrowStream Batch::ToArrow() const {
    const Storage& storage = Data();
    const auto rows = static_cast<std::int64_t>(Size());
    const auto words = static_cast<std::int64_t>(words_per_fingerprint_);
    std::vector<ArrowExportNode> columns = chem::detail::arrow_identity_columns(Identity(), rows);
    ArrowExportNode values;
    values.name = "item";
    values.format = "L";
    values.length = static_cast<std::int64_t>(storage.words.size());
    values.buffers = {nullptr, chem::detail::non_null_buffer(storage.words.data())};
    ArrowExportNode fingerprints;
    fingerprints.name = "fingerprint";
    fingerprints.format = "+w:" + std::to_string(words);
    fingerprints.length = rows;
    fingerprints.buffers = {nullptr};
    fingerprints.children.push_back(std::move(values));
    columns.push_back(std::move(fingerprints));
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

Batch Batch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const fingerprint::Spec spec = read_spec(reader);
    Batch batch(spec);
    const auto words = static_cast<std::int64_t>(batch.words_per_fingerprint_);
    const chem::detail::ArrowColumns columns(reader,
                                             {{"fingerprint", "+w:" + std::to_string(words), "L"}});
    chem::detail::read_arrow_batches(
        reader, columns,
        [&](const ArrowArray& array, const chem::detail::ArrowIdentity& identity,
            std::uint64_t rows_before) {
            const auto list = chem::detail::arrow_fixed_size_list(
                columns.Find(array, "fingerprint"), sizeof(std::uint64_t), words);
            for (std::int64_t row = 0; row < array.length; ++row) {
                chem::detail::append_arrow_row(rows_before + static_cast<std::uint64_t>(row), [&] {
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
    std::vector<ArrowExportNode> columns = chem::detail::arrow_identity_columns(Identity(), rows);
    columns.push_back(
        list_column("indices", UINT32_FORMAT, rows, storage.row_offsets, storage.indices));
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

SparseBatch SparseBatch::FromArrow(io::ArrowStream&& stream) {
    chem::detail::ArrowStreamReader reader(std::move(stream));
    const fingerprint::Spec spec = read_spec(reader);
    SparseBatch batch(spec);
    const chem::detail::ArrowColumns columns(reader, {{"indices", "+L", "I"}});
    chem::detail::read_arrow_batches(
        reader, columns,
        [&](const ArrowArray& array, const chem::detail::ArrowIdentity& identity,
            std::uint64_t rows_before) {
            const auto indices = chem::detail::arrow_large_list(columns.Find(array, "indices"),
                                                                sizeof(std::uint32_t));
            for (std::int64_t row = 0; row < array.length; ++row) {
                chem::detail::append_arrow_row(rows_before + static_cast<std::uint64_t>(row), [&] {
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
    std::vector<ArrowExportNode> columns = chem::detail::arrow_identity_columns(Identity(), rows);
    columns.push_back(
        list_column("indices", UINT32_FORMAT, rows, storage.row_offsets, storage.indices));
    columns.push_back(
        list_column("counts", UINT32_FORMAT, rows, storage.row_offsets, storage.counts));
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

CountBatch CountBatch::FromArrow(io::ArrowStream&& stream) {
    return count_batch_from_arrow<CountBatch, CountFingerprint, std::uint32_t>(std::move(stream),
                                                                               UINT32_FORMAT);
}

io::ArrowStream CountBatch64::ToArrow() const {
    const Storage& storage = Data();
    const auto rows = static_cast<std::int64_t>(Size());
    std::vector<ArrowExportNode> columns = chem::detail::arrow_identity_columns(Identity(), rows);
    columns.push_back(
        list_column("indices", UINT64_FORMAT, rows, storage.row_offsets, storage.indices));
    columns.push_back(
        list_column("counts", UINT32_FORMAT, rows, storage.row_offsets, storage.counts));
    return chem::detail::export_arrow_stream(std::move(columns), rows, table_metadata(spec_),
                                             {storage_, identity_});
}

CountBatch64 CountBatch64::FromArrow(io::ArrowStream&& stream) {
    return count_batch_from_arrow<CountBatch64, CountFingerprint64, std::uint64_t>(
        std::move(stream), UINT64_FORMAT);
}

} // namespace vallis::chem::fingerprint
