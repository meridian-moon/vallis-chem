// Probe for a private static Arrow beside another Arrow in the same process.
//
// Exports two C functions and nothing else: one hands a three-row table to
// the caller through the Arrow C Stream Interface, the other writes the table
// as Parquet and as an Arrow IPC file and reads both back. The tests load this
// library into a Python process that already holds pyarrow's libarrow.

// The vendored C Data Interface header comes first: Arrow's own copy, pulled
// in by arrow/c/bridge.h below, must coexist with it through the shared
// include guards, as it will in vallis-chem.
#include "vallis/chem/io/detail/arrow_abi.h"

#include <exception>
#include <memory>
#include <string>
#include <utility>

#include <arrow/api.h>
#include <arrow/c/bridge.h>
#include <arrow/io/file.h>
#include <arrow/ipc/reader.h>
#include <arrow/ipc/writer.h>
#include <arrow/util/compression.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/properties.h>

#define VALLIS_PROBE_EXPORT extern "C" __attribute__((visibility("default")))

namespace {

constexpr int PROBE_OK = 0;
constexpr int PROBE_MISMATCH = 1;
constexpr int PROBE_ARROW_ERROR = 2;
constexpr int PROBE_EXCEPTION = 3;

arrow::Result<std::shared_ptr<arrow::RecordBatch>> make_batch() {
    arrow::UInt64Builder index_builder;
    ARROW_RETURN_NOT_OK(index_builder.AppendValues({0, 1, 2}));
    arrow::LargeStringBuilder title_builder;
    ARROW_RETURN_NOT_OK(title_builder.AppendValues({"a", "b", ""}));
    arrow::DoubleBuilder value_builder;
    ARROW_RETURN_NOT_OK(value_builder.Append(1.5));
    ARROW_RETURN_NOT_OK(value_builder.AppendNull());
    ARROW_RETURN_NOT_OK(value_builder.Append(3.5));

    ARROW_ASSIGN_OR_RAISE(auto record_index, index_builder.Finish());
    ARROW_ASSIGN_OR_RAISE(auto title, title_builder.Finish());
    ARROW_ASSIGN_OR_RAISE(auto value, value_builder.Finish());

    auto schema = arrow::schema({
        arrow::field("record_index", arrow::uint64(), /*nullable=*/false),
        arrow::field("title", arrow::large_utf8()),
        arrow::field("value", arrow::float64()),
    });
    return arrow::RecordBatch::Make(std::move(schema), 3, {record_index, title, value});
}

arrow::Status make_stream(struct ArrowArrayStream* out) {
    ARROW_ASSIGN_OR_RAISE(auto batch, make_batch());
    ARROW_ASSIGN_OR_RAISE(auto reader, arrow::RecordBatchReader::Make({batch}, batch->schema()));
    return arrow::ExportRecordBatchReader(std::move(reader), out);
}

// Parquet with zstd and IPC with lz4 exercise two of the bundled codecs.
// Parquet has no large_string type, so the Arrow schema is stored in the file
// for readers to restore `title` as large_string rather than string.
arrow::Status write_parquet(const arrow::Table& table, const std::string& path) {
    ARROW_ASSIGN_OR_RAISE(auto sink, arrow::io::FileOutputStream::Open(path));
    auto properties =
        parquet::WriterProperties::Builder().compression(parquet::Compression::ZSTD)->build();
    auto arrow_properties = parquet::ArrowWriterProperties::Builder().store_schema()->build();
    ARROW_RETURN_NOT_OK(parquet::arrow::WriteTable(table, arrow::default_memory_pool(), sink,
                                                   /*chunk_size=*/1024, properties,
                                                   arrow_properties));
    return sink->Close();
}

arrow::Result<std::shared_ptr<arrow::Table>> read_parquet(const std::string& path) {
    ARROW_ASSIGN_OR_RAISE(auto source, arrow::io::ReadableFile::Open(path));
    ARROW_ASSIGN_OR_RAISE(auto reader,
                          parquet::arrow::OpenFile(source, arrow::default_memory_pool()));
    return reader->ReadTable();
}

arrow::Status write_ipc(const arrow::Table& table, const std::string& path) {
    ARROW_ASSIGN_OR_RAISE(auto sink, arrow::io::FileOutputStream::Open(path));
    auto options = arrow::ipc::IpcWriteOptions::Defaults();
    ARROW_ASSIGN_OR_RAISE(options.codec, arrow::util::Codec::Create(arrow::Compression::LZ4_FRAME));
    ARROW_ASSIGN_OR_RAISE(auto writer, arrow::ipc::MakeFileWriter(sink, table.schema(), options));
    ARROW_RETURN_NOT_OK(writer->WriteTable(table));
    ARROW_RETURN_NOT_OK(writer->Close());
    return sink->Close();
}

arrow::Result<std::shared_ptr<arrow::Table>> read_ipc(const std::string& path) {
    ARROW_ASSIGN_OR_RAISE(auto source, arrow::io::ReadableFile::Open(path));
    ARROW_ASSIGN_OR_RAISE(auto reader, arrow::ipc::RecordBatchFileReader::Open(source));
    return reader->ToTable();
}

arrow::Result<bool> roundtrip(const std::string& base) {
    ARROW_ASSIGN_OR_RAISE(auto batch, make_batch());
    ARROW_ASSIGN_OR_RAISE(auto table, arrow::Table::FromRecordBatches({batch}));

    const std::string parquet_path = base + ".parquet";
    const std::string ipc_path = base + ".arrow";
    ARROW_RETURN_NOT_OK(write_parquet(*table, parquet_path));
    ARROW_RETURN_NOT_OK(write_ipc(*table, ipc_path));

    ARROW_ASSIGN_OR_RAISE(auto from_parquet, read_parquet(parquet_path));
    ARROW_ASSIGN_OR_RAISE(auto from_ipc, read_ipc(ipc_path));
    return from_parquet->Equals(*table) && from_ipc->Equals(*table);
}

} // namespace

// Fills `out` with a stream of one batch of three rows: record_index 0..2,
// title "a", "b", "" and value 1.5, null, 3.5. Returns 0 on success.
VALLIS_PROBE_EXPORT int vallis_probe_make_stream(struct ArrowArrayStream* out) {
    try {
        return make_stream(out).ok() ? PROBE_OK : PROBE_ARROW_ERROR;
    } catch (const std::exception&) {
        return PROBE_EXCEPTION;
    }
}

// Writes `<path>.parquet` and `<path>.arrow`, reads both back and compares
// them with the table they were written from. Returns 0 when both match.
VALLIS_PROBE_EXPORT int vallis_probe_roundtrip(const char* path) {
    try {
        auto result = roundtrip(path);
        if (!result.ok()) {
            return PROBE_ARROW_ERROR;
        }
        return *result ? PROBE_OK : PROBE_MISMATCH;
    } catch (const std::exception&) {
        return PROBE_EXCEPTION;
    }
}
