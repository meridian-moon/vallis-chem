/// \file table_arrow.cpp
/// \brief The Arrow C++ code behind read_table and write_table.
///
/// Builds in vallis_chem_arrow_objects with hidden visibility (see
/// table_internal.h); Arrow objects stay inside this file, and only C stream
/// structs and standard exceptions leave it.

#include <arrow/c/bridge.h>
#include <arrow/io/file.h>
#include <arrow/ipc/reader.h>
#include <arrow/ipc/writer.h>
#include <arrow/record_batch.h>
#include <arrow/util/compression.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/properties.h>

#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

#include "table_internal.h"

namespace vallis::chem::io::detail {

namespace {

void check(const arrow::Status& status, const std::string& what, const std::string& path) {
    if (!status.ok()) {
        throw std::runtime_error("MolIO: cannot " + what + " '" + path + "': " + status.ToString());
    }
}

template <typename T>
T unwrap(arrow::Result<T> result, const std::string& what, const std::string& path) {
    check(result.status(), what, path);
    return std::move(result).ValueUnsafe();
}

/// Import a valid C stream as an Arrow reader. Arrow moves the struct into the
/// reader (leaving its release null), so the reader owns the producer's stream
/// from here on and releases it when it is destroyed, on any path. Should an
/// import fail without moving it, the caller's ArrowStream still owns it.
std::shared_ptr<arrow::RecordBatchReader> import_stream(ArrowArrayStream* stream,
                                                        const std::string& path) {
    return unwrap(arrow::ImportRecordBatchReader(stream), "write", path);
}

/// Remove the temporary file a failed write left behind. The failure itself
/// is already being reported, so errors here are ignored. The file is closed
/// first because Windows cannot remove an open file.
void discard_partial(arrow::io::OutputStream& output, const std::string& file) noexcept {
    // This runs inside catch blocks that rethrow the original failure, so an
    // exception escaping here would call std::terminate instead. Building the
    // filesystem::path can throw bad_alloc and Close() is not noexcept; at
    // worst the partial file stays behind, which beats losing the real error.
    try {
        (void)output.Close();
        std::error_code ignored;
        std::filesystem::remove(std::filesystem::path(file), ignored);
    } catch (...) { // NOLINT(bugprone-empty-catch): swallowing is the point, see above
    }
}

/// Write every batch of `reader` with `write`, then `close` the writer, and
/// remove the partial `file` when anything fails, so a failed write leaves no
/// truncated table behind. Messages name the table's final `path`.
template <typename Write, typename Close>
void write_batches(arrow::RecordBatchReader& reader, arrow::io::OutputStream& output,
                   const std::string& path, const std::string& file, Write write, Close close) {
    try {
        while (true) {
            std::shared_ptr<arrow::RecordBatch> batch;
            check(reader.ReadNext(&batch), "write", path);
            if (!batch) {
                break;
            }
            check(write(*batch), "write", path);
        }
        check(close(), "write", path);
        check(output.Close(), "write", path);
    } catch (...) {
        discard_partial(output, file);
        throw;
    }
}

arrow::Compression::type parquet_codec(Compression compression) {
    switch (compression) {
        case Compression::NONE:
            return arrow::Compression::UNCOMPRESSED;
        case Compression::ZSTD:
            return arrow::Compression::ZSTD;
        case Compression::LZ4:
            // Parquet's LZ4_RAW codec, which every current reader understands.
            return arrow::Compression::LZ4;
        case Compression::SNAPPY:
            return arrow::Compression::SNAPPY;
    }
    throw std::invalid_argument("MolIO: unknown table compression");
}

/// Keeps the Parquet FileReader alive for as long as its batch reader: the
/// batch reader reads row groups through it, and the exported C stream may
/// outlive read_parquet by any amount of time.
class ParquetFileBatchReader final : public arrow::RecordBatchReader {
public:
    ParquetFileBatchReader(std::unique_ptr<parquet::arrow::FileReader> file,
                           std::unique_ptr<arrow::RecordBatchReader> batches)
        : file_(std::move(file)), batches_(std::move(batches)) {}

    std::shared_ptr<arrow::Schema> schema() const override { return batches_->schema(); }

    arrow::Status ReadNext(std::shared_ptr<arrow::RecordBatch>* batch) override {
        return batches_->ReadNext(batch);
    }

    arrow::Status Close() override { return batches_->Close(); }

private:
    // Declared first so it is destroyed after the batch reader that uses it.
    std::unique_ptr<parquet::arrow::FileReader> file_;
    std::unique_ptr<arrow::RecordBatchReader> batches_;
};

/// Streams an IPC file's record batches in order, one at a time.
class IpcFileBatchReader final : public arrow::RecordBatchReader {
public:
    explicit IpcFileBatchReader(std::shared_ptr<arrow::ipc::RecordBatchFileReader> file)
        : file_(std::move(file)) {}

    std::shared_ptr<arrow::Schema> schema() const override { return file_->schema(); }

    arrow::Status ReadNext(std::shared_ptr<arrow::RecordBatch>* batch) override {
        if (next_ >= file_->num_record_batches()) {
            batch->reset();
            return arrow::Status::OK();
        }
        ARROW_ASSIGN_OR_RAISE(*batch, file_->ReadRecordBatch(next_));
        ++next_;
        return arrow::Status::OK();
    }

private:
    std::shared_ptr<arrow::ipc::RecordBatchFileReader> file_;
    int next_ = 0;
};

} // namespace

void write_parquet(const std::string& path, const std::string& output_file,
                   ArrowArrayStream* stream, const TableOptions& options) {
    auto reader = import_stream(stream, path);
    auto output = unwrap(arrow::io::FileOutputStream::Open(output_file), "write", path);

    parquet::WriterProperties::Builder properties;
    properties.compression(parquet_codec(options.compression));
    properties.max_row_group_length(options.parquet_row_group_size);
    // Storing the Arrow schema keeps types Parquet has no exact match for
    // (large_string, for one) and restores them on read.
    parquet::ArrowWriterProperties::Builder arrow_properties;
    arrow_properties.store_schema();

    std::unique_ptr<parquet::arrow::FileWriter> writer;
    try {
        writer = unwrap(
            parquet::arrow::FileWriter::Open(*reader->schema(), arrow::default_memory_pool(),
                                             output, properties.build(), arrow_properties.build()),
            "write", path);
    } catch (...) {
        discard_partial(*output, output_file);
        throw;
    }
    write_batches(
        *reader, *output, path, output_file,
        [&writer](const arrow::RecordBatch& batch) { return writer->WriteRecordBatch(batch); },
        [&writer] { return writer->Close(); });
}

void write_ipc(const std::string& path, const std::string& output_file, ArrowArrayStream* stream,
               const TableOptions& options) {
    arrow::ipc::IpcWriteOptions write_options = arrow::ipc::IpcWriteOptions::Defaults();
    switch (options.compression) {
        case Compression::NONE:
            break;
        case Compression::ZSTD:
            write_options.codec =
                unwrap(arrow::util::Codec::Create(arrow::Compression::ZSTD), "write", path);
            break;
        case Compression::LZ4:
            write_options.codec =
                unwrap(arrow::util::Codec::Create(arrow::Compression::LZ4_FRAME), "write", path);
            break;
        case Compression::SNAPPY:
            // table.cpp refuses SNAPPY for IPC before calling here.
            throw std::invalid_argument("MolIO: Arrow IPC files do not support SNAPPY");
    }

    auto reader = import_stream(stream, path);
    auto output = unwrap(arrow::io::FileOutputStream::Open(output_file), "write", path);
    std::shared_ptr<arrow::ipc::RecordBatchWriter> writer;
    try {
        writer = unwrap(arrow::ipc::MakeFileWriter(output, reader->schema(), write_options),
                        "write", path);
    } catch (...) {
        discard_partial(*output, output_file);
        throw;
    }
    write_batches(
        *reader, *output, path, output_file,
        [&writer](const arrow::RecordBatch& batch) { return writer->WriteRecordBatch(batch); },
        [&writer] { return writer->Close(); });
}

void read_parquet(const std::string& path, ArrowArrayStream* out) {
    auto input = unwrap(arrow::io::ReadableFile::Open(path), "read", path);
    parquet::arrow::FileReaderBuilder builder;
    check(builder.Open(input), "read", path);
    auto file = unwrap(builder.Build(), "read", path);
    auto batches = unwrap(file->GetRecordBatchReader(), "read", path);
    auto reader = std::make_shared<ParquetFileBatchReader>(std::move(file), std::move(batches));
    check(arrow::ExportRecordBatchReader(std::move(reader), out), "read", path);
}

void read_ipc(const std::string& path, ArrowArrayStream* out) {
    auto input = unwrap(arrow::io::ReadableFile::Open(path), "read", path);
    auto file = unwrap(arrow::ipc::RecordBatchFileReader::Open(input), "read", path);
    auto reader = std::make_shared<IpcFileBatchReader>(std::move(file));
    check(arrow::ExportRecordBatchReader(std::move(reader), out), "read", path);
}

} // namespace vallis::chem::io::detail
