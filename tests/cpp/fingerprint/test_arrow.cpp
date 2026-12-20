#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/io/arrow_stream.h"

#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

fingerprint::Spec make_spec(std::uint64_t size_bits, ValueType value_type) {
    fingerprint::Spec spec;
    spec.size_bits = size_bits;
    spec.value_type = value_type;
    spec.source_name = "unit-test";
    spec.source_type = "arrow";
    spec.source_version = "1";
    spec.parameters = "radius=2;quoted=\"yes\"";
    spec.has_source_type_id = true;
    spec.source_type_id = 7;
    return spec;
}

Batch dense_batch() {
    const auto spec = make_spec(130, ValueType::BINARY);
    Batch batch(spec);
    Fingerprint a(spec);
    a.SetBit(0);
    a.SetBit(64);
    a.SetBit(129);
    Fingerprint b(spec);
    b.SetBit(3);
    batch.Append(a, "first", 10);
    batch.Append(b, "", 12);
    batch.Append(a, "third title", 13);
    return batch;
}

SparseBatch sparse_batch() {
    const auto spec = make_spec(std::numeric_limits<std::uint64_t>::max(), ValueType::BINARY);
    SparseBatch batch(spec);
    batch.Append(SparseFingerprint(spec, {1u, 7u, 4000000000u}), "a", 0);
    batch.Append(SparseFingerprint(spec, {}), "b", 1);
    batch.Append(SparseFingerprint(spec, {2u}), "c", 5);
    return batch;
}

CountBatch count_batch() {
    const auto spec = make_spec(2048, ValueType::COUNTED);
    CountBatch batch(spec);
    batch.Append(CountFingerprint(spec, {1u, 9u}, {3u, 1u}), "x", 2);
    batch.Append(CountFingerprint(spec, {}, {}), "y", 3);
    batch.Append(CountFingerprint(spec, {2047u}, {65535u}), "z", 4);
    return batch;
}

/// Owns an ArrowSchema and releases it.
struct SchemaHolder {
    ArrowSchema schema{};
    SchemaHolder() = default;
    SchemaHolder(const SchemaHolder&) = delete;
    SchemaHolder& operator=(const SchemaHolder&) = delete;
    SchemaHolder(SchemaHolder&&) = delete;
    SchemaHolder& operator=(SchemaHolder&&) = delete;
    ~SchemaHolder() {
        if (schema.release != nullptr) {
            schema.release(&schema);
        }
    }
};

/// Owns an ArrowArray and releases it.
struct ArrayHolder {
    ArrowArray array{};
    ArrayHolder() = default;
    ArrayHolder(const ArrayHolder&) = delete;
    ArrayHolder& operator=(const ArrayHolder&) = delete;
    ArrayHolder(ArrayHolder&&) = delete;
    ArrayHolder& operator=(ArrayHolder&&) = delete;
    ~ArrayHolder() {
        if (array.release != nullptr) {
            array.release(&array);
        }
    }
};

std::map<std::string, std::string> decode_metadata(const char* metadata) {
    std::map<std::string, std::string> entries;
    if (metadata == nullptr) {
        return entries;
    }
    auto read_int = [&metadata]() {
        std::int32_t value = 0;
        std::memcpy(&value, metadata, sizeof(value));
        metadata += sizeof(value);
        return value;
    };
    const std::int32_t count = read_int();
    for (std::int32_t i = 0; i < count; ++i) {
        const std::int32_t key_length = read_int();
        std::string key(metadata, static_cast<std::size_t>(key_length));
        metadata += key_length;
        const std::int32_t value_length = read_int();
        std::string value(metadata, static_cast<std::size_t>(value_length));
        metadata += value_length;
        entries.emplace(std::move(key), std::move(value));
    }
    return entries;
}

std::string encode_metadata(const std::map<std::string, std::string>& entries) {
    std::string out;
    auto write_int = [&out](std::int32_t value) {
        std::array<char, sizeof(value)> bytes{};
        std::memcpy(bytes.data(), &value, sizeof(value));
        out.append(bytes.data(), bytes.size());
    };
    write_int(static_cast<std::int32_t>(entries.size()));
    for (const auto& [key, value] : entries) {
        write_int(static_cast<std::int32_t>(key.size()));
        out += key;
        write_int(static_cast<std::int32_t>(value.size()));
        out += value;
    }
    return out;
}

/// Forwards to another stream, replacing the schema's metadata (or removing it when
/// \c metadata is nullopt) and optionally renaming one field.
struct RewritingStream {
    io::ArrowStream inner;
    std::optional<std::string> metadata;
    std::string rename_from;
    std::string rename_to;

    static io::ArrowStream Wrap(io::ArrowStream inner, std::optional<std::string> metadata,
                                std::string rename_from = {}, std::string rename_to = {}) {
        auto* self = new RewritingStream{std::move(inner), std::move(metadata),
                                         std::move(rename_from), std::move(rename_to)};
        io::ArrowStream stream;
        ArrowArrayStream* raw = stream.Get();
        raw->get_schema = &GetSchema;
        raw->get_next = &GetNext;
        raw->get_last_error = &GetLastError;
        raw->private_data = self;
        raw->release = &Release;
        return stream;
    }

    static int GetSchema(ArrowArrayStream* stream, ArrowSchema* out) {
        auto* self = static_cast<RewritingStream*>(stream->private_data);
        ArrowArrayStream* raw = self->inner.Get();
        const int status = raw->get_schema(raw, out);
        if (status != 0) {
            return status;
        }
        // The producer releases what it allocated through private_data, so pointing
        // these at strings this wrapper owns is safe while the stream lives.
        out->metadata = self->metadata ? self->metadata->data() : nullptr;
        for (std::int64_t i = 0; i < out->n_children; ++i) {
            if (!self->rename_from.empty() && self->rename_from == out->children[i]->name) {
                out->children[i]->name = self->rename_to.c_str();
            }
        }
        return 0;
    }

    static int GetNext(ArrowArrayStream* stream, ArrowArray* out) {
        auto* self = static_cast<RewritingStream*>(stream->private_data);
        ArrowArrayStream* raw = self->inner.Get();
        return raw->get_next(raw, out);
    }

    static const char* GetLastError(ArrowArrayStream* stream) {
        auto* self = static_cast<RewritingStream*>(stream->private_data);
        ArrowArrayStream* raw = self->inner.Get();
        return raw->get_last_error(raw);
    }

    static void Release(ArrowArrayStream* stream) {
        delete static_cast<RewritingStream*>(stream->private_data);
        stream->release = nullptr;
    }
};

std::map<std::string, std::string> metadata_of(io::ArrowStream& stream) {
    SchemaHolder holder;
    ArrowArrayStream* raw = stream.Get();
    EXPECT_EQ(raw->get_schema(raw, &holder.schema), 0);
    return decode_metadata(holder.schema.metadata);
}

const ArrowArray& child(const ArrowArray& array, std::int64_t index) {
    return *array.children[index];
}

} // namespace

TEST(FingerprintArrow, ExportedStreamStaysValidAfterBatchIsDestroyed) {
    std::optional<Batch> batch = dense_batch();
    const std::vector<std::uint64_t> words = batch->Words();
    io::ArrowStream stream = batch->ToArrow();
    batch.reset();

    ArrowArrayStream* raw = stream.Get();
    SchemaHolder schema;
    ASSERT_EQ(raw->get_schema(raw, &schema.schema), 0);
    EXPECT_STREQ(schema.schema.format, "+s");
    ASSERT_EQ(schema.schema.n_children, 3);
    EXPECT_STREQ(schema.schema.children[0]->name, "record_index");
    EXPECT_STREQ(schema.schema.children[0]->format, "L");
    EXPECT_STREQ(schema.schema.children[1]->name, "title");
    EXPECT_STREQ(schema.schema.children[1]->format, "U");
    EXPECT_STREQ(schema.schema.children[2]->name, "fingerprint");
    EXPECT_STREQ(schema.schema.children[2]->format, "+w:3");
    ASSERT_EQ(schema.schema.children[2]->n_children, 1);
    EXPECT_STREQ(schema.schema.children[2]->children[0]->format, "L");

    ArrayHolder array;
    ASSERT_EQ(raw->get_next(raw, &array.array), 0);
    ASSERT_NE(array.array.release, nullptr);
    EXPECT_EQ(array.array.length, 3);
    ASSERT_EQ(array.array.n_children, 3);

    const auto* record_indices =
        static_cast<const std::uint64_t*>(child(array.array, 0).buffers[1]);
    EXPECT_EQ(record_indices[0], 10u);
    EXPECT_EQ(record_indices[2], 13u);
    const auto* title_offsets = static_cast<const std::int64_t*>(child(array.array, 1).buffers[1]);
    const auto* title_data = static_cast<const char*>(child(array.array, 1).buffers[2]);
    EXPECT_EQ(std::string(title_data + title_offsets[2], title_data + title_offsets[3]),
              "third title");
    const ArrowArray& values = child(child(array.array, 2), 0);
    EXPECT_EQ(values.length, 9);
    const auto* exported_words = static_cast<const std::uint64_t*>(values.buffers[1]);
    EXPECT_EQ(std::vector<std::uint64_t>(exported_words, exported_words + 9), words);

    ArrayHolder end;
    ASSERT_EQ(raw->get_next(raw, &end.array), 0);
    EXPECT_EQ(end.array.release, nullptr);
}

TEST(FingerprintArrow, ExportedChildrenOutliveTheirParent) {
    const Batch batch = dense_batch();
    io::ArrowStream stream = batch.ToArrow();
    ArrowArrayStream* raw = stream.Get();
    ArrayHolder array;
    ASSERT_EQ(raw->get_next(raw, &array.array), 0);

    // A consumer may move a child out and release the parent first.
    ArrayHolder moved;
    moved.array = *array.array.children[2];
    array.array.children[2]->release = nullptr;
    array.array.release(&array.array);
    stream = io::ArrowStream();

    const auto* exported = static_cast<const std::uint64_t*>(moved.array.children[0]->buffers[1]);
    EXPECT_EQ(exported[0], batch.Words()[0]);
}

TEST(FingerprintArrow, ExportSharesTheBatchStorage) {
    const Batch dense = dense_batch();
    io::ArrowStream dense_stream = dense.ToArrow();
    ArrayHolder dense_array;
    ASSERT_EQ(dense_stream.Get()->get_next(dense_stream.Get(), &dense_array.array), 0);
    EXPECT_EQ(child(dense_array.array, 0).buffers[1], dense.RecordIndices().data());
    EXPECT_EQ(child(dense_array.array, 1).buffers[1], dense.Identity().title_offsets.data());
    EXPECT_EQ(child(dense_array.array, 1).buffers[2], dense.Identity().title_data.data());
    EXPECT_EQ(child(child(dense_array.array, 2), 0).buffers[1], dense.WordData());

    const SparseBatch sparse = sparse_batch();
    io::ArrowStream sparse_stream = sparse.ToArrow();
    ArrayHolder sparse_array;
    ASSERT_EQ(sparse_stream.Get()->get_next(sparse_stream.Get(), &sparse_array.array), 0);
    EXPECT_EQ(child(sparse_array.array, 0).buffers[1], sparse.RecordIndices().data());
    EXPECT_EQ(child(sparse_array.array, 1).buffers[2], sparse.Identity().title_data.data());
    EXPECT_EQ(child(sparse_array.array, 2).buffers[1], sparse.RowOffsetData());
    EXPECT_EQ(child(child(sparse_array.array, 2), 0).buffers[1], sparse.IndexData());

    const CountBatch count = count_batch();
    io::ArrowStream count_stream = count.ToArrow();
    ArrayHolder count_array;
    ASSERT_EQ(count_stream.Get()->get_next(count_stream.Get(), &count_array.array), 0);
    EXPECT_EQ(child(count_array.array, 0).buffers[1], count.RecordIndices().data());
    EXPECT_EQ(child(count_array.array, 1).buffers[1], count.Identity().title_offsets.data());
    EXPECT_EQ(child(count_array.array, 2).buffers[1], count.RowOffsetData());
    EXPECT_EQ(child(child(count_array.array, 2), 0).buffers[1], count.IndexData());
    EXPECT_EQ(child(count_array.array, 3).buffers[1], count.RowOffsetData());
    EXPECT_EQ(child(child(count_array.array, 3), 0).buffers[1], count.CountData());
}

TEST(FingerprintArrow, SchemaCarriesTheLayoutAndMetadata) {
    const SparseBatch sparse = sparse_batch();
    io::ArrowStream sparse_stream = sparse.ToArrow();
    SchemaHolder sparse_schema;
    ASSERT_EQ(sparse_stream.Get()->get_schema(sparse_stream.Get(), &sparse_schema.schema), 0);
    ASSERT_EQ(sparse_schema.schema.n_children, 3);
    EXPECT_STREQ(sparse_schema.schema.children[2]->name, "indices");
    EXPECT_STREQ(sparse_schema.schema.children[2]->format, "+L");
    EXPECT_STREQ(sparse_schema.schema.children[2]->children[0]->format, "I");

    const CountBatch count = count_batch();
    io::ArrowStream count_stream = count.ToArrow();
    SchemaHolder count_schema;
    ASSERT_EQ(count_stream.Get()->get_schema(count_stream.Get(), &count_schema.schema), 0);
    ASSERT_EQ(count_schema.schema.n_children, 4);
    EXPECT_STREQ(count_schema.schema.children[2]->name, "indices");
    EXPECT_STREQ(count_schema.schema.children[3]->name, "counts");
    EXPECT_STREQ(count_schema.schema.children[3]->format, "+L");
    EXPECT_STREQ(count_schema.schema.children[3]->children[0]->format, "I");

    const auto metadata = decode_metadata(count_schema.schema.metadata);
    EXPECT_EQ(metadata.at("vallis.format_version"), "1");
    EXPECT_NE(metadata.at("vallis.fingerprint_spec_json").find("\"size_bits\":2048"),
              std::string::npos);
}

TEST(FingerprintArrow, RoundTripsEveryBatchType) {
    const Batch dense = dense_batch();
    EXPECT_EQ(Batch::FromArrow(dense.ToArrow()), dense);

    const SparseBatch sparse = sparse_batch();
    EXPECT_EQ(SparseBatch::FromArrow(sparse.ToArrow()), sparse);

    const CountBatch count = count_batch();
    EXPECT_EQ(CountBatch::FromArrow(count.ToArrow()), count);
}

TEST(FingerprintArrow, EmptyBatchesRoundTrip) {
    const Batch dense(make_spec(2048, ValueType::BINARY));
    const Batch dense_back = Batch::FromArrow(dense.ToArrow());
    EXPECT_EQ(dense_back, dense);
    EXPECT_EQ(dense_back.Size(), 0u);

    const SparseBatch sparse(make_spec(64, ValueType::BINARY));
    EXPECT_EQ(SparseBatch::FromArrow(sparse.ToArrow()), sparse);

    const CountBatch count(make_spec(64, ValueType::COUNTED));
    EXPECT_EQ(CountBatch::FromArrow(count.ToArrow()), count);
}

TEST(FingerprintArrow, FromArrowWithoutMetadataThrows) {
    io::ArrowStream stream = RewritingStream::Wrap(dense_batch().ToArrow(), std::nullopt);
    try {
        (void)Batch::FromArrow(std::move(stream));
        FAIL() << "FromArrow accepted a stream without metadata";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "missing vallis.fingerprint_spec_json metadata");
    }
}

TEST(FingerprintArrow, FromArrowRejectsAnotherFormatVersion) {
    io::ArrowStream original = dense_batch().ToArrow();
    auto metadata = metadata_of(original);
    metadata["vallis.format_version"] = "2";
    io::ArrowStream stream = RewritingStream::Wrap(std::move(original), encode_metadata(metadata));
    EXPECT_THROW((void)Batch::FromArrow(std::move(stream)), std::invalid_argument);
}

TEST(FingerprintArrow, FromArrowRejectsSpecJsonThatDoesNotParse) {
    io::ArrowStream original = dense_batch().ToArrow();
    auto metadata = metadata_of(original);
    metadata["vallis.fingerprint_spec_json"] = "{not json";
    io::ArrowStream stream = RewritingStream::Wrap(std::move(original), encode_metadata(metadata));
    EXPECT_THROW((void)Batch::FromArrow(std::move(stream)), std::invalid_argument);
}

TEST(FingerprintArrow, FromArrowRejectsAMissingColumn) {
    io::ArrowStream original = sparse_batch().ToArrow();
    auto metadata = metadata_of(original);
    io::ArrowStream stream =
        RewritingStream::Wrap(std::move(original), encode_metadata(metadata), "indices", "other");
    try {
        (void)SparseBatch::FromArrow(std::move(stream));
        FAIL() << "FromArrow accepted a stream without an indices column";
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find("indices"), std::string::npos) << error.what();
    }
}

TEST(FingerprintArrow, FromArrowRejectsAnotherBatchTypesTable) {
    // A count table carries a counted spec and a counts column; a sparse binary
    // batch must not take it.
    EXPECT_THROW((void)SparseBatch::FromArrow(count_batch().ToArrow()), std::invalid_argument);
    EXPECT_THROW((void)CountBatch::FromArrow(sparse_batch().ToArrow()), std::invalid_argument);
    EXPECT_THROW((void)Batch::FromArrow(sparse_batch().ToArrow()), std::invalid_argument);
}

TEST(FingerprintArrow, FromArrowRejectsAnInvalidStream) {
    EXPECT_THROW((void)Batch::FromArrow(io::ArrowStream()), std::invalid_argument);
}

TEST(FingerprintArrow, AppendingAfterExportLeavesTheExportUnchanged) {
    Batch batch = dense_batch();
    const auto* exported_storage = batch.WordData();
    const std::vector<std::uint64_t> words = batch.Words();
    io::ArrowStream stream = batch.ToArrow();

    Fingerprint extra(batch.Spec());
    extra.SetBit(5);
    batch.Append(extra, "later", 99);
    EXPECT_NE(batch.WordData(), exported_storage);

    ArrayHolder array;
    ASSERT_EQ(stream.Get()->get_next(stream.Get(), &array.array), 0);
    EXPECT_EQ(array.array.length, 3);
    const ArrowArray& values = child(child(array.array, 2), 0);
    EXPECT_EQ(values.buffers[1], exported_storage);
    const auto* exported = static_cast<const std::uint64_t*>(values.buffers[1]);
    EXPECT_EQ(std::vector<std::uint64_t>(exported, exported + 9), words);
    EXPECT_EQ(batch.Size(), 4u);
}

TEST(FingerprintBatchStorage, CopiesShareStorageUntilOneIsModified) {
    Batch original = dense_batch();
    Batch copy = original;
    EXPECT_EQ(copy.WordData(), original.WordData());
    EXPECT_EQ(copy.RecordIndices().data(), original.RecordIndices().data());

    Fingerprint extra(original.Spec());
    extra.SetBit(1);
    copy.Append(extra, "copy only", 50);

    EXPECT_NE(copy.WordData(), original.WordData());
    EXPECT_EQ(original.Size(), 3u);
    EXPECT_EQ(copy.Size(), 4u);
    EXPECT_EQ(original.Titles().size(), 3u);
    EXPECT_EQ(copy.Titles().back(), "copy only");
    EXPECT_EQ(original, dense_batch());
}

TEST(FingerprintBatchStorage, AnUnsharedBatchAppendsInPlace) {
    SparseBatch batch(make_spec(64, ValueType::BINARY));
    const auto spec = batch.Spec();
    batch.Append(SparseFingerprint(spec, {1u}));
    batch.Append(SparseFingerprint(spec, {2u}));
    const auto* before = batch.RowOffsetData();
    // Two rows and the sentinel fill the doubled capacity of four offsets only
    // at the fourth row, so this append must not reallocate.
    batch.Append(SparseFingerprint(spec, {3u}));
    EXPECT_EQ(batch.RowOffsetData(), before);
}

TEST(FingerprintBatchStorage, CountBatchCopiesAreIndependent) {
    CountBatch original = count_batch();
    CountBatch copy = original;
    copy.Append(CountFingerprint(original.Spec(), {5u}, {2u}));
    EXPECT_EQ(original, count_batch());
    EXPECT_NE(copy, original);
    EXPECT_EQ(copy.Counts().back(), 2u);
}

TEST(FingerprintBatchStorage, DenseBatchesCompareByValue) {
    EXPECT_EQ(dense_batch(), dense_batch());
    Batch other = dense_batch();
    Fingerprint extra(other.Spec());
    extra.SetBit(2);
    other.Append(extra);
    EXPECT_NE(other, dense_batch());

    const Batch reference = dense_batch();
    Batch retitled(reference.Spec());
    for (std::size_t row = 0; row < reference.Size(); ++row) {
        const std::uint64_t* words = reference.RowWords(row);
        Fingerprint fp(reference.Spec(), std::vector<std::uint64_t>(words, words + 3));
        retitled.Append(fp, "different", reference.RecordIndices()[row]);
    }
    EXPECT_NE(retitled, reference);
}

TEST(FingerprintBatchStorage, MovedFromBatchesStayUsable) {
    Batch source = dense_batch();
    Batch target = std::move(source);
    EXPECT_EQ(target.Size(), 3u);
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(source.Size(), 0u);
}

} // namespace vallis::chem::fingerprint::test
