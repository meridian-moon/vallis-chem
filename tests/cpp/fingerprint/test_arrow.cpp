#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/io/arrow_stream.h"

#include <array>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <functional>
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

/// Forwards to another stream, letting a test damage the schema or each record batch
/// before the consumer sees it, as a hostile or broken producer could.
///
/// The exporter releases through its private data alone, so a mutation that nulls or
/// repoints a pointer in the structs it handed out does not disturb its release.
struct MutatingStream {
    io::ArrowStream inner;
    std::function<void(ArrowSchema&)> mutate_schema;
    std::function<void(ArrowArray&)> mutate_array;
    /// End the stream before its first record batch, as a producer of an empty table
    /// may.
    bool drop_batches = false;

    static io::ArrowStream Wrap(io::ArrowStream inner,
                                std::function<void(ArrowSchema&)> mutate_schema,
                                std::function<void(ArrowArray&)> mutate_array,
                                bool drop_batches = false) {
        auto* self = new MutatingStream{std::move(inner), std::move(mutate_schema),
                                        std::move(mutate_array), drop_batches};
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
        auto* self = static_cast<MutatingStream*>(stream->private_data);
        ArrowArrayStream* raw = self->inner.Get();
        const int status = raw->get_schema(raw, out);
        if (status == 0 && self->mutate_schema) {
            self->mutate_schema(*out);
        }
        return status;
    }

    static int GetNext(ArrowArrayStream* stream, ArrowArray* out) {
        auto* self = static_cast<MutatingStream*>(stream->private_data);
        if (self->drop_batches) {
            *out = ArrowArray{};
            return 0;
        }
        ArrowArrayStream* raw = self->inner.Get();
        const int status = raw->get_next(raw, out);
        if (status == 0 && out->release != nullptr && self->mutate_array) {
            self->mutate_array(*out);
        }
        return status;
    }

    static const char* GetLastError(ArrowArrayStream* stream) {
        auto* self = static_cast<MutatingStream*>(stream->private_data);
        ArrowArrayStream* raw = self->inner.Get();
        return raw->get_last_error(raw);
    }

    static void Release(ArrowArrayStream* stream) {
        delete static_cast<MutatingStream*>(stream->private_data);
        stream->release = nullptr;
    }
};

/// Expect FromArrow of \p batch's export, damaged by \p mutate_array (and
/// \p mutate_schema), to throw std::invalid_argument whose message contains \p expected.
template <typename BatchType>
void expect_rejected(const BatchType& batch, std::function<void(ArrowArray&)> mutate_array,
                     const std::string& expected,
                     std::function<void(ArrowSchema&)> mutate_schema = {}) {
    io::ArrowStream stream =
        MutatingStream::Wrap(batch.ToArrow(), std::move(mutate_schema), std::move(mutate_array));
    try {
        (void)BatchType::FromArrow(std::move(stream));
        ADD_FAILURE() << "FromArrow accepted a malformed stream";
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find(expected), std::string::npos) << error.what();
    }
}

/// Expect FromArrow of \p batch's schema, changed by \p mutate_schema and followed by no
/// record batch, to throw std::invalid_argument whose message contains \p expected.
template <typename BatchType>
void expect_rejected_without_batches(const BatchType& batch,
                                     std::function<void(ArrowSchema&)> mutate_schema,
                                     const std::string& expected) {
    io::ArrowStream stream =
        MutatingStream::Wrap(batch.ToArrow(), std::move(mutate_schema), {}, true);
    try {
        (void)BatchType::FromArrow(std::move(stream));
        ADD_FAILURE() << "FromArrow accepted a malformed stream with no record batch";
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find(expected), std::string::npos) << error.what();
    }
}

/// A schema mutation that appends a uint64 field named \p name to the schema's field
/// table. \p extra holds the new field and table and must outlive the stream.
struct ExtraField {
    ArrowSchema field{};
    std::vector<ArrowSchema*> table;
};

std::function<void(ArrowSchema&)> add_field(ExtraField& extra, const char* name) {
    return [&extra, name](ArrowSchema& s) {
        extra.field.format = "L";
        extra.field.name = name;
        extra.table.assign(s.children, s.children + s.n_children);
        extra.table.push_back(&extra.field);
        s.children = extra.table.data();
        s.n_children = static_cast<std::int64_t>(extra.table.size());
    };
}

ArrowArray& column_array(ArrowArray& batch, std::int64_t index) { return *batch.children[index]; }

ArrowArray& values_array(ArrowArray& batch, std::int64_t index) {
    return *batch.children[index]->children[0];
}

std::map<std::string, std::string> metadata_of(io::ArrowStream& stream) {
    SchemaHolder holder;
    ArrowArrayStream* raw = stream.Get();
    EXPECT_EQ(raw->get_schema(raw, &holder.schema), 0);
    return decode_metadata(holder.schema.metadata);
}

const ArrowArray& child(const ArrowArray& array, std::int64_t index) {
    return *array.children[index];
}

/// One node of an export: the record batch itself (column -1), a top-level column, or
/// that column's list value child.
struct ExportNode {
    std::int64_t column = -1;
    bool value_child = false;

    template <typename Node>
    Node& In(Node& batch) const {
        if (column < 0) {
            return batch;
        }
        Node& node = *batch.children[column];
        return value_child ? *node.children[0] : node;
    }
};

/// Expect FromArrow to reject \p batch's export when \p node is marked dictionary-encoded,
/// once in its schema alone and once in its array alone. The dictionaries are never read.
template <typename BatchType>
void expect_dictionary_rejected(const BatchType& batch, ExportNode node,
                                const std::string& expected) {
    static ArrowSchema dictionary_schema{};
    static ArrowArray dictionary_array{};
    expect_rejected(
        batch, [node](ArrowArray& a) { node.In(a).dictionary = &dictionary_array; }, expected);
    expect_rejected(batch, {}, expected,
                    [node](ArrowSchema& s) { node.In(s).dictionary = &dictionary_schema; });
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

int failing_get_schema(ArrowArrayStream* /*stream*/, ArrowSchema* /*out*/) { return EIO; }

int failing_get_next(ArrowArrayStream* /*stream*/, ArrowArray* /*out*/) { return EIO; }

/// dense_batch()'s export with its callbacks changed by \p damage, as a broken producer
/// could hand it over. The exporter releases through its private data, so the stream is
/// still freed.
io::ArrowStream damaged_stream(const std::function<void(ArrowArrayStream&)>& damage) {
    io::ArrowStream stream = dense_batch().ToArrow();
    damage(*stream.Get());
    return stream;
}

void expect_invalid_naming(io::ArrowStream stream, const std::string& expected) {
    try {
        (void)Batch::FromArrow(std::move(stream));
        ADD_FAILURE() << "FromArrow accepted a stream without " << expected;
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find(expected), std::string::npos) << error.what();
    }
}

TEST(FingerprintArrow, FromArrowRejectsAStreamWithoutGetSchemaOrGetNext) {
    expect_invalid_naming(damaged_stream([](ArrowArrayStream& s) { s.get_schema = nullptr; }),
                          "get_schema");
    expect_invalid_naming(damaged_stream([](ArrowArrayStream& s) { s.get_next = nullptr; }),
                          "get_next");
}

TEST(FingerprintArrow, FromArrowReportsAFailingProducerWithoutGetLastError) {
    auto expect_producer_failure = [](io::ArrowStream stream) {
        try {
            (void)Batch::FromArrow(std::move(stream));
            ADD_FAILURE() << "FromArrow accepted a failing stream";
        } catch (const std::runtime_error& error) {
            EXPECT_NE(std::string(error.what()).find("unknown error"), std::string::npos)
                << error.what();
        }
    };
    expect_producer_failure(damaged_stream([](ArrowArrayStream& s) {
        s.get_schema = &failing_get_schema;
        s.get_last_error = nullptr;
    }));
    expect_producer_failure(damaged_stream([](ArrowArrayStream& s) {
        s.get_next = &failing_get_next;
        s.get_last_error = nullptr;
    }));
}

TEST(FingerprintArrow, FromArrowReadsAWorkingStreamWithoutGetLastError) {
    const Batch batch =
        Batch::FromArrow(damaged_stream([](ArrowArrayStream& s) { s.get_last_error = nullptr; }));
    EXPECT_EQ(batch.Size(), dense_batch().Size());
}

// The hostile-producer tests below damage a valid export. Column indices: 0 is
// record_index, 1 is title, then fingerprint (dense), indices (sparse, count) and
// counts (count). sparse_batch() has row offsets {0, 3, 3, 4}.

TEST(FingerprintArrow, FromArrowRejectsAMissingBufferTable) {
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).buffers = nullptr; }, "indices");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).buffers = nullptr; }, "indices");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).buffers = nullptr; }, "record_index");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 1).buffers = nullptr; }, "title");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 2).buffers = nullptr; }, "fingerprint");
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.buffers = nullptr; }, "(record batch)");
}

TEST(FingerprintArrow, FromArrowRejectsAWrongBufferCount) {
    // Only the count is changed; a correct reader never looks past the real table.
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).n_buffers = 1; }, "indices");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).n_buffers = 3; }, "indices");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).n_buffers = 3; }, "indices");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 1).n_buffers = 4; }, "title");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).n_buffers = 3; }, "record_index");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 2).n_buffers = 2; }, "fingerprint");
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.n_buffers = 0; }, "(record batch)");
}

TEST(FingerprintArrow, FromArrowRejectsAMissingDataBuffer) {
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).buffers[1] = nullptr; },
        "record_index");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { values_array(a, 2).buffers[1] = nullptr; },
        "fingerprint");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).buffers[1] = nullptr; }, "indices");
    expect_rejected(
        count_batch(), [](ArrowArray& a) { values_array(a, 3).buffers[1] = nullptr; }, "counts");
}

TEST(FingerprintArrow, FromArrowRejectsAMissingOffsetsBuffer) {
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).buffers[1] = nullptr; }, "indices");
    expect_rejected(
        count_batch(), [](ArrowArray& a) { column_array(a, 3).buffers[1] = nullptr; }, "counts");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 1).buffers[1] = nullptr; }, "title");
}

TEST(FingerprintArrow, FromArrowAcceptsMissingBuffersInAnEmptyColumn) {
    // The C data interface lets a zero-length array leave its data and offsets null.
    const SparseBatch sparse(make_spec(64, ValueType::BINARY));
    auto strip = [](ArrowArray& a) {
        for (std::int64_t index = 0; index < a.n_children; ++index) {
            ArrowArray& column = column_array(a, index);
            for (std::int64_t buffer = 1; buffer < column.n_buffers; ++buffer) {
                column.buffers[buffer] = nullptr;
            }
        }
        values_array(a, 2).buffers[1] = nullptr;
    };
    io::ArrowStream stream = MutatingStream::Wrap(sparse.ToArrow(), {}, strip);
    EXPECT_EQ(SparseBatch::FromArrow(std::move(stream)), sparse);
}

TEST(FingerprintArrow, FromArrowRejectsNullsWithoutAValidityBitmap) {
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).null_count = 1; }, "record_index");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 1).null_count = 3; }, "title");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { values_array(a, 2).null_count = 1; }, "fingerprint");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).null_count = 2; }, "indices");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).null_count = 1; }, "indices");
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.null_count = 1; }, "(record batch)");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).null_count = -2; }, "record_index");
}

TEST(FingerprintArrow, FromArrowReadsAnUnknownNullCountWithoutABitmapAsNoNulls) {
    std::function<void(ArrowArray&)> unknown = [&unknown](ArrowArray& array) {
        array.null_count = -1;
        for (std::int64_t index = 0; index < array.n_children; ++index) {
            unknown(*array.children[index]);
        }
    };
    const Batch dense = dense_batch();
    EXPECT_EQ(Batch::FromArrow(MutatingStream::Wrap(dense.ToArrow(), {}, unknown)), dense);
    const SparseBatch sparse = sparse_batch();
    EXPECT_EQ(SparseBatch::FromArrow(MutatingStream::Wrap(sparse.ToArrow(), {}, unknown)), sparse);
    const CountBatch count = count_batch();
    EXPECT_EQ(CountBatch::FromArrow(MutatingStream::Wrap(count.ToArrow(), {}, unknown)), count);
}

TEST(FingerprintArrow, FromArrowRejectsMissingChildren) {
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.children = nullptr; }, "(record batch)");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { a.children[2] = nullptr; }, "(record batch)");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).children = nullptr; }, "indices");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).children[0] = nullptr; }, "indices");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 2).children[0] = nullptr; },
        "fingerprint");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { column_array(a, 2).n_children = 0; }, "indices");

    expect_rejected(dense_batch(), {}, "schema", [](ArrowSchema& s) { s.children = nullptr; });
    expect_rejected(dense_batch(), {}, "schema", [](ArrowSchema& s) { s.children[1] = nullptr; });
    expect_rejected(sparse_batch(), {}, "indices",
                    [](ArrowSchema& s) { s.children[2]->children = nullptr; });
    expect_rejected(sparse_batch(), {}, "indices",
                    [](ArrowSchema& s) { s.children[2]->children[0] = nullptr; });
}

TEST(FingerprintArrow, FromArrowRejectsListOffsetsOutOfRange) {
    // Each vector outlives its FromArrow call, which is all the damaged stream needs.
    const std::vector<std::int64_t> past_the_values = {0, 3, 3, 5};
    expect_rejected(
        sparse_batch(),
        [&](ArrowArray& a) { column_array(a, 2).buffers[1] = past_the_values.data(); }, "indices");
    const std::vector<std::int64_t> decreasing = {0, 3, 2, 4};
    expect_rejected(
        sparse_batch(), [&](ArrowArray& a) { column_array(a, 2).buffers[1] = decreasing.data(); },
        "indices");
    const std::vector<std::int64_t> negative = {-1, 3, 3, 4};
    expect_rejected(
        sparse_batch(), [&](ArrowArray& a) { column_array(a, 2).buffers[1] = negative.data(); },
        "indices");
    const std::vector<std::int64_t> title_decreasing = {0, 1, 0, 1};
    expect_rejected(
        sparse_batch(),
        [&](ArrowArray& a) { column_array(a, 1).buffers[1] = title_decreasing.data(); }, "title");
    // The values a list's offsets name must lie within its child.
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).length = 3; }, "indices");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { values_array(a, 2).length = 8; }, "fingerprint");
}

TEST(FingerprintArrow, FromArrowRejectsOffsetsThatOverflow) {
    constexpr std::int64_t huge = std::numeric_limits<std::int64_t>::max();
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.offset = huge; }, "(record batch)");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).offset = huge; }, "record_index");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).offset = huge; }, "indices");
    // A fixed-size list's first value index is its row offset times the list size.
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 2).offset = huge / 2; }, "fingerprint");
}

TEST(FingerprintArrow, FromArrowRejectsNegativeLengthsAndOffsets) {
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.length = -1; }, "(record batch)");
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.offset = -1; }, "(record batch)");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).length = -1; }, "record_index");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { column_array(a, 0).offset = -1; }, "record_index");
    expect_rejected(dense_batch(), [](ArrowArray& a) { column_array(a, 1).offset = -1; }, "title");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).offset = -1; }, "indices");
    expect_rejected(
        sparse_batch(), [](ArrowArray& a) { values_array(a, 2).length = -1; }, "indices");
    expect_rejected(
        dense_batch(), [](ArrowArray& a) { values_array(a, 2).offset = -1; }, "fingerprint");
}

TEST(FingerprintArrow, FromArrowRejectsDictionaryEncodedColumns) {
    // A dictionary-encoded array's format is its index type, so uint64 indices into a
    // uint64 dictionary carry format "L"; reading them as values would return indices.
    expect_dictionary_rejected(dense_batch(), {0, false}, "record_index");
    expect_dictionary_rejected(dense_batch(), {1, false}, "title");
    expect_dictionary_rejected(dense_batch(), {2, false}, "fingerprint");
    expect_dictionary_rejected(dense_batch(), {2, true}, "fingerprint");
    expect_dictionary_rejected(sparse_batch(), {2, false}, "indices");
    expect_dictionary_rejected(sparse_batch(), {2, true}, "indices");
    expect_dictionary_rejected(count_batch(), {2, false}, "indices");
    expect_dictionary_rejected(count_batch(), {2, true}, "indices");
    expect_dictionary_rejected(count_batch(), {3, false}, "counts");
    expect_dictionary_rejected(count_batch(), {3, true}, "counts");
    expect_dictionary_rejected(dense_batch(), {}, "(record batch)");
}

TEST(FingerprintArrow, FromArrowRejectsSchemaChildCountsThatDoNotMatchTheType) {
    // A primitive or string type has no children and a list has one, in the schema as
    // well as in the array. Each borrowed child table is long enough for its new count.
    expect_rejected(dense_batch(), {}, "record_index", [](ArrowSchema& s) {
        s.children[0]->n_children = 1;
        s.children[0]->children = s.children[2]->children;
    });
    expect_rejected(dense_batch(), {}, "title", [](ArrowSchema& s) {
        s.children[1]->n_children = 1;
        s.children[1]->children = s.children[2]->children;
    });
    expect_rejected(dense_batch(), {}, "fingerprint", [](ArrowSchema& s) {
        s.children[2]->children[0]->n_children = 1;
        s.children[2]->children[0]->children = s.children[2]->children;
    });
    expect_rejected(sparse_batch(), {}, "indices", [](ArrowSchema& s) {
        s.children[2]->children[0]->n_children = 1;
        s.children[2]->children[0]->children = s.children[2]->children;
    });
    expect_rejected(count_batch(), {}, "counts", [](ArrowSchema& s) {
        s.children[3]->children[0]->n_children = 1;
        s.children[3]->children[0]->children = s.children[3]->children;
    });
    expect_rejected(dense_batch(), {}, "fingerprint", [](ArrowSchema& s) {
        s.children[2]->n_children = 2;
        s.children[2]->children = s.children;
    });
    // The record batch's array and its schema must agree on the column count. The schema
    // gains a column rather than losing one, which the schema check alone would catch.
    ExtraField extra;
    expect_rejected(dense_batch(), {}, "(record batch)", add_field(extra, "extra"));
    expect_rejected(dense_batch(), [](ArrowArray& a) { a.n_children = 2; }, "(record batch)");
}

TEST(FingerprintArrow, FromArrowRejectsAnotherPhysicalType) {
    // Formats are compared exactly: a type of another width, offset size or list size
    // gives the same bytes another meaning.
    auto format = [](ExportNode node, const char* value) {
        return [node, value](ArrowSchema& s) { node.In(s).format = value; };
    };
    expect_rejected(dense_batch(), {}, "record_index", format({0, false}, "l"));
    expect_rejected(dense_batch(), {}, "title", format({1, false}, "u"));
    expect_rejected(dense_batch(), {}, "fingerprint", format({2, false}, "+w:4"));
    expect_rejected(dense_batch(), {}, "fingerprint", format({2, true}, "l"));
    expect_rejected(sparse_batch(), {}, "indices", format({2, false}, "+l"));
    expect_rejected(sparse_batch(), {}, "indices", format({2, true}, "i"));
    expect_rejected(count_batch(), {}, "counts", format({3, true}, "L"));
    expect_rejected(dense_batch(), {}, "struct", format({}, "+us:0,1,2"));
    expect_rejected(dense_batch(), {}, "struct", format({}, nullptr));
}

TEST(FingerprintArrow, FromArrowRejectsADuplicatedColumn) {
    // Arrow allows two fields of one name; which of them holds the data is ambiguous.
    expect_rejected(dense_batch(), {}, "'record_index' appears more than once",
                    [](ArrowSchema& s) { s.children[1]->name = "record_index"; });
}

TEST(FingerprintArrow, ToArrowRejectsSpecStringsThatAreNotUtf8) {
    const std::vector<std::pair<std::string, std::string fingerprint::Spec::*>> fields = {
        {"source_name", &fingerprint::Spec::source_name},
        {"source_type", &fingerprint::Spec::source_type},
        {"source_version", &fingerprint::Spec::source_version},
        {"parameters", &fingerprint::Spec::parameters},
    };
    for (const auto& [name, member] : fields) {
        SCOPED_TRACE(name);
        fingerprint::Spec spec = make_spec(64, ValueType::BINARY);
        spec.*member = "bad\xff\xfe";
        try {
            (void)Batch(spec).ToArrow();
            ADD_FAILURE() << "ToArrow accepted a spec string that is not UTF-8";
        } catch (const std::invalid_argument& error) {
            EXPECT_NE(std::string(error.what()).find(name), std::string::npos) << error.what();
        }
    }

    fingerprint::Spec binary = make_spec(64, ValueType::BINARY);
    binary.parameters = "truncated \xc3";
    EXPECT_THROW((void)SparseBatch(binary).ToArrow(), std::invalid_argument);
    fingerprint::Spec counted = make_spec(64, ValueType::COUNTED);
    counted.source_name = "\xc0\xaf"; // an overlong encoding of '/'
    EXPECT_THROW((void)CountBatch(counted).ToArrow(), std::invalid_argument);
}

TEST(FingerprintArrow, NonAsciiUtf8SpecStringsRoundTrip) {
    fingerprint::Spec spec = make_spec(64, ValueType::BINARY);
    spec.source_name = "caf\xc3\xa9 \xe2\x82\xac \xf0\x9f\x98\x80";
    const Batch batch(spec);
    EXPECT_EQ(Batch::FromArrow(batch.ToArrow()).Spec(), spec);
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

// A producer may end a stream before its first record batch, as for an empty table. The
// columns must then be checked against the schema alone.

TEST(FingerprintArrow, AStreamWithoutRecordBatchesReadsAsAnEmptyBatch) {
    const Batch dense = dense_batch();
    const Batch dense_back = Batch::FromArrow(MutatingStream::Wrap(dense.ToArrow(), {}, {}, true));
    EXPECT_EQ(dense_back, Batch(dense.Spec()));

    const SparseBatch sparse = sparse_batch();
    const SparseBatch sparse_back =
        SparseBatch::FromArrow(MutatingStream::Wrap(sparse.ToArrow(), {}, {}, true));
    EXPECT_EQ(sparse_back, SparseBatch(sparse.Spec()));

    const CountBatch count = count_batch();
    const CountBatch count_back =
        CountBatch::FromArrow(MutatingStream::Wrap(count.ToArrow(), {}, {}, true));
    EXPECT_EQ(count_back, CountBatch(count.Spec()));
}

TEST(FingerprintArrow, AStreamWithoutRecordBatchesHasItsColumnsChecked) {
    static ArrowSchema dictionary_schema{};
    auto rename = [](std::int64_t column, const char* name) {
        return [column, name](ArrowSchema& s) { s.children[column]->name = name; };
    };
    auto format = [](ExportNode node, const char* value) {
        return [node, value](ArrowSchema& s) { node.In(s).format = value; };
    };
    auto dictionary = [](ExportNode node) {
        return [node](ArrowSchema& s) { node.In(s).dictionary = &dictionary_schema; };
    };

    expect_rejected_without_batches(dense_batch(), rename(2, "other"), "no 'fingerprint' column");
    expect_rejected_without_batches(dense_batch(), rename(1, "record_index"),
                                    "'record_index' appears more than once");
    expect_rejected_without_batches(dense_batch(), format({2, false}, "+w:4"),
                                    "'fingerprint' has Arrow format");
    expect_rejected_without_batches(dense_batch(), format({2, true}, "l"),
                                    "'fingerprint' has Arrow format");
    expect_rejected_without_batches(dense_batch(), dictionary({2, true}),
                                    "'fingerprint' is dictionary-encoded");
    expect_rejected_without_batches(dense_batch(), dictionary({1, false}),
                                    "'title' is dictionary-encoded");

    expect_rejected_without_batches(sparse_batch(), rename(2, "other"), "no 'indices' column");
    ExtraField extra;
    expect_rejected_without_batches(sparse_batch(), add_field(extra, "indices"),
                                    "'indices' appears more than once");
    expect_rejected_without_batches(sparse_batch(), format({2, true}, "i"),
                                    "'indices' has Arrow format");
    expect_rejected_without_batches(sparse_batch(), dictionary({2, false}),
                                    "'indices' is dictionary-encoded");

    expect_rejected_without_batches(count_batch(), rename(3, "other"), "no 'counts' column");
    expect_rejected_without_batches(count_batch(), add_field(extra, "counts"),
                                    "'counts' appears more than once");
    expect_rejected_without_batches(count_batch(), format({3, true}, "L"),
                                    "'counts' has Arrow format");
    expect_rejected_without_batches(count_batch(), dictionary({3, true}),
                                    "'counts' is dictionary-encoded");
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
