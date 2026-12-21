#ifndef VALLIS_CHEM_TESTS_DESCRIPTOR_ARROW_TEST_SUPPORT_H
#define VALLIS_CHEM_TESTS_DESCRIPTOR_ARROW_TEST_SUPPORT_H

/// \file
/// Helpers for the descriptor Arrow tests: owners for the C data interface structs, the
/// interface's metadata encoding, and a stream wrapper that lets a test damage what an
/// export hands out, as a hostile or broken producer could.

#include "vallis/chem/io/arrow_stream.h"

#include <gtest/gtest.h>

#include <array>
#include <cstdint>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

namespace vallis::chem::descriptor::test {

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

inline std::map<std::string, std::string> decode_metadata(const char* metadata) {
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

inline std::string encode_metadata(const std::map<std::string, std::string>& entries) {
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

/// Forwards to another stream, letting a test damage the schema or each record batch
/// before the consumer sees it.
///
/// The exporter releases through its private data alone, so a mutation that nulls or
/// repoints a pointer in the structs it handed out does not disturb its release. Anything
/// a mutation points at must outlive the stream; \c keep_alive holds such strings.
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

/// The schema metadata of \p stream, read without consuming its batches.
inline std::map<std::string, std::string> metadata_of(io::ArrowStream& stream) {
    SchemaHolder holder;
    ArrowArrayStream* raw = stream.Get();
    EXPECT_EQ(raw->get_schema(raw, &holder.schema), 0);
    return decode_metadata(holder.schema.metadata);
}

/// \p stream with its schema metadata replaced by \p rewrite applied to the original.
inline io::ArrowStream with_metadata(
    io::ArrowStream stream,
    const std::function<void(std::map<std::string, std::string>&)>& rewrite) {
    auto entries = metadata_of(stream);
    rewrite(entries);
    auto encoded = std::make_shared<std::string>(encode_metadata(entries));
    return MutatingStream::Wrap(
        std::move(stream), [encoded](ArrowSchema& schema) { schema.metadata = encoded->data(); },
        {});
}

/// \p stream with no schema metadata at all.
inline io::ArrowStream without_metadata(io::ArrowStream stream) {
    return MutatingStream::Wrap(std::move(stream),
                                [](ArrowSchema& schema) { schema.metadata = nullptr; }, {});
}

/// \p stream's schema, changed by \p mutate_schema when given, with no record batch.
inline io::ArrowStream without_batches(io::ArrowStream stream,
                                       std::function<void(ArrowSchema&)> mutate_schema = {}) {
    return MutatingStream::Wrap(std::move(stream), std::move(mutate_schema), {}, true);
}

/// The index of the top-level field named \p name in \p stream's schema, or -1.
inline std::int64_t field_index(io::ArrowStream& stream, const std::string& name) {
    SchemaHolder holder;
    ArrowArrayStream* raw = stream.Get();
    EXPECT_EQ(raw->get_schema(raw, &holder.schema), 0);
    for (std::int64_t i = 0; i < holder.schema.n_children; ++i) {
        if (name == holder.schema.children[i]->name) {
            return i;
        }
    }
    return -1;
}

/// Expect \p read to throw std::invalid_argument whose message contains \p expected.
template <typename Read>
void expect_invalid(Read&& read, const std::string& expected) {
    try {
        read();
        ADD_FAILURE() << "FromArrow accepted a malformed stream (expected '" << expected << "')";
    } catch (const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find(expected), std::string::npos) << error.what();
    }
}

} // namespace vallis::chem::descriptor::test

#endif // VALLIS_CHEM_TESTS_DESCRIPTOR_ARROW_TEST_SUPPORT_H
