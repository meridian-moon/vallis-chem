/// \file test_table.cpp
/// \brief Tests for io::ArrowStream and table I/O (read_table/write_table).
///
/// The fixtures are built and read back through the Arrow C stream interface
/// by hand, with no Arrow headers, because that is all a caller of the public
/// API has: the test exercises exactly what vallis-bio and the batches see.

#include <gtest/gtest.h>

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

#include "vallis/chem/io/arrow_stream.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/read.h"
#include "vallis/chem/io/table.h"
#include "vallis/chem/io/write.h"

#ifndef _WIN32
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace io = vallis::chem::io;

namespace {

// ---------------------------------------------------------------------------
// A hand-built producer: one record batch of struct<x: int64, name: utf8>
// with x = [1, null, 3] and name = ["a", "bc", null].
// ---------------------------------------------------------------------------

struct SchemaData {
    std::string format;
    std::string name;
    std::vector<ArrowSchema*> children;
};

void release_schema(ArrowSchema* schema) {
    auto* data = static_cast<SchemaData*>(schema->private_data);
    for (ArrowSchema* child : data->children) {
        // A consumer may move a child out, leaving its release null.
        if (child->release != nullptr) child->release(child);
        delete child;
    }
    delete data;
    schema->release = nullptr;
}

void make_schema(ArrowSchema* out, const std::string& format, const std::string& name,
                 std::int64_t flags, std::vector<ArrowSchema*> children = {}) {
    auto* data = new SchemaData{format, name, std::move(children)};
    out->format = data->format.c_str();
    out->name = data->name.c_str();
    out->metadata = nullptr;
    out->flags = flags;
    out->n_children = static_cast<std::int64_t>(data->children.size());
    out->children = data->children.empty() ? nullptr : data->children.data();
    out->dictionary = nullptr;
    out->release = &release_schema;
    out->private_data = data;
}

struct ArrayData {
    std::vector<std::vector<std::uint8_t>> storage;
    std::vector<const void*> buffers;
    std::vector<ArrowArray*> children;
};

void release_array(ArrowArray* array) {
    auto* data = static_cast<ArrayData*>(array->private_data);
    for (ArrowArray* child : data->children) {
        if (child->release != nullptr) child->release(child);
        delete child;
    }
    delete data;
    array->release = nullptr;
}

/// Fill `out` with an array whose buffers are copies of `storage`; an empty
/// storage entry stands for a null buffer (no validity bitmap).
void make_array(ArrowArray* out, std::int64_t length, std::int64_t null_count,
                std::vector<std::vector<std::uint8_t>> storage,
                std::vector<ArrowArray*> children = {}) {
    auto* data = new ArrayData{std::move(storage), {}, std::move(children)};
    for (const auto& buffer : data->storage) {
        data->buffers.push_back(buffer.empty() ? nullptr : buffer.data());
    }
    out->length = length;
    out->null_count = null_count;
    out->offset = 0;
    out->n_buffers = static_cast<std::int64_t>(data->buffers.size());
    out->n_children = static_cast<std::int64_t>(data->children.size());
    out->buffers = data->buffers.data();
    out->children = data->children.empty() ? nullptr : data->children.data();
    out->dictionary = nullptr;
    out->release = &release_array;
    out->private_data = data;
}

template <typename T>
std::vector<std::uint8_t> bytes_of(const std::vector<T>& values) {
    std::vector<std::uint8_t> out(values.size() * sizeof(T));
    std::memcpy(out.data(), values.data(), out.size());
    return out;
}

void make_fixture_schema(ArrowSchema* out) {
    auto* x = new ArrowSchema;
    make_schema(x, "l", "x", ARROW_FLAG_NULLABLE);
    auto* name = new ArrowSchema;
    make_schema(name, "u", "name", ARROW_FLAG_NULLABLE);
    make_schema(out, "+s", "", 0, {x, name});
}

void make_fixture_batch(ArrowArray* out) {
    auto* x = new ArrowArray;
    make_array(x, 3, 1, {{0b101}, bytes_of(std::vector<std::int64_t>{1, 0, 3})});
    auto* name = new ArrowArray;
    make_array(name, 3, 1,
               {{0b011},
                bytes_of(std::vector<std::int32_t>{0, 1, 3, 3}),
                bytes_of(std::vector<char>{'a', 'b', 'c'})});
    make_array(out, 3, 0, {{}}, {x, name});
}

/// Producer state. `release_count`, when set, counts calls to release;
/// `fail_next` makes get_next fail, as a producer hitting an error mid-stream.
/// `on_get_next`, when set, runs at the start of every get_next call, while
/// write_table has its output file open. `on_get_schema` does the same for
/// get_schema, which write_table's import calls once the output is open.
struct StreamState {
    bool sent = false;
    bool fail_next = false;
    int* release_count = nullptr;
    /// When set, receives whether the released struct had a get_last_error.
    bool* had_last_error_at_release = nullptr;
    std::function<void()> on_get_next;
    std::function<void()> on_get_schema;
};

int stream_get_schema(ArrowArrayStream* stream, ArrowSchema* out) {
    auto* state = static_cast<StreamState*>(stream->private_data);
    if (state->on_get_schema) state->on_get_schema();
    make_fixture_schema(out);
    return 0;
}

int stream_get_next(ArrowArrayStream* stream, ArrowArray* out) {
    auto* state = static_cast<StreamState*>(stream->private_data);
    if (state->on_get_next) state->on_get_next();
    if (state->fail_next) return EIO;
    if (state->sent) {
        out->release = nullptr; // end of stream
        return 0;
    }
    state->sent = true;
    make_fixture_batch(out);
    return 0;
}

const char* stream_get_last_error(ArrowArrayStream* stream) {
    auto* state = static_cast<StreamState*>(stream->private_data);
    return state->fail_next ? "fixture producer failed" : nullptr;
}

void stream_release(ArrowArrayStream* stream) {
    auto* state = static_cast<StreamState*>(stream->private_data);
    if (state->release_count != nullptr) ++*state->release_count;
    if (state->had_last_error_at_release != nullptr) {
        *state->had_last_error_at_release = stream->get_last_error != nullptr;
    }
    delete state;
    stream->release = nullptr;
}

ArrowArrayStream make_raw_stream(int* release_count = nullptr, bool fail_next = false) {
    ArrowArrayStream raw{};
    raw.get_schema = &stream_get_schema;
    raw.get_next = &stream_get_next;
    raw.get_last_error = &stream_get_last_error;
    raw.release = &stream_release;
    raw.private_data = new StreamState{false, fail_next, release_count, {}};
    return raw;
}

/// Bind `raw` to ArrowStream's rvalue-reference constructor. ArrowArrayStream is
/// trivially copyable, so clang-tidy reads std::move on it as a no-op and loses
/// track of the transfer; the constructor nulls `raw.release`, which the tests
/// check.
ArrowArrayStream&& hand_over(ArrowArrayStream& raw) { return static_cast<ArrowArrayStream&&>(raw); }

io::ArrowStream make_stream(int* release_count = nullptr, bool fail_next = false) {
    return io::ArrowStream(make_raw_stream(release_count, fail_next));
}

/// The fixture stream, calling `on_get_next` from every get_next.
io::ArrowStream make_observed_stream(std::function<void()> on_get_next) {
    ArrowArrayStream raw = make_raw_stream();
    static_cast<StreamState*>(raw.private_data)->on_get_next = std::move(on_get_next);
    return io::ArrowStream(hand_over(raw));
}

/// The fixture stream, calling `on_get_schema` from every get_schema.
io::ArrowStream make_schema_observed_stream(std::function<void()> on_get_schema) {
    ArrowArrayStream raw = make_raw_stream();
    static_cast<StreamState*>(raw.private_data)->on_get_schema = std::move(on_get_schema);
    return io::ArrowStream(hand_over(raw));
}

// ---------------------------------------------------------------------------
// Reading a stream back through the C interface.
// ---------------------------------------------------------------------------

bool is_valid(const ArrowArray& array, std::int64_t index) {
    if (array.null_count == 0 || array.buffers[0] == nullptr) return true;
    const auto* bitmap = static_cast<const std::uint8_t*>(array.buffers[0]);
    const auto bit = static_cast<unsigned>(index % 8);
    return ((static_cast<unsigned>(bitmap[index / 8]) >> bit) & 1U) != 0U;
}

struct ReadBack {
    std::vector<std::string> names;
    std::vector<std::string> formats;
    std::vector<std::optional<std::int64_t>> x;
    std::vector<std::optional<std::string>> name;
};

template <typename Offset>
std::optional<std::string> string_at(const ArrowArray& column, std::int64_t index) {
    if (!is_valid(column, index)) return std::nullopt;
    const auto* offsets = static_cast<const Offset*>(column.buffers[1]);
    const auto* chars = static_cast<const char*>(column.buffers[2]);
    return std::string(chars + offsets[index],
                       static_cast<std::size_t>(offsets[index + 1] - offsets[index]));
}

ReadBack consume(io::ArrowStream& stream) {
    ReadBack table;
    ArrowArrayStream* raw = stream.Get();

    ArrowSchema schema{};
    EXPECT_EQ(raw->get_schema(raw, &schema), 0);
    EXPECT_STREQ(schema.format, "+s");
    for (std::int64_t i = 0; i < schema.n_children; ++i) {
        table.names.emplace_back(schema.children[i]->name);
        table.formats.emplace_back(schema.children[i]->format);
    }
    schema.release(&schema);
    if (table.formats.size() != 2) return table;

    while (true) {
        ArrowArray batch{};
        const int status = raw->get_next(raw, &batch);
        EXPECT_EQ(status, 0);
        if (status != 0 || batch.release == nullptr) break;
        const ArrowArray& x = *batch.children[0];
        const ArrowArray& name = *batch.children[1];
        for (std::int64_t row = 0; row < batch.length; ++row) {
            const std::int64_t xi = batch.offset + x.offset + row;
            table.x.push_back(is_valid(x, xi)
                                  ? std::optional<std::int64_t>(
                                        static_cast<const std::int64_t*>(x.buffers[1])[xi])
                                  : std::nullopt);
            const std::int64_t ni = batch.offset + name.offset + row;
            table.name.push_back(table.formats[1] == "U" ? string_at<std::int64_t>(name, ni)
                                                         : string_at<std::int32_t>(name, ni));
        }
        batch.release(&batch);
    }
    return table;
}

void expect_fixture(const ReadBack& table) {
    EXPECT_EQ(table.names, (std::vector<std::string>{"x", "name"}));
    EXPECT_EQ(table.formats, (std::vector<std::string>{"l", "u"}));
    EXPECT_EQ(table.x, (std::vector<std::optional<std::int64_t>>{1, std::nullopt, 3}));
    EXPECT_EQ(table.name, (std::vector<std::optional<std::string>>{"a", "bc", std::nullopt}));
}

class Table : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = std::filesystem::temp_directory_path() /
               ("vallis_table_" +
                std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()));
        std::filesystem::create_directories(dir_);
    }
    void TearDown() override { std::filesystem::remove_all(dir_); }

    std::string Path(const std::string& file) const { return (dir_ / file).string(); }

    /// The names of the files in the test directory, sorted, so a test can
    /// check that no temporary file was left behind.
    std::vector<std::string> Entries() const {
        std::vector<std::string> names;
        for (const auto& entry : std::filesystem::directory_iterator(dir_)) {
            names.push_back(entry.path().filename().string());
        }
        std::sort(names.begin(), names.end());
        return names;
    }

    std::filesystem::path dir_;
};

} // namespace

// ============================================================================
// Table I/O
// ============================================================================

TEST_F(Table, ParquetRoundTripKeepsValuesAndNulls) {
    const std::string path = Path("fixture.parquet");
    io::write_table(path, make_stream());
    io::ArrowStream stream = io::read_table(path);
    ASSERT_TRUE(stream.Valid());
    expect_fixture(consume(stream));
}

TEST_F(Table, IpcRoundTripKeepsValuesAndNulls) {
    for (const char* file : {"fixture.arrow", "fixture.feather"}) {
        SCOPED_TRACE(file);
        const std::string path = Path(file);
        io::write_table(path, make_stream());
        io::ArrowStream stream = io::read_table(path);
        ASSERT_TRUE(stream.Valid());
        expect_fixture(consume(stream));
    }
}

TEST_F(Table, EveryCompressionRoundTrips) {
    const std::vector<std::pair<io::Compression, const char*>> cases = {
        {io::Compression::NONE, "none"},
        {io::Compression::ZSTD, "zstd"},
        {io::Compression::LZ4, "lz4"},
        {io::Compression::SNAPPY, "snappy"},
    };
    for (const auto& [compression, label] : cases) {
        SCOPED_TRACE(label);
        io::TableOptions options;
        options.compression = compression;
        options.parquet_row_group_size = 2;
        const std::string parquet = Path(std::string(label) + ".parquet");
        io::write_table(parquet, make_stream(), options);
        io::ArrowStream stream = io::read_table(parquet);
        expect_fixture(consume(stream));
        if (compression == io::Compression::SNAPPY) continue; // IPC has no Snappy codec
        const std::string ipc = Path(std::string(label) + ".arrow");
        io::write_table(ipc, make_stream(), options);
        io::ArrowStream ipc_stream = io::read_table(ipc);
        expect_fixture(consume(ipc_stream));
    }
}

TEST_F(Table, SnappyIpcIsRejectedAndConsumesTheStream) {
    int releases = 0;
    io::TableOptions options;
    options.compression = io::Compression::SNAPPY;
    EXPECT_THROW(io::write_table(Path("x.arrow"), make_stream(&releases), options),
                 std::invalid_argument);
    EXPECT_EQ(releases, 1);
}

TEST_F(Table, NonPositiveRowGroupSizeIsRejected) {
    io::TableOptions options;
    options.parquet_row_group_size = 0;
    EXPECT_THROW(io::write_table(Path("x.parquet"), make_stream(), options), std::invalid_argument);
}

TEST_F(Table, UppercaseExtensionIsAccepted) {
    const std::string path = Path("FIXTURE.PARQUET");
    io::write_table(path, make_stream());
    io::ArrowStream stream = io::read_table(path);
    expect_fixture(consume(stream));
}

TEST_F(Table, UnknownExtensionIsFormatError) {
    int releases = 0;
    try {
        io::write_table(Path("x.csv"), make_stream(&releases));
        FAIL() << "write_table accepted .csv";
    } catch (const io::FormatError& error) {
        const std::string message = error.what();
        EXPECT_NE(message.find(".parquet"), std::string::npos) << message;
        EXPECT_NE(message.find(".arrow"), std::string::npos) << message;
        EXPECT_NE(message.find(".feather"), std::string::npos) << message;
    }
    EXPECT_EQ(releases, 1);
    EXPECT_THROW(io::read_table(Path("x.csv")), io::FormatError);
}

TEST_F(Table, WriteConsumesTheStreamEvenWhenItThrows) {
    int releases = 0;
    io::ArrowStream stream = make_stream(&releases);
    EXPECT_THROW(io::write_table(Path("x.csv"), std::move(stream)), io::FormatError);
    // Released inside write_table, not left to the caller.
    EXPECT_FALSE(stream.Valid()); // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(releases, 1);

    io::ArrowStream failing = make_stream(&releases, /*fail_next=*/true);
    EXPECT_THROW(io::write_table(Path("x.parquet"), std::move(failing)), io::FileError);
    EXPECT_FALSE(failing.Valid()); // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(releases, 2);
}

TEST_F(Table, ReadOfMissingFileIsFileError) {
    EXPECT_THROW(io::read_table(Path("missing.parquet")), io::FileError);
    EXPECT_THROW(io::read_table(Path("missing.arrow")), io::FileError);
}

TEST_F(Table, ReadOfNonTableContentIsFileError) {
    const std::string path = Path("not_really.parquet");
    {
        std::FILE* file = std::fopen(path.c_str(), "w");
        ASSERT_NE(file, nullptr);
        std::fputs("not a parquet file", file);
        std::fclose(file);
    }
    EXPECT_THROW(io::read_table(path), io::FileError);
}

TEST_F(Table, FailedWriteReleasesTheStreamOnceAndReportsTheProducerError) {
    for (const char* file : {"broken.parquet", "broken.arrow"}) {
        SCOPED_TRACE(file);
        int releases = 0;
        try {
            io::write_table(Path(file), make_stream(&releases, /*fail_next=*/true));
            FAIL() << "write_table succeeded on a failing stream";
        } catch (const io::FileError& error) {
            EXPECT_NE(std::string(error.what()).find("fixture producer failed"), std::string::npos)
                << error.what();
        }
        EXPECT_EQ(releases, 1);
        // The partial file is removed rather than left truncated.
        EXPECT_FALSE(std::filesystem::exists(Path(file)));
    }
}

namespace {

std::string file_bytes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

} // namespace

TEST_F(Table, RewritingAFileFromItsOwnStreamKeepsTheData) {
    // read_table reads lazily, so the input is still open while write_table
    // writes the same path; recompressing a file in place must not lose it.
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        const std::string path = Path(file);
        io::write_table(path, make_stream());
        io::TableOptions options;
        options.compression = io::Compression::LZ4;
        io::write_table(path, io::read_table(path), options);
        io::ArrowStream stream = io::read_table(path);
        expect_fixture(consume(stream));
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        std::filesystem::remove(path);
    }
}

TEST_F(Table, FailedWriteOverAnExistingFileLeavesItIntact) {
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        const std::string path = Path(file);
        io::write_table(path, make_stream());
        const std::string before = file_bytes(path);
        ASSERT_FALSE(before.empty());
        EXPECT_THROW(io::write_table(path, make_stream(nullptr, /*fail_next=*/true)),
                     io::FileError);
        EXPECT_EQ(file_bytes(path), before);
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        io::ArrowStream stream = io::read_table(path);
        expect_fixture(consume(stream));
        std::filesystem::remove(path);
    }
}

TEST_F(Table, SuccessfulAndFailedWritesLeaveNoTemporaryFiles) {
    io::write_table(Path("a.parquet"), make_stream());
    io::write_table(Path("b.arrow"), make_stream());
    EXPECT_THROW(io::write_table(Path("c.parquet"), make_stream(nullptr, /*fail_next=*/true)),
                 io::FileError);
    EXPECT_THROW(io::write_table(Path("d.arrow"), make_stream(nullptr, /*fail_next=*/true)),
                 io::FileError);
    EXPECT_EQ(Entries(), (std::vector<std::string>{"a.parquet", "b.arrow"}));
}

TEST_F(Table, WriteRejectsAStreamWithoutGetSchemaOrGetNextAndLeavesNoFile) {
    for (const char* file : {"broken.parquet", "broken.arrow"}) {
        for (const bool drop_schema : {true, false}) {
            SCOPED_TRACE(std::string(file) + (drop_schema ? " get_schema" : " get_next"));
            int releases = 0;
            ArrowArrayStream raw = make_raw_stream(&releases);
            if (drop_schema) {
                raw.get_schema = nullptr;
            } else {
                raw.get_next = nullptr;
            }
            try {
                io::write_table(Path(file), io::ArrowStream(hand_over(raw)));
                ADD_FAILURE() << "write_table accepted a stream without a callback";
            } catch (const std::invalid_argument& error) {
                const char* callback = drop_schema ? "get_schema" : "get_next";
                EXPECT_NE(std::string(error.what()).find(callback), std::string::npos)
                    << error.what();
            }
            EXPECT_EQ(releases, 1);
            EXPECT_TRUE(Entries().empty());
        }
    }
}

TEST_F(Table, FailingStreamWithoutGetLastErrorIsFileErrorAndLeavesNoFile) {
    for (const char* file : {"broken.parquet", "broken.arrow"}) {
        SCOPED_TRACE(file);
        int releases = 0;
        ArrowArrayStream raw = make_raw_stream(&releases, /*fail_next=*/true);
        raw.get_last_error = nullptr;
        EXPECT_THROW(io::write_table(Path(file), io::ArrowStream(hand_over(raw))), io::FileError);
        EXPECT_EQ(releases, 1);
        EXPECT_TRUE(Entries().empty());
    }
}

TEST_F(Table, WriteLeavesTheCallersStreamUnmodified) {
    // write_table consumes the stream, so what it must not do is write into
    // the struct it was handed: the producer's release sees that struct.
    int releases = 0;
    bool had_last_error = true;
    ArrowArrayStream raw = make_raw_stream(&releases, /*fail_next=*/true);
    raw.get_last_error = nullptr;
    static_cast<StreamState*>(raw.private_data)->had_last_error_at_release = &had_last_error;
    EXPECT_THROW(io::write_table(Path("a.parquet"), io::ArrowStream(hand_over(raw))),
                 io::FileError);
    EXPECT_EQ(releases, 1);
    EXPECT_FALSE(had_last_error);
}

TEST_F(Table, TemporaryNameAddsAtMostThirteenCharacters) {
    // `.`, eight hex digits and `.tmp`, so a target name near the file
    // system's limit leaves room for its temporary file.
    constexpr std::size_t MAX_ADDED = 13;
    for (const std::string file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        std::vector<std::string> seen;
        io::write_table(Path(file), make_observed_stream([&] {
                            for (const std::string& name : Entries()) {
                                if (name != file) {
                                    seen.push_back(name);
                                }
                            }
                        }));
        ASSERT_FALSE(seen.empty());
        for (const std::string& name : seen) {
            EXPECT_EQ(name.rfind(file + ".", 0), 0U) << name;
            EXPECT_LE(name.size(), file.size() + MAX_ADDED) << name;
        }
        std::filesystem::remove(Path(file));
    }
}

TEST_F(Table, WriteOverADirectoryIsFileErrorAndLeavesNoTemporaryFile) {
    // The rename onto a directory fails, so the error is reported and the
    // finished temporary file is removed.
    std::filesystem::create_directories(Path("taken.parquet"));
    int releases = 0;
    EXPECT_THROW(io::write_table(Path("taken.parquet"), make_stream(&releases)), io::FileError);
    EXPECT_EQ(releases, 1);
    EXPECT_TRUE(std::filesystem::is_directory(Path("taken.parquet")));
    EXPECT_EQ(Entries(), std::vector<std::string>{"taken.parquet"});
}

#ifndef _WIN32

// Fault injection defined in src/detail/file_replace.cpp, outside the public API.
namespace vallis::chem::detail::test {
void SetDirectoryOpenErrorForTesting(int error) noexcept;
void SetDirectorySyncErrorForTesting(int error) noexcept;
} // namespace vallis::chem::detail::test

namespace {

using std::filesystem::perms;

/// Inject an errno into one step of the post-rename directory sync for one
/// test, and clear it afterwards so later tests sync normally.
class ScopedDirectoryFault {
public:
    using Setter = void (*)(int) noexcept;
    ScopedDirectoryFault(Setter setter, int error) : setter_(setter) { setter_(error); }
    ScopedDirectoryFault(const ScopedDirectoryFault&) = delete;
    ScopedDirectoryFault& operator=(const ScopedDirectoryFault&) = delete;
    ~ScopedDirectoryFault() { setter_(0); }

private:
    Setter setter_;
};

/// A file's permission bits as an integer, so a failure prints them readably.
unsigned permission_bits(const std::string& path) {
    return static_cast<unsigned>(std::filesystem::status(path).permissions() & perms::all);
}

/// Set the process umask for one test and restore the old one afterwards.
class ScopedUmask {
public:
    explicit ScopedUmask(mode_t mask) : previous_(::umask(mask)) {}
    ScopedUmask(const ScopedUmask&) = delete;
    ScopedUmask& operator=(const ScopedUmask&) = delete;
    ~ScopedUmask() { ::umask(previous_); }

private:
    mode_t previous_;
};

constexpr unsigned OWNER_ONLY = 0600;
constexpr unsigned OWNER_GROUP_READ = 0640;

} // namespace

TEST_F(Table, OverwriteKeepsTheTargetsPermissionBits) {
    // Under a 022 umask a freshly created file would be 0644, so 0600 and
    // 0640 surviving shows that the target's bits are carried over.
    const ScopedUmask umask(022);
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        for (const unsigned mode : {OWNER_ONLY, OWNER_GROUP_READ}) {
            SCOPED_TRACE(file);
            SCOPED_TRACE(mode);
            const std::string path = Path(file);
            io::write_table(path, make_stream());
            std::filesystem::permissions(path, static_cast<perms>(mode));
            io::write_table(path, make_stream());
            EXPECT_EQ(permission_bits(path), mode);
            io::ArrowStream stream = io::read_table(path);
            expect_fixture(consume(stream));
            std::filesystem::remove(path);
        }
    }
}

TEST_F(Table, FailedOverwriteLeavesTheTargetsPermissionBits) {
    const ScopedUmask umask(022);
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        const std::string path = Path(file);
        io::write_table(path, make_stream());
        std::filesystem::permissions(path, static_cast<perms>(OWNER_ONLY));
        const std::string before = file_bytes(path);
        EXPECT_THROW(io::write_table(path, make_stream(nullptr, /*fail_next=*/true)),
                     io::FileError);
        EXPECT_EQ(permission_bits(path), OWNER_ONLY);
        EXPECT_EQ(file_bytes(path), before);
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        std::filesystem::remove(path);
    }
}

TEST_F(Table, NewFileGetsTheUmaskDefaultPermissions) {
    // 0666 & ~027: what any newly created file gets, not the temporary
    // file's owner-only mode.
    const ScopedUmask umask(027);
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        const std::string path = Path(file);
        io::write_table(path, make_stream());
        EXPECT_EQ(permission_bits(path), OWNER_GROUP_READ);
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        std::filesystem::remove(path);
    }
}

TEST_F(Table, TemporaryFileIsOwnerOnlyWhileTheTableIsWritten) {
    // get_next runs while the temporary file is open and being written, so
    // the producer can look at it mid-write.
    const ScopedUmask umask(022);
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        std::vector<unsigned> seen;
        io::write_table(Path(file), make_observed_stream([&] {
                            for (const auto& entry : std::filesystem::directory_iterator(dir_)) {
                                if (entry.path().extension() == ".tmp") {
                                    seen.push_back(permission_bits(entry.path().string()));
                                }
                            }
                        }));
        ASSERT_FALSE(seen.empty());
        for (const unsigned mode : seen) {
            EXPECT_EQ(mode, OWNER_ONLY);
        }
        std::filesystem::remove(Path(file));
    }
}

TEST_F(Table, TemporaryFileIsTheDescriptorArrowWrites) {
    // The file created owner-only is the one Arrow fills and the one renamed
    // into place: same inode at the first get_next and at the end.
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        std::optional<ino_t> temporary_inode;
        io::write_table(Path(file), make_observed_stream([&] {
                            if (temporary_inode) {
                                return;
                            }
                            for (const auto& entry : std::filesystem::directory_iterator(dir_)) {
                                struct stat info{};
                                if (entry.path().extension() == ".tmp" &&
                                    ::stat(entry.path().c_str(), &info) == 0) {
                                    temporary_inode = info.st_ino;
                                }
                            }
                        }));
        ASSERT_TRUE(temporary_inode.has_value());
        struct stat info{};
        ASSERT_EQ(::stat(Path(file).c_str(), &info), 0);
        EXPECT_EQ(info.st_ino, *temporary_inode);
        std::filesystem::remove(Path(file));
    }
}

TEST_F(Table, WriteKeepsTheDescriptorWhenTheTemporaryLosesItsPermissions) {
    // The import calls get_schema after the temporary file is open. Taking
    // every permission bit away there makes a later reopen by name fail with
    // EACCES, while the descriptor that created the file keeps writing. The
    // target's permissions are applied to the file afterwards.
    if (::geteuid() == 0) {
        GTEST_SKIP() << "root opens files regardless of their permission bits";
    }
    const ScopedUmask umask(022);
    constexpr unsigned UMASK_DEFAULT = 0644;
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        int revoked = 0;
        io::write_table(Path(file), make_schema_observed_stream([&] {
                            for (const auto& entry : std::filesystem::directory_iterator(dir_)) {
                                std::error_code error;
                                if (entry.path().extension() == ".tmp") {
                                    std::filesystem::permissions(entry.path(), perms::none, error);
                                    revoked += error ? 0 : 1;
                                }
                            }
                        }));
        EXPECT_EQ(revoked, 1);
        EXPECT_EQ(permission_bits(Path(file)), UMASK_DEFAULT);
        io::ArrowStream stream = io::read_table(Path(file));
        expect_fixture(consume(stream));
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        std::filesystem::remove(Path(file));
    }
}

TEST_F(Table, WriteNearTheNameLimitSucceeds) {
    // A 240-byte name gives a 253-byte temporary name, under the 255-byte
    // limit common to POSIX file systems. Not run on Windows, where the
    // whole path would pass MAX_PATH unless long paths are enabled.
    constexpr std::size_t NAME_LENGTH = 240;
    for (const std::string extension : {".parquet", ".arrow"}) {
        SCOPED_TRACE(extension);
        const std::string file = std::string(NAME_LENGTH - extension.size(), 'n') + extension;
        io::write_table(Path(file), make_stream());
        io::ArrowStream stream = io::read_table(Path(file));
        expect_fixture(consume(stream));
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        std::filesystem::remove(Path(file));
    }
}

TEST_F(Table, DirectorySyncFailureIsReported) {
    const ScopedDirectoryFault fault(&vallis::chem::detail::test::SetDirectorySyncErrorForTesting,
                                     EIO);
    for (const char* file : {"fixture.parquet", "fixture.arrow"}) {
        SCOPED_TRACE(file);
        const std::string path = Path(file);
        std::ofstream(path) << "old contents";
        try {
            io::write_table(path, make_stream());
            ADD_FAILURE() << "write_table did not report the failed directory sync";
        } catch (const io::FileError& error) {
            const std::string message = error.what();
            EXPECT_NE(message.find(path), std::string::npos) << message;
            EXPECT_NE(message.find("directory could not be synced"), std::string::npos) << message;
        }
        // The rename happened before the sync failed, so the new table is in
        // place and nothing is rolled back.
        io::ArrowStream stream = io::read_table(path);
        expect_fixture(consume(stream));
        EXPECT_EQ(Entries(), std::vector<std::string>{file});
        std::filesystem::remove(path);
    }
}

TEST_F(Table, UnsupportedDirectorySyncIsBestEffort) {
    const ScopedDirectoryFault fault(&vallis::chem::detail::test::SetDirectorySyncErrorForTesting,
                                     EINVAL);
    const std::string path = Path("fixture.parquet");
    io::write_table(path, make_stream());
    io::ArrowStream stream = io::read_table(path);
    expect_fixture(consume(stream));
}

TEST_F(Table, UnreadableDirectoryIsBestEffort) {
    const ScopedDirectoryFault fault(&vallis::chem::detail::test::SetDirectoryOpenErrorForTesting,
                                     EACCES);
    const std::string path = Path("fixture.parquet");
    io::write_table(path, make_stream());
    io::ArrowStream stream = io::read_table(path);
    expect_fixture(consume(stream));
}

#endif // _WIN32

TEST_F(Table, WriteIntoAMissingDirectoryIsFileErrorAndReleasesTheStream) {
    int releases = 0;
    EXPECT_THROW(io::write_table(Path("no/such/dir/x.parquet"), make_stream(&releases)),
                 io::FileError);
    EXPECT_EQ(releases, 1);
}

TEST_F(Table, WriteOfAnEmptyStreamIsRejected) {
    EXPECT_THROW(io::write_table(Path("x.parquet"), io::ArrowStream()), std::invalid_argument);
}

TEST_F(Table, MoleculeReadOfParquetPointsToReadTable) {
    for (const char* file : {"x.parquet", "x.ARROW", "x.feather"}) {
        SCOPED_TRACE(file);
        try {
            io::read(Path(file));
            FAIL() << "io::read accepted a table path";
        } catch (const io::FormatError& error) {
            EXPECT_NE(std::string(error.what()).find("read_table"), std::string::npos)
                << error.what();
        }
        try {
            io::write(Path(file));
            FAIL() << "io::write accepted a table path";
        } catch (const io::FormatError& error) {
            EXPECT_NE(std::string(error.what()).find("write_table"), std::string::npos)
                << error.what();
        }
    }
}

// ============================================================================
// ArrowStream ownership
// ============================================================================

TEST(ArrowStream, DefaultIsInvalid) {
    io::ArrowStream stream;
    EXPECT_FALSE(stream.Valid());
    EXPECT_EQ(stream.Get()->release, nullptr);
}

TEST(ArrowStream, ConstructionTakesOwnership) {
    int releases = 0;
    ArrowArrayStream raw = make_raw_stream(&releases);
    {
        io::ArrowStream stream(hand_over(raw));
        EXPECT_EQ(raw.release, nullptr);
        EXPECT_TRUE(stream.Valid());
    }
    EXPECT_EQ(releases, 1);
}

TEST(ArrowStream, ReleaseHandsOverOwnership) {
    int releases = 0;
    ArrowArrayStream raw{};
    {
        io::ArrowStream stream = make_stream(&releases);
        raw = stream.Release();
        EXPECT_FALSE(stream.Valid());
        EXPECT_NE(raw.release, nullptr);
    }
    EXPECT_EQ(releases, 0);
    raw.release(&raw);
    EXPECT_EQ(releases, 1);
}

TEST(ArrowStream, MoveConstructionLeavesTheSourceInvalid) {
    int releases = 0;
    {
        io::ArrowStream source = make_stream(&releases);
        io::ArrowStream target(std::move(source));
        EXPECT_FALSE(source.Valid()); // NOLINT(bugprone-use-after-move)
        EXPECT_TRUE(target.Valid());
    }
    EXPECT_EQ(releases, 1);
}

TEST(ArrowStream, MoveAssignmentReleasesThePreviousStream) {
    int first_releases = 0;
    int second_releases = 0;
    {
        io::ArrowStream target = make_stream(&first_releases);
        io::ArrowStream source = make_stream(&second_releases);
        target = std::move(source);
        EXPECT_EQ(first_releases, 1);
        EXPECT_EQ(second_releases, 0);
        EXPECT_TRUE(target.Valid());
        EXPECT_FALSE(source.Valid()); // NOLINT(bugprone-use-after-move)
    }
    EXPECT_EQ(first_releases, 1);
    EXPECT_EQ(second_releases, 1);
}

TEST(ArrowStream, SelfMoveAssignmentKeepsTheStream) {
    int releases = 0;
    {
        io::ArrowStream stream = make_stream(&releases);
        io::ArrowStream& alias = stream;
        stream = std::move(alias);
        EXPECT_TRUE(stream.Valid());
        EXPECT_EQ(releases, 0);
    }
    EXPECT_EQ(releases, 1);
}

TEST(ArrowStream, IsNotCopyable) {
    static_assert(!std::is_copy_constructible_v<io::ArrowStream> &&
                  !std::is_copy_assignable_v<io::ArrowStream>);
    static_assert(std::is_nothrow_move_constructible_v<io::ArrowStream> &&
                  std::is_nothrow_move_assignable_v<io::ArrowStream>);
}
