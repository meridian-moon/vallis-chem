/// \file table.cpp
/// \brief Implementation of read_table and write_table: format selection,
/// argument checks and stream ownership. The Arrow code is in table_arrow.cpp
/// (see table_internal.h for the split).

#include "vallis/chem/io/table.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <memory>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

#include "table_internal.h"
#include "vallis/chem/io/exceptions.h"

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <share.h>
#include <sys/stat.h>
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace vallis::chem::io {

namespace detail {

namespace {

bool ends_with_ci(const std::string& text, const std::string& suffix) {
    if (text.size() < suffix.size()) {
        return false;
    }
    return std::equal(suffix.begin(), suffix.end(),
                      text.end() - static_cast<std::ptrdiff_t>(suffix.size()), [](char a, char b) {
                          return std::tolower(static_cast<unsigned char>(a)) ==
                                 std::tolower(static_cast<unsigned char>(b));
                      });
}

} // namespace

std::optional<TableFormat> table_format(const std::string& path) {
    if (ends_with_ci(path, ".parquet")) {
        return TableFormat::PARQUET;
    }
    if (ends_with_ci(path, ".arrow") || ends_with_ci(path, ".feather")) {
        return TableFormat::IPC;
    }
    return std::nullopt;
}

void reject_table_path(const std::string& path) {
    if (table_format(path)) {
        throw FormatError("io: '" + path + "' is a table format; use read_table/write_table");
    }
}

} // namespace detail

namespace {

detail::TableFormat require_table_format(const std::string& path) {
    auto format = detail::table_format(path);
    if (!format) {
        throw FormatError("io: '" + path +
                          "' is not a table file; read_table and write_table accept "
                          ".parquet, .arrow and .feather");
    }
    return *format;
}

/// The filesystem path for a UTF-8 path string, the encoding Arrow assumes for
/// the same string. On POSIX both are the bytes as given; on Windows a plain
/// std::string would be read in the ANSI code page instead.
std::filesystem::path filesystem_path(const std::string& path) {
    return {std::u8string(path.begin(), path.end())};
}

/// A fresh name for the temporary file a write of `path` goes to: `path`
/// plus `.`, eight hex digits and `.tmp`, thirteen characters in all, so a
/// target name near the file system's 255-byte limit still leaves room. It is
/// in the target's directory, so renaming it over the target never crosses
/// filesystems. The random part keeps concurrent writers, in this process or
/// others, from choosing the same name; the counter mixed into it separates
/// writers in this process should the random device repeat. A clash that
/// remains is caught by O_EXCL and retried with a new name.
std::string temporary_path(const std::string& path) {
    static std::atomic<std::uint32_t> counter{0};
    std::random_device device;
    // Multiplying by an odd constant is a bijection on 32 bits, so distinct
    // counter values still give distinct names if the device repeats.
    const std::uint32_t mixed =
        static_cast<std::uint32_t>(device()) ^ (counter.fetch_add(1) * 0x9E3779B9U);
    std::ostringstream name;
    name << path << '.' << std::hex << std::setw(8) << std::setfill('0') << mixed << ".tmp";
    return name.str();
}

/// The temporary file a write goes to: its name and, on POSIX, the descriptor
/// it was created with (-1 on Windows, where Arrow opens it by name).
struct Temporary {
    std::string name;
    int descriptor = -1;
};

/// Create the file `name` if nothing is there yet, readable and writable by
/// its owner only. Returns the errno value of the failure (EEXIST when the
/// name is taken), or 0 with `descriptor` set to the open file on POSIX and
/// left at -1 on Windows.
int create_owner_only(const std::string& name, int& descriptor) {
#ifdef _WIN32
    int opened = -1;
    const errno_t error =
        _wsopen_s(&opened, filesystem_path(name).c_str(),
                  _O_CREAT | _O_EXCL | _O_WRONLY | _O_BINARY, _SH_DENYNO, _S_IREAD | _S_IWRITE);
    if (error != 0) {
        return error;
    }
    _close(opened);
    descriptor = -1;
#else
    do {
        descriptor =
            ::open(name.c_str(), O_CREAT | O_EXCL | O_WRONLY | O_CLOEXEC, S_IRUSR | S_IWUSR);
    } while (descriptor == -1 && errno == EINTR);
    if (descriptor == -1) {
        return errno;
    }
#endif
    return 0;
}

/// Create the temporary file a write of `path` goes to.
///
/// The file is created empty and owner-only before Arrow writes to it, so the
/// table is never streamed into a file other users can read. O_EXCL makes
/// sure the name is new, so two writers never share a file. On POSIX the
/// descriptor from the creation is what Arrow writes through, so no other
/// file can be swapped in under the name between creation and writing. On
/// Windows Arrow reopens the file by name (FileOutputStream opens an existing
/// file with truncation, which keeps its access); a user who can write to the
/// directory could swap it in between, but such a user can replace `path`
/// itself anyway.
Temporary create_temporary(const std::string& path) {
    constexpr int ATTEMPTS = 8;
    Temporary temporary;
    int error = EEXIST;
    for (int attempt = 0; attempt < ATTEMPTS && error == EEXIST; ++attempt) {
        temporary.name = temporary_path(path);
        error = create_owner_only(temporary.name, temporary.descriptor);
    }
    if (error != 0) {
        throw FileError("io: cannot write '" + path + "': cannot create the temporary file '" +
                        temporary.name + "': " + std::generic_category().message(error));
    }
    return temporary;
}

#ifndef _WIN32
/// The permission bits a file newly created at `path` gets, or nullopt.
///
/// This is 0666 less the umask, or what the directory's default ACL gives.
/// Rather than computing it, an empty probe file is created next to `path`
/// with mode 0666 and its mode read back, so the kernel applies the same rules
/// it would to any new file. Reading the umask instead would mean setting it
/// (umask(2) only sets), which changes it for a moment for every thread in
/// the process.
std::optional<std::filesystem::perms> new_file_permissions(const std::string& path) {
    const std::string probe = temporary_path(path);
    int descriptor = -1;
    do {
        descriptor = ::open(probe.c_str(), O_CREAT | O_EXCL | O_WRONLY | O_CLOEXEC,
                            S_IRUSR | S_IWUSR | S_IRGRP | S_IWGRP | S_IROTH | S_IWOTH);
    } while (descriptor == -1 && errno == EINTR);
    if (descriptor == -1) {
        return std::nullopt;
    }
    struct stat info{};
    const bool known = ::fstat(descriptor, &info) == 0;
    ::close(descriptor);
    ::unlink(probe.c_str());
    if (!known) {
        return std::nullopt;
    }
    return static_cast<std::filesystem::perms>(info.st_mode) & std::filesystem::perms::all;
}
#endif

/// Give the finished temporary file the permission bits `path` should end up
/// with: those of the file already at `path` (followed through a symbolic
/// link), or those of a newly created file when there is none.
///
/// Only the read, write and execute bits are copied, never set-user-ID,
/// set-group-ID or sticky. Owner, group, ACLs and extended attributes are not
/// copied: changing the owner needs privileges the writer usually lacks. When
/// the bits cannot be read or set, the file stays owner-only, which is never
/// broader than intended.
///
/// On Windows std::filesystem::permissions maps only the read-only attribute,
/// and a file created there already takes its access from the directory, as
/// any new file does, so nothing is changed.
void apply_target_permissions(const std::string& temporary, const std::string& path) {
#ifdef _WIN32
    (void)temporary;
    (void)path;
#else
    namespace fs = std::filesystem;
    std::error_code error;
    const fs::file_status target = fs::status(filesystem_path(path), error);
    std::optional<fs::perms> bits;
    if (!error && fs::is_regular_file(target)) {
        bits = target.permissions() & fs::perms::all;
    } else {
        bits = new_file_permissions(path);
    }
    if (bits) {
        fs::permissions(filesystem_path(temporary), *bits, fs::perm_options::replace, error);
    }
#endif
}

/// Remove a temporary file, ignoring errors: it runs while another failure
/// is being reported.
void remove_temporary(const std::string& temporary) {
    if (temporary.empty()) {
        return;
    }
    std::error_code ignored;
    std::filesystem::remove(filesystem_path(temporary), ignored);
}

#ifndef _WIN32
/// Errors the tests inject into the directory sync after a rename (0 for
/// none), set through the test namespace below. A real failure of either call
/// cannot be provoked portably from a test.
std::atomic<int> injected_directory_open_error{0};
std::atomic<int> injected_directory_sync_error{0};

/// open(2) a directory for fsync, retrying on EINTR. Returns -1 with errno set
/// on failure.
int open_directory(const char* directory) noexcept {
    if (const int injected = injected_directory_open_error.load(); injected != 0) {
        errno = injected;
        return -1;
    }
    int descriptor = -1;
    do {
        descriptor = ::open(directory, O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    } while (descriptor == -1 && errno == EINTR);
    return descriptor;
}

/// fsync(2) a descriptor, retrying on EINTR. Returns -1 with errno set on
/// failure.
int sync_descriptor(int descriptor) noexcept {
    if (const int injected = injected_directory_sync_error.load(); injected != 0) {
        errno = injected;
        return -1;
    }
    int result = -1;
    do {
        result = ::fsync(descriptor);
    } while (result == -1 && errno == EINTR);
    return result;
}

/// Throw the FileError for a directory sync that failed after the rename.
[[noreturn]] void throw_directory_sync_error(const std::string& path, const std::string& reason) {
    throw FileError("io: the table was written to '" + path +
                    "', but its directory could not be synced (" + reason +
                    "), so the replacement may not survive a crash");
}

/// Flush the directory holding `path` to disk, so the rename into it survives
/// a crash, or throw FileError.
///
/// The rename has already happened, so the new table stays in place when this
/// throws: rolling it back would need another rename that could fail the same
/// way. Two failures are skipped instead, because no caller could do better:
/// a directory the process may write but not read (open fails with EACCES or
/// EPERM), and a file system that cannot sync a directory (fsync fails with
/// EINVAL, ENOTSUP or EOPNOTSUPP). There the rename is not made durable.
void sync_directory_of(const std::string& path) {
    std::filesystem::path directory;
    try {
        directory = filesystem_path(path).parent_path();
        if (directory.empty()) {
            directory = ".";
        }
    } catch (const std::exception& error) {
        throw_directory_sync_error(path, error.what());
    }
    const int descriptor = open_directory(directory.c_str());
    if (descriptor == -1) {
        const int error = errno;
        if (error == EACCES || error == EPERM) {
            return;
        }
        throw_directory_sync_error(path, "open: " + std::generic_category().message(error));
    }
    const int result = sync_descriptor(descriptor);
    const int error = errno;
    ::close(descriptor);
    if (result == 0 || error == EINVAL || error == ENOTSUP || error == EOPNOTSUPP) {
        return;
    }
    throw_directory_sync_error(path, "fsync: " + std::generic_category().message(error));
}
#endif

/// Move the finished temporary file over `path`, replacing any file there, or
/// remove it and throw FileError.
///
/// On POSIX this is rename(2), which replaces `path` atomically, followed by
/// a sync of the directory so the rename is durable (see sync_directory_of,
/// which can throw with the new file already in place). On Windows it is
/// MoveFileExW with MOVEFILE_REPLACE_EXISTING and MOVEFILE_WRITE_THROUGH,
/// which returns only once the move is on disk. There the replace fails if
/// another process holds `path` open without delete sharing; that surfaces as
/// a FileError and leaves the old file as it was. A stream from read_table
/// over the same file is released before this runs, so it does not count.
void replace_with(const std::string& temporary, const std::string& path) {
    std::error_code error;
#ifdef _WIN32
    if (MoveFileExW(filesystem_path(temporary).c_str(), filesystem_path(path).c_str(),
                    MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) == 0) {
        error = std::error_code(static_cast<int>(GetLastError()), std::system_category());
    }
#else
    std::filesystem::rename(filesystem_path(temporary), filesystem_path(path), error);
#endif
    if (error) {
        remove_temporary(temporary);
        throw FileError("io: cannot write '" + path + "': cannot replace it with the written '" +
                        temporary + "': " + error.message());
    }
#ifndef _WIN32
    sync_directory_of(path);
#endif
}

/// A private stream that owns the caller's stream and forwards every callback
/// to it, supplying an empty get_last_error when the producer left it null.
/// Arrow's importer calls get_last_error unchecked, and the caller's struct
/// was handed over to be consumed, not modified.
struct ForwardedStream {
    ArrowArrayStream inner;

    static int get_schema(ArrowArrayStream* stream, ArrowSchema* out) {
        ArrowArrayStream& inner = from(stream)->inner;
        return inner.get_schema(&inner, out);
    }

    static int get_next(ArrowArrayStream* stream, ArrowArray* out) {
        ArrowArrayStream& inner = from(stream)->inner;
        return inner.get_next(&inner, out);
    }

    static const char* get_last_error(ArrowArrayStream* stream) {
        ArrowArrayStream& inner = from(stream)->inner;
        return inner.get_last_error != nullptr ? inner.get_last_error(&inner) : nullptr;
    }

    static void release(ArrowArrayStream* stream) {
        std::unique_ptr<ForwardedStream> state(from(stream));
        if (state->inner.release != nullptr) {
            state->inner.release(&state->inner);
        }
        stream->release = nullptr;
    }

    static ForwardedStream* from(ArrowArrayStream* stream) {
        return static_cast<ForwardedStream*>(stream->private_data);
    }
};

/// Take ownership of `inner`, which has get_schema and get_next, behind a
/// stream whose callbacks are all set.
ArrowStream forward_stream(ArrowStream&& inner) {
    auto state = std::make_unique<ForwardedStream>(ForwardedStream{inner.Release()});
    ArrowArrayStream wrapper{};
    wrapper.get_schema = &ForwardedStream::get_schema;
    wrapper.get_next = &ForwardedStream::get_next;
    wrapper.get_last_error = &ForwardedStream::get_last_error;
    wrapper.release = &ForwardedStream::release;
    wrapper.private_data = state.release();
    // The rvalue parameter marks the ownership hand-off; the struct itself is trivially copyable.
    // NOLINTNEXTLINE(performance-move-const-arg)
    return ArrowStream(std::move(wrapper));
}

} // namespace

void write_table(const std::string& path, ArrowStream&& stream, const TableOptions& options) {
    // Own the stream from here on, so it is released on every path out of
    // this function, the throwing ones included.
    ArrowStream owned(std::move(stream));
    const detail::TableFormat format = require_table_format(path);
    if (!owned.Valid()) {
        throw std::invalid_argument("io: write_table was given an empty stream");
    }
    // Arrow's importer calls these callbacks without checking them, so a broken
    // producer that leaves one null would crash the process instead of failing.
    ArrowArrayStream* raw = owned.Get();
    if (raw->get_schema == nullptr) {
        throw std::invalid_argument("io: write_table was given a stream with no get_schema");
    }
    if (raw->get_next == nullptr) {
        throw std::invalid_argument("io: write_table was given a stream with no get_next");
    }
    if (options.parquet_row_group_size <= 0) {
        throw std::invalid_argument("io: the Parquet row group size must be positive");
    }
    if (format == detail::TableFormat::IPC && options.compression == Compression::SNAPPY) {
        throw std::invalid_argument(
            "io: Arrow IPC files support NONE, ZSTD or LZ4 compression, not SNAPPY");
    }
    // Write to a temporary file and rename it into place, so an existing file
    // at `path` is never truncated: it survives a failed write intact, and a
    // stream reading it lazily (read_table of the same path) is not cut short.
    ArrowStream forwarded = forward_stream(std::move(owned));
    const Temporary temporary = create_temporary(path);
    try {
        // The writers take over the descriptor at once and close it on every
        // path, so nothing here needs to.
        if (format == detail::TableFormat::PARQUET) {
            detail::write_parquet(path, temporary.name, temporary.descriptor, forwarded.Get(),
                                  options);
        } else {
            detail::write_ipc(path, temporary.name, temporary.descriptor, forwarded.Get(), options);
        }
        apply_target_permissions(temporary.name, path);
    } catch (const std::runtime_error& error) {
        // The writers remove their file on failure already; this repeats it
        // for anything thrown outside their cleanup.
        remove_temporary(temporary.name);
        throw FileError(error.what());
    } catch (...) {
        remove_temporary(temporary.name);
        throw;
    }
    replace_with(temporary.name, path);
}

ArrowStream read_table(const std::string& path) {
    const detail::TableFormat format = require_table_format(path);
    ArrowStream stream;
    try {
        if (format == detail::TableFormat::PARQUET) {
            detail::read_parquet(path, stream.Get());
        } else {
            detail::read_ipc(path, stream.Get());
        }
    } catch (const std::runtime_error& error) {
        throw FileError(error.what());
    }
    return stream;
}

#ifndef _WIN32
// Fault injection for the tests, which declare these themselves; they are not
// part of the public API.
namespace test {

/// Make every directory open in write_table's post-rename sync fail with
/// `error` (an errno value), or behave normally again when it is 0.
void SetDirectoryOpenErrorForTesting(int error) noexcept {
    injected_directory_open_error.store(error);
}

/// Make every directory fsync in write_table's post-rename sync fail with
/// `error` (an errno value), or behave normally again when it is 0.
void SetDirectorySyncErrorForTesting(int error) noexcept {
    injected_directory_sync_error.store(error);
}

} // namespace test
#endif

} // namespace vallis::chem::io
