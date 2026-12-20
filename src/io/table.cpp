/// \file table.cpp
/// \brief Implementation of read_table and write_table: format selection,
/// argument checks and stream ownership. The Arrow code is in table_arrow.cpp
/// (see table_internal.h for the split).

#include "vallis/chem/io/table.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

#include "table_internal.h"
#include "vallis/chem/io/exceptions.h"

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
        throw FormatError("MolIO: '" + path + "' is a table format; use read_table/write_table");
    }
}

} // namespace detail

namespace {

detail::TableFormat require_table_format(const std::string& path) {
    auto format = detail::table_format(path);
    if (!format) {
        throw FormatError("MolIO: '" + path +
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

/// A fresh name for the temporary file a write of `path` goes to: `path` plus
/// a random suffix and `.tmp`. It is in the target's directory, so renaming it
/// over the target never crosses filesystems. The random part keeps
/// concurrent writers, in this process or others, from sharing a file; the
/// counter separates writers in this process should the random device repeat.
std::string temporary_path(const std::string& path) {
    static std::atomic<std::uint64_t> counter{0};
    std::random_device device;
    const std::uint64_t random = (static_cast<std::uint64_t>(device()) << 32U) ^ device();
    std::ostringstream name;
    name << path << '.' << std::hex << random << '.' << counter.fetch_add(1) << ".tmp";
    return name.str();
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

/// Move the finished temporary file over `path`, replacing any file there, or
/// remove it and throw FileError.
///
/// std::filesystem::rename replaces an existing file on POSIX, atomically
/// (rename(2)), and on Windows, where the standard library uses
/// MoveFileExW(MOVEFILE_REPLACE_EXISTING). On Windows the replace fails if
/// another process holds `path` open without delete sharing; that surfaces as
/// a FileError and leaves the old file as it was. A stream from read_table
/// over the same file is released before this runs, so it does not count.
void replace_with(const std::string& temporary, const std::string& path) {
    std::error_code error;
    std::filesystem::rename(filesystem_path(temporary), filesystem_path(path), error);
    if (error) {
        remove_temporary(temporary);
        throw FileError("MolIO: cannot write '" + path + "': cannot replace it with the written '" +
                        temporary + "': " + error.message());
    }
}

} // namespace

void write_table(const std::string& path, ArrowStream&& stream, const TableOptions& options) {
    // Own the stream from here on, so it is released on every path out of
    // this function, the throwing ones included.
    ArrowStream owned(std::move(stream));
    const detail::TableFormat format = require_table_format(path);
    if (!owned.Valid()) {
        throw std::invalid_argument("MolIO: write_table was given an empty stream");
    }
    if (options.parquet_row_group_size <= 0) {
        throw std::invalid_argument("MolIO: the Parquet row group size must be positive");
    }
    if (format == detail::TableFormat::IPC && options.compression == Compression::SNAPPY) {
        throw std::invalid_argument(
            "MolIO: Arrow IPC files support NONE, ZSTD or LZ4 compression, not SNAPPY");
    }
    // Write to a temporary file and rename it into place, so an existing file
    // at `path` is never truncated: it survives a failed write intact, and a
    // stream reading it lazily (read_table of the same path) is not cut short.
    std::string temporary;
    try {
        temporary = temporary_path(path);
        if (format == detail::TableFormat::PARQUET) {
            detail::write_parquet(path, temporary, owned.Get(), options);
        } else {
            detail::write_ipc(path, temporary, owned.Get(), options);
        }
    } catch (const std::runtime_error& error) {
        // The writers remove their file on failure already; this repeats it
        // for anything thrown outside their cleanup.
        remove_temporary(temporary);
        throw FileError(error.what());
    } catch (...) {
        remove_temporary(temporary);
        throw;
    }
    replace_with(temporary, path);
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

} // namespace vallis::chem::io
