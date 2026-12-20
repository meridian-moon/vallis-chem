/// \file table.cpp
/// \brief Implementation of read_table and write_table: format selection,
/// argument checks and stream ownership. The Arrow code is in table_arrow.cpp
/// (see table_internal.h for the split).

#include "vallis/chem/io/table.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <stdexcept>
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
    return std::equal(suffix.begin(), suffix.end(), text.end() - static_cast<std::ptrdiff_t>(suffix.size()),
                      [](char a, char b) {
                          return std::tolower(static_cast<unsigned char>(a)) ==
                                 std::tolower(static_cast<unsigned char>(b));
                      });
}

}  // namespace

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

}  // namespace detail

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

}  // namespace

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
    try {
        if (format == detail::TableFormat::PARQUET) {
            detail::write_parquet(path, owned.Get(), options);
        } else {
            detail::write_ipc(path, owned.Get(), options);
        }
    } catch (const std::runtime_error& error) {
        throw FileError(error.what());
    }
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

}  // namespace vallis::chem::io
