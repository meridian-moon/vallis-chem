#pragma once

/// \file table_internal.h
/// \brief The split between table I/O's public functions and its Arrow code
/// (not installed).
///
/// table.cpp holds read_table and write_table. It includes no Arrow headers,
/// so it builds with the library's default visibility and the two functions
/// are exported. table_arrow.cpp holds the Arrow C++ code behind them; it
/// builds in vallis_chem_arrow_objects with hidden visibility, so nothing of
/// Arrow's is exported (see CMakeLists.txt). Only C stream structs cross
/// between the two.
///
/// The Arrow side throws only standard exceptions (std::runtime_error for an
/// Arrow failure), which table.cpp turns into io::FileError. io's exception
/// classes are all inline, so every file that throws one emits its type_info;
/// keeping them out of the hidden-visibility objects means callers outside
/// the library catch the same io types they always have.

#include <optional>
#include <string>

#include "vallis/chem/io/detail/arrow_abi.h"
#include "vallis/chem/io/table.h"

namespace vallis::chem::io::detail {

enum class TableFormat { PARQUET, IPC };

/// \brief The table format a path's extension names, compared
/// case-insensitively, or nullopt. Defined in table.cpp.
std::optional<TableFormat> table_format(const std::string& path);

/// \brief Throw FormatError, pointing to read_table/write_table, when `path`
/// names a table format. Tables are not molecule records, so their formats are
/// not registered; io::read and io::write call this first.
void reject_table_path(const std::string& path);

/// \brief Write `stream` as Parquet to the file `output_file`, removing it on
/// failure. `path` is the table's final path, which error messages name;
/// table.cpp passes a temporary file next to it as `output_file` and renames
/// that over `path` once this returns. `output_descriptor` is a descriptor
/// open for writing on `output_file`, which this takes over and closes on
/// every path, or -1 to open `output_file` by name. The file's contents are
/// flushed to disk (fsync, or _commit on Windows) before it is closed.
/// `stream` is valid. Arrow moves it into its reader, which releases it
/// before this returns or throws (so a producer reading `path` has closed it
/// by then); were the import to fail without moving it, the caller's
/// ArrowStream would still release it.
/// \throws std::runtime_error With Arrow's message.
void write_parquet(const std::string& path, const std::string& output_file, int output_descriptor,
                   ArrowArrayStream* stream, const TableOptions& options);

/// \brief Write `stream` as an Arrow IPC file to `output_file`; as
/// write_parquet.
/// The codec is not SNAPPY, which table.cpp refuses for IPC.
/// \throws std::runtime_error With Arrow's message.
void write_ipc(const std::string& path, const std::string& output_file, int output_descriptor,
               ArrowArrayStream* stream, const TableOptions& options);

/// \brief Open `path` as Parquet and export it into the empty `out`.
/// \throws std::runtime_error With Arrow's message.
void read_parquet(const std::string& path, ArrowArrayStream* out);

/// \brief Open `path` as an Arrow IPC file and export it into the empty `out`.
/// \throws std::runtime_error With Arrow's message.
void read_ipc(const std::string& path, ArrowArrayStream* out);

} // namespace vallis::chem::io::detail
