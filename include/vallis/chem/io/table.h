#pragma once

/// \file table.h
/// \brief Arrow and Parquet table files, read and written as Arrow C streams.
///
/// Table I/O is separate from molecule I/O: a table is not a molecule record,
/// so these formats are not in the FormatRegistry, and io::read and io::write
/// refuse their extensions. The format comes from the extension, compared
/// case-insensitively: `.parquet` is Parquet; `.arrow` and `.feather` are the
/// Arrow IPC file format (Feather version 2 is that format).

#include <cstdint>
#include <string>

#include "vallis/chem/io/arrow_stream.h"

namespace vallis::chem::io {

/// \brief Compression codec for a table file.
///
/// Parquet supports every codec. Arrow IPC files support NONE, ZSTD and LZ4
/// (LZ4 frame); SNAPPY there is rejected.
enum class Compression { NONE, ZSTD, LZ4, SNAPPY };

/// \brief Options for write_table.
struct TableOptions {
    /// \brief Codec for Parquet column chunks and for IPC record batch bodies.
    Compression compression = Compression::ZSTD;
    /// \brief Maximum rows per Parquet row group; must be positive. IPC
    ///     files keep the producer's batches as they come.
    std::int64_t parquet_row_group_size = 65536;
};

/// \brief Write a stream to a Parquet or Arrow IPC file.
///
/// The stream is consumed on every path, including failures: it is released
/// before this function returns or throws.
///
/// The write is an atomic, durable replace. The table goes to a temporary
/// file in the same directory (`path` plus `.`, eight hex digits and `.tmp`,
/// so a name up to 242 bytes fits the common 255-byte limit), which is
/// flushed to disk and then renamed over `path`; on POSIX the directory is
/// flushed after the rename, and on Windows the rename is made with
/// MOVEFILE_WRITE_THROUGH. After a crash, `path` holds the old table or the
/// complete new one. On macOS this covers a process or system crash but not
/// a power loss, because fsync there does not flush the drive's write cache
/// (F_FULLFSYNC would). On POSIX, when the directory can be written but not
/// read, or its file system does not support syncing a directory, the rename
/// itself is not made durable and no error is reported. A file already at
/// `path` is left unchanged when the
/// write fails, and the temporary file is removed. Since the old file is
/// never truncated, rewriting a file from its own stream
/// (`write_table(path, read_table(path), options)`) is supported. The
/// directory needs space for a second copy of the table while both files
/// exist.
///
/// On POSIX the table is written through the descriptor that created the
/// temporary file, so no other file can be swapped in under its name. When
/// nothing is at `path` yet, an empty probe file (a temporary name of the
/// same form) is created next to it for a moment to learn the permission bits
/// a new file gets. On Windows a file at `path` that another process holds
/// open without delete sharing makes the replace fail with FileError and is
/// left as it was; that case is not covered by the tests.
///
/// The new file takes the permission bits of the file it replaces (read,
/// write and execute only), or, when there was none, those any newly created
/// file gets (0666 less the umask on POSIX). The temporary file is readable
/// and writable by its owner only while the table is written. The replaced
/// file's owner, group, ACLs, extended attributes and hard links are not
/// carried over, and a symbolic link at `path` is replaced by the new file,
/// not written through. On Windows the file takes its access from the
/// directory, as any new file does.
///
/// \param path Output path; its extension selects the format.
/// \param stream The table to write, with the producer's schema and metadata.
/// \param options Compression and Parquet row group size.
/// \throws FormatError When the extension is not `.parquet`, `.arrow` or
///     `.feather`.
/// \throws std::invalid_argument When `stream` is invalid or has no `get_schema`
///     or `get_next` callback, the row group size is not positive, or the codec
///     is SNAPPY for an IPC file. A stream with no `get_last_error` is accepted;
///     a failure it reports then carries no producer text.
/// \throws FileError When the file cannot be written or replaced, or the
///     producer reports an error; the message is Arrow's (or the producer's).
///     On POSIX it can also arrive after `path` was replaced: when the
///     directory cannot be synced after the rename, the new table stays at
///     `path` and the message says the replacement may not survive a crash.
void write_table(const std::string& path, ArrowStream&& stream, const TableOptions& options = {});

/// \brief Open a Parquet or Arrow IPC file as a stream.
///
/// The file is opened and its schema read here; record batches are read as the
/// consumer pulls them, so an error in the file body surfaces from the
/// stream's `get_next`.
///
/// \param path Input path; its extension selects the format.
/// \returns A valid stream over the file's record batches.
/// \throws FormatError When the extension is not `.parquet`, `.arrow` or
///     `.feather`.
/// \throws FileError When the file cannot be opened or is not a valid file of
///     that format; the message is Arrow's.
ArrowStream read_table(const std::string& path);

} // namespace vallis::chem::io
