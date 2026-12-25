#pragma once

/// \file ct_writer.h
/// \brief Writes Mol as Maestro CT blocks with maeparser (not installed).

#include <memory>
#include <ostream>
#include <string>

#include "mol.h"
#include "vallis/chem/io/maestro/config.h"

namespace vallis::chem::io::maestro::detail {

/// Layer 1 writer: converts Mol IR to Maestro file format.
///
/// Uses a pimpl pattern to keep maeparser (private dependency) out of
/// the public header. Supports plain text and gzip-compressed output.
class CtWriter {
public:
    /// Construct from filename. Compression inferred from extension.
    ///
    /// :param filename: Output file path (.mae or .mae.gz/.maegz).
    /// :param mode: WRITE_CREATE (default) or WRITE_APPEND.
    /// :raises io::Error: If APPEND mode with compressed filename.
    /// :raises io::FileError: If file cannot be opened.
    explicit CtWriter(const std::string& filename, WriteMode mode = WRITE_CREATE);

    /// Construct from shared ostream.
    ///
    /// :param stream: Output stream (caller retains ownership via shared_ptr).
    /// :param mode: WRITE_CREATE (default) or WRITE_APPEND.
    /// :raises io::FileError: If the stream is null or in a failed state, or if
    ///     maeparser cannot write to it.
    explicit CtWriter(std::shared_ptr<std::ostream> stream, WriteMode mode = WRITE_CREATE);

    ~CtWriter();

    CtWriter(CtWriter&&) noexcept;
    CtWriter& operator=(CtWriter&&) noexcept;
    CtWriter(const CtWriter&) = delete;
    CtWriter& operator=(const CtWriter&) = delete;

    /// Write a single Mol as one CT block.
    ///
    /// :param mol: The molecule IR to write.
    /// :returns: True on success, false if the stream is in a failed state after
    ///     writing.
    /// :raises io::Error: If writer is closed.
    bool Write(const Mol& mol);

    /// Flush and release the underlying stream.
    ///
    /// Calling Close on a closed writer does nothing and returns true.
    ///
    /// :returns: True on success, false if the stream is in a failed state after
    ///     flushing, including a failure left by an earlier Write.
    bool Close();

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace vallis::chem::io::maestro::detail
