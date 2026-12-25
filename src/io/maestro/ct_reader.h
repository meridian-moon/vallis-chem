#pragma once

/// \file ct_reader.h
/// \brief Reads Maestro CT blocks into Mol with maeparser (not installed).

#include <istream>
#include <memory>
#include <string>

#include "mol.h"

namespace vallis::chem::io::maestro::detail {

/// Reads Maestro format files (.mae, .mae.gz, .maegz) into Mol objects.
///
/// Wraps the maeparser library to sequentially read CT blocks from a Maestro
/// file. Each call to Read() populates a Mol with atom coordinates,
/// bond connectivity, and associated properties.
///
/// Example::
///
///     CtReader reader("input.mae");
///     Mol mol;
///     while (reader.Read(mol)) {
///         // process mol
///     }
class CtReader {
public:
    /// Constructs a reader from a filename.
    ///
    /// :param filename: Path to a Maestro file (.mae or .mae.gz).
    /// :raises io::FileError: If the file cannot be opened.
    explicit CtReader(const std::string& filename);

    /// Constructs a reader from an input stream.
    ///
    /// :param stream: Shared pointer to an input stream.
    /// :raises io::FileError: If the stream is null or in a failed state, or if
    ///     maeparser cannot read from it.
    explicit CtReader(std::shared_ptr<std::istream> stream);

    /// Reads the next CT block into a Mol.
    ///
    /// Clears and repopulates the provided Mol with data from the
    /// next CT block in the file. Returns false at end of file.
    ///
    /// :param mol: Mol to populate.
    /// :returns: True if a molecule was read, false at end of file.
    /// :raises io::FormatError: If the CT block is malformed, or if the gzip data of a
    ///     file this reader opened is corrupt or truncated. CT blocks decompressed
    ///     before the damage was found are returned first.
    bool Read(Mol& mol);

    ~CtReader();

    CtReader(const CtReader&) = delete;
    CtReader& operator=(const CtReader&) = delete;
    CtReader(CtReader&&) noexcept;
    CtReader& operator=(CtReader&&) noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> pimpl_;
};

} // namespace vallis::chem::io::maestro::detail
