#pragma once

/// \file maestro_writer.h
/// \brief Writes OpenEye molecules to Maestro files (.mae, .mae.gz, .maegz).

#include <memory>
#include <string>

#include <oechem.h>

#include "vallis/chem/io/maestro/config.h"

namespace vallis::chem::io {

/// Writes OpenEye molecules to a Maestro file.
///
/// A multi-conformer molecule is written as one CT block per conformer. The writer
/// runs no perception: it writes only what is already on the molecule.
///
/// Example::
///
///     MaestroWriter writer("output.mae");
///     writer.Write(mol);
///     writer.Close();
class MaestroWriter {
public:
    /// Constructs a writer for a file; a .mae.gz or .maegz name (any letter case)
    /// writes gzip.
    ///
    /// :param filename: Output file path.
    /// :param mode: WRITE_CREATE (default) or WRITE_APPEND.
    /// :raises io::Error: If ``mode`` is WRITE_APPEND and the name is a gzip name.
    /// :raises io::FileError: If the file cannot be opened.
    explicit MaestroWriter(const std::string& filename,
                           maestro::WriteMode mode = maestro::WRITE_CREATE);

    /// Constructs a writer for a file with a configuration.
    ///
    /// :param filename: Output file path.
    /// :param config: Write mode and default owner.
    /// :raises io::Error: If the mode is WRITE_APPEND and the name is a gzip name.
    /// :raises io::FileError: If the file cannot be opened.
    MaestroWriter(const std::string& filename, const maestro::WriterConfig& config);

    /// Constructs a writer for an OpenEye output stream, which must outlive the writer and
    /// stay open until the writer is closed, because Close flushes it to detect write errors.
    ///
    /// :param ofs: An open OpenEye output file stream.
    /// :param mode: WRITE_CREATE (default) or WRITE_APPEND.
    /// :raises io::FileError: If the stream is not open.
    explicit MaestroWriter(OEPlatform::oeofstream& ofs,
                           maestro::WriteMode mode = maestro::WRITE_CREATE);

    /// Constructs a writer for an OpenEye output stream with a configuration.
    ///
    /// :param ofs: An open OpenEye output file stream.
    /// :param config: Write mode and default owner.
    /// :raises io::FileError: If the stream is not open.
    MaestroWriter(OEPlatform::oeofstream& ofs, const maestro::WriterConfig& config);

    /// Closes the writer, as Close() does, but drops a failure instead of throwing.
    ~MaestroWriter();

    MaestroWriter(MaestroWriter&&) noexcept;
    MaestroWriter& operator=(MaestroWriter&&) noexcept;
    MaestroWriter(const MaestroWriter&) = delete;
    MaestroWriter& operator=(const MaestroWriter&) = delete;

    /// Writes a molecule, one CT block per conformer.
    ///
    /// :param mol: The molecule to write.
    /// :returns: True on success, false if the output failed.
    /// :raises io::Error: If the writer is closed.
    bool Write(const OEChem::OEMolBase& mol);

    /// Flushes and closes the output. A second call does nothing.
    ///
    /// :raises io::Error: If the output could not be flushed, including after a
    ///     failed Write.
    void Close();

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/// Writes one molecule to a new Maestro file.
///
/// :param filename: Output file path; a .mae.gz or .maegz name writes gzip.
/// :param mol: The molecule to write.
/// :returns: True on success, false if writing or closing the file failed.
/// :raises io::FileError: If the file cannot be opened.
bool write_maestro(const std::string& filename, const OEChem::OEMolBase& mol);

/// Writes one molecule to a Maestro file with a configuration.
///
/// :param filename: Output file path; a .mae.gz or .maegz name writes gzip.
/// :param mol: The molecule to write.
/// :param config: Write mode and default owner.
/// :returns: True on success, false if writing or closing the file failed.
/// :raises io::Error: If the mode is WRITE_APPEND and the name is a gzip name.
/// :raises io::FileError: If the file cannot be opened.
bool write_maestro(const std::string& filename, const OEChem::OEMolBase& mol,
                   const maestro::WriterConfig& config);

/// Writes one molecule to an OpenEye output stream.
///
/// :param ofs: An open OpenEye output file stream.
/// :param mol: The molecule to write.
/// :returns: True on success, false if writing or flushing failed.
/// :raises io::FileError: If the stream is not open.
bool write_maestro(OEPlatform::oeofstream& ofs, const OEChem::OEMolBase& mol);

/// Writes one molecule to an OpenEye output stream with a configuration.
///
/// :param ofs: An open OpenEye output file stream.
/// :param mol: The molecule to write.
/// :param config: Write mode and default owner.
/// :returns: True on success, false if writing or flushing failed.
/// :raises io::FileError: If the stream is not open.
bool write_maestro(OEPlatform::oeofstream& ofs, const OEChem::OEMolBase& mol,
                   const maestro::WriterConfig& config);

} // namespace vallis::chem::io
