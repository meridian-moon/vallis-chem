#pragma once

/// \file maestro_reader.h
/// \brief Reads OpenEye molecules from Maestro files (.mae, .mae.gz, .maegz).

#include <memory>
#include <string>

#include <oechem.h>

#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/read_status.h"

namespace vallis::chem::io {

/// Reads OpenEye molecules from a Maestro file, one CT block at a time.
///
/// ``Read(OEChem::OEMol&)`` groups consecutive CT blocks into one multi-conformer
/// molecule under the config's conformer test (``maestro::ReaderConfig::SetConfTest``).
/// With the default, ``oechem::CONF_TEST_DEFAULT``, each CT block is its own molecule.
///
/// With more than one thread in the config, a background thread parses CT blocks and
/// worker threads convert them while the caller reads. Close or destroying the reader,
/// at any point in the file, stops and joins those threads.
///
/// Example::
///
///     maestro::ReaderConfig config;
///     config.SetConfTest(oechem::CONF_TEST_ISOMERIC);
///     MaestroReader reader("input.mae", config);
///     OEChem::OEMol mol;
///     while (reader.Read(mol)) {
///         // process mol
///     }
class MaestroReader {
public:
    /// Constructs a reader from a filename.
    ///
    /// :param filename: Path to a Maestro file (.mae, .mae.gz or .maegz, in any letter case).
    /// :param config: Tag format, perception, thread count and conformer test.
    /// :raises io::FileError: If the file cannot be opened.
    explicit MaestroReader(const std::string& filename, maestro::ReaderConfig config = {});

    /// Constructs a reader from an OpenEye input stream.
    ///
    /// The stream must outlive the reader; with more than one thread, a background
    /// thread reads from it.
    ///
    /// :param ifs: An open OpenEye input file stream.
    /// :param config: Tag format, perception, thread count and conformer test.
    /// :raises io::FileError: If the stream is not open.
    explicit MaestroReader(OEPlatform::oeifstream& ifs, maestro::ReaderConfig config = {});

    /// Reads the next molecule, grouping conformers under the config's conformer test.
    ///
    /// Grouping reads ahead one CT block. When that block is malformed, the group read
    /// so far is returned and the next read raises the block's error.
    ///
    /// :param mol: OEMol to populate.
    /// :returns: True if a molecule was read, false at end of file.
    /// :raises io::FormatError: If a CT block is malformed or cannot be converted.
    bool Read(OEChem::OEMol& mol);

    /// Reads the next CT block as one molecule, whatever the conformer test.
    ///
    /// :param mol: OEMolBase to populate.
    /// :returns: True if a molecule was read, false at end of file.
    /// :raises io::FormatError: If the CT block is malformed or cannot be converted.
    bool Read(OEChem::OEMolBase& mol);

    /// Reads the next molecule without throwing on a malformed CT block.
    ///
    /// Read() throws io::FormatError on a bad block, which forces every caller that
    /// wants to report the failure to wrap the call. TryRead reports the same
    /// information as a value. After a RECORD_ERROR, every later call returns
    /// END_OF_STREAM: maeparser cannot resume after a failed CT block.
    ///
    /// Failures that are not std::exception propagate; TryRead converts parse and
    /// I/O errors, not foreign throws. If the final copy into the caller's molecule
    /// throws (allocation failure, a throwing copy path), that exception propagates;
    /// the record was already consumed from the stream, so it is lost, but the stream
    /// itself remains readable.
    ///
    /// :param mol: OEMol to populate. Untouched unless the status is OK.
    /// :returns: OK, END_OF_STREAM, or RECORD_ERROR with a diagnostic.
    ReadResult TryRead(OEChem::OEMol& mol);

    /// Non-grouping overload, matching Read(OEChem::OEMolBase&).
    ///
    /// :param mol: OEMolBase to populate. Untouched unless the status is OK.
    /// :returns: OK, END_OF_STREAM, or RECORD_ERROR with a diagnostic.
    ReadResult TryRead(OEChem::OEMolBase& mol);

    /// Stops and joins the reader's threads and releases its input at once, without
    /// waiting for the reader to be destroyed.
    ///
    /// Every later Read returns false and every later TryRead returns END_OF_STREAM. An
    /// error held back by a grouped read is discarded. A second call does nothing.
    /// The configuration getters keep working.
    void Close() noexcept;

    /// :returns: False, always. maeparser cannot resume after a failed CT block.
    [[nodiscard]] bool CanResynchronize() const;

    /// :returns: The perception bitmask in use.
    [[nodiscard]] maestro::Perception GetPerception() const;

    /// :returns: The tag format bitmask in use.
    [[nodiscard]] maestro::Tag GetTagFormat() const;

    /// :returns: The configuration in use; a thread count of 0 reads as 1.
    [[nodiscard]] maestro::ReaderConfig GetConfig() const;

    ~MaestroReader();
    MaestroReader(const MaestroReader&) = delete;
    MaestroReader& operator=(const MaestroReader&) = delete;
    MaestroReader(MaestroReader&&) noexcept;
    MaestroReader& operator=(MaestroReader&&) noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> pimpl_;
};

/// Creates a reader from a filename.
///
/// :param filename: Path to a Maestro file (.mae, .mae.gz or .maegz).
/// :param config: Reader configuration.
/// :returns: A reader positioned at the first CT block.
/// :raises io::FileError: If the file cannot be opened.
MaestroReader read_maestro(const std::string& filename, maestro::ReaderConfig config = {});

/// Creates a reader from an OpenEye input stream, which must outlive the reader.
///
/// :param ifs: An open OpenEye input file stream.
/// :param config: Reader configuration.
/// :returns: A reader positioned at the first CT block.
/// :raises io::FileError: If the stream is not open.
MaestroReader read_maestro(OEPlatform::oeifstream& ifs, maestro::ReaderConfig config = {});

/// Reads the first CT block of a file as one molecule.
///
/// :param filename: Path to a Maestro file (.mae, .mae.gz or .maegz).
/// :param mol: OEMolBase to populate.
/// :param config: Reader configuration; its thread count is ignored.
/// :returns: True if a molecule was read, false if the file holds no CT block.
/// :raises io::FileError: If the file cannot be opened.
/// :raises io::FormatError: If the CT block is malformed or cannot be converted.
bool read_maestro(const std::string& filename, OEChem::OEMolBase& mol,
                  maestro::ReaderConfig config = {});

/// Reads the first CT block from an OpenEye input stream's position as one molecule.
///
/// The reader buffers ahead, so the stream is left past that block, at no defined
/// position.
///
/// :param ifs: An open OpenEye input file stream.
/// :param mol: OEMolBase to populate.
/// :param config: Reader configuration; its thread count is ignored.
/// :returns: True if a molecule was read, false if the stream holds no CT block.
/// :raises io::FileError: If the stream is not open.
/// :raises io::FormatError: If the CT block is malformed or cannot be converted.
bool read_maestro(OEPlatform::oeifstream& ifs, OEChem::OEMolBase& mol,
                  maestro::ReaderConfig config = {});

} // namespace vallis::chem::io
