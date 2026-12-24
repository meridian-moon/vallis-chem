#pragma once

/// \file maestro_handler.h
/// \brief Built-in Maestro format handler: registers ".mae", ".mae.gz" and ".maegz" with
/// io's format registry, so io::read and io::write handle Maestro files.

#include <any>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>

#include <oechem.h>

#include "vallis/chem/io/format_handler.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/maestro_writer.h"
#include "vallis/chem/io/read_status.h"

namespace vallis::chem::io::builtin {

/// \brief Source for Maestro files, reading through MaestroReader.
///
/// Given a multi-conformer molecule (OEMCMolBase, which io's readers pass when reading
/// OEMol), Next() and TryNext() group consecutive CT blocks under the config's conformer
/// test; given any other molecule, they read one CT block.
///
/// maeparser leaves no stream position after a failed CT block, so a record error ends
/// the input: Next() warns, naming the failed CT block by its 0-based index, and returns
/// false from then on; TryNext() returns a RecordError that is not resynchronized, then
/// EndOfStream. A group read before the failed block is returned first.
class MaestroSource : public Source {
public:
    /// \param path File to read.
    /// \param config Reader configuration.
    /// \throws FileError when the file cannot be opened.
    MaestroSource(const std::string& path, const maestro::ReaderConfig& config);

    bool Next(OEChem::OEGraphMol& mol) override;
    /// \returns false, with a warning naming the record, at a CT block that cannot be
    /// read, and false on every later call.
    bool Next(OEChem::OEMolBase& mol) override;
    /// \returns false: maeparser cannot resume after a failed CT block.
    bool CanResynchronize() const override;
    /// \returns std::nullopt: the parser exposes no record position.
    std::optional<std::uint64_t> Position() override;
    ReadResult TryNext(OEChem::OEMolBase& mol) override;

private:
    ReadResult ReadRecord(OEChem::OEMolBase& mol);

    std::string path_;
    MaestroReader reader_;
    /// CT blocks returned so far, and so the 0-based index of the next CT block, which is
    /// the one named when a read fails. A grouped record counts one CT block per conformer.
    std::size_t blocks_returned_ = 0;
    bool failed_ = false; // a record failed; the input has ended
};

/// \brief Sink that writes Maestro CT blocks through MaestroWriter.
class MaestroSink : public Sink {
public:
    /// \param path File to write; a ".mae.gz" or ".maegz" name, in any letter case,
    /// writes gzip.
    /// \param config Writer configuration.
    /// \throws Error when the mode is WRITE_APPEND and the name is a gzip name.
    /// \throws FileError when the file cannot be opened.
    MaestroSink(const std::string& path, const maestro::WriterConfig& config);

    /// \returns false when the output failed.
    /// \throws Error after Close().
    bool Write(const OEChem::OEMolBase& mol) override;
    /// Warns, naming the file, when the final flush fails: Sink::Close() has no way to
    /// report it, and it runs from io::Writer's destructor, which must not throw.
    void Close() override;

private:
    std::string path_;
    MaestroWriter writer_;
};

/// \brief FormatHandler for Maestro (".mae.gz", ".maegz" and ".mae").
///
/// The config may be a maestro::ReaderConfig or maestro::WriterConfig, used as given;
/// an oechem::ReaderConfig, whose num_threads (0 keeps the Maestro default) and
/// conf_test the reader takes; an oechem::WriterConfig, which the writer ignores; or
/// empty, for the defaults. Any other type is warned about and the defaults are used.
class MaestroHandler : public FormatHandler {
public:
    FormatInfo Info() const override;
    /// \throws FileError when the file cannot be opened.
    /// \throws FormatError when an oechem::ReaderConfig names no conformer test.
    std::unique_ptr<Source> MakeReader(const std::string& path,
                                       const std::any& config) const override;
    /// \throws FileError when the file cannot be opened.
    std::unique_ptr<Sink> MakeWriter(const std::string& path,
                                     const std::any& config) const override;
};

} // namespace vallis::chem::io::builtin
