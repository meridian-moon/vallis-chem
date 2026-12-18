#pragma once

/// \file mmcif_handler.h
/// \brief Built-in mmCIF format handler: io's native reader and writer for
/// ".cif" and ".mmcif", delegating to OEChem where the native path does not
/// apply.

#include <any>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <set>
#include <string>

#include <oechem.h>
#include <oeplatform.h>

#include "vallis/chem/io/format_handler.h"
#include "vallis/chem/io/oechem_config.h"
#include "vallis/chem/io/read_status.h"
#include "vallis/chem/io/structure/mmcif_write.h"

namespace vallis::chem::io {

namespace structure {
class MmcifDocument;
struct Structure;
} // namespace structure

namespace builtin {

/// \brief Source for mmCIF files.
///
/// Records are (data block, model) pairs: a multi-model block yields one
/// molecule per model, and only the first model carries the header (title,
/// PDB data pairs and the OEChem MMCIF block), as OEChem's PDB reader does.
/// A block that cannot be converted ends Next(), with a warning naming it;
/// TryNext() reports it as a record error and continues at the next block.
///
/// An explicit ReaderConfig::format hands the file to OEChem unchanged, and
/// a document with no `_atom_site` item (small-molecule CIF) is read by
/// OEChem as OEFormat::CIF.
class MmcifSource : public Source {
public:
    /// \param path File to read; ".gz" is decompressed.
    /// \param cfg Reader configuration. ReaderConfig::iflavor applies when
    /// ReaderConfig::iflavor_format is 0 or OEFormat::MMCIF.
    /// \throws FileError when the file cannot be opened.
    /// \throws FormatError on a CIF syntax error.
    MmcifSource(const std::string& path, const oechem::ReaderConfig& cfg);
    ~MmcifSource() override;

    bool Next(OEChem::OEGraphMol& mol) override;
    /// \returns false, with a warning naming the block, at a block that
    /// cannot be converted, and false on every later call.
    bool Next(OEChem::OEMolBase& mol) override;
    bool CanResynchronize() const override;
    std::optional<std::uint64_t> Position() override;
    ReadResult TryNext(OEChem::OEMolBase& mol) override;

private:
    /// One native record, or the error of the block that failed to convert.
    ReadResult ReadRecord(OEChem::OEMolBase& mol);
    /// Reports, once, blocks without atoms and models left empty by the
    /// alternate-location filter.
    void WarnSkipped();

    std::string path_;
    std::unique_ptr<Source> delegate_;
    std::unique_ptr<structure::MmcifDocument> doc_;
    std::unique_ptr<structure::Structure> block_; // block being read, if any
    std::size_t next_block_ = 0;
    std::size_t next_model_ = 0;
    unsigned int iflavor_ = 0;
    std::size_t empty_models_ = 0;
    bool skipped_warned_ = false;
    bool next_failed_ = false; // Next() hit a bad block; it stays at end
};

/// \brief Sink that writes one mmCIF data block per molecule.
///
/// Block names come from molecule titles, made CIF-safe and unique. A
/// multi-conformer molecule becomes one block with a model per conformer.
/// An explicit WriterConfig::format hands writing to OEChem.
class MmcifSink : public Sink {
public:
    /// \param path File to write; a ".gz" suffix gzips the output.
    /// \param cfg Writer configuration.
    /// \throws FileError when the file cannot be opened.
    MmcifSink(const std::string& path, const oechem::WriterConfig& cfg);
    ~MmcifSink() override;

    /// \returns false, with a warning and nothing written, when the molecule
    /// holds a value mmCIF cannot represent. Returns false, with one warning
    /// naming the file, once the file cannot be written, and on every later
    /// call, so no block follows a partly written one.
    bool Write(const OEChem::OEMolBase& mol) override;
    /// Warns, naming the file, when the final flush fails; Close() cannot
    /// report it otherwise.
    void Close() override;

private:
    /// Enters the failed state, warning once.
    void FailOutput();

    std::string path_;
    std::unique_ptr<Sink> delegate_;
    std::unique_ptr<OEPlatform::oeofstream> file_;
    std::unique_ptr<OEPlatform::oeogzstream> gz_;
    OEPlatform::oeostream* out_ = nullptr; // gz_ or file_; null once closed
    structure::BlockNames used_names_;
    bool output_failed_ = false;
};

/// \brief FormatHandler for mmCIF (".cif", ".mmcif" and their ".gz" forms).
class MmcifHandler : public FormatHandler {
public:
    FormatInfo Info() const override;
    std::unique_ptr<Source> MakeReader(const std::string& path,
                                       const std::any& config) const override;
    std::unique_ptr<Sink> MakeWriter(const std::string& path,
                                     const std::any& config) const override;
};

} // namespace builtin
} // namespace vallis::chem::io
