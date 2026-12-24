/// \file maestro_handler.cpp
/// \brief MaestroHandler: the built-in io format handler for Maestro files.

#include "vallis/chem/io/maestro_handler.h"

#include <exception>
#include <string>

#include <oesystem.h>

#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/format_registry.h"
#include "vallis/chem/io/oechem_config.h"

namespace vallis::chem::io {
namespace builtin {

namespace {

maestro::ReaderConfig reader_config_from(const std::any& config) {
    maestro::ReaderConfig cfg;
    if (!config.has_value()) return cfg;
    if (const auto* maestro_cfg = std::any_cast<maestro::ReaderConfig>(&config)) {
        return *maestro_cfg;
    }
    // io's Python read() passes an oechem::ReaderConfig whatever the format, so its
    // fields that mean something to Maestro are honored and the rest ignored.
    if (const auto* oechem_cfg = std::any_cast<oechem::ReaderConfig>(&config)) {
        if (oechem_cfg->num_threads != 0) cfg.SetNumThreads(oechem_cfg->num_threads);
        if (oechem_cfg->conf_test > oechem::CONF_TEST_ABS_CANONICAL) {
            // The OEChem handler's error for the same value, so both formats fail alike.
            throw FormatError("io: unknown conf_test value " +
                              std::to_string(oechem_cfg->conf_test));
        }
        cfg.SetConfTest(oechem_cfg->conf_test);
        return cfg;
    }
    OESystem::OEThrow.Warning(
        "io: Maestro reader received an unexpected config type; using defaults");
    return cfg;
}

maestro::WriterConfig writer_config_from(const std::any& config) {
    // An oechem::WriterConfig, which io's Python write() passes, holds nothing Maestro uses.
    if (!config.has_value() || std::any_cast<oechem::WriterConfig>(&config) != nullptr) {
        return {};
    }
    if (const auto* maestro_cfg = std::any_cast<maestro::WriterConfig>(&config)) {
        return *maestro_cfg;
    }
    OESystem::OEThrow.Warning(
        "io: Maestro writer received an unexpected config type; using defaults");
    return {};
}

} // namespace

MaestroSource::MaestroSource(const std::string& path, const maestro::ReaderConfig& config)
    : path_(path), reader_(path, config) {}

bool MaestroSource::Next(OEChem::OEGraphMol& mol) {
    return Next(static_cast<OEChem::OEMolBase&>(mol));
}

bool MaestroSource::Next(OEChem::OEMolBase& mol) {
    if (failed_) {
        mol.Clear();
        return false;
    }
    const ReadResult result = ReadRecord(mol);
    if (result.status == ReadStatus::RecordError) {
        // The warning is the only sign that this false is not the end of the file. A grouped
        // read returns the blocks before a failed one, so the count is the failed block's.
        OESystem::OEThrow.Warning("io: Maestro record %zu in %s could not be read: %s",
                                  blocks_returned_, path_.c_str(), result.message.c_str());
    }
    return result.status == ReadStatus::Ok;
}

bool MaestroSource::CanResynchronize() const { return false; }

std::optional<std::uint64_t> MaestroSource::Position() { return std::nullopt; }

ReadResult MaestroSource::TryNext(OEChem::OEMolBase& mol) { return ReadRecord(mol); }

ReadResult MaestroSource::ReadRecord(OEChem::OEMolBase& mol) {
    if (failed_) {
        mol.Clear();
        return read_end();
    }
    // MaestroReader::Read throws where TryRead would return the error, and saves TryRead's
    // staging copy; the source clears the molecule itself on failure.
    try {
        mol.Clear();
        bool ok = false;
        std::size_t blocks = 1;
        if (auto* mcmol = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
            if (auto* oemol = dynamic_cast<OEChem::OEMol*>(&mol)) {
                ok = reader_.Read(*oemol);
            } else {
                OEChem::OEMol grouped;
                ok = reader_.Read(grouped);
                if (ok) OEChem::OECopyMol(*mcmol, grouped);
            }
            // Each CT block is one conformer of the grouped molecule.
            blocks = mcmol->NumConfs();
        } else {
            ok = reader_.Read(mol);
        }
        if (!ok) {
            mol.Clear();
            return read_end();
        }
        blocks_returned_ += blocks;
        return read_ok();
    } catch (const std::exception& e) {
        failed_ = true;
        mol.Clear();
        return read_error(e.what(), false);
    }
}

MaestroSink::MaestroSink(const std::string& path, const maestro::WriterConfig& config)
    : path_(path), writer_(path, config) {}

bool MaestroSink::Write(const OEChem::OEMolBase& mol) { return writer_.Write(mol); }

void MaestroSink::Close() {
    try {
        writer_.Close();
    } catch (const Error& e) {
        OESystem::OEThrow.Warning("io: unable to finish writing Maestro file %s: %s", path_.c_str(),
                                  e.what());
    }
}

FormatInfo MaestroHandler::Info() const {
    return {
        "Maestro", {".mae.gz", ".maegz", ".mae"}, "Schrodinger Maestro format",
        true,  // supports_read
        true,  // supports_write
        false, // supports_threaded_read
        false  // supports_threaded_write
    };
}

std::unique_ptr<Source> MaestroHandler::MakeReader(const std::string& path,
                                                   const std::any& config) const {
    return std::make_unique<MaestroSource>(path, reader_config_from(config));
}

std::unique_ptr<Sink> MaestroHandler::MakeWriter(const std::string& path,
                                                 const std::any& config) const {
    return std::make_unique<MaestroSink>(path, writer_config_from(config));
}

} // namespace builtin

/// Referenced from the io SWIG module so that the linker keeps this object, and with it
/// the VALLIS_IO_REGISTER_FORMAT static initializer below, in libvallis_chem.
void force_link_maestro_handler() {}

} // namespace vallis::chem::io

VALLIS_IO_REGISTER_FORMAT(vallis::chem::io::builtin::MaestroHandler)
