/// \file mmcif_handler.cpp
/// \brief MmcifHandler: io's native mmCIF reader and writer, registered for
/// ".cif" and ".mmcif".

#include "vallis/chem/io/mmcif_handler.h"

#include "gz_suffix.h"
#include "oechem_internal.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/format_registry.h"
#include "vallis/chem/io/structure/mmcif.h"
#include "vallis/chem/io/structure/mmcif_write.h"
#include "vallis/chem/io/structure/oemol_bridge.h"
#include "vallis/chem/io/structure/structure.h"

#include <oesystem.h>

#include <sstream>
#include <utility>

namespace vallis::chem::io {
namespace builtin {

// ============================================================================
// MmcifSource
// ============================================================================

MmcifSource::MmcifSource(const std::string& path, const oechem::ReaderConfig& cfg) : path_(path) {
    if (cfg.format != 0) {
        // OEChem decompresses through OEPlatform, which reads a truncated or
        // corrupt gzip stream as a clean, shorter text. read_text_file runs
        // the file through gunzip's member checks first, so a damaged file is
        // a FormatError here, at open, as on the native path. The rule is the
        // same on both paths: a ".gz" path must hold intact gzip data, and
        // one without the gzip magic number is a FormatError too (see
        // read_text_file). The text is discarded: OEChem reads the file
        // itself.
        if (detail::has_gz_suffix(path)) (void)structure::read_text_file(path);
        delegate_ = make_oechem_source(path, cfg);
        return;
    }
    // Parsing the whole document up front makes a syntax error a FormatError
    // at open, and tells mmCIF from small-molecule CIF before any record.
    auto doc = std::make_unique<structure::MmcifDocument>(structure::read_text_file(path), path);
    if (doc->Kind() == structure::DocumentKind::SMALL_MOLECULE) {
        // Not named "small": the Windows SDK defines small as a macro for char.
        oechem::ReaderConfig cif_cfg = cfg;
        cif_cfg.format = OEChem::OEFormat::CIF;
        delegate_ = make_oechem_source(path, cif_cfg);
        return;
    }
    doc_ = std::move(doc);

    if (cfg.conf_test != oechem::CONF_TEST_DEFAULT) {
        OESystem::OEThrow.Warning(
            "MolIO: conf_test is ignored when reading mmCIF '%s'; each model is its own record",
            path.c_str());
    }
    if (cfg.iflavor_format == 0 || cfg.iflavor_format == OEChem::OEFormat::MMCIF) {
        iflavor_ = cfg.iflavor;
    } else {
        // Flavor bits are per format; another format's bits would mean
        // something else to the mmCIF conversion.
        OESystem::OEThrow.Warning(
            "MolIO: iflavor_format %u is not mmCIF; its iflavor is ignored when reading '%s'",
            cfg.iflavor_format, path.c_str());
    }
}

// WarnSkipped can throw only while building or reporting its warning (out of memory,
// or an OEThrow handler that throws). Catching that here would hide the failure instead of
// terminating, so the choice is left open (BACKLOG.md).
// NOLINTNEXTLINE(bugprone-exception-escape)
MmcifSource::~MmcifSource() { WarnSkipped(); }

bool MmcifSource::Next(OEChem::OEGraphMol& mol) {
    if (delegate_) return delegate_->Next(mol);
    return Next(static_cast<OEChem::OEMolBase&>(mol));
}

bool MmcifSource::Next(OEChem::OEMolBase& mol) {
    if (delegate_) return delegate_->Next(mol);
    // Spec 5.6: the boolean API ends at a bad block, as other io readers
    // do; TryNext() is the way to read past it. The warning is the only
    // sign that false here is not the end of the file. Staying at the end
    // keeps the Python iterator protocol: no record after StopIteration.
    if (next_failed_) {
        mol.Clear();
        return false;
    }
    ReadResult r = ReadRecord(mol);
    if (r.status == ReadStatus::RecordError) {
        next_failed_ = true;
        OESystem::OEThrow.Warning("%s; reading of '%s' stopped", r.message.c_str(), path_.c_str());
    }
    return r.status == ReadStatus::Ok;
}

bool MmcifSource::CanResynchronize() const {
    return delegate_ ? delegate_->CanResynchronize() : true;
}

std::optional<std::uint64_t> MmcifSource::Position() {
    return delegate_ ? delegate_->Position() : std::nullopt;
}

ReadResult MmcifSource::TryNext(OEChem::OEMolBase& mol) {
    if (delegate_) return delegate_->TryNext(mol);
    return ReadRecord(mol);
}

ReadResult MmcifSource::ReadRecord(OEChem::OEMolBase& mol) {
    for (;;) {
        if (!block_) {
            if (next_block_ >= doc_->NumBlocks()) {
                mol.Clear();
                WarnSkipped();
                return read_end();
            }
            const std::size_t index = next_block_++;
            try {
                block_ = std::make_unique<structure::Structure>(doc_->ReadBlock(index));
            } catch (const structure::BlockError& e) {
                mol.Clear();
                return read_error(e.what(), true);
            }
            next_model_ = 0;
        }
        if (next_model_ >= block_->models.size()) {
            block_.reset();
            continue;
        }
        structure::to_oemol(*block_, next_model_++, mol, iflavor_);
        // A model whose atoms all sit at alternate locations other than
        // ' ', 'A' or '1' converts to nothing; OEChem's PDB reader returns
        // no molecule there, so neither does this reader.
        if (mol.NumAtoms() == 0) {
            ++empty_models_;
            continue;
        }
        return read_ok();
    }
}

void MmcifSource::WarnSkipped() {
    if (skipped_warned_ || !doc_) return;
    const auto& blocks = doc_->SkippedBlocks();
    if (blocks.empty() && empty_models_ == 0) return;
    skipped_warned_ = true;
    std::string names;
    for (const std::string& name : blocks) names += (names.empty() ? "" : ", ") + name;
    std::ostringstream msg;
    msg << "MolIO: skipped in mmCIF '" << path_ << "': ";
    if (!blocks.empty()) {
        msg << blocks.size() << " data block(s) without _atom_site (" << names << ")";
        if (empty_models_ != 0) msg << "; ";
    }
    if (empty_models_ != 0)
        msg << empty_models_ << " model(s) with no atom outside alternate locations";
    OESystem::OEThrow.Warning("%s", msg.str().c_str());
}

// ============================================================================
// MmcifSink
// ============================================================================

MmcifSink::MmcifSink(const std::string& path, const oechem::WriterConfig& cfg) : path_(path) {
    if (cfg.format != 0) {
        delegate_ = make_oechem_sink(path, cfg);
        return;
    }
    file_ = std::make_unique<OEPlatform::oeofstream>();
    if (!file_->open(path)) {
        throw FileError("MolIO: unable to open '" + path + "' for writing");
    }
    out_ = file_.get();
    if (detail::has_gz_suffix(path)) {
        gz_ = std::make_unique<OEPlatform::oeogzstream>(file_.get(), false);
        out_ = gz_.get();
    }
    if (cfg.oflavor != 0 || cfg.oflavor_format != 0) {
        OESystem::OEThrow.Warning(
            "MolIO: oflavor and oflavor_format are ignored when writing mmCIF '%s'", path.c_str());
    }
}

MmcifSink::~MmcifSink() { Close(); }

bool MmcifSink::Write(const OEChem::OEMolBase& mol) {
    if (delegate_) return delegate_->Write(mol);
    if (out_ == nullptr || output_failed_) return false;
    std::ostringstream block;
    std::string name;
    try {
        structure::Structure s = structure::from_oemol(mol);
        name = structure::make_block_name(mol.GetTitle(), used_names_);
        s.block_name = name;
        structure::write_mmcif_block(s, block);
    } catch (const vallis::chem::io::Error& e) {
        // A record that writes nothing must not reserve its block name.
        if (!name.empty()) used_names_.Release(name);
        OESystem::OEThrow.Warning("MolIO: '%s' not written as mmCIF: %s", mol.GetTitle(), e.what());
        return false;
    }
    const std::string text = block.str();
    bool ok = out_->write(text) == text.size();
    // Flushing the plain file makes true mean the block reached the OS, at
    // one write call per block. The gzip path is not flushed: a flush per
    // block would cost compression, so its failures surface on a later
    // block's short write or at close.
    if (ok && !gz_) ok = file_->flush();
    if (!ok) FailOutput();
    return ok;
}

void MmcifSink::FailOutput() {
    if (output_failed_) return;
    output_failed_ = true;
    OESystem::OEThrow.Warning(
        "MolIO: unable to write to mmCIF '%s'; it is incomplete, and no further block is written",
        path_.c_str());
}

void MmcifSink::Close() {
    if (delegate_) {
        delegate_->Close();
        return;
    }
    if (out_ == nullptr) return;
    out_ = nullptr;
    // oeostream::close() reports nothing, so file_ is flushed first and the
    // flush checked. The gzip stream's flush reports true even when file_
    // cannot take its bytes, so only file_'s flush, after the gzip stream
    // has closed and pushed its remaining data and trailer into file_, tells.
    if (gz_) gz_->close();
    const bool ok = file_->flush();
    file_->close();
    if (!ok && !output_failed_) {
        OESystem::OEThrow.Warning("MolIO: unable to finish writing mmCIF '%s'; it is incomplete",
                                  path_.c_str());
    }
}

// ============================================================================
// MmcifHandler
// ============================================================================

FormatInfo MmcifHandler::Info() const {
    return {
        "mmCIF", {".cif", ".mmcif", ".cif.gz", ".mmcif.gz"}, "Macromolecular CIF (MolIO native)",
        true,  // supports_read
        true,  // supports_write
        false, // supports_threaded_read
        false  // supports_threaded_write
    };
}

std::unique_ptr<Source> MmcifHandler::MakeReader(const std::string& path,
                                                 const std::any& config) const {
    oechem::ReaderConfig cfg;
    if (config.has_value()) {
        try {
            cfg = std::any_cast<oechem::ReaderConfig>(config);
        } catch (const std::bad_any_cast&) {
            OESystem::OEThrow.Warning(
                "MolIO: mmCIF reader received unexpected config type; using defaults");
        }
    }
    return std::make_unique<MmcifSource>(path, cfg);
}

std::unique_ptr<Sink> MmcifHandler::MakeWriter(const std::string& path,
                                               const std::any& config) const {
    oechem::WriterConfig cfg;
    if (config.has_value()) {
        try {
            cfg = std::any_cast<oechem::WriterConfig>(config);
        } catch (const std::bad_any_cast&) {
            OESystem::OEThrow.Warning(
                "MolIO: mmCIF writer received unexpected config type; using defaults");
        }
    }
    return std::make_unique<MmcifSink>(path, cfg);
}

} // namespace builtin

/// Force-link function so the mmCIF handler's static registration survives
/// static linking (mirrors oeio_force_link_fchk_handler).
void oeio_force_link_mmcif_handler() {
    // Exists solely to be referenced from the SWIG module and tests so the
    // linker does not drop mmcif_handler.o (and its VALLIS_IO_REGISTER_FORMAT
    // static initializer) from the static library.
}

} // namespace vallis::chem::io

VALLIS_IO_REGISTER_FORMAT(vallis::chem::io::builtin::MmcifHandler)
