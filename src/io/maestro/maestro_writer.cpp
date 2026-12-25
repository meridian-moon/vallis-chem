#include "vallis/chem/io/maestro_writer.h"

#include <memory>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "converter.h"
#include "ct_writer.h"
#include "mol.h"
#include "streams.h"
#include "vallis/chem/io/exceptions.h"

namespace vallis::chem::io {

namespace {

using maestro::detail::Converter;
using maestro::detail::CtWriter;

// An unopened oeofstream would otherwise swallow everything written to it.
std::shared_ptr<std::ostream> open_output(OEPlatform::oeofstream& ofs) {
    if (ofs.fd() < 0) {
        throw FileError("io: cannot write Maestro output: the stream is not open");
    }
    return maestro::detail::make_output_stream(ofs);
}

} // namespace

struct MaestroWriter::Impl {
    // Names the output in Close's error; empty for a stream.
    std::string path;
    // The writer runs no perception: it writes what is on the molecule.
    Converter converter;
    CtWriter writer;
    bool closed = false;

    Impl(std::string filename, const maestro::WriterConfig& config)
        : path(std::move(filename)),
          converter(config.GetTags(), maestro::PERCEPTION_NONE, config.GetDefaultOwner()),
          writer(path, config.GetMode()) {}

    Impl(OEPlatform::oeofstream& ofs, const maestro::WriterConfig& config)
        : converter(config.GetTags(), maestro::PERCEPTION_NONE, config.GetDefaultOwner()),
          writer(open_output(ofs), config.GetMode()) {}

    bool Write(const OEChem::OEMolBase& mol) {
        std::vector<maestro::detail::Mol> blocks;
        converter.ConvertToMaestro(blocks, mol);
        for (const auto& block : blocks) { // NOLINT(readability-use-anyofallof)
            if (!writer.Write(block)) return false;
        }
        return true;
    }

    // Marks the writer closed before reporting, so a failure is reported once and a
    // second Close does nothing.
    bool CloseOnce() {
        if (closed) return true;
        closed = true;
        return writer.Close();
    }

    void Close() {
        if (!CloseOnce()) {
            throw Error("io: Maestro writer could not flush " + (path.empty() ? "stream" : path));
        }
    }
};

MaestroWriter::MaestroWriter(const std::string& filename, const maestro::WriteMode mode)
    : impl_(std::make_unique<Impl>(filename, maestro::WriterConfig(maestro::TAG_ALL, mode))) {}

MaestroWriter::MaestroWriter(const std::string& filename, const maestro::WriterConfig& config)
    : impl_(std::make_unique<Impl>(filename, config)) {}

MaestroWriter::MaestroWriter(OEPlatform::oeofstream& ofs, const maestro::WriteMode mode)
    : impl_(std::make_unique<Impl>(ofs, maestro::WriterConfig(maestro::TAG_ALL, mode))) {}

MaestroWriter::MaestroWriter(OEPlatform::oeofstream& ofs, const maestro::WriterConfig& config)
    : impl_(std::make_unique<Impl>(ofs, config)) {}

MaestroWriter::~MaestroWriter() {
    if (!impl_) return; // moved from
    // A destructor cannot report a failed flush; callers who need to know call Close.
    try {
        (void)impl_->CloseOnce();
    } catch (...) { // NOLINT(bugprone-empty-catch)
    }
}

MaestroWriter::MaestroWriter(MaestroWriter&&) noexcept = default;

MaestroWriter& MaestroWriter::operator=(MaestroWriter&& other) noexcept {
    if (this != &other) {
        // Close the file this writer holds now, as its destructor would.
        MaestroWriter discarded(std::move(*this));
        impl_ = std::move(other.impl_);
    }
    return *this;
}

bool MaestroWriter::Write(const OEChem::OEMolBase& mol) {
    if (!impl_) {
        throw Error("io: cannot write to a moved-from Maestro writer");
    }
    return impl_->Write(mol);
}

void MaestroWriter::Close() {
    if (impl_) impl_->Close();
}

namespace {

// Close's error becomes false, so a one-call write reports every failure the same way.
bool write_one(MaestroWriter& writer, const OEChem::OEMolBase& mol) {
    const bool ok = writer.Write(mol);
    try {
        writer.Close();
    } catch (const Error&) {
        return false;
    }
    return ok;
}

} // namespace

bool write_maestro(const std::string& filename, const OEChem::OEMolBase& mol) {
    MaestroWriter writer(filename);
    return write_one(writer, mol);
}

bool write_maestro(const std::string& filename, const OEChem::OEMolBase& mol,
                   const maestro::WriterConfig& config) {
    MaestroWriter writer(filename, config);
    return write_one(writer, mol);
}

bool write_maestro(OEPlatform::oeofstream& ofs, const OEChem::OEMolBase& mol) {
    MaestroWriter writer(ofs);
    return write_one(writer, mol);
}

bool write_maestro(OEPlatform::oeofstream& ofs, const OEChem::OEMolBase& mol,
                   const maestro::WriterConfig& config) {
    MaestroWriter writer(ofs, config);
    return write_one(writer, mol);
}

} // namespace vallis::chem::io
