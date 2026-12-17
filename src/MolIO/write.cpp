/// \file write.cpp
/// \brief Implementation of Writer class and Tier 1 write() overloads.

#include "vallis/chem/MolIO/write.h"
#include "vallis/chem/MolIO/exceptions.h"
#include "vallis/chem/MolIO/format_registry.h"

namespace Vallis::MolIO {

// ============================================================================
// Writer
// ============================================================================

Writer::Writer(std::unique_ptr<MolSink> sink, std::string path)
    : sink_(std::move(sink)), path_(std::move(path)) {}

Writer::~Writer() { close(); }

Writer::Writer(Writer&&) noexcept = default;
Writer& Writer::operator=(Writer&&) noexcept = default;

bool Writer::append(const OEChem::OEMolBase& mol) { return sink_ ? sink_->write(mol) : false; }

bool Writer::append(const OEChem::OEMolBase& mol,
                    const std::vector<const OESystem::OEScalarGrid*>& grids) {
    return sink_ ? sink_->write(mol, grids) : false;
}

void Writer::close() {
    if (sink_) {
        sink_->close();
        sink_.reset();
    }
}

// ============================================================================
// Free functions
// ============================================================================

Writer write(const std::string& path) {
    auto* handler = FormatRegistry::instance().lookup(path);
    if (!handler) {
        throw FormatError("MolIO: unrecognized file extension for '" + path + "'");
    }
    auto sink = handler->make_writer(path, std::any{});
    if (!sink) {
        throw FileError("MolIO: failed to create writer for '" + path + "'");
    }
    return Writer(std::move(sink), path);
}

// Installed SDK signature; changing it breaks source and binary compatibility for SDK consumers.
// NOLINTNEXTLINE(performance-unnecessary-value-param)
Writer write(const std::string& path, std::any config) {
    auto* handler = FormatRegistry::instance().lookup(path);
    if (!handler) {
        throw FormatError("MolIO: unrecognized file extension for '" + path + "'");
    }
    auto sink = handler->make_writer(path, config);
    if (!sink) {
        throw FileError("MolIO: failed to create writer for '" + path + "'");
    }
    return Writer(std::move(sink), path);
}

} // namespace Vallis::MolIO
