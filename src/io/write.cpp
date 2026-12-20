/// \file write.cpp
/// \brief Implementation of Writer class and Tier 1 write() overloads.

#include "vallis/chem/io/write.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/format_registry.h"

#include "table_internal.h"

namespace vallis::chem::io {

// ============================================================================
// Writer
// ============================================================================

Writer::Writer(std::unique_ptr<Sink> sink, std::string path)
    : sink_(std::move(sink)), path_(std::move(path)) {}

Writer::~Writer() { Close(); }

Writer::Writer(Writer&&) noexcept = default;
Writer& Writer::operator=(Writer&&) noexcept = default;

bool Writer::Append(const OEChem::OEMolBase& mol) { return sink_ ? sink_->Write(mol) : false; }

bool Writer::Append(const OEChem::OEMolBase& mol,
                    const std::vector<const OESystem::OEScalarGrid*>& grids) {
    return sink_ ? sink_->Write(mol, grids) : false;
}

void Writer::Close() {
    if (sink_) {
        sink_->Close();
        sink_.reset();
    }
}

// ============================================================================
// Free functions
// ============================================================================

Writer write(const std::string& path) {
    detail::reject_table_path(path);
    auto* handler = FormatRegistry::Instance().Lookup(path);
    if (!handler) {
        throw FormatError("MolIO: unrecognized file extension for '" + path + "'");
    }
    auto sink = handler->MakeWriter(path, std::any{});
    if (!sink) {
        throw FileError("MolIO: failed to create writer for '" + path + "'");
    }
    return Writer(std::move(sink), path);
}

// Installed SDK signature; changing it breaks source and binary compatibility for SDK consumers.
// NOLINTNEXTLINE(performance-unnecessary-value-param)
Writer write(const std::string& path, std::any config) {
    detail::reject_table_path(path);
    auto* handler = FormatRegistry::Instance().Lookup(path);
    if (!handler) {
        throw FormatError("MolIO: unrecognized file extension for '" + path + "'");
    }
    auto sink = handler->MakeWriter(path, config);
    if (!sink) {
        throw FileError("MolIO: failed to create writer for '" + path + "'");
    }
    return Writer(std::move(sink), path);
}

} // namespace vallis::chem::io
