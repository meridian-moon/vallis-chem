/// \file read.cpp
/// \brief Implementation of Tier 1 read() overloads.

#include "vallis/chem/io/read.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/format_registry.h"

#include "table_internal.h"

namespace vallis::chem::io {

Reader read(const std::string& path) {
    detail::reject_table_path(path);
    auto* handler = FormatRegistry::Instance().Lookup(path);
    if (!handler) {
        throw FormatError("MolIO: unrecognized file extension for '" + path + "'");
    }
    auto source = handler->MakeReader(path, std::any{});
    if (!source) {
        throw FileError("MolIO: failed to create reader for '" + path + "'");
    }
    return Reader(std::move(source));
}

// Installed SDK signature; changing it breaks source and binary compatibility for SDK consumers.
// NOLINTNEXTLINE(performance-unnecessary-value-param)
Reader read(const std::string& path, std::any config) {
    detail::reject_table_path(path);
    auto* handler = FormatRegistry::Instance().Lookup(path);
    if (!handler) {
        throw FormatError("MolIO: unrecognized file extension for '" + path + "'");
    }
    auto source = handler->MakeReader(path, config);
    if (!source) {
        throw FileError("MolIO: failed to create reader for '" + path + "'");
    }
    return Reader(std::move(source));
}

Reader read(OEPlatform::oeifstream& stream, const std::string& format_hint) {
    if (format_hint.empty()) {
        throw FormatError("MolIO: stream-based read requires a format hint");
    }

    // Construct the extension with a leading dot if not already present.
    std::string ext = format_hint;
    if (ext.front() != '.') {
        ext = "." + ext;
    }

    auto* handler = FormatRegistry::Instance().LookupExt(ext);
    if (!handler) {
        throw FormatError("MolIO: unrecognized format hint '" + format_hint + "'");
    }

    auto source = handler->MakeReader(stream, std::any{});
    if (!source) {
        throw FileError("MolIO: failed to create stream reader for format '" + format_hint + "'");
    }
    return Reader(std::move(source));
}

} // namespace vallis::chem::io
