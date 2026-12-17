/// \file value.h
/// \brief Plain value types shared by structure annotations.
#pragma once

#include <string>

namespace Vallis::MolAnnotation {

/// \brief A position in the molecule's coordinate frame.
struct Point3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    bool operator==(const Point3& other) const {
        return x == other.x && y == other.y && z == other.z;
    }
};

/// \brief Binary data tagged with its media type.
struct Blob {
    std::string bytes;     ///< Raw content; may contain NUL bytes.
    std::string mime_type; ///< Media type such as ``image/png``.
    /// Marks a value the JSON writer left out rather than an empty blob.
    bool omitted = false;

    bool operator==(const Blob& other) const {
        return bytes == other.bytes && mime_type == other.mime_type && omitted == other.omitted;
    }
};

} // namespace Vallis::MolAnnotation
