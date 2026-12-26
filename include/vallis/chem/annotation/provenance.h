/// \file provenance.h
/// \brief Where an annotation came from.
#pragma once

#include <string>
#include <vector>

namespace vallis::chem::annotation {

/// \brief A link to a record in an external database.
struct Reference {
    std::string database; ///< Database name such as ``PubMed``.
    std::string id;       ///< Identifier within that database.
    std::string url;      ///< Optional direct link.

    bool operator==(const Reference& other) const {
        return database == other.database && id == other.id && url == other.url;
    }
};

/// \brief The source, evidence and authorship of an annotation.
struct Provenance {
    std::string source;                ///< Where the information comes from, e.g. "UniProtKB".
    std::string source_version;        ///< Release or entry version of the source.
    std::string record_id;             ///< Identifier of the record in the source.
    std::vector<std::string> evidence; ///< Evidence codes.
    std::vector<Reference> references; ///< Literature and database references.
    std::string created_by;            ///< Tool and version that made the annotation.

    /// \brief True when no field carries any information.
    bool Empty() const {
        return source.empty() && source_version.empty() && record_id.empty() && evidence.empty() &&
               references.empty() && created_by.empty();
    }

    bool operator==(const Provenance& other) const {
        return source == other.source && source_version == other.source_version &&
               record_id == other.record_id && evidence == other.evidence &&
               references == other.references && created_by == other.created_by;
    }
};

} // namespace vallis::chem::annotation
