/// \file sequence.h
/// \brief Reference sequences that annotations point into.
#pragma once

#include "vallis/chem/MolAnnotation/provenance.h"

#include <string>

namespace Vallis::MolAnnotation {

/// \brief A named sequence, such as a UniProtKB entry, that reference-range targets address.
struct ReferenceSequence {
    std::string id;       ///< Identifier such as ``UniProtKB:P00533``.
    std::string sequence; ///< One upper-case letter per residue.
    std::string description;
    std::string organism;
    int taxon_id = 0; ///< NCBI taxon id, 0 when unknown.
    Provenance provenance;

    /// \brief Throw std::invalid_argument for an empty id or a sequence that is not upper-case
    /// letters.
    void Check() const;

    bool operator==(const ReferenceSequence& other) const {
        return id == other.id && sequence == other.sequence && description == other.description &&
               organism == other.organism && taxon_id == other.taxon_id &&
               provenance == other.provenance;
    }
};

} // namespace Vallis::MolAnnotation
