/// \file sequence.h
/// \brief Reference sequences that annotations point into.
#pragma once

#include "vallis/chem/MolAnnotation/provenance.h"

#include <string>
#include <vector>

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

/// \brief How a construct is aligned to a reference.
enum class AlignmentMode {
    SEMI_GLOBAL, ///< Reference residues outside the aligned construct cost nothing.
    GLOBAL       ///< Every reference residue is aligned or charged as a gap.
};

/// \brief The kind of one alignment run.
enum class RunType {
    MATCH,          ///< Reference and construct positions aligned (identical or not).
    REFERENCE_ONLY, ///< Reference residues with no construct position.
    CONSTRUCT_ONLY  ///< Construct positions with no reference residue.
};

/// \brief A stretch of an alignment of one type.
struct Run {
    RunType type = RunType::MATCH;
    int reference_begin = -1; ///< 1-based; -1 for a CONSTRUCT_ONLY run.
    int construct_begin = -1; ///< 1-based; -1 for a REFERENCE_ONLY run.
    int length = 0;
};

/// \brief Align a construct sequence to a reference sequence with BLOSUM62 and affine gaps.
///
/// A gap of length `k` costs `gap_open + (k - 1) * gap_extend`. In SEMI_GLOBAL mode the
/// reference residues before and after the aligned construct cost nothing and appear as
/// REFERENCE_ONLY runs; in GLOBAL mode they are charged as gaps.
std::vector<Run> align_sequences(const std::string& reference, const std::string& construct,
                                 AlignmentMode mode = AlignmentMode::SEMI_GLOBAL, int gap_open = 10,
                                 int gap_extend = 1);

} // namespace Vallis::MolAnnotation
