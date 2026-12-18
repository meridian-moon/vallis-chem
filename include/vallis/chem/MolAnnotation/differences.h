/// \file differences.h
/// \brief Annotations derived from a sequence map: reference segments, variants and gaps.
#pragma once

#include "vallis/chem/MolAnnotation/kinds.h"
#include "vallis/chem/MolAnnotation/provenance.h"
#include "vallis/chem/MolAnnotation/sequence.h"

#include <string>
#include <vector>

namespace Vallis::MolAnnotation {

class AnnotationSet;

/// \brief What annotate_sequence_differences stamps on the annotations it adds.
struct DifferenceOptions {
    std::string origin = ORIGIN_UNCLASSIFIED; ///< Origin of every variant.
    Provenance provenance;                    ///< Provenance of every annotation.
};

/// \brief Walk a sequence map and add the annotations it implies to the set.
///
/// Adds a ``reference`` SegmentAnnotation per maximal run of MATCH columns, a
/// VariantAnnotation per difference (``substitution``, ``insertion``, ``deletion`` or
/// ``delins``), ``expression_tag`` segments or insertions for construct-only runs at the
/// ends, and a ``residues`` MissingAnnotation per run of unobserved construct positions.
/// Reference-only columns before or after the aligned span get no annotation. The map
/// need not be in the set, but its reference must be.
///
/// Throws std::invalid_argument for an unknown reference or a map that reaches past the
/// end of its reference; the set is unchanged when it throws.
/// \returns The ids of the added annotations, in the order they were added.
std::vector<std::string> annotate_sequence_differences(AnnotationSet& set, const SequenceMap& map,
                                                       const DifferenceOptions& options = {});

} // namespace Vallis::MolAnnotation
