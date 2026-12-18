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
/// A column where either residue is ``X`` (unknown) is not a substitution. A MATCH run
/// whose observed residues are not in increasing residue order (author numbering that
/// restarts, for example) gets one ``reference`` segment per increasing piece, each with
/// its own source range. A construct with no observed residue gets one n_terminal
/// MissingAnnotation over all of it, with no anchors. An all-tag terminal run with no
/// observed residue and no ``entity:`` map has nothing a segment can point at, so the
/// MissingAnnotation covering it carries the tag ``expression_tag`` instead.
///
/// Throws std::invalid_argument for an unknown reference or a map that reaches past the
/// end of its reference, and passes on any AnnotationSet::Add failure; the set is
/// unchanged when it throws.
/// \returns The ids of the added annotations, in the order they were added.
std::vector<std::string> annotate_sequence_differences(AnnotationSet& set, const SequenceMap& map,
                                                       const DifferenceOptions& options = {});

} // namespace Vallis::MolAnnotation
