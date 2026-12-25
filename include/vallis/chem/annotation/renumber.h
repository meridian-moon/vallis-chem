/// \file renumber.h
/// \brief Rewrite the residue keys of an annotation set after a renumbering.
#pragma once

#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/hierarchy/residue_renumbering.h"

#include <string>

namespace vallis::chem::annotation {

/// \brief A copy of the set with its residue keys replaced by those after a renumbering.
///
/// Rewritten are the residues of ATOM, RESIDUE, FRAGMENT and INTERACTION targets, the ends of
/// RESIDUE_RANGE targets and the observed residues of the sequence maps, each when its component
/// equals ``component`` exactly. Each key becomes what ``ResidueRenumbering::Place`` gives for it,
/// so a residue the molecule lacks moves with its neighbors.
///
/// Everything else stays as it is: ids, the order of annotations, references and maps, the id the
/// set generates next, residue and atom names, alternate locations and properties. Text that
/// happens to hold residue numbers, such as a label, a string property or a provenance record id,
/// is not rewritten.
///
/// Annotations that name two different residues the molecule lacks can end up with one key, when
/// parts of a chain move toward each other.
///
/// A renumbering that changes nothing gives an equal copy.
/// \param set The set to copy; it is never changed.
/// \param renumbering Every residue of the molecule the set describes, changed or not.
/// \param component The component of the keys to rewrite; empty for keys without one.
/// \throws std::invalid_argument naming the annotation, or the reference and chain of the sequence
///     map, when
///
///     - a residue it names has no place in the renumbering. That includes the end of a range at a
///       position whose residues move apart, because a range end has no residue name;
///     - another residue of the molecule, from another position, ends at the new position of a
///       residue it names, the ends of a range included;
///     - a range would end before it begins, or would not cover the same residues of the molecule
///       as before, waters and ligands included;
///     - two residues of a sequence map would get one key.
AnnotationSet renumber_residues(const AnnotationSet& set,
                                const hierarchy::ResidueRenumbering& renumbering,
                                const std::string& component = "");

} // namespace vallis::chem::annotation
