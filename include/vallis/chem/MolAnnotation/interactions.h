/// \file interactions.h
/// \brief Matching interaction annotations to the hints OEBio perceives.
#pragma once

#include "vallis/chem/MolAnnotation/annotation.h"
#include "vallis/chem/MolAnnotation/annotation_set.h"
#include "vallis/chem/MolAnnotation/target.h"

#include <string>
#include <vector>

namespace OEBio {
class OEInteractionHint;
class OEInteractionHintContainer;
} // namespace OEBio

namespace Vallis::MolAnnotation {

/// \brief The INTERACTION target describing a perceived hint.
///
/// The type is the hint's interaction type name; the begin and end atoms are the atoms of the
/// hint's begin and end fragments, read through atom_key_of. Perceived atoms carry no design
/// unit component, so the keys have an empty component.
Target interaction_target(const OEBio::OEInteractionHint& hint,
                          const std::string& role = ROLE_SUBJECT);

/// \brief The annotations holding an INTERACTION target with the hint's type and atoms.
///
/// Atom order within a side does not matter; the begin and end sides are not exchanged, so a
/// hint matches only an annotation written with the same begin and end sides. The result is
/// in insertion order and is found through the set's interaction index, not a scan. The index
/// covers INTERACTION targets of every role, so an annotation naming the hint only as CONTEXT
/// is returned here too, unlike find_hint.
std::vector<Annotation> annotations_for_hint(const AnnotationSet& set,
                                             const OEBio::OEInteractionHint& hint);

/// \brief The first hint of the container that the annotation describes, or nullptr.
///
/// Only INTERACTION targets with role ROLE_SUBJECT are matched, whatever the annotation kind;
/// context or other-role INTERACTION targets are ignored. An annotation without a subject
/// INTERACTION target has no hint.
///
/// The pointer is owned by the container and valid while it lives. Python callers use
/// find_hint, which is built on find_hint_index.
const OEBio::OEInteractionHint* find_hint(const OEBio::OEInteractionHintContainer& container,
                                          const Annotation& annotation);

/// \brief The 0-based position, in GetInteractions order, of the first hint the annotation
///        describes, or -1 when there is none.
///
/// Matches ROLE_SUBJECT INTERACTION targets only, as find_hint does.
int find_hint_index(const OEBio::OEInteractionHintContainer& container,
                    const Annotation& annotation);

} // namespace Vallis::MolAnnotation
