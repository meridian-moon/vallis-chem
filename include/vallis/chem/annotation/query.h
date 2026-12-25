/// \file query.h
/// \brief The criteria AnnotationSet::Find accepts.
#pragma once

#include "vallis/chem/annotation/target.h"

#include <string>
#include <vector>

namespace vallis::chem::annotation {

/// \brief Criteria for AnnotationSet::Find; an annotation must satisfy every one that is set.
///
/// A criterion about targets holds when any target of the annotation satisfies it;
/// different criteria may be met by different targets.
struct Query {
    std::string kind;                  ///< Exact kind, when not empty.
    std::string type;                  ///< Exact type, when not empty.
    std::vector<std::string> tags_all; ///< Every one of these tags.
    std::vector<std::string> tags_any; ///< At least one of these tags, when not empty.
    std::string source;                ///< Exact provenance source, when not empty.

    /// \brief A RESIDUE, ATOM or FRAGMENT target on the residue, or a residue range containing it.
    ///
    /// A non-empty ``residue.name`` also has to agree with the name of the
    /// target's residue key; ranges carry no name and are not filtered on it.
    bool use_residue = false;
    ResidueKey residue;
    /// \brief An ATOM target or FRAGMENT member with this atom key.
    ///
    /// A key with an alternate location also finds annotations on the same atom with a blank
    /// alternate location, as ``AnnotationSet::ForAtom`` does.
    bool use_atom = false;
    AtomKey atom;

    /// \brief A target on this chain: an atom or residue key, a residue range, a
    /// fragment member, or a reference range whose ``chain`` is this chain.
    std::string chain;

    /// \brief A reference range on ``reference_id`` overlapping ``[reference_begin,
    /// reference_end]``.
    ///
    /// An empty reference range (an insertion point) overlaps the two positions
    /// it sits between. Not empty enables the test.
    std::string reference_id;
    int reference_begin = 0;
    int reference_end = 0;

    std::string label_contains; ///< Case-sensitive substring of the label, when not empty.
};

} // namespace vallis::chem::annotation
