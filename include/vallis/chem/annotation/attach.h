/// \file attach.h
/// \brief Attaching annotation sets to molecules and design units, and the per-atom mirror.
#pragma once

#include "vallis/chem/annotation/annotation_set.h"

#include <string>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace OEBio {
class OEDesignUnit;
}

namespace vallis::chem::annotation {

/// \brief Generic data tag holding an attached set as one JSON string.
constexpr const char* ANNOTATIONS_TAG = "vallis.annotations";
/// \brief Atom generic data tag holding the space-separated ids of the annotations on the atom.
constexpr const char* ANNOTATION_IDS_TAG = "vallis.annotation_ids";
/// \brief Molecule generic data tag recording the atom tags mirror_to_atoms wrote.
///
/// The value is one string: the tag names, sorted and separated by spaces. The name and this form
/// are public API, so a reader of the molecule can find the mirror's tags without the options it
/// was written with. Code outside this library should read the tag, not write it.
constexpr const char* ANNOTATION_MIRROR_TAGS_TAG = "vallis.annotation_mirror_tags";

/// \brief Store the set on a molecule under ANNOTATIONS_TAG, replacing any earlier value.
///
/// The set is written with to_json and default options, so molecule values travel as OEB and
/// the whole set survives ``.oeb`` files.
/// \throws std::invalid_argument when the set cannot be written as JSON.
void set_annotations(OEChem::OEMolBase& mol, const AnnotationSet& set);

/// \brief The set attached to a molecule, or an empty set when none is attached.
/// \throws std::invalid_argument when ANNOTATIONS_TAG holds data other than a string, or a
///         string that is not an annotation document.
AnnotationSet get_annotations(const OEChem::OEMolBase& mol);

/// \brief Remove the attached set from a molecule.
void clear_annotations(OEChem::OEMolBase& mol);

/// \brief Store the set on a design unit under ANNOTATIONS_TAG, replacing any earlier value.
/// \throws std::invalid_argument when the set cannot be written as JSON.
void set_annotations(OEBio::OEDesignUnit& du, const AnnotationSet& set);

/// \brief The set attached to a design unit, or an empty set when none is attached.
/// \throws std::invalid_argument as for the molecule overload.
AnnotationSet get_annotations(const OEBio::OEDesignUnit& du);

/// \brief Remove the attached set from a design unit.
void clear_annotations(OEBio::OEDesignUnit& du);

/// \brief Which boolean kind tags mirror_to_atoms writes.
struct MirrorOptions {
    /// Entries ``<kind>`` or ``<kind>.<type>``; each writes ``vallis.<entry>`` on the atoms of
    /// the annotations it matches.
    std::vector<std::string> kinds;
};

/// \brief Copy the atoms a set resolves to into per-atom generic data, for tools that read it.
///
/// Clears any earlier mirror with clear_atom_mirror, resolves the set against the molecule,
/// and writes on each resolved atom the string ANNOTATION_IDS_TAG (sorted ids separated by
/// spaces) and ``true`` under ``vallis.<entry>`` for each entry of ``options.kinds`` that the
/// kind, or the kind and type, of one of the atom's annotations matches. The names of the atom
/// tags it will write are recorded, sorted and separated by spaces, in the molecule's string
/// ANNOTATION_MIRROR_TAGS_TAG before any atom data is written, so a failure part way leaves a
/// record that names every tag on the atoms and clear_atom_mirror can use it; the opposite order
/// could leave atom tags nothing names. Nothing is written, record included, when no atom
/// resolves. Unresolved targets are skipped. The mirror is never read back: the set stays the
/// source of truth. Existing atom data under a tag the mirror writes is replaced.
///
/// The mirror owns ANNOTATION_IDS_TAG and the ``vallis.<entry>`` tag names on atoms, and
/// ANNOTATION_MIRROR_TAGS_TAG on the molecule.
/// \throws std::invalid_argument, before the molecule changes, for an entry that is not
///         ``<kind>`` or ``<kind>.<type>`` with a non-empty kind and type and no whitespace,
///         one whose tag would be ANNOTATION_IDS_TAG, or a set holding an annotation id with
///         whitespace, which the space-separated ids string could not keep apart.
void mirror_to_atoms(OEChem::OEMolBase& mol, const AnnotationSet& set,
                     const MirrorOptions& options = {});

/// \brief Remove the mirror written by mirror_to_atoms.
///
/// Removes from every atom ANNOTATION_IDS_TAG when it holds a string, and, only from atoms that
/// carried that ids string, each tag recorded in ANNOTATION_MIRROR_TAGS_TAG when it holds a
/// bool, then removes the record itself. Only values of the type the mirror writes are
/// removed, and a recorded tag on an atom without the mirror's ids string is left alone. The
/// record may come from a file, so a recorded name is acted on only when it is
/// ANNOTATION_IDS_TAG or ``vallis.`` followed by a well-formed mirror entry; other names are
/// ignored. No other generic data is touched.
///
/// One case is accepted: the record and the ids string are ordinary data, so a file whose author
/// forges both, naming a ``vallis.<entry>`` bool that something else put on the same atom, makes
/// this remove that bool.
void clear_atom_mirror(OEChem::OEMolBase& mol);

} // namespace vallis::chem::annotation
