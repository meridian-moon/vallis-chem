/// \file resolve.h
/// \brief Resolving annotation targets to the atoms of a molecule or design unit.
#pragma once

#include <cstddef>
#include <functional>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace OEBio {
class OEDesignUnit;
}

namespace vallis::chem::annotation {

class AnnotationSet;

#ifndef SWIG
namespace detail {
class Resolver;
}
#endif

/// \brief An atom of a molecule, or of one component of a design unit.
struct AtomPosition {
    std::string component; ///< Component tag; empty for a molecule.
    unsigned index = 0;    ///< Atom index (``GetIdx``) within the molecule or component.
    int conformer = -1;    ///< Conformer copied from the target, -1 when it names none.

    bool operator==(const AtomPosition& other) const {
        return component == other.component && index == other.index && conformer == other.conformer;
    }
    bool operator<(const AtomPosition& other) const {
        return std::tie(component, index, conformer) <
               std::tie(other.component, other.index, other.conformer);
    }
};

} // namespace vallis::chem::annotation

template <>
struct std::hash<vallis::chem::annotation::AtomPosition> {
    std::size_t operator()(const vallis::chem::annotation::AtomPosition& position) const noexcept;
};

namespace vallis::chem::annotation {

/// \brief A target that names something the structure does not have.
struct UnresolvedTarget {
    std::string annotation_id;
    std::size_t target_index = 0; ///< Index into the annotation's targets.
    std::string reason;           ///< Such as ``no residue A:145``.
};

/// \brief How resolve treats targets it cannot place.
struct ResolveOptions {
    bool strict = false; ///< Throw std::invalid_argument on the first unresolved target.
};

/// \brief The atoms an annotation set covers in one structure, as plain values.
///
/// A Resolution holds no pointer into the set or the structure it was made from.
class Resolution {
public:
    /// \brief Sorted atom positions covered by the annotation's targets of every role.
    ///
    /// An id with no resolved atoms, or not in the set, gives an empty list.
    std::vector<AtomPosition> AtomsFor(const std::string& id) const;
    /// \brief Sorted atom positions covered by the annotation's targets with ``role``.
    std::vector<AtomPosition> AtomsFor(const std::string& id, const std::string& role) const;
    /// \brief Sorted ids of the annotations covering an atom; the conformer is ignored.
    std::vector<std::string> AnnotationsOn(const AtomPosition& position) const;
    /// \brief Sorted ids of the annotations covering an atom of a molecule (component "").
    std::vector<std::string> AnnotationsOn(unsigned atom_index) const;
    /// \brief The targets that could not be placed, in annotation and target order.
    const std::vector<UnresolvedTarget>& Unresolved() const { return unresolved_; }

private:
    friend class detail::Resolver;

    struct AnnotationAtoms {
        std::vector<AtomPosition> all;
        std::map<std::string, std::vector<AtomPosition>> by_role;
    };

    std::unordered_map<std::string, AnnotationAtoms> atoms_;
    /// Ids per atom, keyed by position with conformer -1, so a lookup ignores conformers.
    std::unordered_map<AtomPosition, std::vector<std::string>> annotations_on_;
    std::vector<UnresolvedTarget> unresolved_;
};

/// \brief Map every target of a set onto the atoms of a molecule in one pass over its atoms.
///
/// ATOM, RESIDUE, RESIDUE_RANGE, FRAGMENT and INTERACTION targets resolve through atom and
/// residue keys; a residue range covers the residues of its chain and component whose
/// ``residue_order`` lies in the range, by that order rather than file order. A residue name
/// in a key selects the atoms whose own residue name matches, so at a microheterogeneous
/// position (SER in alternate location A, THR in B) a key named SER yields SER's atoms only; a
/// key without a name, like a RESIDUE without one, covers every atom of every alternate
/// location. An atom key with a blank ``alt_loc`` selects that atom name in the residue in
/// every alternate location the structure holds, so it resolves on a molecule read with
/// OEChem's default flavor, which keeps the first alternate location with its letter; an
/// atom key with an ``alt_loc`` selects that alternate location only. A REFERENCE_RANGE
/// resolves through every sequence map of its reference (only maps of the target's chain and
/// component when they are set), visiting only the reference positions that the maps' MATCH
/// runs carry. The residue name of each map key selects atoms in the same way, and
/// ``atom_name`` selects that atom name in each residue, which, as for a RESIDUE, includes
/// every alternate location of it. POINT and COMPONENT targets resolve to nothing.
///
/// Targets about residues the structure lacks are not unresolved. A reference position that
/// a map's MATCH run aligns to an unobserved construct residue covers no atoms, so a
/// REFERENCE_RANGE resolves to the atoms of its observed positions, to none when all its
/// aligned positions are unobserved, and is unresolved when no map aligns any of its
/// positions. A RESIDUE_RANGE that finds no residue, and a residue key (RESIDUE target or
/// FRAGMENT member) whose residue is absent, resolve to no atoms when the residues lie within
/// one run of unobserved construct positions of a map of their chain (and component, when
/// set), with blank insertion codes. Unobserved positions carry no author numbers, so they are
/// counted from the nearest observed neighbour (from the one before the run when there is
/// one), across a numbering jump too, and stay below the observed residue after the run.
/// Building a construct is stricter: it numbers an internal run, to find expression tags, only
/// when the flanking author numbers leave exactly the run's length between them. A residue key
/// with a name must also agree with the construct. In a run between two observed residues whose
/// numbers leave exactly its length, the name's one-letter code must be the code at the
/// position the key's number is counted to. In any other run, such as an expression tag at a
/// chain end, nothing confirms the count (the numbering may skip a number), so the code may be
/// that of any position of the run. The number must still lie in the counted run, so where the
/// numbering skips a number the residue farthest from the observed ones is unresolved. A modified
/// residue has its parent's code: the parent in the ``standard_residue`` property of the set's
/// ``modified_residue`` sites on residues of that name (any of them when they differ), which
/// annotate_from_header adds from MODRES, else the parent in a built-in table of common ones (MSE
/// is M). A name without a code (nucleotides, unknown residues) and an ``X`` in the construct agree
/// with anything. A residue key that disagrees is unresolved with ``no residue <residue>``. A
/// header's expression-tag segments and SEQADV insertions on unobserved residues resolve this way.
/// A residue a map names as observed is never unobserved: when the structure lacks it, a
/// REFERENCE_RANGE with a position on it that finds no atoms, and a residue key or RESIDUE_RANGE
/// that covers it, are unresolved, as for any absent residue.
///
/// Otherwise a target is unresolved when it names an absent atom or residue, a residue name
/// that matches no atom where it points (``residue name <name> does not match <actual>``,
/// with the names present joined by ``/``), a reference with no sequence map, or a conformer
/// at or beyond the conformer count (``NumConfs`` for a multi-conformer molecule, else 1).
/// Each position carries the target's conformer.
/// \throws std::invalid_argument ``annotation <id> target <i>: <reason>`` for the first
/// unresolved target when ``options.strict`` is set.
Resolution resolve(const AnnotationSet& set, const OEChem::OEMolBase& mol,
                   const ResolveOptions& options = {});

/// \brief Like the molecule overload, over the components of a design unit.
///
/// Atoms are read through ``GetTaggedComponents(OEDesignUnitComponents::All)``; each
/// position holds the component tag and the atom index within that component's molecule. A
/// target with a component resolves only within it, one without in every component. A
/// COMPONENT target covers every atom of the component, and an absent tag is unresolved.
///
/// Conformers are counted per component. A target with a component, or a key naming one,
/// checks its conformer against that component alone. One without resolves in every
/// component that has the conformer, and is unresolved with ``conformer <n> out of range``
/// only when no component it would search has it. OEDesignUnit currently stores one
/// conformer per component, so in practice only conformer 0 (or none) resolves.
Resolution resolve(const AnnotationSet& set, const OEBio::OEDesignUnit& du,
                   const ResolveOptions& options = {});

} // namespace vallis::chem::annotation
