/// \file target.h
/// \brief Residue and atom keys, and the targets an annotation points at.
#pragma once

#include "vallis/chem/annotation/value.h"
#include "vallis/chem/hierarchy/residue_key.h"

#include <cstddef>
#include <functional>
#include <string>
#include <tuple>
#include <vector>

namespace OEChem {
class OEAtomBase;
}

namespace vallis::chem::annotation {

constexpr const char* ROLE_SUBJECT = "SUBJECT";
constexpr const char* ROLE_ANCHOR = "ANCHOR";
constexpr const char* ROLE_REACTIVE_ATOM = "REACTIVE_ATOM";
constexpr const char* ROLE_PARTNER = "PARTNER";
constexpr const char* ROLE_CONTEXT = "CONTEXT";
constexpr const char* ROLE_BEGIN = "BEGIN";
constexpr const char* ROLE_END = "END";

// The residue key belongs to the hierarchy module; these names keep it usable from here.
using ResidueKey = hierarchy::ResidueKey;
using hierarchy::normalize_insertion_code;
using hierarchy::residue_order;
using hierarchy::SameName;

/// \brief Read ``'\0'`` as the blank alternate location ``' '``; any other character is kept as
/// read.
///
/// Atom keys compare, order, hash and index on this value, so a key built with ``'\0'`` and one
/// built with ``' '`` name the same atom. The case of a named location is significant.
char normalize_alt_loc(char alt_loc);

/// \brief Identifies an atom by residue, atom name and alternate location.
struct AtomKey {
    ResidueKey residue;    ///< The atom's residue.
    std::string atom_name; ///< Atom name.
    char alt_loc = ' ';    ///< Alternate location; a space when there is none.

    bool operator==(const AtomKey& other) const {
        return residue == other.residue && atom_name == other.atom_name &&
               normalize_alt_loc(alt_loc) == normalize_alt_loc(other.alt_loc);
    }
    bool operator<(const AtomKey& other) const {
        if (residue < other.residue) {
            return true;
        }
        if (other.residue < residue) {
            return false;
        }
        const char alt = normalize_alt_loc(alt_loc);
        const char other_alt = normalize_alt_loc(other.alt_loc);
        return std::tie(atom_name, alt) < std::tie(other.atom_name, other_alt);
    }
};

/// \brief Read the residue identifiers of an atom (blank chain and code are kept as read).
ResidueKey residue_key_of(const OEChem::OEAtomBase& atom, const std::string& component = "");

/// \brief Read the atom identifiers of an atom.
AtomKey atom_key_of(const OEChem::OEAtomBase& atom, const std::string& component = "");

/// \brief The shape of a target.
enum class TargetForm {
    ATOM,
    RESIDUE,
    RESIDUE_RANGE,
    REFERENCE_RANGE,
    FRAGMENT,
    COMPONENT,
    INTERACTION,
    POINT
};

/// \brief What an annotation points at; the fields used depend on ``form``.
struct Target {
    TargetForm form = TargetForm::ATOM;
    std::string role = ROLE_SUBJECT;

    AtomKey atom;       ///< ATOM
    ResidueKey residue; ///< RESIDUE

    std::string chain;     ///< RESIDUE_RANGE
    std::string component; ///< RESIDUE_RANGE (optional), COMPONENT (tag)
    int begin_number = 0;
    char begin_insertion_code = ' ';
    int end_number = 0;
    char end_insertion_code = ' ';

    std::string reference_id; ///< REFERENCE_RANGE
    int begin = 0;            ///< 1-based, inclusive; ``begin == end + 1`` is an empty range.
    int end = 0;
    std::string atom_name; ///< Optional atom of a one-position REFERENCE_RANGE.

    std::vector<AtomKey> atoms;       ///< FRAGMENT of atoms
    std::vector<ResidueKey> residues; ///< FRAGMENT of residues

    std::string interaction_type; ///< INTERACTION
    std::vector<AtomKey> begin_atoms;
    std::vector<AtomKey> end_atoms;

    Point3 point;       ///< POINT
    int conformer = -1; ///< Conformer index, -1 when unset.

    bool operator==(const Target& other) const;

    /// \brief Point at one atom.
    static Target Atom(AtomKey key, std::string role = ROLE_SUBJECT);
    /// \brief Point at one residue.
    static Target Residue(ResidueKey key, std::string role = ROLE_SUBJECT);
    /// \brief Point at the residues of a chain between two residue numbers, both included.
    static Target ResidueRange(std::string chain, int begin_number, char begin_icode,
                               int end_number, char end_icode, std::string role = ROLE_SUBJECT,
                               std::string component = "");
    /// \brief Point at positions of a reference sequence, counted from 1, both ends included.
    static Target ReferenceRange(std::string reference_id, int begin, int end,
                                 std::string role = ROLE_SUBJECT);
    /// \brief Point at a set of atoms.
    static Target FragmentOfAtoms(std::vector<AtomKey> atoms, std::string role = ROLE_SUBJECT);
    /// \brief Point at a set of residues.
    static Target FragmentOfResidues(std::vector<ResidueKey> residues,
                                     std::string role = ROLE_SUBJECT);
    /// \brief Point at a whole component, by its tag.
    static Target Component(std::string tag, std::string role = ROLE_SUBJECT);
    /// \brief Point at an interaction between two sets of atoms.
    static Target Interaction(std::string type, std::vector<AtomKey> begin,
                              std::vector<AtomKey> end, std::string role = ROLE_SUBJECT);
    /// \brief Point at a position in space.
    static Target Point(Point3 point, std::string role = ROLE_SUBJECT);

    /// \brief Throw std::invalid_argument when the target is malformed.
    void Check() const;
};

} // namespace vallis::chem::annotation

template <>
struct std::hash<vallis::chem::annotation::AtomKey> {
    std::size_t operator()(const vallis::chem::annotation::AtomKey& key) const noexcept;
};
