#ifndef VALLIS_MOLHEALTH_SRC_LIGAND_PLANAR_GROUPS_H
#define VALLIS_MOLHEALTH_SRC_LIGAND_PLANAR_GROUPS_H

#include "ligand/working_copy.h"

#include <oechem.h>

#include <vector>

namespace Vallis::MolHealth::ligand {

/// \brief The kinds of planar group, named as in findings.
enum class PlanarGroupKind { AROMATIC_RING, DOUBLE_BOND, AMIDE_LIKE };

/// \brief The name of a kind in messages: "aromatic_ring", "double_bond" or "amide_like".
const char* planar_group_kind_name(PlanarGroupKind kind);

/// \brief A set of atoms that should lie in one plane.
struct PlanarGroup {
    PlanarGroupKind kind;
    /// Atoms of the original molecule that define the group, all small-molecule atoms.
    std::vector<const OEChem::OEAtomBase*> core;
    /// Atoms of the original molecule that are fitted: the core first, then the
    /// other members in index order. Heavy atoms that are not metals; they may
    /// lie outside the small molecules.
    std::vector<const OEChem::OEAtomBase*> members;
};

/// \brief The planar groups of the small molecules, each with at least four members.
///
/// Built on the working copy, so aromaticity and bond orders are the copy's
/// (decisions 1 and 14):
///
/// - aromatic_ring: each simple cycle of five or six atoms all of whose
///   bonds are aromatic; members are the cycle and every heavy atom bonded
///   to it.
/// - double_bond: each non-aromatic double bond between C, N, O, or S, where
///   an N has at most three connections (heavy neighbours and hydrogens, so
///   not an amine N-oxide, aminimide or ammonium ylide) and an S at most two
///   heavy neighbours, and where neither atom is a cumulated atom (two or
///   more double or triple bonds (an aromatic bond counts by its Kekulé
///   order) and at most two connections: allenes, ketenes, isocyanates,
///   azides, diazo compounds). A nitro, nitrone or azoxy N, drawn with two
///   double bonds but three connections, is not cumulated; members are the
///   two atoms and their heavy neighbours.
/// - amide_like: a double_bond group whose carbon is double-bonded to O, N or
///   S and single-bonded to at least one N, which also takes in the heavy
///   neighbours of every such N. It replaces the double_bond group, so a
///   ketone or a carboxylate stays a double_bond group.
///
/// A group whose members are the same atoms as an earlier group's is left
/// out. Aromatic rings come first, in order of their lowest atom index, then
/// the double-bond groups in bond-index order.
std::vector<PlanarGroup> find_planar_groups(const WorkingCopy& copy);

} // namespace Vallis::MolHealth::ligand

#endif // VALLIS_MOLHEALTH_SRC_LIGAND_PLANAR_GROUPS_H
