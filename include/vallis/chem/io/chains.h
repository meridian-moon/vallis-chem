#pragma once

/// \file chains.h
/// \brief Rename and remove the chains of a molecule, with the header records that name them.

#include <map>
#include <set>
#include <string>

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::io {

/// \brief What rename_chains does with an annotation set attached to the molecule under
/// ``vallis::chem::annotation::ANNOTATIONS_TAG``.
///
/// The set names residues by chain, so after a renaming it would name other residues or none.
///
/// A multi-conformer molecule and its conformers share their chains, but each can carry a set of
/// its own. A set on any of them counts, whichever of them is given.
enum class AttachedAnnotations {
    THROW,  ///< Refuse to rename the chains.
    CLEAR,  ///< Remove every such set.
    REWRITE ///< Replace every such set by its ``vallis::chem::annotation::rename_chains`` copy.
            ///< When a set cannot follow, the call throws.
};

/// \brief Give chains of a molecule new ids, in its atoms and in every header record that names
/// one.
///
/// Chains are those of ``OEResidue::GetExtChainID``, the author chains of an mmCIF file. A chain is
/// known when an atom has it or a header record names it. Atoms without a chain have the id "",
/// also where COMPND and REMARK 350 of an old PDB file call that chain NULL. All names apply at
/// once, so ``{{"A", "B"}, {"B", "A"}}`` swaps two chains. An empty map, and names that map to
/// themselves, change nothing, not even an attached annotation set.
///
/// The header is the PDB data pairs and the MMCIF block. SEQRES, DBREF, SEQADV, MODRES, HET, HELIX,
/// SHEET, SSBOND, LINK, CISPEP, SITE, REMARK 350, 465 and 470, the entities, and the mmCIF items
/// beside them follow. ``vallis/chem/io/structure/chains.h`` lists what keeps the old names, such
/// as text, label ids and mmCIF categories that this library does not model. The header is written
/// anew, so the layout of its records can change even where no chain does. A molecule without a
/// header gets none.
///
/// An MMCIF block holds a name of any length, and PDB records have one column for a chain. So the
/// data pairs leave out the records that name a chain with a longer id; COMPND and REMARK 350,
/// which list ids, have it. A molecule with pairs and no block, which is one that was read from a
/// PDB file, gets a block when a chain has a longer id, so its header has every record under the
/// right name, and so has an mmCIF file. The block stays when a later call gives the chain a short
/// name.
///
/// A PDB file is no place for such a molecule. OEChem's PDB writer gives a chain with a longer id
/// a free character of its own choosing, without a word, takes none of the data pairs as soon as
/// one atom has an id longer than one character, and so writes hardly any header.
///
/// A multi-conformer molecule changes with all its conformers, also when \p mol is one of them. The
/// header of the molecule counts, and the conformers with a header get the same one. When only
/// conformers have headers, each keeps its own, with the new names.
///
/// \param mol The molecule to change. A call that throws leaves it unchanged, its annotation sets
///     and header included. A design unit is not accepted.
/// \param names New ids by old ones.
/// \param attached What to do with an attached annotation set.
/// \throws std::invalid_argument for each of these:
///
///     - if the molecule has no chain with one of the old ids, also one that maps to itself;
///     - if a new id is empty or has a comma, a colon, a semicolon, a quotation mark, white space
///       or a control character;
///     - if two chains would have one id, which includes a chain that \p names does not list;
///     - if a new id is ``NULL`` and a chain without an id stays, which lists of chains call that;
///     - if \p attached is no value of AttachedAnnotations;
///     - if the molecule carries an annotation set, for AttachedAnnotations::THROW;
///     - if an attached set cannot be read, or already names a chain by a new id, for
///       AttachedAnnotations::REWRITE.
/// \throws Error if the molecule carries an MMCIF block that cannot be parsed, or cannot be written
///     again.
void rename_chains(OEChem::OEMolBase& mol, const std::map<std::string, std::string>& names,
                   AttachedAnnotations attached = AttachedAnnotations::THROW);

/// \brief Remove chains from a molecule: their atoms, and the header records that name them.
///
/// Known chains are those of rename_chains, so one without atoms can be removed from the header. An
/// empty set changes nothing.
///
/// The header is that of rename_chains. A record that names a removed chain goes. SITE and SHEET
/// lose the residues or strands of the chain only, and an entity or an assembly goes when it has no
/// chain left. ``vallis/chem/io/structure/chains.h`` has every rule, and lists what can still name
/// a removed chain, such as text.
///
/// The other atoms keep their indices, coordinates, bonds to each other, charges and hydrogen
/// counts. An atom that was bonded to a removed one, such as the sulfur of a disulfide between two
/// chains, gets no hydrogen in its place: ``OEChem::OEAssignImplicitHydrogens`` or
/// ``OEChem::OEAddExplicitHydrogens`` does that where it is wanted.
///
/// An attached annotation set stays as it is. Its residues of a removed chain are reported as
/// unresolved, as after any deletion of atoms.
///
/// OEChem deletes an atom of a multi-conformer molecule from every conformer, so all of them lose
/// the chains, also when \p mol is one of them.
///
/// \param mol The molecule to change. A call that throws leaves it unchanged. A design unit is not
///     accepted.
/// \param chains The ids of the chains to remove; "" is the chain of atoms without one.
/// \throws std::invalid_argument if the molecule has no chain with one of the ids.
/// \throws Error if the molecule carries an MMCIF block that cannot be parsed, or cannot be written
///     again.
void remove_chains(OEChem::OEMolBase& mol, const std::set<std::string>& chains);

} // namespace vallis::chem::io
