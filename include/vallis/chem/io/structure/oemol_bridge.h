#pragma once

/// \file oemol_bridge.h
/// \brief Conversion between the format-neutral Structure and OEChem molecules.
///
/// to_oemol reproduces the topology OEChem's PDB reader builds (spec 2 and
/// 5.4), or the exact chemistry a model records in Model::bonds, and
/// attaches the header both as PDB data pairs and as an OEChem MMCIF block
/// (spec 5.5).

#include <cstddef>

#include <oechem.h>

#include "vallis/chem/io/structure/structure.h"

namespace vallis::chem::io::structure {

/// \brief Convert model \p model_index of \p s into \p mol (cleared first).
///
/// A model with Model::bonds (read from `_vallis_bond`, or made by from_oemol)
/// carries its exact chemistry: those bonds are the complete bond list, with
/// their orders and aromatic flags, and each atom's formal charge is
/// Atom::charge (0 when unset). Without BondOrder, an atom of an aromatic
/// bond is marked aromatic. Connect, BondOrder perception, FormalCrg,
/// `_struct_conn` bonds and file templates are all skipped; Rings, ImplicitH,
/// aromaticity (with BondOrder) and SecStruct still run as flagged.
///
/// A model without Model::bonds (wwPDB and other writers' files) gets the
/// topology OEChem's PDB reader builds. Explicit bonds (`_struct_conn`
/// disulf/covale and charged file-template bonds) are added before
/// perception; metalc links are not bonded, matching OEChem's PDB reader.
/// The perception steps then run in OEChem's PDB-reader order, each gated by
/// its flag, and residues with a file template get their template bond
/// orders and charges restored afterwards.
///
/// Residues get the label ids as OEResidue SubChainID, EntityID and
/// SequenceID, except label ids from_oemol derived for a molecule without
/// any (Metadata::labels_derived) while the molecule built still derives
/// exactly them: those residues get the values OEChem's PDB reader sets,
/// because OEChem's PDB writer orders a chain's residues by EntityID.
///
/// Only model index 0 gets the title, PDB pairs and MMCIF block, as OEChem's
/// PDB and mmCIF readers give the header to the first record of a
/// multi-model entry only. Without OEIFlavor::MMCIF::ALTLOC only atoms with
/// alt loc ' ', 'A' or '1' are kept, the rule OEChem's PDB reader applies
/// without its ALTLOC flavor; with it, every alternate is kept.
/// \param s Source structure.
/// \param model_index Index into Structure::models.
/// \param mol Destination; an OEMCMolBase receives one conformer.
/// \param iflavor OEIFlavor::MMCIF flags; 0 means OEIFlavor::MMCIF::DEFAULT.
/// \throws FormatError when \p model_index is out of range; \p mol is left empty.
void to_oemol(const Structure& s, std::size_t model_index, OEChem::OEMolBase& mol,
              unsigned int iflavor = 0);

/// \brief Convert \p mol back into a Structure (spec 7.1).
///
/// Every bond of \p mol goes into Model::bonds and every atom's formal charge
/// into Atom::charge, so the molecule's exact chemistry survives mmCIF.
/// Residues of polymer and branched entities keep their author name as
/// label_comp_id, and so does a non-polymer residue whose name such a residue
/// also uses; only other non-polymer residues get component variants and
/// templates built from the molecule. The molecule's title goes into
/// Metadata::molecule_title unless the record is headerless. Label ids the
/// molecule lacks are derived, a ligand keeping the described non-polymer
/// entity its MMCIF block names, and when the molecule carries none they are
/// fingerprinted in Metadata::labels_derived.
///
/// The header comes from the MMCIF block. PDB data pairs that say something else were edited, or
/// their atoms were, and then give every record that pairs can hold: one they lack is gone. Pairs
/// cannot hold the records of a chain whose id is longer than one character (to_pdb_records), so
/// those stay as the block has them. SEQRES has one sequence for all chains of an entity: one that
/// is gone from the pairs stays only for an entity whose every chain has a long id. Earlier
/// versions cut such ids to one character. Pairs with those records are no edit, and in edited
/// pairs the cut records are not read.
Structure from_oemol(const OEChem::OEMolBase& mol);

/// \brief Replace the header data of \p mol with the header of \p s.
///
/// The PDB data pairs and the MMCIF block are each replaced when \p mol has them. A molecule with
/// neither gets PDB data pairs, unless \p s is headerless (Metadata::headerless), so a caller that
/// adds header data to the Structure of such a molecule clears that flag. Atoms, bonds,
/// coordinates and the title stay as they are.
///
/// The data pairs leave out the records of a chain whose id is longer than one character
/// (to_pdb_records). When \p s has such a chain, whatever gets pairs and has no block gets a block
/// too, so that from_oemol finds every record. A Structure read from a block has some values that
/// one read from pairs lacks, such as Structure::block_name, Metadata::entry_id and
/// Entity::description.
///
/// A block that OEChem's mmCIF reader made has the atom table (`_atom_site`), and OEChem's PDB
/// writer makes SEQRES, DBREF, SEQADV, HET, SSBOND and LINK records from a block only when it has
/// one that agrees with its other categories. The new block then has one too, made from the first
/// model of \p s. The writer takes the number of models in the table for NUMMDL. So a block that
/// OEChem read from a file with several models has the atoms of all of them, and a PDB file of the
/// molecule has NUMMDL; after write_header it has none. A block without the table, such as one of
/// to_oemol, stays without it.
///
/// Each conformer of a multi-conformer molecule has header data of its own, or none: to_oemol and a
/// copy of a single-conformer molecule give every conformer a copy, OEChem's PDB reader leaves it
/// to the molecule. The pairs and the block of each conformer are replaced too, where it has them,
/// and its own block decides about the atom table. That table has the first model of \p s too, not
/// the coordinates of the conformer. A conformer with neither stays without.
///
/// \p s must describe \p mol: records such as HET, and the MMCIF block, are derived from the atoms
/// of its first model. Take \p s from from_oemol, and change the atoms of \p mol as the residues of
/// \p s were changed. Nothing checks this.
///
/// \param s Source structure.
/// \param mol A molecule, or a multi-conformer molecule, whose conformers change with it. When
///     \p mol is a conformer (OEConfBase), only its own header changes, not that of its parent or
///     of the other conformers.
/// \throws FormatError when the MMCIF block cannot hold a value of \p s, such as a coordinate that
///     is not finite in the atom table; \p mol is then unchanged.
void write_header(const Structure& s, OEChem::OEMolBase& mol);

} // namespace vallis::chem::io::structure
