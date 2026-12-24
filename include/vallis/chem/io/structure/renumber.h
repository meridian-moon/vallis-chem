#pragma once

/// \file renumber.h
/// \brief Give the residues of a Structure, and the header records that name them, new numbers.

#include <string>
#include <vector>

#include "vallis/chem/hierarchy/residue_renumbering.h"
#include "vallis/chem/io/structure/structure.h"

namespace vallis::chem::io::structure {

/// \brief A header record, or a part of one, that renumber_residues removed.
struct DroppedRecord {
    /// The PDB record name: "REMARK 465", "REMARK 470", "DBREF" (also for DBREF1/DBREF2),
    /// "SEQADV", "MODRES", "HET", "HELIX", "SHEET", "SSBOND", "LINK", "CISPEP" or "SITE". A
    /// connection that PDB files do not list, such as a hydrogen bond, counts as "LINK". A row of
    /// Structure::extra_rows has the name of the record its category stands for ("REMARK 470" for
    /// an unobserved atom of a ligand), or the category where there is none: "_struct_conf" (a
    /// strand or a turn) and "_pdbx_poly_seq_scheme".
    std::string record;
    /// The first residue of the record without a place, with its old number. The name is empty
    /// for DBREF, whose ends have none, and where a row gives none.
    ResidueId residue;
};

/// \brief Renumber the residues of every model of \p s and of the header records that name them.
///
/// Each residue becomes what ``ResidueRenumbering::Place`` gives for it, so a residue the molecule
/// lacks, such as one of REMARK 465, moves with its neighbors. Rewritten are the residues of
/// REMARK 465 and 470, DBREF (the chain's numbers; the database's stay), SEQADV, MODRES, HET,
/// HELIX, SHEET, SSBOND, LINK, CISPEP and SITE. A field that names no residue, such as the number
/// of a SEQADV deletion or the registration of a sheet's first strand, stays as it is.
///
/// The rows of Structure::extra_rows belong to the same categories, so their author numbers and
/// insertion codes change as those of the records do. A row can get an item for an insertion code
/// it did not have.
///
/// What is kept beside a record stays with it: Structure::het_text, Structure::het_atom_counts and
/// the rows of Structure::extra_items, under their new keys. Author numbers in extra items that the
/// model does not hold change too, to ``?`` for a residue without a place: the residue a
/// ``_struct_site`` is for, the third partner of a ``_struct_conn``, and the residues without atoms
/// in ``_pdbx_poly_seq_scheme``. An ``auth_seq_num`` of that category that differs from the
/// ``pdb_seq_num`` beside it is the depositor's and stays, unless the residue has no place. The
/// insertion code filed there for a residue with atoms goes when the residue's code changes; a null
/// number filed there stays null unless the new number is 0.
///
/// The fingerprints of Metadata that still matched their residues match them afterwards, so a
/// header gains no HET or FORMUL record and a molecule no label ids.
///
/// These keep the old numbers:
///
/// - text, such as Site::description, a comment, or a REMARK other than 465 and 470;
/// - Structure::extra_categories;
/// - Structure::extra_pdb_records other than HET. A record family that the PDB reader could not
///   decode is there, whole, instead of in the model, so its records are neither renumbered nor
///   reported.
///
/// A record that names a residue without a place is removed and reported, with these rules:
///
/// - SITE loses only that residue, and goes when no residue is left;
/// - SHEET loses only the strand. The strands left are numbered from 1. The one after a removed
///   strand loses its registration, and its sense becomes relative to the strand now before it. A
///   sheet without strands goes;
/// - HELIX and SSBOND serials that counted the records from 1 still do;
/// - a row of Structure::extra_rows goes when any residue it names has no place. Those of the
///   missing atoms of one residue in one model are reported once.
///
/// Two residues that the models lack can get one number in REMARK 465 when parts of a chain move
/// toward each other; both records stay.
///
/// Label ids do not change. Where they were derived from the author numbers
/// (Metadata::labels_derived), a renumbering that changes the gaps in a chain can make a fresh
/// derivation give others; to_oemol then writes the ones \p s has.
///
/// \param s The structure to change.
/// \param renumbering Every residue of the molecule \p s describes, changed or not.
/// \return The removed records, in the order of the families in a PDB file, then of the model, then
///     of Structure::extra_rows. ``_struct_conf`` follows HELIX, ``_pdbx_poly_seq_scheme`` is last;
///     empty when the renumbering changes nothing.
/// \throws std::invalid_argument naming a residue of a model that has no place, or two residues of
///     one name that were apart and would get one chain, number and insertion code, which no record
///     could tell apart: two of one model, or two of which one has HET data (Structure::het_text,
///     Structure::het_atom_counts, a HET record kept verbatim), even if the models lack it.
///     Residues of different names may meet, and those that already shared a position may move
///     together. HET data compares by het_key, in which residue 100 with the digit 1 as its code
///     reads as residue 1001. \p s is unchanged after a throw.
std::vector<DroppedRecord> renumber_residues(Structure& s,
                                             const hierarchy::ResidueRenumbering& renumbering);

} // namespace vallis::chem::io::structure
