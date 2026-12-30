#pragma once

/// \file chains.h
/// \brief Rename and remove the chains of a Structure, in its models and its header.

#include <map>
#include <set>
#include <string>

#include "vallis/chem/io/structure/structure.h"

namespace vallis::chem::io::structure {

/// \brief Give chains of \p s new ids, in every model and in every header record that names one.
///
/// Chains are author chains (``auth_asym_id``) and compare whole, by case too. A chain is known
/// when it has atoms or a header record names it, so one that only SEQRES and REMARK 465 name can
/// be renamed. Atoms without a chain have the id "", and so has that chain in Entity::strand_ids
/// and AssemblyGen::chains, where a PDB file says NULL. All names apply at once, so
/// ``{{"A", "B"}, {"B", "A"}}`` swaps two chains. An empty map, and names that map to themselves,
/// change nothing.
///
/// Rewritten are the ids in Chain, in Entity (the strands and the COMPND token ``CHAIN``), and in
/// the records of DBREF, SEQADV, MODRES, HET, HELIX, SHEET, SSBOND, LINK, CISPEP, SITE and REMARK
/// 350, 465 and 470, which includes the keys of Structure::het_text and Structure::het_atom_counts.
/// SEQRES follows the strands of the entities. The order of the records, and of the two residues of
/// a bond, stays: ``SSBOND A 7 - B 7`` becomes ``SSBOND B 7 - A 7`` in a swap.
///
/// What is kept beside the records follows:
///
/// - the items of Structure::extra_items and the rows of Structure::extra_rows that name an author
///   chain, lists such as ``_entity_poly.pdbx_strand_id`` included;
/// - HET records kept verbatim in Structure::extra_pdb_records. Their column has one character, so
///   they get the first of a longer name. When another chain has just this character for its id
///   after the call, the record would be of that one, so it goes. Otherwise a later call takes the
///   character for the longer name. Where several longer names start with it, the record is of the
///   chain whose atoms have the residue, else of the first by name;
/// - ``_pdbx_branch_scheme`` in Structure::extra_categories: the ``pdb_asym_id`` of a sugar with
///   atoms, and its ``auth_asym_id`` when the row names the sugar by that too. Any other
///   ``auth_asym_id`` is the depositor's name and stays;
/// - the fingerprints of Metadata that still matched the residues.
///
/// These keep the old names:
///
/// - label ids: ``label_asym_id``, ``asym_id``, Entity::subchains and the lists of them that
///   ``_pdbx_struct_assembly_gen`` has;
/// - text, such as Site::description ("BINDING SITE FOR RESIDUE ZN B 101"), a title, a comment,
///   or a REMARK other than 350, 465 and 470;
/// - the other categories of Structure::extra_categories, such as ``_pdbx_validate_close_contact``,
///   ``_struct_ncs_dom_lim``, ``_pdbx_refine_tls_group``, ``_pdbx_struct_conn_angle``,
///   ``_pdbx_struct_special_symmetry`` and ``_pdbx_modification_feature``;
/// - the other records of Structure::extra_pdb_records. A record family that the PDB reader could
///   not decode is there, whole, instead of in the model.
///
/// An mmCIF file holds a chain id of any length. A PDB record has one column for it, so
/// to_pdb_records leaves out the records that name a chain with a longer id. COMPND and REMARK 350,
/// which list ids, have it.
///
/// \param s The structure to change.
/// \param names New ids by old ones.
/// \throws std::invalid_argument when \p s has no chain of one of the old ids, also one that maps
/// to
///     itself; when a new id is empty or has a comma, a colon, a semicolon, a quotation mark,
///     white space or a control character; when a new id is ``NULL`` and a chain without an id
///     stays; or when two chains would have one id, which includes a chain that \p names does not
///     list. \p s is unchanged after a throw.
void rename_chains(Structure& s, const std::map<std::string, std::string>& names);

/// \brief Remove chains from \p s, with the header records that name them.
///
/// Known chains are those of rename_chains. An empty set changes nothing. What is removed is not
/// reported.
///
/// The residues of the chains go from every model, with their bonds, and so do the records and the
/// rows of Structure::extra_rows that name them: DBREF, SEQADV, MODRES, HET, REMARK 465 and 470.
/// Records that name a removed chain and one that stays follow renumber_residues:
///
/// - HELIX, SSBOND, LINK and CISPEP go, and serials that counted the records from 1 still do;
/// - SITE loses the residues of the chain, and goes when none is left;
/// - SHEET loses the strands of the chain, and those left are numbered from 1. The one after a
///   removed strand loses its registration, and its sense becomes relative to the strand now before
///   it. A sheet without strands goes.
///
/// Of the rest of the header,
///
/// - an entity loses the chain, and goes when no chain and no residue of it is left, with what is
///   kept about it: its Structure::extra_items, and the rows of Structure::extra_rows and
///   Structure::extra_categories whose ``entity_id`` names it. A category that names entities by
///   another item, such as ``_em_entity_assembly.entity_id_list``, keeps its rows. A
///   ``_entity.pdbx_number_of_molecules`` that counted its molecules counts those left. The other
///   entities keep their ids;
/// - an assembly loses the chain (REMARK 350, ``_pdbx_struct_assembly_gen``), and goes when none is
///   left. Its text and numbers, such as "HEXAMERIC" or a buried area, still describe the whole
///   assembly, and so does ``oligomeric_count``. Operators stay;
/// - a component goes when a residue, a sequence or a record used it and none does now, as those
///   that the MMCIF block or the HETNAM and FORMUL records list. Component::formul_number follows
///   where it was the one that the order of the chains gives;
/// - items that say what a site is for (``_struct_site``) or name the third partner of a
///   connection become ``?`` when that residue goes;
/// - rows of ``_pdbx_branch_scheme`` go with their sugars.
///
/// Label ids and the ids of entities do not change. Where they were derived
/// (Metadata::labels_derived), a fresh derivation from the chains left can give others; to_oemol
/// then writes the ones \p s has.
///
/// Text and the rest of Structure::extra_categories and Structure::extra_pdb_records stay, as for
/// rename_chains, so they can name a chain that is gone.
///
/// \param s The structure to change.
/// \param chains The ids of the chains to remove; "" is the chain of atoms without one.
/// \throws std::invalid_argument when \p s has no chain of one of the ids; \p s is then unchanged.
void remove_chains(Structure& s, const std::set<std::string>& chains);

} // namespace vallis::chem::io::structure
