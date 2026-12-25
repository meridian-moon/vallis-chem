/// \file header.h
/// \brief Annotations read from the mmCIF or PDB header of a structure.
#pragma once

#include <string>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::annotation {

class AnnotationSet;

/// \brief Add the annotations a molecule's mmCIF or PDB header implies to the set.
///
/// Reads the header through io's ``from_oemol``. Every annotation gets provenance source
/// ``mmCIF`` when the molecule carries an OEChem MMCIF block, else ``PDB``, and record id the
/// entry's PDB id (``Metadata::id_code``, else ``Metadata::entry_id``). In order:
///
/// - each polymer entity with a full sequence becomes the reference ``entity:<id>``, one letter
///   per residue and a modified residue as its MODRES parent: amino-acid codes, or for a
///   nucleic acid (its polymer type names nucleotides or, with none given, most of its
///   residues are nucleotides) ``A``, ``C``, ``G``, ``T`` from DNA ``DA``, ``DC``, ``DG``,
///   ``DT`` and ``A``, ``C``, ``G``, ``U`` from RNA; an unknown residue is ``X``. Each polypeptide
///   strand whose construct comes from that entity gets a sequence map of one MATCH run. Each
///   nucleic-acid strand gets one only from the residues' ``label_seq_id`` in the first model, so a
///   PDB-format record, whose label ids are derived, gives it none. A strand with two residues
///   whose keys are equal, such as ``10A`` and ``10a`` (keys ignore the case of an insertion
///   code), gets no map; its other annotations are added;
/// - each DBREF becomes a SegmentAnnotation over the author residue range, with source
///   reference ``<database>:<accession>`` (``UNP`` written ``UniProtKB``) and the database
///   range. When a chain's DBREFs name two or more distinct references, its segments have type
///   ``fusion_partner`` and the tag ``fusion``; otherwise type ``reference``;
/// - each SEQADV becomes a VariantAnnotation, its origin read from the conflict text ignoring
///   case: ``ENGINEERED MUTATION`` and ``ENGINEERED`` give ``engineered``, ``CONFLICT``
///   ``conflict``, ``VARIANT`` ``natural``, and any other text ``unclassified`` with the text,
///   as read, in the ``conflict`` property. ``DELETION`` and ``INSERTION`` give variants of
///   those types (origin unclassified); otherwise the type is ``deletion`` when the row names no
///   observed residue, ``insertion`` when it names no database residue, else ``substitution``.
///   The REFERENCE_RANGE subject is the database position (``db_seq``) when the row gives one,
///   an insertion's being the empty range after it; the RESIDUE subject is the observed residue
///   when the row names it. ``EXPRESSION TAG`` and ``LINKER`` rows become one-residue
///   ``expression_tag`` and ``linker`` segments instead. A row with neither subject is skipped;
/// - each run of missing residues of one chain and model becomes a ``residues``
///   MissingAnnotation. When the records belong to the first model (or give no model number)
///   and the chain has an entity map whose unobserved positions they match one for one, in
///   order, with the same letter and an author number between the flanking observed residues',
///   the runs are the map's unobserved runs, with the REFERENCE_RANGE on ``entity:<id>`` and
///   anchors on the flanking observed residues. Otherwise records are grouped while their
///   author numbers follow one another with no observed residue between, and anchored where
///   exactly one gap between the chain's observed polymer residues encloses the run; a position
///   listed under two residue names counts once, and residues that a matched map holds are
///   grouped by their map positions instead of their numbers. A gap listed more than once, by
///   several models or by records with and without a model number, is added once: as the map places
///   it when some of the records match the map, and else as the first of them does, in any record
///   order and whatever else their lists hold. A run of other residues is a gap of its own, even
///   when its length and anchors equal another's, unless it is part of a gap the map places and
///   belongs to the first model (or gives no model number);
/// - each residue with missing atoms becomes an ``atoms`` MissingAnnotation, once when
///   several models list the same atoms of it; two residue names at one position are two
///   residues;
/// - each HELIX and each SHEET strand becomes a ``helix`` or ``strand`` RegionAnnotation;
/// - each ``disulf``, ``covale`` and ``metalc`` connection becomes a ``disulfide``,
///   ``covalent`` or ``metal_coordination`` ConnectionAnnotation between two atoms, with the
///   distance when given; other connection types are skipped, and so is a connection either of
///   whose partners has a symmetry operator other than the identity (``1555``, ``1_555`` or
///   none), since an atom target cannot name a symmetry mate and would resolve to a false bond
///   within the molecule, and so is a connection naming an alternate location the molecule does
///   not carry (the default reader keeps only the first one of an atom);
/// - each MODRES becomes a ``modified_residue`` SiteAnnotation with the ``standard_residue``
///   property;
/// - each SITE with residues becomes a SiteAnnotation labelled with the site id, of type
///   ``binding`` when its description contains ``BINDING SITE FOR`` (ignoring case), else
///   ``site``, with the ``evidence`` and ``description`` properties when given;
/// - each CISPEP becomes a ``cis_peptide`` annotation with two RESIDUE subjects and the
///   ``angle`` property.
///
/// A molecule with no header (``Metadata::headerless``) adds nothing. Throws
/// std::invalid_argument when an ``entity:`` reference or map conflicts with one already in the
/// set, and passes on any AnnotationSet::Add failure; the set is unchanged when it throws.
/// \returns The ids of the added annotations, in the order they were added.
std::vector<std::string> annotate_from_header(const OEChem::OEMolBase& mol, AnnotationSet& set);

} // namespace vallis::chem::annotation
