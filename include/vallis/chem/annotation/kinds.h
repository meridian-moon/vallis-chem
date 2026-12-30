/// \file kinds.h
/// \brief Annotation kind names, type names and the typed annotation classes.
#pragma once

#include "vallis/chem/annotation/annotation.h"

#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

constexpr const char* KIND_REGION = "region";
constexpr const char* KIND_SEGMENT = "segment";
constexpr const char* KIND_SITE = "site";
constexpr const char* KIND_CONNECTION = "connection";
constexpr const char* KIND_VARIANT = "variant";
constexpr const char* KIND_MISSING = "missing";
constexpr const char* KIND_INTERACTION = "interaction";
constexpr const char* KIND_CIS_PEPTIDE = "cis_peptide";
constexpr const char* KIND_UNIPROT_FEATURE = "uniprot_feature";

constexpr const char* REGION_DOMAIN = "domain";
constexpr const char* REGION_REPEAT = "repeat";
constexpr const char* REGION_ZINC_FINGER = "zinc_finger";
constexpr const char* REGION_MOTIF = "motif";
constexpr const char* REGION_REGION = "region";
constexpr const char* REGION_COILED_COIL = "coiled_coil";
constexpr const char* REGION_COMPOSITIONAL_BIAS = "compositional_bias";
constexpr const char* REGION_TRANSMEMBRANE = "transmembrane";
constexpr const char* REGION_INTRAMEMBRANE = "intramembrane";
constexpr const char* REGION_TOPOLOGICAL_DOMAIN = "topological_domain";
constexpr const char* REGION_SIGNAL_PEPTIDE = "signal_peptide";
constexpr const char* REGION_TRANSIT_PEPTIDE = "transit_peptide";
constexpr const char* REGION_PROPEPTIDE = "propeptide";
constexpr const char* REGION_CHAIN = "chain";
constexpr const char* REGION_PEPTIDE = "peptide";
constexpr const char* REGION_DISORDERED = "disordered";
constexpr const char* REGION_HELIX = "helix";
constexpr const char* REGION_STRAND = "strand";
constexpr const char* REGION_TURN = "turn";

constexpr const char* SEGMENT_REFERENCE = "reference";
constexpr const char* SEGMENT_EXPRESSION_TAG = "expression_tag";
constexpr const char* SEGMENT_LINKER = "linker";
constexpr const char* SEGMENT_FUSION_PARTNER = "fusion_partner";

constexpr const char* SITE_CATALYTIC = "catalytic";
constexpr const char* SITE_COVALENT = "covalent";
constexpr const char* SITE_BINDING = "binding";
constexpr const char* SITE_METAL = "metal";
constexpr const char* SITE_MODIFIED_RESIDUE = "modified_residue";
constexpr const char* SITE_PTM = "ptm";
constexpr const char* SITE_GLYCOSYLATION = "glycosylation";
constexpr const char* SITE_LIPIDATION = "lipidation";
constexpr const char* SITE_SITE = "site";

constexpr const char* CONNECTION_DISULFIDE = "disulfide";
constexpr const char* CONNECTION_COVALENT = "covalent";
constexpr const char* CONNECTION_METAL_COORDINATION = "metal_coordination";
constexpr const char* CONNECTION_CROSS_LINK = "cross_link";

constexpr const char* VARIANT_SUBSTITUTION = "substitution";
constexpr const char* VARIANT_INSERTION = "insertion";
constexpr const char* VARIANT_DELETION = "deletion";
constexpr const char* VARIANT_DELINS = "delins";

constexpr const char* ORIGIN_ENGINEERED = "engineered";
constexpr const char* ORIGIN_NATURAL = "natural";
constexpr const char* ORIGIN_CONFLICT = "conflict";
constexpr const char* ORIGIN_MUTAGENESIS = "mutagenesis";
constexpr const char* ORIGIN_ISOFORM = "isoform";
constexpr const char* ORIGIN_SPECIES_DIFFERENCE = "species_difference";
constexpr const char* ORIGIN_UNCLASSIFIED = "unclassified";

constexpr const char* MISSING_RESIDUES = "residues";
constexpr const char* MISSING_ATOMS = "atoms";

constexpr const char* SEGMENT_N_TERMINAL = "n_terminal";
constexpr const char* SEGMENT_INTERNAL = "internal";
constexpr const char* SEGMENT_C_TERMINAL = "c_terminal";

/// \brief A named stretch of sequence: a domain, motif, helix and so on.
///
/// Adds no data members; the region type is the annotation type and the
/// optional pattern is the ``pattern`` property.
class RegionAnnotation : public Annotation {
public:
    RegionAnnotation() : Annotation(KIND_REGION) {}

    std::string GetRegionType() const { return GetType(); }
    void SetRegionType(std::string region_type) { SetType(std::move(region_type)); }

    /// \brief The ``pattern`` property, or an empty string when it is not set.
    std::string GetPattern() const;
    void SetPattern(std::string pattern);

    /// \brief A domain over a 1-based inclusive range of a reference sequence.
    static RegionAnnotation Domain(std::string reference_id, int begin, int end, std::string label);
    /// \brief A region over a range of residues.
    static RegionAnnotation OfResidues(std::string region_type, std::string chain, int begin_number,
                                       char begin_icode, int end_number, char end_icode,
                                       std::string component = "");
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static RegionAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

/// \brief A part of the construct: a reference stretch, tag, linker or fusion partner.
///
/// Adds no data members; the segment type is the annotation type and the
/// source range lives in properties.
class SegmentAnnotation : public Annotation {
public:
    SegmentAnnotation() : Annotation(KIND_SEGMENT) {}

    std::string GetSegmentType() const { return GetType(); }
    void SetSegmentType(std::string segment_type) { SetType(std::move(segment_type)); }

    /// \brief The ``reference_id`` property, or an empty string when it is not set.
    std::string GetSourceReference() const;
    void SetSourceReference(std::string reference_id);

    /// \brief The ``source_begin`` property; throws std::out_of_range when it is not set.
    std::int64_t GetSourceBegin() const;
    /// \brief The ``source_end`` property; throws std::out_of_range when it is not set.
    std::int64_t GetSourceEnd() const;
    void SetSourceRange(int begin, int end);

    /// \brief The ``organism`` property, or an empty string when it is not set.
    std::string GetOrganism() const;
    void SetOrganism(std::string organism);
    /// \brief The ``taxon_id`` property; throws std::out_of_range when it is not set.
    std::int64_t GetTaxonId() const;
    void SetTaxonId(int taxon_id);

    /// \brief A segment over a range of residues.
    static SegmentAnnotation OfResidues(std::string segment_type, std::string chain,
                                        int begin_number, char begin_icode, int end_number,
                                        char end_icode, std::string component = "");
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static SegmentAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

/// \brief A functional site: catalytic, covalent, binding, metal and so on.
///
/// Adds no data members; the site type is the annotation type and the
/// mechanism and ligand are properties. SUBJECT targets are the residues or
/// atoms of the site; REACTIVE_ATOM and PARTNER targets refine it.
class SiteAnnotation : public Annotation {
public:
    SiteAnnotation() : Annotation(KIND_SITE) {}

    std::string GetSiteType() const { return GetType(); }
    void SetSiteType(std::string site_type) { SetType(std::move(site_type)); }

    /// \brief The ``mechanism`` property, or an empty string when it is not set.
    std::string GetMechanism() const;
    void SetMechanism(std::string mechanism);
    /// \brief The ``ligand_name`` property, or an empty string when it is not set.
    std::string GetLigandName() const;
    void SetLigandName(std::string ligand_name);
    /// \brief The ``ligand_id`` property, or an empty string when it is not set.
    std::string GetLigandId() const;
    void SetLigandId(std::string ligand_id);

    /// \brief The targets with the REACTIVE_ATOM role.
    std::vector<Target> ReactiveAtoms() const;
    /// \brief The targets with the PARTNER role.
    std::vector<Target> Partners() const;

    /// \brief A catalytic residue with its reactive atom.
    static SiteAnnotation Catalytic(const ResidueKey& residue, const AtomKey& reactive_atom);
    /// \brief A covalent site: a residue, its reactive atom and the atom it bonds to.
    static SiteAnnotation Covalent(const ResidueKey& residue, const AtomKey& reactive_atom,
                                   const AtomKey& partner_atom);
    /// \brief A binding site made of residues, for the named ligand.
    static SiteAnnotation Binding(std::vector<ResidueKey> residues, std::string ligand_name);
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static SiteAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

/// \brief A bond-like link between two positions: a disulfide, cross-link and so on.
///
/// Adds no data members; the connection type is the annotation type and the
/// distance is a property.
class ConnectionAnnotation : public Annotation {
public:
    ConnectionAnnotation() : Annotation(KIND_CONNECTION) {}

    std::string GetConnectionType() const { return GetType(); }
    void SetConnectionType(std::string connection_type) { SetType(std::move(connection_type)); }

    /// \brief The ``distance`` property in angstroms, or NaN when it is not set.
    double GetDistance() const;
    void SetDistance(double distance);

    /// \brief A connection between two atoms.
    static ConnectionAnnotation Between(std::string connection_type, const AtomKey& a,
                                        const AtomKey& b);
    /// \brief A connection between two positions of a reference; empty atom names are allowed.
    static ConnectionAnnotation BetweenPositions(std::string connection_type,
                                                 const std::string& reference_id, int position_a,
                                                 std::string atom_a, int position_b,
                                                 std::string atom_b);
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static ConnectionAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

/// \brief A non-covalent interaction, such as a hydrogen bond or a salt bridge.
///
/// Adds no data members; the interaction type is the annotation type and the
/// single SUBJECT target is an INTERACTION target.
class InteractionAnnotation : public Annotation {
public:
    InteractionAnnotation() : Annotation(KIND_INTERACTION) {}

    std::string GetInteractionType() const { return GetType(); }

    /// \brief The ``note`` property, or an empty string when it is not set.
    std::string GetNote() const;
    void SetNote(std::string note);

    /// \brief An annotation for an interaction target; the type is the target's.
    static InteractionAnnotation For(const Target& interaction_target);
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static InteractionAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

/// \brief A difference between the construct and its reference sequence.
///
/// Adds no data members; the variant type is the annotation type. The
/// ``reference_residues``, ``observed_residues`` and ``origin`` properties are
/// required. The REFERENCE_RANGE SUBJECT indexes the variant on the reference;
/// RESIDUE SUBJECTs are the observed residues in a structure.
class VariantAnnotation : public Annotation {
public:
    VariantAnnotation() : Annotation(KIND_VARIANT) {}

    std::string GetVariantType() const { return GetType(); }
    void SetVariantType(std::string variant_type) { SetType(std::move(variant_type)); }

    /// \brief The ``origin`` property, or an empty string when it is not set.
    std::string GetOrigin() const;
    void SetOrigin(std::string origin);
    /// \brief The ``reference_residues`` property, or an empty string when it is not set.
    std::string GetReferenceResidues() const;
    void SetReferenceResidues(std::string residues);
    /// \brief The ``observed_residues`` property, or an empty string when it is not set.
    std::string GetObservedResidues() const;
    void SetObservedResidues(std::string residues);

    /// \brief Copy the first REFERENCE_RANGE SUBJECT into ``out``.
    /// \returns false, leaving ``out`` unchanged, when there is none.
    bool GetReferenceRange(Target& out) const;
    /// \brief The RESIDUE SUBJECT targets, in order.
    std::vector<ResidueKey> ObservedResidueKeys() const;
    /// \brief The targets with the ANCHOR role.
    std::vector<Target> Anchors() const;

    /// \brief A single-residue substitution at a reference position.
    static VariantAnnotation Substitution(std::string reference_id, int position,
                                          std::string reference_residues,
                                          std::string observed_residues, std::string origin);
    /// \brief An insertion after ``after_position``; its reference range is empty.
    static VariantAnnotation Insertion(std::string reference_id, int after_position,
                                       std::string inserted, std::string origin);
    /// \brief A deletion of the reference range ``begin`` to ``end``.
    static VariantAnnotation Deletion(std::string reference_id, int begin, int end,
                                      std::string deleted, std::string origin);
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static VariantAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

/// \brief Residues or atoms absent from a structure.
///
/// Adds no data members; the missing type is the annotation type. Missing
/// residues carry ANCHOR atom targets where the gap attaches: either none (no
/// flanking residue is observed) or the full set for the segment position, a
/// ``C`` atom before and an ``N`` atom after the gap; missing atoms
/// have one RESIDUE SUBJECT and the ``atom_names`` list property.
class MissingAnnotation : public Annotation {
public:
    MissingAnnotation() : Annotation(KIND_MISSING) {}

    std::string GetMissingType() const { return GetType(); }
    void SetMissingType(std::string missing_type) { SetType(std::move(missing_type)); }

    /// \brief The ``length`` property, or -1 when it is not set (unknown).
    int GetLength() const;
    /// \brief Set the ``length`` property; -1 removes it.
    void SetLength(int length);
    /// \brief The ``segment_position`` property, or an empty string when it is not set.
    std::string GetSegmentPosition() const;
    void SetSegmentPosition(std::string segment_position);
    /// \brief The ``atom_names`` list property, or an empty list when it is not set.
    std::vector<std::string> GetAtomNames() const;
    void SetAtomNames(std::vector<std::string> atom_names);

    /// \brief The targets with the ANCHOR role.
    std::vector<Target> Anchors() const;

    /// \brief Missing residues, with a ``C`` anchor on ``before`` and an ``N`` anchor on ``after``.
    ///
    /// Either pointer may be null to leave that anchor out; ``length`` is -1 when unknown.
    static MissingAnnotation Residues(std::string segment_position, int length,
                                      const ResidueKey* before, const ResidueKey* after);
    /// \brief An internal gap between two residues.
    static MissingAnnotation ResiduesBetween(std::string segment_position, int length,
                                             const ResidueKey& before, const ResidueKey& after);
    /// \brief A gap after ``before``, such as a missing C-terminal stretch.
    static MissingAnnotation ResiduesAfter(std::string segment_position, int length,
                                           const ResidueKey& before);
    /// \brief A gap before ``after``, such as a missing N-terminal stretch.
    static MissingAnnotation ResiduesBefore(std::string segment_position, int length,
                                            const ResidueKey& after);
    /// \brief Missing atoms of one residue.
    static MissingAnnotation Atoms(const ResidueKey& residue, std::vector<std::string> atom_names);
    /// \brief Copy a generic annotation as a validated typed one.
    /// \throws std::invalid_argument for another kind or an invalid annotation of this kind.
    static MissingAnnotation FromAnnotation(const Annotation& annotation);

    void Validate() const override;
};

} // namespace vallis::chem::annotation
