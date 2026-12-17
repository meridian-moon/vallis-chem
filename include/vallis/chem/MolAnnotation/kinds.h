/// \file kinds.h
/// \brief Annotation kind names, type names and the typed annotation classes.
#pragma once

#include "vallis/chem/MolAnnotation/annotation.h"

#include <string>
#include <utility>

namespace Vallis::MolAnnotation {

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
    int GetSourceBegin() const;
    /// \brief The ``source_end`` property; throws std::out_of_range when it is not set.
    int GetSourceEnd() const;
    void SetSourceRange(int begin, int end);

    /// \brief The ``organism`` property, or an empty string when it is not set.
    std::string GetOrganism() const;
    void SetOrganism(std::string organism);
    /// \brief The ``taxon_id`` property; throws std::out_of_range when it is not set.
    int GetTaxonId() const;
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

} // namespace Vallis::MolAnnotation
