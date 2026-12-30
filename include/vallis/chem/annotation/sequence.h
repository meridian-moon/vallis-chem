/// \file sequence.h
/// \brief Reference sequences that annotations point into.
#pragma once

#include "vallis/chem/annotation/provenance.h"
#include "vallis/chem/annotation/target.h"

#include <cstddef>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace OEBio {
class OEDesignUnit;
}

namespace vallis::chem::annotation {

class AnnotationSet;

/// \brief A named sequence, such as a UniProtKB entry, that reference-range targets address.
struct ReferenceSequence {
    std::string id;       ///< Identifier such as ``UniProtKB:P00533``.
    std::string sequence; ///< One upper-case letter per residue.
    std::string description;
    std::string organism;
    int taxon_id = 0; ///< NCBI taxon id, 0 when unknown.
    Provenance provenance;

    /// \brief Throw std::invalid_argument for an empty id, an empty sequence or a sequence that is
    /// not upper-case letters.
    void Check() const;

    bool operator==(const ReferenceSequence& other) const {
        return id == other.id && sequence == other.sequence && description == other.description &&
               organism == other.organism && taxon_id == other.taxon_id &&
               provenance == other.provenance;
    }
};

/// \brief How a construct is aligned to a reference.
enum class AlignmentMode {
    SEMI_GLOBAL, ///< Reference residues outside the aligned construct cost nothing.
    GLOBAL       ///< Every reference residue is aligned or charged as a gap.
};

/// \brief The kind of one alignment run.
enum class RunType {
    MATCH,          ///< Reference and construct positions aligned (identical or not).
    REFERENCE_ONLY, ///< Reference residues with no construct position.
    CONSTRUCT_ONLY  ///< Construct positions with no reference residue.
};

/// \brief A stretch of an alignment of one type.
struct Run {
    RunType type = RunType::MATCH;
    int reference_begin = -1; ///< 1-based; -1 for a CONSTRUCT_ONLY run.
    int construct_begin = -1; ///< 1-based; -1 for a REFERENCE_ONLY run.
    int length = 0;
};

/// \brief Align a construct sequence to a reference sequence with BLOSUM62 and affine gaps.
///
/// A gap of length `k` costs `gap_open + (k - 1) * gap_extend`. In SEMI_GLOBAL mode the
/// reference residues before and after the aligned construct cost nothing and appear as
/// REFERENCE_ONLY runs; in GLOBAL mode they are charged as gaps. For general sequence
/// alignment, use ``vallis.bio.sequence``; this function returns annotation's run type.
/// Throws std::invalid_argument for a negative gap cost.
///
/// Memory grows with the product of the two lengths: the aligner keeps about 2 bytes per
/// (reference + 1) x (construct + 1) cell.
std::vector<Run> align_sequences(const std::string& reference, const std::string& construct,
                                 AlignmentMode mode = AlignmentMode::SEMI_GLOBAL, int gap_open = 10,
                                 int gap_extend = 1);

/// \brief One position of a construct: its residue letter and, when observed, its residue key.
struct ConstructResidue {
    char code = 'X';       ///< One-letter code of the residue ('X' when unknown).
    bool observed = false; ///< True when the structure has coordinates for the residue.
    ResidueKey key;        ///< Meaningful only when ``observed``.
    bool expression_tag = false;

    /// \brief Compares code, observed and expression_tag and, when observed, the key (including
    /// SameName).
    bool operator==(const ConstructResidue& other) const {
        if (code != other.code || observed != other.observed ||
            expression_tag != other.expression_tag) {
            return false;
        }
        return !observed || (key == other.key && SameName(key, other.key));
    }
};

/// \brief The alignment of one construct chain to a reference sequence.
///
/// The runs cover the construct positions 1..N exactly once and in order; the reference
/// positions of the runs increase. The map stores per-position residues for the construct,
/// and the component of every observed residue key is set to the map's component, so a
/// residue is looked up with the component of its map.
///
/// Keys ignore the case of an insertion code, so a chain with residues ``10A`` and ``10a`` has
/// two residues of one key and no map can hold it: ``from_json`` also refuses a saved set with
/// such a map.
class SequenceMap {
public:
    /// \brief An empty map with no reference; it exists so containers of maps can be built.
    SequenceMap() = default;
    /// \brief Build a map.
    ///
    /// Throws std::invalid_argument when the chain or component contains the unit separator
    /// ``'\x1f'``, when the runs do not cover the construct positions 1..N
    /// (N = ``residues.size()``) exactly once in order, when a run is malformed, when
    /// reference positions do not increase, or when two observed residues share a key.
    SequenceMap(std::string reference_id, std::string chain, std::string component,
                std::vector<Run> runs, std::vector<ConstructResidue> residues);

    const std::string& GetReferenceId() const { return reference_id_; }
    const std::string& GetChain() const { return chain_; }
    const std::string& GetComponent() const { return component_; }
    const std::vector<Run>& GetRuns() const { return runs_; }
    const std::vector<ConstructResidue>& GetResidues() const { return residues_; }
    /// \brief The construct's one-letter codes, one per construct position.
    std::string ConstructSequence() const;
    /// \brief Identical MATCH columns over MATCH columns; 0 when there is none.
    double GetIdentity() const { return identity_; }
    /// \brief Construct positions in MATCH runs over construct positions, both without
    /// expression tags; 0 when there is none.
    double GetCoverage() const { return coverage_; }
    /// \brief Recompute identity and coverage against the reference.
    void Recompute(const ReferenceSequence& reference);

    /// \brief The construct position of a reference position, or -1 when it is unaligned.
    int ReferenceToConstruct(int reference_position) const;
    /// \brief The reference position of a construct position, or -1 when it is unaligned.
    int ConstructToReference(int construct_position) const;
    /// \brief The observed residue at a reference position; false when unaligned or unobserved.
    bool ReferenceToResidue(int reference_position, ResidueKey& out) const;
    /// \brief The reference position of an observed residue, or -1.
    int ResidueToReference(const ResidueKey& key) const;

    /// \brief True when identity, runs and residues are equal; the identity and coverage numbers
    /// are not compared.
    bool SameContent(const SequenceMap& other) const;

private:
    std::string reference_id_;
    std::string chain_;
    std::string component_;
    std::vector<Run> runs_;
    std::vector<ConstructResidue> residues_;
    double identity_ = 0.0;
    double coverage_ = 0.0;
    /// Indexes into runs_ of the runs that carry reference or construct positions.
    std::vector<std::size_t> reference_runs_;
    std::vector<std::size_t> construct_runs_;
    std::unordered_map<ResidueKey, int> residue_positions_;
};

/// \brief Build a map from (reference position, residue) pairs.
///
/// The pairs are sorted by strictly increasing reference position. The construct is the
/// given residues, all observed; each code comes from the residue name (a modified residue
/// such as MSE gives its parent's code) and is 'X' for an empty name or any name that is not an
/// amino acid, nucleotides included. Gaps between consecutive reference positions become
/// REFERENCE_ONLY runs. Throws std::invalid_argument for unsorted pairs.
SequenceMap sequence_map_from_pairs(const std::string& reference_id, const std::string& chain,
                                    const std::vector<std::pair<int, ResidueKey>>& pairs,
                                    const std::string& component = "");

/// \brief Thresholds and scoring for align_to_reference.
struct AlignmentOptions {
    double min_identity = 0.9; ///< Lowest identity a map may reach.
    double min_coverage = 0.5; ///< Lowest coverage a map may reach.
    int gap_open = 10;
    int gap_extend = 1;
};

/// \brief Align a chain of a molecule to a reference of the set and add the map to the set.
///
/// The construct is the chain's full entity sequence when the molecule's header has one, else
/// its observed protein residues. Throws std::invalid_argument for an unknown reference, a
/// chain with no protein residues, a chain with two residues whose keys are equal (such as
/// ``10A`` and ``10a``, since keys ignore the case of an insertion code), a negative gap cost,
/// or an alignment below ``min_identity`` or ``min_coverage``.
/// \returns The map that was added.
SequenceMap align_to_reference(AnnotationSet& set, const std::string& reference_id,
                               const OEChem::OEMolBase& mol, const std::string& chain,
                               const AlignmentOptions& options = {});

/// \brief Like the molecule overload, for the component of a design unit with tag ``component``.
///
/// The map's component is ``component``. Throws std::invalid_argument when the design unit
/// has no such component.
SequenceMap align_to_reference(AnnotationSet& set, const std::string& reference_id,
                               const OEBio::OEDesignUnit& du, const std::string& component,
                               const std::string& chain, const AlignmentOptions& options = {});

} // namespace vallis::chem::annotation
