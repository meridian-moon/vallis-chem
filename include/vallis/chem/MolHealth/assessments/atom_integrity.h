#ifndef VALLIS_MOLHEALTH_ASSESSMENTS_ATOM_INTEGRITY_H
#define VALLIS_MOLHEALTH_ASSESSMENTS_ATOM_INTEGRITY_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::MolHealth {

/// \brief Settings for AtomIntegrityAssessment, in angstroms.
struct AtomIntegrityOptions {
    /// Two atoms closer than this are coincident. The shortest real bond, H-H
    /// at 0.74 A, is well above it, so only misplaced or copied atoms fall under.
    double coincident_distance = 0.5;
};

/// \brief Reports atoms that cannot all be real: copies, overlaps, and bad coordinates.
///
/// Every atom of the molecule is examined, whatever its element or residue.
/// Two atoms conflict, meaning both can be present at once, unless both have
/// a non-blank alternate location code and the codes differ. Every finding is
/// an ERROR:
///
/// - "nonfinite_coordinates": one atom with a NaN or infinite coordinate.
/// - "duplicate_atom_name": the conflicting atoms of one residue entry that
///   share a non-empty trimmed name, as an accidentally copied atom record
///   gives; observed is the largest distance between two of them with finite
///   coordinates, and is left unset when there is no such pair.
/// - "coincident_atoms": conflicting atoms closer than coincident_distance,
///   joined into one group when close pairs share an atom; observed is the
///   group's smallest distance. A pair already reported as a duplicated name
///   is left out, and so is any atom with a non-finite coordinate.
///
/// Findings are ordered by code in the order above, then by the index of the
/// group's first atom.
class AtomIntegrityAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if coincident_distance is NaN, infinite,
    ///         zero, or negative.
    explicit AtomIntegrityAssessment(const AtomIntegrityOptions& options = AtomIntegrityOptions());

    const AtomIntegrityOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    AtomIntegrityOptions options_;
};

} // namespace Vallis::MolHealth

#endif // VALLIS_MOLHEALTH_ASSESSMENTS_ATOM_INTEGRITY_H
