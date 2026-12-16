#ifndef VALLIS_MOLHEALTH_ASSESSMENTS_VALENCE_H
#define VALLIS_MOLHEALTH_ASSESSMENTS_VALENCE_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::MolHealth {

/// \brief Reports atoms whose valence OEChem considers invalid.
///
/// Runs OECheckAtomValence on every atom of an element in OEChem's valence
/// model (H, B, C, N, O, F, Si, P, S, Cl, Se, Br, I); other elements, including
/// metals, are skipped because OEChem accepts them unchecked and prints a
/// warning (atomic number 0 is accepted silently). Each failure is an ERROR finding,
/// code "invalid_valence". Implicit hydrogen counts must be assigned, as
/// OpenEye's readers do by default: with zeroed counts, normal atoms are
/// reported as under-valent.
class ValenceAssessment : public Assessment {
public:
    ValenceAssessment();

    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;
};

} // namespace Vallis::MolHealth

#endif // VALLIS_MOLHEALTH_ASSESSMENTS_VALENCE_H
