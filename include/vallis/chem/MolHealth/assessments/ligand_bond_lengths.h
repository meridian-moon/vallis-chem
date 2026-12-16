#ifndef VALLIS_MOLHEALTH_ASSESSMENTS_LIGAND_BOND_LENGTHS_H
#define VALLIS_MOLHEALTH_ASSESSMENTS_LIGAND_BOND_LENGTHS_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::MolHealth {

/// \brief Settings for LigandBondLengthAssessment.
struct LigandBondLengthOptions {
    double slop = 0.02;     ///< Angstroms, added to sigma in quadrature.
    double warning_z = 4.0; ///< |Z| at which a WARNING is given.
    double error_z = 10.0;  ///< |Z| at which an ERROR is given.
};

/// \brief Compares small-molecule bond lengths with the mean values of
/// Allen et al. (1987).
///
/// A bond is eligible when at least one atom is in a small-molecule residue
/// and neither atom is a metal or a hydrogen. The first usable row of the
/// Allen table whose pattern matches the bond gives d and sigma;
/// sigma_eff = sqrt(sigma^2 + slop^2) and Z = (observed - d) / sigma_eff.
/// |Z| >= warning_z gives a WARNING finding and |Z| >= error_z an ERROR
/// finding, code "ligand_bond_length_outlier". An eligible bond that no row
/// matches is counted in n_unmatched and not reported.
class LigandBondLengthAssessment : public Assessment {
public:
    /// \throws std::invalid_argument for a NaN, infinite or negative value,
    ///         or error_z < warning_z.
    explicit LigandBondLengthAssessment(
        const LigandBondLengthOptions& options = LigandBondLengthOptions());

    const LigandBondLengthOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    LigandBondLengthOptions options_;
};

} // namespace Vallis::MolHealth

#endif // VALLIS_MOLHEALTH_ASSESSMENTS_LIGAND_BOND_LENGTHS_H
