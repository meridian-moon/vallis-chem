#ifndef VALLIS_MOLHEALTH_ASSESSMENTS_LIGAND_PLANARITY_H
#define VALLIS_MOLHEALTH_ASSESSMENTS_LIGAND_PLANARITY_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::MolHealth {

/// \brief Settings for LigandPlanarityAssessment, in angstroms.
struct LigandPlanarityOptions {
    double warning_distance = 0.10; ///< Angstroms from the best plane at which a WARNING is given.
    double error_distance = 0.25;   ///< Angstroms from the best plane at which an ERROR is given.
};

/// \brief Reports aromatic rings and conjugated groups of small molecules that are not planar.
///
/// Groups are aromatic rings of five or six atoms, non-aromatic double bonds
/// between C, N, O and S, and amide-like groups (amides, ureas, carbamates,
/// amidines, guanidinium), each with the heavy atoms bonded to it. A double
/// bond gives no group when either atom has another multiple bond (allenes,
/// ketenes, azides) or is an S with more than two heavy neighbours
/// (sulfoxides, sulfones). Metals are never members. For each
/// group with at least four atoms, the largest atom distance from the
/// least-squares plane at or above warning_distance gives a WARNING finding,
/// and at or above error_distance an ERROR finding, code
/// "ligand_planarity_outlier".
class LigandPlanarityAssessment : public Assessment {
public:
    /// \throws std::invalid_argument for a NaN, infinite or negative distance,
    ///         or error_distance < warning_distance.
    explicit LigandPlanarityAssessment(
        const LigandPlanarityOptions& options = LigandPlanarityOptions());

    const LigandPlanarityOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    LigandPlanarityOptions options_;
};

} // namespace Vallis::MolHealth

#endif // VALLIS_MOLHEALTH_ASSESSMENTS_LIGAND_PLANARITY_H
