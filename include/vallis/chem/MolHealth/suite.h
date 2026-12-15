#ifndef OEHEALTH_SUITE_H
#define OEHEALTH_SUITE_H

#include "oehealth/assessment.h"

#include <memory>
#include <string>
#include <vector>

namespace OEHEALTH {

/// \brief A named, ordered set of assessments that is itself an assessment.
///
/// Children are fixed at construction, so a suite cannot contain itself.
class AssessmentSuite : public Assessment {
public:
    /// \throws std::invalid_argument if the name is empty or any child is null.
    AssessmentSuite(std::string name, std::string description,
                    std::vector<std::shared_ptr<Assessment>> children);

    std::string GetName() const override;
    std::string GetDescription() const override;
    const std::vector<std::shared_ptr<Assessment>>& GetChildren() const;

    /// \brief Run every child in order against the same context.
    ///
    /// A child that throws a std::exception is recorded as a child result
    /// with status ERROR and the exception message; the remaining children
    /// still run. The suite's status is the worst child status, or
    /// NOT_APPLICABLE when it has no children.
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    std::string name_;
    std::string description_;
    std::vector<std::shared_ptr<Assessment>> children_;
};

/// \brief The protein geometry suite: bond lengths, bond angles, clashes,
/// valence, and Ramachandran, each with default options.
std::shared_ptr<AssessmentSuite> make_protein_geometry_suite();

/// \brief The protein health suite: the protein geometry suite, then missing
/// atoms, atom integrity, chain breaks, peptide omega, CA chirality, and
/// C-beta deviation.
///
/// \p completeness_severity is the finding severity of the missing-atom and
/// chain-break checks: WARNING to screen a structure before use, INFO to list
/// gaps in a model without changing its status. Every other child uses its
/// default options; build an AssessmentSuite by hand for other settings.
///
/// The nested valence check needs implicit hydrogen counts. Structures read
/// from files have them; after deleting atoms in memory, call
/// OEChem::OEAssignMDLHydrogens before running the suite, or the atom where a
/// truncated side chain now ends is reported with an invalid valence.
/// OEChem::OEAssignImplicitHydrogens does not fix this: it gives that atom
/// too many hydrogens.
std::shared_ptr<AssessmentSuite> make_protein_health_suite(
    Severity completeness_severity = Severity::WARNING);

/// \brief The ligand geometry suite: ligand bond lengths and ligand planarity,
/// each with default options.
std::shared_ptr<AssessmentSuite> make_ligand_geometry_suite();

} // namespace OEHEALTH

#endif // OEHEALTH_SUITE_H
