#include "vallis/chem/MolHealth/assessments/ligand_bond_lengths.h"

#include "ligand/allen_matcher.h"
#include "ligand/atom_labels.h"
#include "ligand/working_copy.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace Vallis::MolHealth {

LigandBondLengthAssessment::LigandBondLengthAssessment(const LigandBondLengthOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.slop) || options_.slop < 0.0) {
        throw std::invalid_argument("ligand bond length slop must be finite and not negative");
    }
    validate_thresholds("ligand bond length", options_.warning_z, options_.error_z);
}

const LigandBondLengthOptions& LigandBondLengthAssessment::GetOptions() const { return options_; }

std::string LigandBondLengthAssessment::GetName() const { return "ligand_bond_lengths"; }

std::string LigandBondLengthAssessment::GetDescription() const {
    return "Compares small-molecule bond lengths with the mean values of Allen et al. (1987).";
}

AssessmentResult LigandBondLengthAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const ligand::WorkingCopy copy(ctx);
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    std::size_t n_bonds = 0;
    std::size_t n_unmatched = 0;
    std::size_t n_assessed = 0;
    double sum_z2 = 0.0;
    for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
        ++n_bonds;
        if (match.row == nullptr) {
            ++n_unmatched;
            continue;
        }
        const OEChem::OEAtomBase* first = match.bond->GetBgn();
        const OEChem::OEAtomBase* second = match.bond->GetEnd();
        const double observed = geometry::distance(mol, first, second);
        // A non-finite coordinate is not a measurement: skip the bond, as the
        // protein checks do. A length of zero is measured and stays an outlier.
        if (!std::isfinite(observed)) {
            continue;
        }
        ++n_assessed;
        const data::AllenRow& row = *match.row;
        const double sigma_eff = std::sqrt(row.sigma * row.sigma + options_.slop * options_.slop);
        const double z = (observed - row.d) / sigma_eff;
        sum_z2 += z * z;
        if (!meets_threshold(std::fabs(z), options_.warning_z)) {
            continue;
        }
        Finding finding;
        finding.code = "ligand_bond_length_outlier";
        finding.severity =
            meets_threshold(std::fabs(z), options_.error_z) ? Severity::ERROR : Severity::WARNING;
        finding.kind = FindingKind::BOND;
        finding.atoms = {make_atom_ref(first), make_atom_ref(second)};
        finding.observed = observed;
        finding.expected = row.d;
        finding.deviation = z;
        finding.details = {
            {"sigma", row.sigma},
            {"sigma_eff", sigma_eff},
            {"n", static_cast<double>(row.n)},
            {"allen_row", static_cast<double>(row.row)},
        };
        std::string description = row.bond;
        if (row.substructure[0] != '\0') {
            description += std::string(" ") + row.substructure;
        }
        finding.message = atom_path(ligand::message_refs({first, second})) + " " +
                          format_fixed(observed, 3) + " A, expected " + format_fixed(row.d, 3) +
                          " (Allen row " + std::to_string(row.row) + ": " + description +
                          "), sigma_eff " + format_fixed(sigma_eff, 3) + ", Z " +
                          format_fixed(z, 1);
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_ligands", static_cast<double>(copy.GetSmallMoleculeResidues().size())},
        {"n_bonds", static_cast<double>(n_bonds)},
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_unmatched", static_cast<double>(n_unmatched)},
        {"n_outliers", static_cast<double>(result.findings.size())},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        if (copy.GetSmallMoleculeResidues().empty()) {
            result.message = "no small-molecule residues";
        } else if (n_unmatched == n_bonds) {
            result.message = "no small-molecule bonds matched an Allen (1987) row";
        } else {
            result.message = "no matched small-molecule bonds could be measured";
        }
        return result;
    }
    result.metrics.push_back({"rmsz", std::sqrt(sum_z2 / static_cast<double>(n_assessed))});
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::MolHealth
