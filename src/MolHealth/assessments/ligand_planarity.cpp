#include "vallis/chem/MolHealth/assessments/ligand_planarity.h"

#include "geometry/plane_fit.h"
#include "ligand/atom_labels.h"
#include "ligand/planar_groups.h"
#include "ligand/working_copy.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::MolHealth {

namespace {

/// "A LIG 401 aromatic_ring C1 C2 C3": the first atom's residue, the kind, then
/// the atom names, each prefixed with its residue when that differs from the first.
std::string group_label(const std::vector<AtomRef>& atoms, const char* kind) {
    const std::string first_residue = residue_label(atoms.front());
    std::string label = first_residue + " " + kind;
    for (const AtomRef& atom : atoms) {
        const std::string residue = residue_label(atom);
        label += " " + (residue == first_residue ? atom.atom_name : residue + " " + atom.atom_name);
    }
    return label;
}

} // namespace

LigandPlanarityAssessment::LigandPlanarityAssessment(const LigandPlanarityOptions& options)
    : options_(options) {
    validate_thresholds("ligand planarity", options_.warning_distance, options_.error_distance);
}

const LigandPlanarityOptions& LigandPlanarityAssessment::GetOptions() const { return options_; }

std::string LigandPlanarityAssessment::GetName() const { return "ligand_planarity"; }

std::string LigandPlanarityAssessment::GetDescription() const {
    return "Reports aromatic rings and conjugated groups of small molecules that are not planar.";
}

AssessmentResult LigandPlanarityAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const ligand::WorkingCopy copy(ctx);
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    const std::vector<ligand::PlanarGroup> groups = ligand::find_planar_groups(copy);
    std::size_t n_assessed = 0;
    double max_distance = 0.0;
    for (const ligand::PlanarGroup& group : groups) {
        std::vector<std::array<double, 3>> points;
        points.reserve(group.members.size());
        for (const OEChem::OEAtomBase* atom : group.members) {
            points.push_back(geometry::coordinates(mol, atom));
        }
        // A non-finite coordinate is not a measurement: skip the group.
        const bool finite = std::all_of(points.begin(), points.end(), [](const auto& point) {
            return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
        });
        if (!finite) {
            continue;
        }
        ++n_assessed;
        const geometry::PlaneDistances fit = geometry::plane_distances(points);
        max_distance = std::max(max_distance, fit.max_distance);
        if (!meets_threshold(fit.max_distance, options_.warning_distance)) {
            continue;
        }
        Finding finding;
        finding.code = "ligand_planarity_outlier";
        finding.severity = meets_threshold(fit.max_distance, options_.error_distance)
                               ? Severity::ERROR
                               : Severity::WARNING;
        finding.kind = FindingKind::GROUP;
        for (const OEChem::OEAtomBase* atom : group.members) {
            finding.atoms.push_back(make_atom_ref(atom));
        }
        finding.observed = fit.max_distance;
        finding.expected = 0.0;
        finding.details = {
            {"rms_distance", fit.rms_distance},
            {"n_atoms", static_cast<double>(group.members.size())},
        };
        finding.message = group_label(ligand::message_refs(group.members),
                                      ligand::planar_group_kind_name(group.kind)) +
                          ": max distance " + format_fixed(fit.max_distance, 3) +
                          " A from plane (rms " + format_fixed(fit.rms_distance, 3) + ")";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_ligands", static_cast<double>(copy.GetSmallMoleculeResidues().size())},
        {"n_groups", static_cast<double>(groups.size())},
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_outliers", static_cast<double>(result.findings.size())},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        if (copy.GetSmallMoleculeResidues().empty()) {
            result.message = "no small-molecule residues";
        } else if (groups.empty()) {
            result.message = "no planar groups in the small molecules";
        } else {
            result.message = "no planar groups could be measured";
        }
        return result;
    }
    result.metrics.push_back({"max_distance", max_distance});
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::MolHealth
