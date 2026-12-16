#include "vallis/chem/MolHealth/assessments/atom_integrity.h"

#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::MolHealth {

namespace {

// Margin added to the neighbor-search cutoff so pairs exactly at
// coincident_distance are candidates whether or not OENearestNbrs treats its
// cutoff as inclusive. The strict distance test decides which are close.
constexpr double SEARCH_MARGIN = 0.01;

constexpr std::size_t NO_GROUP = std::numeric_limits<std::size_t>::max();

bool is_finite(const std::array<double, 3>& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

/// Union-find over atom indices. Join links the larger root under the
/// smaller, so each root is the smallest index in its group.
class DisjointSets {
public:
    explicit DisjointSets(std::size_t size) : parent_(size) {
        std::iota(parent_.begin(), parent_.end(), std::size_t{0});
    }

    std::size_t Find(std::size_t i) {
        while (parent_[i] != i) {
            parent_[i] = parent_[parent_[i]];
            i = parent_[i];
        }
        return i;
    }

    void Join(std::size_t a, std::size_t b) {
        const std::size_t root_a = Find(a);
        const std::size_t root_b = Find(b);
        parent_[std::max(root_a, root_b)] = std::min(root_a, root_b);
    }

private:
    std::vector<std::size_t> parent_;
};

/// One finding before it is built, keyed for ordering by its first atom.
struct Group {
    std::vector<const OEChem::OEAtomBase*> atoms; ///< In molecule order.
    double observed = std::nan("");
    std::string name; ///< The shared name, for duplicate_atom_name only.
};

bool by_first_atom(const Group& x, const Group& y) {
    return x.atoms.front()->GetIdx() < y.atoms.front()->GetIdx();
}

std::vector<AtomRef> atom_refs(const std::vector<const OEChem::OEAtomBase*>& atoms) {
    std::vector<AtomRef> refs;
    refs.reserve(atoms.size());
    for (const OEChem::OEAtomBase* atom : atoms) {
        refs.push_back(make_atom_ref(atom));
    }
    return refs;
}

} // namespace

AtomIntegrityAssessment::AtomIntegrityAssessment(const AtomIntegrityOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.coincident_distance) || options_.coincident_distance <= 0.0) {
        throw std::invalid_argument(
            "atom_integrity coincident_distance must be finite and positive");
    }
}

const AtomIntegrityOptions& AtomIntegrityAssessment::GetOptions() const { return options_; }

std::string AtomIntegrityAssessment::GetName() const { return "atom_integrity"; }

std::string AtomIntegrityAssessment::GetDescription() const {
    return "Reports coincident atoms, duplicated atom names within a residue, and non-finite "
           "coordinates.";
}

AssessmentResult AtomIntegrityAssessment::Assess(const StructureContext& ctx) const {
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    AssessmentResult result;
    result.assessment = GetName();

    const std::size_t max_idx = mol.GetMaxAtomIdx();
    std::vector<std::array<double, 3>> xyz(max_idx);
    std::vector<bool> finite(max_idx, false);
    std::vector<char> altloc(max_idx, ' ');
    std::vector<const OEChem::OEAtomBase*> by_index(max_idx, nullptr);
    std::size_t n_atoms = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const std::size_t i = atom->GetIdx();
        by_index[i] = atom;
        xyz[i] = geometry::coordinates(mol, atom);
        finite[i] = is_finite(xyz[i]);
        altloc[i] = alternate_location(atom);
        ++n_atoms;
    }

    if (n_atoms == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no atoms to check";
        result.metrics = {{"n_atoms_checked", 0.0},
                          {"n_nonfinite_atoms", 0.0},
                          {"n_duplicate_names", 0.0},
                          {"n_coincident_groups", 0.0}};
        return result;
    }

    std::vector<const OEChem::OEAtomBase*> nonfinite;
    for (const OEChem::OEAtomBase* atom : by_index) {
        if (atom != nullptr && !finite[atom->GetIdx()]) {
            nonfinite.push_back(atom);
        }
    }

    // Name test, per residue entry. Coordinates play no part in who belongs,
    // so a copy with a non-finite coordinate is still a duplicate.
    std::vector<Group> duplicates;
    std::vector<std::size_t> duplicate_group(max_idx, NO_GROUP);
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        std::map<std::string, std::vector<const OEChem::OEAtomBase*>> by_name;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            std::string name = trimmed_atom_name(atom);
            if (!name.empty()) {
                by_name[name].push_back(atom);
            }
        }
        for (auto& [name, atoms] : by_name) {
            Group group;
            group.name = name;
            for (const OEChem::OEAtomBase* atom : atoms) {
                const bool has_conflict =
                    std::any_of(atoms.begin(), atoms.end(), [&](const OEChem::OEAtomBase* other) {
                        return other != atom &&
                               altlocs_compatible(altloc[atom->GetIdx()], altloc[other->GetIdx()]);
                    });
                if (has_conflict) {
                    group.atoms.push_back(atom);
                }
            }
            if (group.atoms.empty()) {
                continue;
            }
            double largest = -1.0;
            for (std::size_t a = 0; a < group.atoms.size(); ++a) {
                for (std::size_t b = a + 1; b < group.atoms.size(); ++b) {
                    const std::size_t i = group.atoms[a]->GetIdx();
                    const std::size_t j = group.atoms[b]->GetIdx();
                    if (finite[i] && finite[j] && altlocs_compatible(altloc[i], altloc[j])) {
                        largest = std::max(largest, geometry::point_distance(xyz[i], xyz[j]));
                    }
                }
            }
            if (largest >= 0.0) {
                group.observed = largest;
            }
            for (const OEChem::OEAtomBase* atom : group.atoms) {
                duplicate_group[atom->GetIdx()] = duplicates.size();
            }
            duplicates.push_back(std::move(group));
        }
    }

    // Distance test. OEGetNearestNbrs never pairs an atom with a non-finite
    // coordinate (probed on OpenEye 2026.1); the finite check keeps that true
    // whatever a later toolkit does.
    DisjointSets sets(max_idx);
    std::vector<std::pair<std::size_t, double>> close_pairs; // first atom, distance
    const double cutoff = options_.coincident_distance;
    for (OESystem::OEIter<OEChem::OENbrs> pair =
             OEChem::OEGetNearestNbrs(mol, cutoff + SEARCH_MARGIN);
         pair; ++pair) {
        const std::size_t i = pair->GetBgn()->GetIdx();
        const std::size_t j = pair->GetEnd()->GetIdx();
        if (!finite[i] || !finite[j] || !altlocs_compatible(altloc[i], altloc[j])) {
            continue;
        }
        if (duplicate_group[i] != NO_GROUP && duplicate_group[i] == duplicate_group[j]) {
            continue;
        }
        // Double-precision coordinates and a strict test: a pair exactly at
        // coincident_distance is not close.
        const double d = geometry::point_distance(xyz[i], xyz[j]);
        if (d >= cutoff) {
            continue;
        }
        sets.Join(i, j);
        close_pairs.emplace_back(i, d);
    }
    std::map<std::size_t, Group> coincident_by_root;
    for (const auto& [i, d] : close_pairs) {
        Group& group = coincident_by_root[sets.Find(i)];
        group.observed = std::isnan(group.observed) ? d : std::min(group.observed, d);
    }
    for (const OEChem::OEAtomBase* atom : by_index) {
        if (atom == nullptr || !finite[atom->GetIdx()]) {
            continue;
        }
        const auto found = coincident_by_root.find(sets.Find(atom->GetIdx()));
        if (found != coincident_by_root.end()) {
            found->second.atoms.push_back(atom);
        }
    }

    std::sort(duplicates.begin(), duplicates.end(), by_first_atom);
    for (const OEChem::OEAtomBase* atom : nonfinite) {
        Finding finding;
        finding.code = "nonfinite_coordinates";
        finding.severity = Severity::ERROR;
        finding.kind = FindingKind::ATOM;
        finding.atoms = {make_atom_ref(atom)};
        finding.message = atom_path(finding.atoms) + " has non-finite coordinates";
        result.findings.push_back(std::move(finding));
    }
    for (const Group& group : duplicates) {
        Finding finding;
        finding.code = "duplicate_atom_name";
        finding.severity = Severity::ERROR;
        finding.kind = FindingKind::GROUP;
        finding.atoms = atom_refs(group.atoms);
        finding.observed = group.observed;
        finding.message = residue_label(finding.atoms.front()) + " has " +
                          std::to_string(group.atoms.size()) + " atoms named " + group.name +
                          (std::isnan(group.observed)
                               ? std::string(" (separation undefined)")
                               : " (largest separation " + format_fixed(group.observed, 3) + " A)");
        result.findings.push_back(std::move(finding));
    }
    // Roots are each group's smallest index, so map order is first-atom order.
    for (const auto& [root, group] : coincident_by_root) {
        Finding finding;
        finding.code = "coincident_atoms";
        finding.severity = Severity::ERROR;
        finding.kind = FindingKind::GROUP;
        finding.atoms = atom_refs(group.atoms);
        finding.observed = group.observed;
        finding.message = atom_path(finding.atoms) + " within " + format_fixed(cutoff, 3) +
                          " A (closest " + format_fixed(group.observed, 3) + " A)";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_atoms_checked", static_cast<double>(n_atoms)},
        {"n_nonfinite_atoms", static_cast<double>(nonfinite.size())},
        {"n_duplicate_names", static_cast<double>(duplicates.size())},
        {"n_coincident_groups", static_cast<double>(coincident_by_root.size())},
    };
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::MolHealth
