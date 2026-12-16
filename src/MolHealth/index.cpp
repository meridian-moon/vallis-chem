#include "vallis/chem/MolHealth/index.h"

#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace Vallis::MolHealth {

namespace {

using ResidueKey = std::tuple<std::string, int, std::string>;

ResidueKey residue_key(const AtomRef& atom) {
    return {atom.chain_id, atom.residue_number, atom.insert_code};
}

Severity worse(Severity a, Severity b) { return static_cast<int>(a) < static_cast<int>(b) ? b : a; }

void collect(const AssessmentResult& result, std::vector<LocatedFinding>& out) {
    for (const Finding& finding : result.findings) {
        out.push_back({result.assessment, finding});
    }
    for (const AssessmentResult& child : result.children) {
        collect(child, out);
    }
}

/// The residues a finding counts toward: those of its SUBJECT atoms, and for a
/// RESIDUE finding those of all its atoms. The value is the first atom seen in
/// each residue, which supplies the residue name.
std::map<ResidueKey, AtomRef> counted_residues(const Finding& finding) {
    std::map<ResidueKey, AtomRef> residues;
    for (const AtomRef& atom : finding.atoms) {
        if (atom.role == AtomRole::SUBJECT || finding.kind == FindingKind::RESIDUE) {
            residues.emplace(residue_key(atom), atom);
        }
    }
    return residues;
}

/// A severity and the finding codes behind it, for one atom or one residue.
struct Rollup {
    Severity severity = Severity::INFO;
    std::set<std::string> codes;

    void Add(const Finding& finding) {
        severity = codes.empty() ? finding.severity : worse(severity, finding.severity);
        codes.insert(finding.code);
    }
};

std::string describe(const AtomRef& ref) {
    std::string text = "atom_idx " + std::to_string(ref.atom_idx) + " (" + atom_path({ref});
    if (!ref.alt_loc.empty()) {
        text += " altloc " + ref.alt_loc;
    }
    return text + ")";
}

void check_field(const AtomRef& ref, const char* field, const std::string& in_result,
                 const std::string& in_mol) {
    if (in_result != in_mol) {
        throw std::invalid_argument("annotate_molecule: " + describe(ref) + " has " + field + " '" +
                                    in_mol + "' in the molecule but '" + in_result +
                                    "' in the result");
    }
}

void check_reference(const std::vector<OEChem::OEAtomBase*>& by_idx, const AtomRef& ref) {
    if (ref.atom_idx >= by_idx.size() || by_idx[ref.atom_idx] == nullptr) {
        throw std::invalid_argument("annotate_molecule: " + describe(ref) +
                                    " is not in the molecule");
    }
    const AtomRef actual = make_atom_ref(by_idx[ref.atom_idx]);
    check_field(ref, "atom_name", ref.atom_name, actual.atom_name);
    check_field(ref, "residue_name", ref.residue_name, actual.residue_name);
    check_field(ref, "chain_id", ref.chain_id, actual.chain_id);
    check_field(ref, "residue_number", std::to_string(ref.residue_number),
                std::to_string(actual.residue_number));
    check_field(ref, "insert_code", ref.insert_code, actual.insert_code);
    check_field(ref, "alt_loc", ref.alt_loc, actual.alt_loc);
}

std::string join(const std::set<std::string>& codes) {
    std::string text;
    for (const std::string& code : codes) {
        text += (text.empty() ? "" : ",") + code;
    }
    return text;
}

} // namespace

FindingIndex::FindingIndex(const AssessmentResult& result) { collect(result, findings_); }

std::vector<LocatedFinding> FindingIndex::Findings() const { return findings_; }

std::vector<LocatedFinding> FindingIndex::ForAtom(unsigned int atom_idx) const {
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [atom_idx](const AtomRef& atom) { return atom.atom_idx == atom_idx; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<LocatedFinding> FindingIndex::ForResidue(const std::string& chain_id,
                                                     int residue_number,
                                                     const std::string& insert_code) const {
    const ResidueKey key{chain_id, residue_number, insert_code};
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [&key](const AtomRef& atom) { return residue_key(atom) == key; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<AtomSeverity> FindingIndex::AtomSeverities() const {
    std::map<unsigned int, AtomSeverity> by_atom;
    for (const LocatedFinding& located : findings_) {
        for (const AtomRef& atom : located.finding.atoms) {
            if (atom.role != AtomRole::SUBJECT) {
                continue;
            }
            const auto [it, inserted] =
                by_atom.emplace(atom.atom_idx, AtomSeverity{atom, located.finding.severity});
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<AtomSeverity> severities;
    severities.reserve(by_atom.size());
    for (const auto& entry : by_atom) {
        severities.push_back(entry.second);
    }
    return severities;
}

std::vector<ResidueSeverity> FindingIndex::ResidueSeverities() const {
    std::map<ResidueKey, ResidueSeverity> by_residue;
    for (const LocatedFinding& located : findings_) {
        for (const auto& [key, atom] : counted_residues(located.finding)) {
            const ResidueSeverity entry{atom.chain_id, atom.residue_number, atom.insert_code,
                                        atom.residue_name, located.finding.severity};
            const auto [it, inserted] = by_residue.emplace(key, entry);
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<ResidueSeverity> severities;
    severities.reserve(by_residue.size());
    for (const auto& entry : by_residue) {
        severities.push_back(entry.second);
    }
    return severities;
}

void annotate_molecule(OEChem::OEMolBase& mol, const AssessmentResult& result,
                       const AnnotationOptions& options) {
    std::vector<OEChem::OEAtomBase*> by_idx(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        by_idx[atom->GetIdx()] = atom;
    }
    const std::vector<LocatedFinding> findings = FindingIndex(result).Findings();
    // Every reference is checked before anything is written, so a mismatch
    // leaves the molecule unchanged.
    for (const LocatedFinding& located : findings) {
        for (const AtomRef& ref : located.finding.atoms) {
            check_reference(by_idx, ref);
        }
    }

    std::map<unsigned int, Rollup> atom_rollups;
    std::map<ResidueKey, Rollup> residue_rollups;
    for (const LocatedFinding& located : findings) {
        for (const AtomRef& atom : located.finding.atoms) {
            if (atom.role == AtomRole::SUBJECT) {
                atom_rollups[atom.atom_idx].Add(located.finding);
            }
        }
        if (options.by_residue) {
            for (const auto& entry : counted_residues(located.finding)) {
                residue_rollups[entry.first].Add(located.finding);
            }
        }
    }

    const unsigned int severity_tag = OESystem::OEGetTag("oehealth_severity");
    const unsigned int codes_tag = OESystem::OEGetTag("oehealth_codes");
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        int code = 0;
        std::set<std::string> codes;
        const auto add = [&code, &codes](const Rollup& rollup) {
            code = std::max(code, static_cast<int>(rollup.severity) + 1);
            codes.insert(rollup.codes.begin(), rollup.codes.end());
        };
        if (const auto found = atom_rollups.find(atom->GetIdx()); found != atom_rollups.end()) {
            add(found->second);
        }
        if (options.by_residue) {
            const auto found = residue_rollups.find(residue_key(make_atom_ref(atom)));
            if (found != residue_rollups.end()) {
                add(found->second);
            }
        }
        if (options.write_bfactor) {
            OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
            residue.SetBFactor(static_cast<float>(code));
            OEChem::OEAtomSetResidue(atom, residue);
        }
        if (options.write_data) {
            // OEChem refuses a write whose type differs from the tag's current
            // type, so delete first to guarantee that the old value is replaced.
            atom->DeleteData(severity_tag);
            atom->DeleteData(codes_tag);
            atom->SetIntData(severity_tag, code);
            if (code != 0) {
                atom->SetStringData(codes_tag, join(codes));
            }
        }
    }
}

} // namespace Vallis::MolHealth
