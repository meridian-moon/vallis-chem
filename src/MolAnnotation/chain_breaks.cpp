#include "vallis/chem/MolAnnotation/differences.h"

#include "vallis/chem/MolAnnotation/annotation_set.h"
#include "vallis/chem/MolAnnotation/kinds.h"

#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Vallis::MolAnnotation {

namespace {

std::string trimmed(const std::string& text) {
    const std::size_t first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return {};
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

/// The atoms of one residue that decide whether it is an amino acid and how it bonds.
struct BackboneResidue {
    ResidueKey key;
    bool has_ca = false;
    std::vector<const OEChem::OEAtomBase*> n_atoms;
    std::vector<const OEChem::OEAtomBase*> c_atoms;

    bool IsAminoAcid() const { return has_ca && !n_atoms.empty() && !c_atoms.empty(); }
};

/// Residues in order of their first atom. Atoms with alternate locations land in the
/// residue of their (chain, number, insertion code), so each residue appears once.
std::vector<BackboneResidue> group_residues(const OEChem::OEMolBase& mol) {
    std::vector<BackboneResidue> residues;
    std::map<std::tuple<std::string, int, char>, std::size_t> position;
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (!OEChem::OEHasResidue(&*atom)) {
            continue;
        }
        const ResidueKey key = residue_key_of(*atom);
        const auto [found, inserted] = position.try_emplace(
            std::make_tuple(key.chain, key.number, key.insertion_code), residues.size());
        if (inserted) {
            residues.emplace_back();
            residues.back().key = key;
        }
        BackboneResidue& residue = residues[found->second];
        const std::string name = trimmed(atom->GetName());
        if (name == "N") {
            residue.n_atoms.push_back(&*atom);
        } else if (name == "CA") {
            residue.has_ca = true;
        } else if (name == "C") {
            residue.c_atoms.push_back(&*atom);
        }
    }
    return residues;
}

bool backbone_bonded(const OEChem::OEMolBase& mol, const BackboneResidue& before,
                     const BackboneResidue& after) {
    return std::any_of(before.c_atoms.begin(), before.c_atoms.end(), [&](const auto* c_atom) {
        return std::any_of(after.n_atoms.begin(), after.n_atoms.end(), [&](const auto* n_atom) {
            return mol.GetBond(c_atom, n_atom) != nullptr;
        });
    });
}

/// True when the set holds a missing-residues annotation whose anchors are exactly the
/// ``C`` of ``before`` and the ``N`` of ``after``. Only the annotations on ``before`` are
/// looked at, so the cost does not grow with the size of the set.
bool is_covered(const AnnotationSet& set, const ResidueKey& before, const ResidueKey& after) {
    for (const Annotation& annotation : set.ForResidue(before)) {
        if (annotation.GetKind() != KIND_MISSING || annotation.GetType() != MISSING_RESIDUES) {
            continue;
        }
        const std::vector<Target> anchors = annotation.TargetsWithRole(ROLE_ANCHOR);
        if (anchors.size() == 2 && anchors[0].form == TargetForm::ATOM &&
            anchors[1].form == TargetForm::ATOM && anchors[0].atom.atom_name == "C" &&
            anchors[0].atom.residue == before && anchors[1].atom.atom_name == "N" &&
            anchors[1].atom.residue == after) {
            return true;
        }
    }
    return false;
}

} // namespace

std::vector<std::string> annotate_chain_breaks(AnnotationSet& set, const OEChem::OEMolBase& mol,
                                               const Provenance& provenance) {
    std::vector<MissingAnnotation> breaks;
    std::unordered_map<std::string, std::size_t> previous_in_chain;
    const std::vector<BackboneResidue> residues = group_residues(mol);
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const BackboneResidue& residue = residues[i];
        if (!residue.IsAminoAcid()) {
            continue;
        }
        const auto previous = previous_in_chain.find(residue.key.chain);
        if (previous != previous_in_chain.end()) {
            const BackboneResidue& before = residues[previous->second];
            if (!backbone_bonded(mol, before, residue) &&
                !is_covered(set, before.key, residue.key)) {
                MissingAnnotation missing = MissingAnnotation::ResiduesBetween(
                    SEGMENT_INTERNAL, -1, before.key, residue.key);
                missing.SetProvenance(provenance);
                breaks.push_back(std::move(missing));
            }
        }
        previous_in_chain[residue.key.chain] = i;
    }
    // Add to a copy and move it in so a failing Add leaves the set unchanged.
    AnnotationSet staged(set);
    std::vector<std::string> ids;
    ids.reserve(breaks.size());
    for (MissingAnnotation& missing : breaks) {
        ids.push_back(staged.Add(std::move(missing)));
    }
    set = std::move(staged);
    return ids;
}

} // namespace Vallis::MolAnnotation
