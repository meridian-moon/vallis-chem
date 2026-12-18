#include "vallis/chem/MolAnnotation/differences.h"

#include "vallis/chem/MolAnnotation/annotation_set.h"
#include "vallis/chem/MolAnnotation/kinds.h"

#include <oechem.h>

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <tuple>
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
    int model = 0;
    bool has_ca = false;
    std::vector<const OEChem::OEAtomBase*> n_atoms;
    std::vector<const OEChem::OEAtomBase*> c_atoms;

    bool IsAminoAcid() const { return has_ca && !n_atoms.empty() && !c_atoms.empty(); }
};

bool is_alternate_location(char alt_loc) { return alt_loc != ' ' && alt_loc != '\0'; }

/// One residue by OEChem identity, with the atoms that belong to it. The residue data is
/// read from its first atom.
struct ResidueAtoms {
    std::vector<const OEChem::OEAtomBase*> atoms;
    int model = 0;
    bool has_alternate_location = false;
};

/// Residues in order of their first atom index. Atoms of one residue are usually contiguous,
/// but not always, so they are grouped by OEChem residue identity (``OESameResidue``); the
/// key narrows the comparisons. OESameResidue compares the model number, so residues of
/// different models are never grouped. It ignores the fragment number, so it is part of
/// the key: residues that repeat a chain, number and name in another TER fragment are
/// distinct residues.
std::vector<ResidueAtoms> residues_by_identity(const OEChem::OEMolBase& mol) {
    std::vector<const OEChem::OEAtomBase*> by_index(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        by_index[atom->GetIdx()] = &*atom;
    }
    using Key = std::tuple<std::string, int, char, std::string, int, int>;
    std::map<Key, std::vector<std::size_t>> groups_by_key;
    std::vector<ResidueAtoms> residues;
    for (const OEChem::OEAtomBase* atom : by_index) {
        if (atom == nullptr || !OEChem::OEHasResidue(atom)) {
            continue;
        }
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        const Key key{residue.GetExtChainID(),     residue.GetResidueNumber(),
                      residue.GetInsertCode(),     residue.GetName(),
                      residue.GetFragmentNumber(), residue.GetModelNumber()};
        std::vector<std::size_t>& candidates = groups_by_key[key];
        std::size_t group = residues.size();
        for (const std::size_t candidate : candidates) {
            if (OEChem::OESameResidue(OEChem::OEAtomGetResidue(residues[candidate].atoms.front()),
                                      residue)) {
                group = candidate;
                break;
            }
        }
        if (group == residues.size()) {
            residues.emplace_back();
            residues.back().model = residue.GetModelNumber();
            candidates.push_back(group);
        }
        residues[group].atoms.push_back(atom);
        residues[group].has_alternate_location |=
            is_alternate_location(residue.GetAlternateLocation());
    }
    return residues;
}

/// Chain positions in order of their first atom index, with the backbone atoms of every
/// residue at that position.
///
/// OESameResidue ignores alternate locations, so ordinary A/B atoms already share a residue.
/// Microheterogeneity (A SER 52 / B THR 52) gives two residues with different names that
/// model one position; C of SER is not bonded to N of THR, so treating them as neighbours
/// would report a false break. Residues are therefore merged into one position when they
/// share model, chain, number, insertion code and fragment, and both have atoms with an alternate
/// location id. Residues that repeat an address without alternate locations stay separate.
std::vector<BackboneResidue> group_residues(const OEChem::OEMolBase& mol) {
    std::vector<BackboneResidue> positions;
    std::map<std::tuple<int, std::string, int, char, int>, std::size_t> variant_positions;
    for (const ResidueAtoms& residue : residues_by_identity(mol)) {
        std::size_t index = positions.size();
        if (residue.has_alternate_location) {
            const OEChem::OEResidue& first = OEChem::OEAtomGetResidue(residue.atoms.front());
            index =
                variant_positions
                    .try_emplace(std::make_tuple(residue.model, first.GetExtChainID(),
                                                 first.GetResidueNumber(), first.GetInsertCode(),
                                                 first.GetFragmentNumber()),
                                 index)
                    .first->second;
        }
        if (index == positions.size()) {
            positions.emplace_back();
            positions.back().key = residue_key_of(*residue.atoms.front());
            positions.back().model = residue.model;
        }
        BackboneResidue& position = positions[index];
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            const std::string name = trimmed(atom->GetName());
            if (name == "N") {
                position.n_atoms.push_back(atom);
            } else if (name == "CA") {
                position.has_ca = true;
            } else if (name == "C") {
                position.c_atoms.push_back(atom);
            }
        }
    }
    return positions;
}

bool backbone_bonded(const OEChem::OEMolBase& mol, const BackboneResidue& before,
                     const BackboneResidue& after) {
    return std::any_of(before.c_atoms.begin(), before.c_atoms.end(), [&](const auto* c_atom) {
        return std::any_of(after.n_atoms.begin(), after.n_atoms.end(), [&](const auto* n_atom) {
            return mol.GetBond(c_atom, n_atom) != nullptr;
        });
    });
}

/// True when the set holds a missing-residues annotation whose two anchors are the ``C`` of
/// ``before`` and the ``N`` of ``after``, in either stored order. Only the annotations on
/// ``before`` are looked at, so the cost does not grow with the size of the set.
bool is_covered(const AnnotationSet& set, const ResidueKey& before, const ResidueKey& after) {
    for (const Annotation& annotation : set.ForResidue(before)) {
        if (annotation.GetKind() != KIND_MISSING || annotation.GetType() != MISSING_RESIDUES) {
            continue;
        }
        const std::vector<Target> anchors = annotation.TargetsWithRole(ROLE_ANCHOR);
        const auto is_anchor = [](const Target& target, const char* atom_name,
                                  const ResidueKey& residue) {
            return target.form == TargetForm::ATOM && target.atom.atom_name == atom_name &&
                   target.atom.residue == residue;
        };
        if (anchors.size() == 2 &&
            ((is_anchor(anchors[0], "C", before) && is_anchor(anchors[1], "N", after)) ||
             (is_anchor(anchors[0], "N", after) && is_anchor(anchors[1], "C", before)))) {
            return true;
        }
    }
    return false;
}

} // namespace

std::vector<std::string> annotate_chain_breaks(AnnotationSet& set, const OEChem::OEMolBase& mol,
                                               const Provenance& provenance) {
    std::vector<MissingAnnotation> breaks;
    // Consecutive residues are paired only within one model and chain: the last residue of
    // model 1 is not the predecessor of the first residue of model 2.
    std::map<std::pair<int, std::string>, std::size_t> previous_in_chain;
    // Residue keys carry no model, so the same break found in several models would give
    // identical annotations. Each pair of residue keys is added once per call.
    std::set<std::pair<ResidueKey, ResidueKey>> seen_breaks;
    const std::vector<BackboneResidue> residues = group_residues(mol);
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const BackboneResidue& residue = residues[i];
        if (!residue.IsAminoAcid()) {
            continue;
        }
        const auto previous = previous_in_chain.find({residue.model, residue.key.chain});
        if (previous != previous_in_chain.end()) {
            const BackboneResidue& before = residues[previous->second];
            if (!backbone_bonded(mol, before, residue) &&
                !is_covered(set, before.key, residue.key) &&
                seen_breaks.emplace(before.key, residue.key).second) {
                MissingAnnotation missing = MissingAnnotation::ResiduesBetween(
                    SEGMENT_INTERNAL, -1, before.key, residue.key);
                missing.SetProvenance(provenance);
                breaks.push_back(std::move(missing));
            }
        }
        previous_in_chain[{residue.model, residue.key.chain}] = i;
    }
    if (breaks.empty()) {
        return {};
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
