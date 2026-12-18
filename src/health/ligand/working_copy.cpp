#include "ligand/working_copy.h"

#include "ligand/small_molecules.h"
#include "vallis/chem/health/detail/common.h"

#include <oequacpac.h>

#include <algorithm>
#include <deque>
#include <map>
#include <string>
#include <tuple>

namespace vallis::chem::health::ligand {

namespace {

/// Patterns reach two bonds past a bond with up to one atom outside the small
/// molecules, so matched atoms lie up to three bonds out and need their
/// neighbours: four bonds.
constexpr int NEIGHBOURHOOD_BONDS = 4;

} // namespace

WorkingCopy::WorkingCopy(const StructureContext& context)
    : residues_(small_molecule_residues(context)) {
    const std::vector<ResidueInfo>& residues = context.GetResidues();

    // Residue lookup by identity, linear in residues, so that a reached atom finds
    // its residue without per-atom data over the whole structure. The key mirrors
    // the one StructureContext groups residues by.
    using Key = std::tuple<std::string, int, std::string, std::string>;
    std::map<Key, std::vector<std::size_t>> residues_by_key;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        residues_by_key[{residues[i].chain_id, residues[i].number, residues[i].insert_code,
                         residues[i].name}]
            .push_back(i);
    }
    std::unordered_set<std::size_t> scanned;
    // Records the duplicate names of one residue, once.
    auto scan_residue = [&](std::size_t index) {
        if (!scanned.insert(index).second) {
            return;
        }
        std::unordered_set<std::string> names;
        for (const OEChem::OEAtomBase* atom : residues[index].atoms) {
            // atom_integrity skips empty names too: SDF and SMILES atoms have none.
            const std::string name = trimmed_atom_name(atom);
            if (!name.empty() && !names.insert(name).second) {
                duplicate_names_.insert(atom->GetIdx());
            }
        }
    };
    // Scans the residue of a reached atom. Several residues can share a key when
    // they differ in fields outside it, so the candidate holding the atom is used.
    auto scan_residue_of = [&](const OEChem::OEAtomBase* atom) {
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        const auto found =
            residues_by_key.find({chain_id_of(residue), residue.GetResidueNumber(),
                                  residue_char(residue.GetInsertCode()), trim(residue.GetName())});
        if (found == residues_by_key.end()) {
            return;
        }
        for (std::size_t candidate : found->second) {
            const auto& atoms = residues[candidate].atoms;
            if (found->second.size() == 1 ||
                std::find(atoms.begin(), atoms.end(), atom) != atoms.end()) {
                scan_residue(candidate);
                return;
            }
        }
    };

    std::unordered_map<unsigned int, int> depth;
    std::vector<const OEChem::OEAtomBase*> included;
    // Duplicate-name atoms are never included: only the first-listed alternate
    // location may define the chemistry that SMARTS sees.
    auto include = [&](const OEChem::OEAtomBase* atom, int bonds) {
        scan_residue_of(atom);
        if (duplicate_names_.count(atom->GetIdx()) != 0) {
            return false;
        }
        if (depth.emplace(atom->GetIdx(), bonds).second) {
            included.push_back(atom);
            return true;
        }
        return false;
    };

    // (1) The small molecules themselves.
    for (std::size_t index : residues_) {
        scan_residue(index);
    }
    std::deque<const OEChem::OEAtomBase*> queue;
    for (std::size_t index : residues_) {
        for (const OEChem::OEAtomBase* atom : residues[index].atoms) {
            small_molecule_atoms_.insert(atom->GetIdx());
            if (include(atom, 0)) {
                queue.push_back(atom);
            }
        }
    }

    // (2) Everything within NEIGHBOURHOOD_BONDS bonds.
    while (!queue.empty()) {
        const OEChem::OEAtomBase* atom = queue.front();
        queue.pop_front();
        const int bonds = depth.at(atom->GetIdx());
        if (bonds == NEIGHBOURHOOD_BONDS) {
            continue;
        }
        for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
            if (include(nbr, bonds + 1)) {
                queue.push_back(nbr);
            }
        }
    }

    // (3) Whole ring systems, so that no ring is cut.
    std::vector<const OEChem::OEAtomBase*> ring_atoms;
    for (const OEChem::OEAtomBase* atom : included) {
        if (atom->IsInRing()) {
            ring_atoms.push_back(atom);
        }
    }
    for (std::size_t i = 0; i < ring_atoms.size(); ++i) {
        const OEChem::OEAtomBase* atom = ring_atoms[i];
        for (OESystem::OEIter<const OEChem::OEBondBase> bond = atom->GetBonds(); bond; ++bond) {
            if (bond->IsInRing() && include(bond->GetNbr(atom), NEIGHBOURHOOD_BONDS)) {
                ring_atoms.push_back(bond->GetNbr(atom));
            }
        }
    }

    // (4) Ring substituents: an exocyclic double bond changes a ring's aromaticity.
    for (const OEChem::OEAtomBase* atom : ring_atoms) {
        for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
            include(nbr, NEIGHBOURHOOD_BONDS);
        }
    }

    // (5) Hydrogens, so that every copied atom keeps its hydrogen count.
    const std::size_t before_hydrogens = included.size();
    for (std::size_t i = 0; i < before_hydrogens; ++i) {
        for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = included[i]->GetAtoms(); nbr; ++nbr) {
            if (nbr->IsHydrogen()) {
                include(nbr, NEIGHBOURHOOD_BONDS);
            }
        }
    }

    // Copy in original index order so the copy does not depend on search order.
    // The comparator orders by atom index, not by address, so the order is deterministic.
    // NOLINTNEXTLINE(bugprone-nondeterministic-pointer-iteration-order)
    std::sort(included.begin(), included.end(),
              [](const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b) {
                  return a->GetIdx() < b->GetIdx();
              });
    for (const OEChem::OEAtomBase* atom : included) {
        OEChem::OEAtomBase* copy = mol_.NewAtom(atom->GetAtomicNum());
        copy->SetFormalCharge(atom->GetFormalCharge());
        copy->SetImplicitHCount(atom->GetImplicitHCount());
        copy->SetIsotope(atom->GetIsotope());
        copy_atoms_.emplace(atom->GetIdx(), copy);
        if (original_atoms_.size() <= copy->GetIdx()) {
            original_atoms_.resize(copy->GetIdx() + 1, nullptr);
        }
        original_atoms_[copy->GetIdx()] = atom;
    }
    for (const OEChem::OEAtomBase* atom : included) {
        for (OESystem::OEIter<const OEChem::OEBondBase> bond = atom->GetBonds(); bond; ++bond) {
            const OEChem::OEAtomBase* nbr = bond->GetNbr(atom);
            const auto other = copy_atoms_.find(nbr->GetIdx());
            if (atom->GetIdx() > nbr->GetIdx() || other == copy_atoms_.end()) {
                continue;
            }
            OEChem::OEBondBase* copy =
                mol_.NewBond(copy_atoms_.at(atom->GetIdx()), other->second, bond->GetOrder());
            if (original_bonds_.size() <= copy->GetIdx()) {
                original_bonds_.resize(copy->GetIdx() + 1, nullptr);
            }
            original_bonds_[copy->GetIdx()] = bond;
        }
    }

    OEChem::OEFindRingAtomsAndBonds(mol_);
    prepare_for_matching(mol_);
}

void prepare_for_matching(OEChem::OEMolBase& mol) {
    OEProton::OEHypervalentNormalization(mol);
    OEChem::OEClearAromaticFlags(mol);
    OEChem::OEAssignAromaticFlags(mol, OEChem::OEAroModel::OpenEye);
}

const OEChem::OEMolBase& WorkingCopy::GetMolecule() const { return mol_; }

const std::vector<std::size_t>& WorkingCopy::GetSmallMoleculeResidues() const { return residues_; }

const OEChem::OEAtomBase* WorkingCopy::GetOriginalAtom(const OEChem::OEAtomBase* copy_atom) const {
    return copy_atom->GetIdx() < original_atoms_.size() ? original_atoms_[copy_atom->GetIdx()]
                                                        : nullptr;
}

const OEChem::OEBondBase* WorkingCopy::GetOriginalBond(const OEChem::OEBondBase* copy_bond) const {
    return copy_bond->GetIdx() < original_bonds_.size() ? original_bonds_[copy_bond->GetIdx()]
                                                        : nullptr;
}

const OEChem::OEAtomBase* WorkingCopy::GetCopyAtom(const OEChem::OEAtomBase* original) const {
    if (original == nullptr) {
        return nullptr;
    }
    const auto found = copy_atoms_.find(original->GetIdx());
    return found == copy_atoms_.end() ? nullptr : found->second;
}

bool WorkingCopy::IsSmallMoleculeAtom(const OEChem::OEAtomBase* original) const {
    return small_molecule_atoms_.count(original->GetIdx()) != 0;
}

bool WorkingCopy::IsDuplicateName(const OEChem::OEAtomBase* original) const {
    return duplicate_names_.count(original->GetIdx()) != 0;
}

} // namespace vallis::chem::health::ligand
