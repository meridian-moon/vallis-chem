#include "vallis/chem/hierarchy/residue_table.h"

#include <oechem.h>

#include <algorithm>
#include <stdexcept>

namespace vallis::chem::hierarchy {

namespace {

std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

} // namespace

ResidueTable::ResidueTable(const OEChem::OEMolBase& mol) {
    // Atom iteration order need not be index order, and deleted atoms leave gaps.
    std::vector<const OEChem::OEAtomBase*> by_index(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        by_index[atom->GetIdx()] = atom;
    }

    for (std::size_t index = 0; index < by_index.size(); ++index) {
        const OEChem::OEAtomBase* atom = by_index[index];
        if (atom == nullptr) {
            continue;
        }
        ResidueKey key;
        char alt_loc = ' ';
        // OEAtomGetResidue makes up a residue (UNL, number 1) for an atom that has none, so such
        // an atom keeps the empty key instead.
        if (OEChem::OEHasResidue(atom)) {
            const OEChem::OEResidue& data = OEChem::OEAtomGetResidue(atom);
            key.chain = trim(data.GetExtChainID());
            key.number = data.GetResidueNumber();
            key.insertion_code = normalize_insertion_code(data.GetInsertCode());
            key.name = trim(data.GetName());
            alt_loc = data.GetAlternateLocation();
        }

        // Atoms of one residue are usually contiguous, but not always.
        std::vector<std::size_t>& same_position = residues_by_key_[key];
        const auto found = std::find_if(
            same_position.begin(), same_position.end(),
            [&](std::size_t candidate) { return residues_[candidate].key.name == key.name; });
        std::size_t residue_index = residues_.size();
        if (found != same_position.end()) {
            residue_index = *found;
        } else {
            same_position.push_back(residue_index);
            residues_.emplace_back().key = key;
            atom_names_.emplace_back();
        }

        Residue& residue = residues_[residue_index];
        residue.atom_indices.push_back(index);
        atom_names_[residue_index].push_back(trim(atom->GetName()));
        const bool blank = alt_loc == ' ' || alt_loc == '\0';
        const auto place =
            std::lower_bound(residue.alt_locs.begin(), residue.alt_locs.end(), alt_loc);
        if (!blank && (place == residue.alt_locs.end() || *place != alt_loc)) {
            residue.alt_locs.insert(place, alt_loc);
        }
    }

    for (std::size_t index = 0; index < residues_.size(); ++index) {
        for (const std::size_t other : residues_by_key_.at(residues_[index].key)) {
            if (other != index) {
                residues_[index].alternate_residues.push_back(other);
            }
        }
    }
}

const std::vector<Residue>& ResidueTable::Residues() const { return residues_; }

std::vector<std::string> ResidueTable::Chains() const {
    std::vector<std::string> chains;
    for (const Residue& residue : residues_) {
        if (std::find(chains.begin(), chains.end(), residue.key.chain) == chains.end()) {
            chains.push_back(residue.key.chain);
        }
    }
    return chains;
}

std::vector<std::size_t> ResidueTable::ResiduesInChain(const std::string& chain) const {
    std::vector<std::size_t> indices;
    for (std::size_t index = 0; index < residues_.size(); ++index) {
        if (residues_[index].key.chain == chain) {
            indices.push_back(index);
        }
    }
    return indices;
}

std::vector<std::size_t> ResidueTable::Find(const ResidueKey& key) const {
    const auto found = residues_by_key_.find(key);
    return found == residues_by_key_.end() ? std::vector<std::size_t>{} : found->second;
}

std::optional<std::size_t> ResidueTable::FindNamed(const ResidueKey& key) const {
    for (const std::size_t index : Find(key)) {
        if (residues_[index].key.name == key.name) {
            return index;
        }
    }
    return std::nullopt;
}

std::vector<std::size_t> ResidueTable::FindAtoms(std::size_t residue_index,
                                                 const std::string& atom_name) const {
    if (residue_index >= residues_.size()) {
        throw std::out_of_range("residue index " + std::to_string(residue_index) +
                                " is out of range for a table of " +
                                std::to_string(residues_.size()) + " residues");
    }
    const std::string wanted = trim(atom_name);
    const std::vector<std::string>& names = atom_names_[residue_index];
    std::vector<std::size_t> indices;
    for (std::size_t i = 0; i < names.size(); ++i) {
        if (names[i] == wanted) {
            indices.push_back(residues_[residue_index].atom_indices[i]);
        }
    }
    return indices;
}

} // namespace vallis::chem::hierarchy
