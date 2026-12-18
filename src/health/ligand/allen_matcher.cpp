#include "ligand/allen_matcher.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace vallis::chem::health::ligand {

namespace {

bool is_eligible(const WorkingCopy& copy, const OEChem::OEBondBase* bond) {
    const OEChem::OEAtomBase* begin = bond->GetBgn();
    const OEChem::OEAtomBase* end = bond->GetEnd();
    if (!copy.IsSmallMoleculeAtom(begin) && !copy.IsSmallMoleculeAtom(end)) {
        return false;
    }
    for (const OEChem::OEAtomBase* atom : {begin, end}) {
        if (atom->IsHydrogen() || atom->IsMetal() || copy.IsDuplicateName(atom)) {
            return false;
        }
    }
    return true;
}

} // namespace

std::vector<const data::AllenRow*> first_matching_rows(
    const OEChem::OEMolBase& mol, const std::vector<const OEChem::OEBondBase*>& bonds,
    data::RowSpan<data::AllenRow> rows) {
    // Compile every row first: a broken row must fail every call, not only
    // the calls that happen to reach it.
    std::vector<OEChem::OESubSearch> searches(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const data::AllenRow& row = rows.begin()[i];
        if (!searches[i].Init(row.smarts)) {
            throw std::logic_error("Allen row " + std::to_string(row.row) +
                                   " has an invalid SMARTS: " + row.smarts);
        }
        // The default limit of 1024 matches would leave bonds of large
        // molecules unmatched without any error.
        searches[i].SetMaxMatches(0);
    }

    std::vector<const data::AllenRow*> found(bonds.size(), nullptr);
    std::unordered_map<const OEChem::OEBondBase*, std::size_t> pending;
    for (std::size_t i = 0; i < bonds.size(); ++i) {
        pending.emplace(bonds[i], i);
    }
    for (std::size_t i = 0; i < rows.size() && !pending.empty(); ++i) {
        for (OESystem::OEIter<OEChem::OEMatchBase> match = searches[i].Match(mol); match; ++match) {
            const OEChem::OEAtomBase* first = nullptr;
            const OEChem::OEAtomBase* second = nullptr;
            for (OESystem::OEIter<OEChem::OEMatchPair<OEChem::OEAtomBase>> pair = match->GetAtoms();
                 pair; ++pair) {
                if (pair->pattern->GetMapIdx() == 1) {
                    first = pair->target;
                } else if (pair->pattern->GetMapIdx() == 2) {
                    second = pair->target;
                }
            }
            if (first == nullptr || second == nullptr) {
                continue;
            }
            const auto entry = pending.find(first->GetBond(second));
            if (entry != pending.end()) {
                found[entry->second] = &rows.begin()[i];
                pending.erase(entry);
            }
        }
    }
    return found;
}

std::vector<BondMatch> match_allen_rows(const WorkingCopy& copy,
                                        data::RowSpan<data::AllenRow> rows) {
    std::vector<const OEChem::OEBondBase*> copy_bonds;
    std::vector<BondMatch> matches;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = copy.GetMolecule().GetBonds(); bond; ++bond) {
        const OEChem::OEBondBase* original = copy.GetOriginalBond(bond);
        if (is_eligible(copy, original)) {
            copy_bonds.push_back(bond);
            matches.push_back({original, nullptr});
        }
    }
    const auto found = first_matching_rows(copy.GetMolecule(), copy_bonds, rows);
    for (std::size_t i = 0; i < matches.size(); ++i) {
        matches[i].row = found[i];
    }
    std::sort(matches.begin(), matches.end(), [](const BondMatch& a, const BondMatch& b) {
        return a.bond->GetIdx() < b.bond->GetIdx();
    });
    return matches;
}

} // namespace vallis::chem::health::ligand
