#include "vallis/chem/hierarchy/residue_renumbering.h"

#include <algorithm>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace vallis::chem::hierarchy {

namespace {

std::string describe(const ResidueKey& key) {
    std::string text = "residue '" + key.chain + "' " + std::to_string(key.number);
    const char code = normalize_insertion_code(key.insertion_code);
    if (code != ' ') {
        text += code;
    }
    return key.name.empty() ? text : text + " " + key.name;
}

void check_pair(const RenumberedResidue& residue) {
    if (!residue.from.component.empty() || !residue.to.component.empty()) {
        throw std::invalid_argument("a renumbered residue must not have a component: " +
                                    describe(residue.from));
    }
    if (residue.from.chain != residue.to.chain) {
        throw std::invalid_argument("a renumbering must not change the chain: " +
                                    describe(residue.from) + " to " + describe(residue.to));
    }
    if (residue.from.name != residue.to.name) {
        throw std::invalid_argument("a renumbering must not change the residue name: " +
                                    describe(residue.from) + " to " + describe(residue.to));
    }
}

/// The change of number; empty when the insertion code changes too.
std::optional<std::int64_t> shift_of(const RenumberedResidue& residue) {
    if (normalize_insertion_code(residue.from.insertion_code) !=
        normalize_insertion_code(residue.to.insertion_code)) {
        return std::nullopt;
    }
    return std::int64_t{residue.to.number} - residue.from.number;
}

ResidueKey without_component(ResidueKey key) {
    key.component.clear();
    return key;
}

/// The asked key at the number and insertion code of another.
ResidueKey moved_to(ResidueKey asked, const ResidueKey& position) {
    asked.number = position.number;
    asked.insertion_code = position.insertion_code;
    return asked;
}

} // namespace

ResidueRenumbering::ResidueRenumbering(std::vector<RenumberedResidue> residues)
    : residues_(std::move(residues)) {
    for (const RenumberedResidue& residue : residues_) {
        check_pair(residue);
        std::vector<ResidueKey>& same_position = new_keys_[residue.from];
        // A pair keeps its name, so the new keys tell the names of the old ones.
        if (std::any_of(same_position.begin(), same_position.end(),
                        [&](const ResidueKey& other) { return other.name == residue.from.name; })) {
            throw std::invalid_argument("a renumbering lists " + describe(residue.from) + " twice");
        }
        same_position.push_back(residue.to);
        taken_.insert(residue.to);
        if (!(residue.from == residue.to)) {
            changed_chains_.insert(residue.from.chain);
        }
        if (residue.polymer) {
            const std::optional<std::int64_t> shift = shift_of(residue);
            const auto [place, added] = shifts_.try_emplace(residue.from, shift);
            if (!added && place->second != shift) {
                place->second.reset();
            }
        }
    }
}

const std::vector<RenumberedResidue>& ResidueRenumbering::Residues() const { return residues_; }

bool ResidueRenumbering::ChangesAnything() const { return !changed_chains_.empty(); }

std::optional<ResidueKey> ResidueRenumbering::Find(const ResidueKey& key) const {
    const auto found = new_keys_.find(without_component(key));
    if (found == new_keys_.end()) {
        return std::nullopt;
    }
    const std::vector<ResidueKey>& candidates = found->second;
    const ResidueKey& first = candidates.front();
    if (candidates.size() == 1) {
        return moved_to(key, first);
    }
    if (key.name.empty()) {
        const bool together = std::all_of(candidates.begin(), candidates.end(),
                                          [&](const ResidueKey& other) { return other == first; });
        return together ? std::optional(moved_to(key, first)) : std::nullopt;
    }
    const auto named =
        std::find_if(candidates.begin(), candidates.end(),
                     [&](const ResidueKey& candidate) { return candidate.name == key.name; });
    return named == candidates.end() ? std::nullopt : std::optional(moved_to(key, *named));
}

std::optional<ResidueKey> ResidueRenumbering::Place(const ResidueKey& key) const {
    if (std::optional<ResidueKey> found = Find(key)) {
        return found;
    }
    if (changed_chains_.count(key.chain) == 0) {
        return key;
    }
    ResidueKey position = without_component(key);
    if (new_keys_.count(position) != 0) {
        return std::nullopt;
    }

    const auto after = shifts_.lower_bound(position);
    const bool has_after = after != shifts_.end() && after->first.chain == key.chain;
    const bool has_before = after != shifts_.begin() && std::prev(after)->first.chain == key.chain;
    if (!has_before && !has_after) {
        return std::nullopt;
    }
    const std::optional<std::int64_t> shift = has_after ? after->second : std::prev(after)->second;
    if (!shift || (has_before && std::prev(after)->second != shift)) {
        return std::nullopt;
    }

    const std::int64_t number = key.number + *shift;
    if (number < std::numeric_limits<int>::min() || number > std::numeric_limits<int>::max()) {
        return std::nullopt;
    }
    position.number = static_cast<int>(number);
    if (taken_.count(position) != 0) {
        return std::nullopt;
    }
    return moved_to(key, position);
}

} // namespace vallis::chem::hierarchy
