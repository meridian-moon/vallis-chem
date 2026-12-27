#include "vallis/chem/mmpa/pair_query.h"

#include "vallis/chem/mmpa/error.h"

#include <oechem.h>

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <utility>

namespace vallis::chem::mmpa {

namespace {

/// \brief One SMARTS, compiled once and matched once per distinct SMILES.
///
/// Many pairs share a constant or variable fragment, so the parse and the
/// match are cached by SMILES for the length of one filter call. The keys
/// view strings of the shared pair list, which outlives the matcher.
class SmartsMatcher {
public:
    explicit SmartsMatcher(const std::string& smarts) {
        if (!subsearch_.Init(smarts.c_str())) {
            throw InvalidQueryError("invalid SMARTS: " + smarts);
        }
    }

    bool Matches(const std::string& smiles) {
        const auto [entry, inserted] = matches_.try_emplace(smiles, false);
        if (inserted) {
            // A fragment that does not parse matches nothing, as in oemmpa.
            molecule_.Clear();
            entry->second =
                OEChem::OESmilesToMol(molecule_, smiles) && subsearch_.SingleMatch(molecule_);
        }
        return entry->second;
    }

private:
    OEChem::OESubSearch subsearch_;
    OEChem::OEGraphMol molecule_;
    std::unordered_map<std::string_view, bool> matches_;
};

std::shared_ptr<const std::vector<MatchedPair>> require_pairs(
    std::shared_ptr<const std::vector<MatchedPair>> pairs) {
    if (!pairs) {
        throw std::invalid_argument("PairQuery requires a pair list");
    }
    return pairs;
}

} // namespace

PairQuery::PairQuery(std::shared_ptr<const std::vector<MatchedPair>> pairs)
    : pairs_(require_pairs(std::move(pairs))), indices_(pairs_->size()) {
    std::iota(indices_.begin(), indices_.end(), std::size_t{0});
}

PairQuery::PairQuery(std::shared_ptr<const std::vector<MatchedPair>> pairs,
                     std::vector<std::size_t> indices, std::vector<std::string> delta_properties)
    : pairs_(std::move(pairs)),
      indices_(std::move(indices)),
      delta_properties_(std::move(delta_properties)) {}

PairQuery PairQuery::WithDelta(const std::string& property_name) const {
    return PairQuery(pairs_, indices_, DeltaPropertiesWith(property_name));
}

PairQuery PairQuery::Improves(const std::string& property_name, bool higher_is_better) const {
    return FilterByDelta(property_name, higher_is_better ? 1 : -1);
}

PairQuery PairQuery::Decreases(const std::string& property_name, bool higher_is_better) const {
    return FilterByDelta(property_name, higher_is_better ? -1 : 1);
}

PairQuery PairQuery::Unchanged(const std::string& property_name) const {
    return FilterByDelta(property_name, 0);
}

PairQuery PairQuery::WhereConstantMatches(const std::string& smarts) const {
    return FilterBySmarts(smarts, &MatchedPair::GetConstantSmiles);
}

PairQuery PairQuery::WhereFromMatches(const std::string& smarts) const {
    return FilterBySmarts(smarts, &MatchedPair::GetSourceVariableSmiles);
}

PairQuery PairQuery::WhereToMatches(const std::string& smarts) const {
    return FilterBySmarts(smarts, &MatchedPair::GetTargetVariableSmiles);
}

PairQuery PairQuery::WhereVariablesMatch(const std::optional<std::string>& from_smarts,
                                         const std::optional<std::string>& to_smarts) const {
    PairQuery query = *this;
    if (from_smarts.has_value()) {
        query = query.WhereFromMatches(*from_smarts);
    }
    if (to_smarts.has_value()) {
        query = query.WhereToMatches(*to_smarts);
    }
    return query;
}

std::size_t PairQuery::Size() const { return indices_.size(); }

const MatchedPair& PairQuery::Get(std::size_t index) const { return (*pairs_)[indices_.at(index)]; }

std::vector<MatchedPair> PairQuery::GetPairs() const {
    std::vector<MatchedPair> pairs;
    pairs.reserve(indices_.size());
    for (const std::size_t index : indices_) {
        pairs.push_back((*pairs_)[index]);
    }
    return pairs;
}

const std::vector<std::string>& PairQuery::GetDeltaProperties() const { return delta_properties_; }

PairQuery PairQuery::FilterByDelta(const std::string& property_name, int sign) const {
    std::vector<std::size_t> selected;
    for (const std::size_t index : indices_) {
        // Plain comparisons, as oemmpa's: NaN passes none of the three.
        const double delta = (*pairs_)[index].GetPropertyDelta(property_name);
        if ((sign > 0 && delta > 0.0) || (sign < 0 && delta < 0.0) || (sign == 0 && delta == 0.0)) {
            selected.push_back(index);
        }
    }
    return PairQuery(pairs_, std::move(selected), DeltaPropertiesWith(property_name));
}

PairQuery PairQuery::FilterBySmarts(const std::string& smarts,
                                    const std::string& (MatchedPair::*region)() const) const {
    SmartsMatcher matcher(smarts);
    std::vector<std::size_t> selected;
    for (const std::size_t index : indices_) {
        if (matcher.Matches(((*pairs_)[index].*region)())) {
            selected.push_back(index);
        }
    }
    return PairQuery(pairs_, std::move(selected), delta_properties_);
}

std::vector<std::string> PairQuery::DeltaPropertiesWith(const std::string& property_name) const {
    std::vector<std::string> properties = delta_properties_;
    if (std::find(properties.begin(), properties.end(), property_name) == properties.end()) {
        properties.push_back(property_name);
    }
    return properties;
}

} // namespace vallis::chem::mmpa
