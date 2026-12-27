#ifndef VALLIS_MMPA_SMARTS_MATCHER_H
#define VALLIS_MMPA_SMARTS_MATCHER_H

#include "vallis/chem/mmpa/error.h"

#include <oechem.h>

#include <string>
#include <string_view>
#include <unordered_map>

namespace vallis::chem::mmpa::detail {

/// \brief One SMARTS, compiled once and matched once per distinct SMILES.
///
/// Pair queries and rule-environment selection filter fragment SMILES that
/// repeat across many rows, so the parse and the match are cached by SMILES
/// for the length of one filter call. The keys view strings of the caller's
/// rows, which must outlive the matcher.
class SmartsMatcher {
public:
    /// \throws InvalidQueryError ``invalid SMARTS: <smarts>``, oemmpa's message,
    ///     when the SMARTS does not parse.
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

} // namespace vallis::chem::mmpa::detail

#endif // VALLIS_MMPA_SMARTS_MATCHER_H
