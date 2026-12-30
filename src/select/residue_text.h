/**
 * @file residue_text.h
 * @brief Text fields of a residue as the selection code compares them.
 */

#ifndef VALLIS_SELECT_RESIDUE_TEXT_H
#define VALLIS_SELECT_RESIDUE_TEXT_H

#include <string>

#include <oechem.h>

namespace vallis::chem::select::detail {

/// Remove the spaces and tabs around a text.
inline std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

/**
 * @brief The chain ID of a residue: OEChem's extended one, trimmed.
 *
 * GetChainID() gives only its first character, so it cannot tell chain "A" from
 * chain "A-2".
 *
 * @return The ID, empty when it is blank.
 */
inline std::string chain_id_of(const OEChem::OEResidue& residue) {
    return trim(residue.GetExtChainID());
}

} // namespace vallis::chem::select::detail

#endif // VALLIS_SELECT_RESIDUE_TEXT_H
