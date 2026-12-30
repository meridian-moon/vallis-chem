/// \file residue_key.h
/// \brief The key that identifies a residue, and the order of residues in a chain.
#pragma once

#include <cstddef>
#include <functional>
#include <string>
#include <tuple>
#include <utility>

namespace vallis::chem::hierarchy {

/// \brief Upper-case a letter insertion code and read ``'\0'`` as blank; other characters are kept.
///
/// Keys compare, order and hash on the normalised code, so ``10a`` and ``10A`` are one residue
/// whichever way a key was built or edited.
char normalize_insertion_code(char insertion_code);

/// \brief Sort key for a residue within a chain: 52 < 52A < 52B < 53.
///
/// The rank of the insertion code is 0 for blank, 1-26 for a letter in either case, and
/// ``27 + (c & 0x7F)`` for any other character, so it lies in [0, 154].
std::pair<int, int> residue_order(int number, char insertion_code);

/// \brief Identifies a residue by chain, number and insertion code.
///
/// The residue name is carried for validation and display only; it is not part
/// of equality, ordering or hashing because index keys do not include it.
struct ResidueKey {
    std::string chain;         ///< Chain identifier.
    int number = 0;            ///< Residue number.
    char insertion_code = ' '; ///< Insertion code; a space when there is none.
    std::string name;          ///< Residue name; empty when unknown.
    std::string component;     ///< Component tag for multi-component molecules.

    bool operator==(const ResidueKey& other) const {
        return chain == other.chain && number == other.number &&
               normalize_insertion_code(insertion_code) ==
                   normalize_insertion_code(other.insertion_code) &&
               component == other.component;
    }
    bool operator<(const ResidueKey& other) const {
        // Rank the code as residue_order does, so a key sorts where a range walk expects it;
        // the code bytes break the tie between two codes that share a rank.
        const auto order = residue_order(number, insertion_code);
        const auto other_order = residue_order(other.number, other.insertion_code);
        const char code = normalize_insertion_code(insertion_code);
        const char other_code = normalize_insertion_code(other.insertion_code);
        return std::tie(component, chain, order, code) <
               std::tie(other.component, other.chain, other_order, other_code);
    }
};

/// \brief True when the names agree, or when either one is empty (unknown).
bool SameName(const ResidueKey& a, const ResidueKey& b);

} // namespace vallis::chem::hierarchy

template <>
struct std::hash<vallis::chem::hierarchy::ResidueKey> {
    std::size_t operator()(const vallis::chem::hierarchy::ResidueKey& key) const noexcept;
};
