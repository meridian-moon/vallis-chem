#include "vallis/chem/hierarchy/residue_key.h"

namespace vallis::chem::hierarchy {

char normalize_insertion_code(char insertion_code) {
    if (insertion_code == '\0') {
        return ' ';
    }
    // ASCII only: std::toupper would depend on the locale and on negative chars.
    if (insertion_code >= 'a' && insertion_code <= 'z') {
        return static_cast<char>(insertion_code - 'a' + 'A');
    }
    return insertion_code;
}

std::pair<int, int> residue_order(int number, char insertion_code) {
    const char code = normalize_insertion_code(insertion_code);
    if (code == ' ') {
        return {number, 0};
    }
    if (code >= 'A' && code <= 'Z') {
        return {number, 1 + (code - 'A')};
    }
    // Non-letters rank after every letter and keep byte order among themselves. Masking keeps
    // the rank non-negative for a char with the high bit set.
    constexpr int LETTERS = 26;
    return {number, 1 + LETTERS + (static_cast<unsigned char>(code) & 0x7F)};
}

bool SameName(const ResidueKey& a, const ResidueKey& b) {
    return a.name.empty() || b.name.empty() || a.name == b.name;
}

} // namespace vallis::chem::hierarchy

namespace {
std::size_t combine_hash(std::size_t seed, std::size_t value) {
    return seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U));
}
} // namespace

std::size_t std::hash<vallis::chem::hierarchy::ResidueKey>::operator()(
    const vallis::chem::hierarchy::ResidueKey& key) const noexcept {
    std::size_t h = std::hash<std::string>{}(key.chain);
    h = combine_hash(h, std::hash<int>{}(key.number));
    h = combine_hash(h, std::hash<char>{}(
                            vallis::chem::hierarchy::normalize_insertion_code(key.insertion_code)));
    return combine_hash(h, std::hash<std::string>{}(key.component));
}
