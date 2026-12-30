#include "vallis/chem/hierarchy/select_residues.h"

#include <algorithm>
#include <string>

namespace vallis::chem::hierarchy {

select::Selector selector_of(const ResidueKey& key) {
    // An empty field of a selector is a wildcard.
    const auto blank_as_space = [](const std::string& text) {
        return text.find_first_not_of(' ') == std::string::npos ? " " : text;
    };
    return {blank_as_space(key.name), key.number, blank_as_space(key.chain),
            std::string(1, normalize_insertion_code(key.insertion_code))};
}

std::vector<std::size_t> select_residues(const ResidueTable& table,
                                         const select::Selector& selector) {
    return select_residues(table, std::set<select::Selector>{selector});
}

std::vector<std::size_t> select_residues(const ResidueTable& table,
                                         const std::set<select::Selector>& selectors) {
    std::vector<select::Selector> wanted(selectors.begin(), selectors.end());
    for (select::Selector& selector : wanted) {
        // A longer code, which only a selector can hold, matches no residue as it is.
        if (selector.insert_code.size() == 1) {
            selector.insert_code[0] = normalize_insertion_code(selector.insert_code[0]);
        }
    }

    std::vector<std::size_t> indices;
    const std::vector<Residue>& residues = table.Residues();
    for (std::size_t index = 0; index < residues.size(); ++index) {
        const select::Selector residue = selector_of(residues[index].key);
        if (std::any_of(wanted.begin(), wanted.end(), [&](const select::Selector& selector) {
                return selector.Matches(residue);
            })) {
            indices.push_back(index);
        }
    }
    return indices;
}

} // namespace vallis::chem::hierarchy
