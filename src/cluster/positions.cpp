/**
 * @file positions.cpp
 * @brief Results over the items a comparison kept, rewritten to the caller's positions.
 */

#include "positions.h"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::cluster::detail {

void map_to_positions(std::vector<Label>& labels, Clusters& members,
                      const std::vector<std::size_t>& positions, std::size_t num_positions) {
    if (positions.size() != labels.size()) {
        throw std::invalid_argument("map_to_positions has " + std::to_string(positions.size()) +
                                    " positions for " + std::to_string(labels.size()) + " labels");
    }
    for (std::size_t k = 0; k < positions.size(); ++k) {
        if (positions[k] >= num_positions) {
            throw std::invalid_argument(
                "map_to_positions position " + std::to_string(positions[k]) +
                " is not below the position count " + std::to_string(num_positions));
        }
        if (k > 0 && positions[k] <= positions[k - 1]) {
            throw std::invalid_argument("map_to_positions positions must be strictly ascending; " +
                                        std::to_string(positions[k]) + " follows " +
                                        std::to_string(positions[k - 1]));
        }
    }
    for (std::size_t c = 0; c < members.size(); ++c) {
        for (const std::size_t member : members[c]) {
            if (member >= positions.size()) {
                throw std::invalid_argument("map_to_positions cluster " + std::to_string(c) +
                                            " names item " + std::to_string(member) + " of " +
                                            std::to_string(positions.size()) + " kept items");
            }
        }
    }

    // Built aside and swapped in, so that a failed allocation leaves the
    // caller's result as it was.
    std::vector<Label> mapped_labels(num_positions, NOISE_LABEL);
    for (std::size_t k = 0; k < positions.size(); ++k) {
        mapped_labels[positions[k]] = labels[k];
    }
    Clusters mapped_members(members.size());
    for (std::size_t c = 0; c < members.size(); ++c) {
        mapped_members[c].reserve(members[c].size());
        for (const std::size_t member : members[c]) {
            mapped_members[c].push_back(positions[member]);
        }
    }
    labels.swap(mapped_labels);
    members.swap(mapped_members);
}

} // namespace vallis::chem::cluster::detail
