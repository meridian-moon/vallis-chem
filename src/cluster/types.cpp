/**
 * @file types.cpp
 * @brief Shared clustering result helpers.
 */

#include "vallis/chem/cluster/types.h"

namespace vallis::chem::cluster {

Clusters labels_to_clusters(const std::vector<Label>& labels) {
    Label max_label = NOISE_LABEL;
    for (const Label label : labels) {
        if (label > max_label) {
            max_label = label;
        }
    }
    if (max_label < 0) {
        return Clusters{};
    }

    const std::size_t cluster_count = static_cast<std::size_t>(max_label) + 1;
    Clusters clusters(cluster_count);
    for (std::size_t index = 0; index < labels.size(); ++index) {
        const Label label = labels[index];
        if (label >= 0) {
            clusters[static_cast<std::size_t>(label)].push_back(index);
        }
    }

    return clusters;
}

} // namespace vallis::chem::cluster
