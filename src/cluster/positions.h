/**
 * @file positions.h
 * @brief Results over the items a comparison kept, rewritten to the caller's positions.
 */

#ifndef VALLIS_CLUSTER_SRC_POSITIONS_H
#define VALLIS_CLUSTER_SRC_POSITIONS_H

#include <cstddef>
#include <vector>

#include "vallis/chem/cluster/types.h"

namespace vallis::chem::cluster::detail {

/**
 * @brief Rewrite labels and members given over the kept items to the caller's positions.
 *
 * A comparison that drops items (descriptor rows with missing values) clusters
 * only the items it kept, numbered 0 to positions.size() - 1. This gives the
 * result back in the caller's numbering: kept item k is position positions[k],
 * and a position no kept item has is noise. Strictly ascending positions keep
 * each cluster's members in ascending order. Nothing is changed when an
 * argument is refused.
 *
 * :param labels: One label per kept item; replaced by num_positions labels,
 *     NOISE_LABEL where no item was kept.
 * :param members: Clusters of kept-item indices; replaced by the same clusters
 *     of positions.
 * :param positions: The caller's position of each kept item.
 * :param num_positions: The number of the caller's positions.
 * :raises std::invalid_argument: When positions.size() != labels.size(), a
 *     position is not below num_positions, the positions are not strictly
 *     ascending, or a member is not below positions.size().
 */
void map_to_positions(std::vector<Label>& labels, Clusters& members,
                      const std::vector<std::size_t>& positions, std::size_t num_positions);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_POSITIONS_H
