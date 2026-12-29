/**
 * @file cluster_metrics.h
 * @brief Shared per-cluster distance statistics used by representative
 *        selection and clustering-quality reporting.
 */

#ifndef VALLIS_CLUSTER_SRC_CLUSTER_METRICS_H
#define VALLIS_CLUSTER_SRC_CLUSTER_METRICS_H

#include <cstddef>
#include <vector>

#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster::detail {

/** @brief Arithmetic mean of a distance list; 0.0 when empty. */
double mean_distance(const std::vector<double>& distances);

/** @brief Maximum of a distance list; 0.0 when empty. */
double max_distance(const std::vector<double>& distances);

/** @brief Median of a distance list (takes by value to sort); 0.0 when empty. */
double median_distance(std::vector<double> distances);

/** @brief Maximum pairwise distance within a cluster; 0.0 for size < 2. */
double cluster_diameter(const Cluster& cluster, const distance::StorageBackend& storage);

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_CLUSTER_METRICS_H
