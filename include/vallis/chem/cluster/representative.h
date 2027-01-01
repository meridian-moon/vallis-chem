/**
 * @file representative.h
 * @brief Representative member selection and ranking for clusters.
 */

#ifndef VALLIS_CLUSTER_REPRESENTATIVE_H
#define VALLIS_CLUSTER_REPRESENTATIVE_H

#include <cstddef>
#include <string>
#include <vector>

#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster {

/**
 * @brief Algorithms for scoring cluster-member representatives.
 */
enum class RepresentativeMethod {
    MEDOID,               ///< Minimize mean in-cluster distance.
    MINIMAX,              ///< Minimize maximum in-cluster distance.
    HIGHEST_NEIGHBORHOOD, ///< Maximize threshold-neighbor fraction.
    WEIGHTED_MEDOID       ///< Combine centrality with penalty and priority metadata.
};

/**
 * @brief Strategy for selecting k representatives from a ranked cluster.
 */
enum class RepresentativeSelection {
    SCORE,    ///< Return the top k representatives by score.
    DIVERSITY ///< Greedily spread representatives across the cluster.
};

/**
 * @brief Weights for weighted-medoid scoring.
 */
struct RepresentativeWeights {
    double alpha = 1.0;
    double beta = 1.0;
    double gamma = 1.0;
};

/**
 * @brief Quality metrics for one representative member.
 */
struct RepresentativeMetrics {
    double mean_distance_to_cluster = 0.0;
    double max_distance_to_cluster = 0.0;
    double median_distance_to_cluster = 0.0;
    double neighbor_fraction_at_threshold = 0.0;
    double nearest_external_distance = 0.0;
    double cluster_radius = 0.0;
    double cluster_diameter = 0.0;
    double silhouette_like_score = 0.0;
    double scaffold_purity = 0.0;
    std::size_t representative_rank = 0;
};

/**
 * @brief A scored representative member and its quality metrics.
 */
struct Representative {
    std::size_t member = 0;
    double score = 0.0;
    RepresentativeMetrics metrics;
};

/**
 * @brief Options for ranking and selecting representative members.
 */
struct RepresentativeOptions {
    RepresentativeMethod method = RepresentativeMethod::MEDOID;
    RepresentativeSelection selection = RepresentativeSelection::SCORE;
    double neighbor_threshold = -1.0;
    RepresentativeWeights weights;
    std::vector<double> liability_penalties;
    std::vector<double> priority_scores;
    std::vector<std::string> scaffold_labels;
};

/**
 * @brief Rank every member of a cluster as a possible representative.
 *
 * :param cluster: Cluster member indices.
 * :param storage: Pairwise distance storage used for scoring and metrics.
 * :param options: Representative scoring options.
 * :returns: Representatives ordered from best to worst under the selected method.
 * :raises std::invalid_argument: If inputs are invalid or sparse distances are incomplete.
 * :raises std::out_of_range: If a cluster member is outside the storage range.
 */
std::vector<Representative> rank_representatives(
    const Cluster& cluster, const distance::StorageBackend& storage,
    const RepresentativeOptions& options = RepresentativeOptions());

/**
 * @brief Select up to k representatives from a cluster.
 *
 * :param cluster: Cluster member indices.
 * :param storage: Pairwise distance storage used for scoring and metrics.
 * :param k: Maximum number of representatives to return.
 * :param options: Representative scoring and selection options.
 * :returns: Selected representatives in selection order.
 */
std::vector<Representative> select_representatives(
    const Cluster& cluster, const distance::StorageBackend& storage, std::size_t k,
    const RepresentativeOptions& options = RepresentativeOptions());

/**
 * @brief Select the best representative member index from a cluster.
 *
 * :param cluster: Cluster member indices.
 * :param storage: Pairwise distance storage used for scoring.
 * :param options: Representative scoring options.
 * :returns: Member index selected as the cluster representative.
 */
std::size_t representative(const Cluster& cluster, const distance::StorageBackend& storage,
                           const RepresentativeOptions& options = RepresentativeOptions());

/**
 * @brief Select the best representative member index with a scoring method.
 *
 * :param cluster: Cluster member indices.
 * :param storage: Pairwise distance storage used for scoring.
 * :param method: Representative scoring method.
 * :returns: Member index selected as the cluster representative.
 */
std::size_t representative(const Cluster& cluster, const distance::StorageBackend& storage,
                           RepresentativeMethod method);

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_REPRESENTATIVE_H
