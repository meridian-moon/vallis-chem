/**
 * @file types.h
 * @brief Shared clustering result types.
 */

#ifndef VALLIS_CLUSTER_TYPES_H
#define VALLIS_CLUSTER_TYPES_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::cluster {

using Cluster = std::vector<std::size_t>;
using Clusters = std::vector<Cluster>;
using Label = int;

constexpr Label NOISE_LABEL = -1;

/**
 * @brief Shared clustering result with integer labels and grouped members.
 *
 * Labels use -1 for noise. Non-negative labels identify clusters. Results are
 * immutable: construct with labels and members, then read via const getters.
 */
class Result {
public:
    Result() = default;
    Result(std::vector<Label> labels, Clusters members)
        : labels_(std::move(labels)), members_(std::move(members)) {}
    virtual ~Result() = default;

    /** @brief Per-item labels; -1 marks noise. */
    const std::vector<Label>& Labels() const { return labels_; }
    /** @brief Cluster member-index lists. */
    const Clusters& Members() const { return members_; }
    /** @brief Number of clusters. */
    std::size_t NumClusters() const { return members_.size(); }
    /** @brief Number of items (length of the labels vector). */
    std::size_t NumSamples() const { return labels_.size(); }

    /** @brief Clustering method name (e.g. "butina"); empty for the base. */
    virtual std::string Method() const { return ""; }

protected:
    std::vector<Label> labels_;
    Clusters members_;
};

/**
 * @brief Convert cluster labels into cluster member lists.
 *
 * :param labels: Per-item labels, where negative values are ignored as noise.
 * :returns: Clusters ordered by non-negative label, preserving item order.
 */
Clusters labels_to_clusters(const std::vector<Label>& labels);

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_TYPES_H
