/**
 * @file bitbirch.h
 * @brief BitBirch clustering over dense binary fingerprint batches.
 */

#ifndef VALLIS_CLUSTER_BITBIRCH_H
#define VALLIS_CLUSTER_BITBIRCH_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "vallis/chem/cluster/types.h"
#include "vallis/chem/fingerprint/batch.h"

namespace vallis::chem::cluster {

/**
 * @brief Merge criterion used when inserting BitBirch subclusters.
 */
enum class BitBirchMergeCriterion { RADIUS, DIAMETER, TOLERANCE, TOLERANCE_TOUGH };

/**
 * @brief Execution mode for BitBirch.
 *
 * `STRICT_PARITY` (default) preserves exact Python BitBirch reference behavior.
 * `FAST` partitions the input, fits chunk trees in parallel, and merges their
 * leaf summaries in a single sequential reclustering pass. `FAST` output is a
 * deterministic function of the clustering inputs and is independent of
 * `num_threads`; it may differ from `STRICT_PARITY` cluster shapes but is
 * quality-equivalent. For inputs at or below the internal chunk target, `FAST`
 * is byte-identical to `STRICT_PARITY`. Implemented for `bitbirch` and
 * `bitbirch_recluster`; `bitbirch_refine` always runs `STRICT_PARITY`, which
 * governs its fit -- see `bitbirch_refine` for how its output can differ from
 * the reference.
 */
enum class BitBirchMode { STRICT_PARITY, FAST };

/**
 * @brief Options for one-pass BitBirch clustering.
 */
struct BitBirchOptions {
    double threshold = 0.65;
    std::size_t branching_factor = 50;
    BitBirchMergeCriterion merge_criterion = BitBirchMergeCriterion::DIAMETER;
    double tolerance = 0.05;
    bool singly = true;
    BitBirchMode mode = BitBirchMode::STRICT_PARITY;
    std::size_t num_threads = 0;
};

/**
 * @brief Options for two-stage BitBirch reclustering.
 */
struct BitBirchReclusteringOptions {
    double initial_threshold = 0.65;
    double second_threshold = 0.7;
    double second_tolerance = 0.0;
    std::size_t branching_factor = 50;
    BitBirchMode mode = BitBirchMode::STRICT_PARITY;
    std::size_t num_threads = 0;
};

/**
 * @brief Options for refinement passes over a BitBirch fit.
 */
struct BitBirchRefinementOptions {
    BitBirchOptions fit_options;
    bool redistribute_largest_cluster = false;
    std::size_t reassign_top_clusters = 0;
    std::size_t num_threads = 0;
};

/**
 * @brief BitBirch clustering result with labels, clusters, and centroid fingerprints.
 */
class BitBirchResult : public Result {
public:
    BitBirchResult() = default;
    BitBirchResult(std::vector<Label> labels, Clusters members, fingerprint::Batch centroids,
                   std::vector<std::size_t> cluster_sizes)
        : Result(std::move(labels), std::move(members)),
          centroids_(std::move(centroids)),
          cluster_sizes_(std::move(cluster_sizes)) {}

    /** @brief Centroid fingerprints, one per cluster. */
    const fingerprint::Batch& Centroids() const { return centroids_; }
    /** @brief Member count per cluster. */
    const std::vector<std::size_t>& ClusterSizes() const { return cluster_sizes_; }

    std::string Method() const override { return "bitbirch"; }

private:
    fingerprint::Batch centroids_;
    std::vector<std::size_t> cluster_sizes_;
};

/**
 * @brief Cluster dense binary fingerprints with BitBirch.
 *
 * :param fingerprints: Dense binary fingerprint batch.
 * :param options: BitBirch clustering options.
 * :returns: Labels, clusters, centroids, and cluster sizes.
 * :raises std::invalid_argument: If options or fingerprints are invalid.
 */
BitBirchResult bitbirch(const fingerprint::Batch& fingerprints,
                        const BitBirchOptions& options = BitBirchOptions());

/**
 * @brief Cluster dense binary fingerprints with two-stage BitBirch reclustering.
 *
 * :param fingerprints: Dense binary fingerprint batch.
 * :param options: Reclustering options.
 * :returns: Labels, clusters, centroids, and cluster sizes.
 * :raises std::invalid_argument: If options or fingerprints are invalid.
 */
BitBirchResult bitbirch_recluster(
    const fingerprint::Batch& fingerprints,
    const BitBirchReclusteringOptions& options = BitBirchReclusteringOptions());

/**
 * @brief Fit BitBirch and apply requested refinement passes.
 *
 * Two passes can leave a leaf subcluster with no members: prune, and
 * reassignment when a selected centroid wins none. Such a subcluster is
 * dropped rather than reported. Both are deliberate divergences from the
 * Python reference, which reports the pruned one as an empty cluster. On
 * reassignment the reference writes the centroids that won members into the
 * first selected subclusters in order and leaves the rest untouched, so with
 * s starved centroids its last s selected subclusters keep members it has
 * already placed in another cluster, unless they were empty to begin with.
 * Member lists are ordered by member count, largest first, so a dropped one
 * is trailing and no label is renumbered.
 *
 * :param fingerprints: Dense binary fingerprint batch.
 * :param options: Refinement options.
 * :returns: Labels, clusters, centroids, and cluster sizes, every cluster
 *     holding at least one member.
 * :raises std::invalid_argument: If options or fingerprints are invalid.
 */
BitBirchResult bitbirch_refine(
    const fingerprint::Batch& fingerprints,
    const BitBirchRefinementOptions& options = BitBirchRefinementOptions());

} // namespace vallis::chem::cluster

#endif // VALLIS_CLUSTER_BITBIRCH_H
