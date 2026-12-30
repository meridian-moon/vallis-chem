/**
 * @file distance_access.h
 * @brief Internal helpers for dense precomputed distance access.
 */

#ifndef VALLIS_CLUSTER_SRC_DISTANCE_ACCESS_H
#define VALLIS_CLUSTER_SRC_DISTANCE_ACCESS_H

#include <cassert>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_set>

#include "vallis/chem/cluster/types.h"
#include "vallis/chem/distance/condensed_index.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::cluster::detail {

// The offset of pair (i, j), in either order, in the condensed matrix of n
// items. n is a storage's sample count, which the storage's constructor
// checked, so the offset is formed by the unchecked helper.
inline std::size_t condensed_index(std::size_t n, std::size_t i, std::size_t j) {
    if (i == j) {
        throw std::invalid_argument("condensed_index requires distinct indices");
    }
    return distance::detail::pair_to_condensed_unchecked(i, j, n);
}

// d(i, j) from the condensed matrix of n items, 0 on the diagonal. The matrix
// paths call it once per pair, so it has no check of its own, for the reason
// above, and it forms the offset by fewer steps than
// pair_to_condensed_unchecked, which must hold for every n whose pair count
// fits size_t. Here the matrix is in memory, 8 bytes per pair, so twice the
// pair count fits too, and the product below is never more than that.
inline double dense_distance(const double* data, std::size_t n, std::size_t i, std::size_t j) {
    assert(i < n && j < n);
    if (i == j) {
        return 0.0;
    }
    const std::size_t lo = i < j ? i : j;
    const std::size_t hi = i < j ? j : i;
    return data[lo * (2 * n - lo - 1) / 2 + (hi - lo - 1)];
}

/**
 * @brief Refuse a cluster whose members cannot name items in the storage.
 *
 * Shared so that every path which reads storage for a caller-supplied cluster
 * runs it *before* its first ``storage.Get``. A bad member index otherwise
 * trips the backend's own range check first, which reports a storage class
 * rather than the cluster the caller has to fix. A path that returns without
 * reading storage skips it -- ``select_representatives`` with ``k == 0``
 * answers an unusable cluster with an empty result rather than a diagnosis.
 *
 * The messages name the cluster, not the operation that happens to be running:
 * ``rank_representatives`` and ``cluster_report`` are both callers.
 *
 * :param cluster: Member indices to validate.
 * :param num_samples: Number of samples the storage holds.
 * :raises std::invalid_argument: If the cluster is empty or repeats a member.
 * :raises std::out_of_range: If a member is at or beyond num_samples.
 */
inline void validate_cluster_members(const Cluster& cluster, const std::size_t num_samples) {
    if (cluster.empty()) {
        throw std::invalid_argument("Cluster must contain at least one member");
    }

    std::unordered_set<std::size_t> seen;
    seen.reserve(cluster.size());
    for (const std::size_t member : cluster) {
        if (member >= num_samples) {
            throw std::out_of_range("Cluster member index is outside the storage range");
        }
        if (!seen.insert(member).second) {
            throw std::invalid_argument("Cluster members must be unique");
        }
    }
}

inline void validate_complete_distance_storage(const distance::StorageBackend& storage,
                                               const std::string& algorithm_name) {
    if (dynamic_cast<const distance::SparseStorage*>(&storage) != nullptr) {
        throw std::invalid_argument(algorithm_name +
                                    " requires complete pairwise distances; "
                                    "SparseStorage is not supported");
    }
    if (storage.NumPairs() > 0 && storage.Data() == nullptr) {
        throw std::invalid_argument(algorithm_name +
                                    " requires contiguous dense or memory-mapped storage");
    }
}

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_DISTANCE_ACCESS_H
