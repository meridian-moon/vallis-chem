/**
 * @file consensus.cpp
 * @brief Co-association consensus over an ensemble of partitions.
 */
#include "vallis/chem/cluster/consensus.h"

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "../detail/interruption.h"
#include "../detail/thread_pool.h"
#include "vallis/chem/distance/condensed_index.h"

namespace vallis::chem::cluster {

namespace {

const double* contiguous_data(const distance::StorageBackend& matrix, const char* function_name) {
    const double* data = matrix.Data();
    if (data == nullptr) {
        throw std::invalid_argument(std::string(function_name) +
                                    " requires contiguous storage; a "
                                    "SparseStorage matrix holds only the pairs below its cutoff");
    }
    return data;
}

/// Offsets must describe a partition of `positions`, and every member must be
/// a non-empty set of in-range, distinct positions. Checked before anything
/// is written, so a malformed call cannot read out of bounds.
void check_members(std::size_t num_items, const std::vector<std::size_t>& offsets,
                   const std::vector<std::size_t>& positions, const std::vector<int>& labels) {
    if (offsets.size() < 2) {
        throw std::invalid_argument("coassociation_distances requires at least one member");
    }
    if (offsets.front() != 0) {
        throw std::invalid_argument("coassociation_distances: offsets must start at 0");
    }
    if (positions.size() != labels.size()) {
        throw std::invalid_argument(
            "coassociation_distances: positions and labels differ in length (" +
            std::to_string(positions.size()) + " and " + std::to_string(labels.size()) + ")");
    }
    // The whole offset structure is checked before any span is indexed: a
    // later decreasing entry must not be discovered only after an earlier
    // span has already read past the end of `positions`.
    for (std::size_t member = 0; member + 1 < offsets.size(); ++member) {
        if (offsets[member + 1] < offsets[member]) {
            throw std::invalid_argument("coassociation_distances: offsets must not decrease");
        }
        if (offsets[member + 1] > positions.size()) {
            throw std::invalid_argument("coassociation_distances: offset " +
                                        std::to_string(offsets[member + 1]) + " exceeds the " +
                                        std::to_string(positions.size()) + " positions given");
        }
    }
    if (offsets.back() != positions.size()) {
        throw std::invalid_argument("coassociation_distances: offsets end at " +
                                    std::to_string(offsets.back()) + " but " +
                                    std::to_string(positions.size()) + " positions were given");
    }
    std::unordered_set<std::size_t> seen;
    for (std::size_t member = 0; member + 1 < offsets.size(); ++member) {
        const std::size_t begin = offsets[member];
        const std::size_t end = offsets[member + 1];
        if (end == begin) {
            throw std::invalid_argument("coassociation_distances: member " +
                                        std::to_string(member) + " observes no item");
        }
        seen.clear();
        seen.reserve(end - begin);
        for (std::size_t slot = begin; slot < end; ++slot) {
            const std::size_t position = positions[slot];
            if (position >= num_items) {
                throw std::invalid_argument("coassociation_distances: member " +
                                            std::to_string(member) + " names position " +
                                            std::to_string(position) + ", out of range for " +
                                            std::to_string(num_items) + " items");
            }
            if (!seen.insert(position).second) {
                throw std::invalid_argument("coassociation_distances: member " +
                                            std::to_string(member) + " names position " +
                                            std::to_string(position) + " more than once");
            }
        }
    }
}

} // namespace

ConsensusMatrixSummary coassociation_distances(std::size_t num_items,
                                               const std::vector<std::size_t>& offsets,
                                               const std::vector<std::size_t>& positions,
                                               const std::vector<int>& labels,
                                               distance::StorageBackend& destination,
                                               const ConsensusOptions& options) {
    if (num_items < 2) {
        throw std::invalid_argument("coassociation_distances requires at least 2 items");
    }
    if (destination.NumSamples() != num_items) {
        throw std::invalid_argument("coassociation_distances: destination holds " +
                                    std::to_string(destination.NumSamples()) + " items but " +
                                    std::to_string(num_items) + " were given");
    }
    double* data = destination.Data();
    if (data == nullptr) {
        throw std::invalid_argument(
            "coassociation_distances requires a contiguous destination; a "
            "SparseStorage destination would drop pairs above its cutoff");
    }
    check_members(num_items, offsets, positions, labels);
    if (options.chunk_size == 0) {
        throw std::invalid_argument("coassociation_distances: chunk_size must be positive");
    }

    const std::size_t num_members = offsets.size() - 1;
    // The destination's constructor validated num_items, so every per-pair
    // offset below is taken unchecked.
    const std::size_t num_pairs = distance::detail::condensed_pair_count_unchecked(num_items);
    // MMapStorage reuses a file of the right size without clearing it, so the
    // counts must start from a known zero rather than from whatever a prior
    // run left on disk.
    std::fill(data, data + num_pairs, 0.0);

    const std::size_t words = (num_members + 63) / 64;
    std::vector<uint64_t> masks(num_items * words, 0u);

    const std::size_t num_threads = chem::detail::resolve_worker_count(options.num_threads, 0);
    std::vector<std::pair<int, std::size_t>> grouped;
    std::vector<std::size_t> cluster_end;

    for (std::size_t member = 0; member < num_members; ++member) {
        const std::size_t begin = offsets[member];
        const std::size_t end = offsets[member + 1];
        const std::size_t word = member / 64;
        const uint64_t bit = uint64_t{1} << (member % 64);

        grouped.clear();
        grouped.reserve(end - begin);
        for (std::size_t slot = begin; slot < end; ++slot) {
            masks[positions[slot] * words + word] |= bit;
            if (labels[slot] >= 0) {
                grouped.emplace_back(labels[slot], positions[slot]);
            }
        }
        if (grouped.size() < 2) {
            continue; // nothing in this member can share a cluster
        }
        std::sort(grouped.begin(), grouped.end());

        // The unit of work is one row of one cluster, not a whole cluster:
        // a member of a few large clusters is the common case, and chunking
        // by cluster would leave all of its quadratic work on one worker.
        // Row `a` owns the pairs (a, b) for b after it in the same cluster,
        // so rows still write distinct slots.
        cluster_end.assign(grouped.size(), 0);
        std::size_t run_start = 0;
        for (std::size_t index = 1; index <= grouped.size(); ++index) {
            if (index == grouped.size() || grouped[index].first != grouped[run_start].first) {
                for (std::size_t slot = run_start; slot < index; ++slot) {
                    cluster_end[slot] = index;
                }
                run_start = index;
            }
        }

        const std::size_t rows = grouped.size();
        // More workers than rows do nothing; capping before the arithmetic
        // keeps 4 * workers from wrapping for any count the size_t interface
        // admits, as take_pairs does.
        const std::size_t workers = std::max<std::size_t>(1, std::min(num_threads, rows));
        // chunk_size is the ceiling, not the chunk: a member small enough to
        // fit one chunk still spreads over the workers, as take_pairs does.
        const std::size_t spread = (rows + 4 * workers - 1) / (4 * workers);
        const std::size_t rows_per_chunk =
            std::max<std::size_t>(1, std::min(options.chunk_size, spread));
        chem::detail::ParallelFor(
            0, rows, rows_per_chunk, workers, [&](std::size_t chunk_begin, std::size_t chunk_end) {
                chem::detail::InterruptionPoint interruption;
                for (std::size_t a = chunk_begin; a < chunk_end; ++a) {
                    interruption.Check();
                    const std::size_t last = cluster_end[a];
                    const std::size_t i = grouped[a].second;
                    for (std::size_t b = a + 1; b < last; ++b) {
                        const std::size_t j = grouped[b].second;
                        data[distance::detail::pair_to_condensed_unchecked(i, j, num_items)] += 1.0;
                    }
                }
            });
    }

    std::atomic<std::size_t> unobserved{0};
    // More workers than rows do nothing; capping before the arithmetic keeps
    // 4 * workers from wrapping for any count the size_t interface admits.
    const std::size_t finalize_workers = std::max<std::size_t>(1, std::min(num_threads, num_items));
    // chunk_size is the ceiling, not the chunk: ParallelFor starts at most one
    // worker per chunk, so a run small enough to fit one chunk would finalize
    // single-threaded, and the shrinking upper-triangular rows stay within a
    // bounded imbalance only when each worker takes several chunks.
    const std::size_t finalize_spread =
        (num_items + 4 * finalize_workers - 1) / (4 * finalize_workers);
    const std::size_t items_per_chunk =
        std::max<std::size_t>(1, std::min(options.chunk_size, finalize_spread));
    chem::detail::ParallelFor(
        0, num_items, items_per_chunk, finalize_workers,
        [&](std::size_t chunk_begin, std::size_t chunk_end) {
            std::size_t local_unobserved = 0;
            chem::detail::InterruptionPoint interruption;
            for (std::size_t i = chunk_begin; i < chunk_end; ++i) {
                interruption.Check();
                const uint64_t* left = masks.data() + i * words;
                for (std::size_t j = i + 1; j < num_items; ++j) {
                    const uint64_t* right = masks.data() + j * words;
                    uint32_t observed = 0;
                    for (std::size_t word = 0; word < words; ++word) {
                        observed += static_cast<uint32_t>(std::popcount(left[word] & right[word]));
                    }
                    const std::size_t index =
                        distance::detail::pair_to_condensed_unchecked(i, j, num_items);
                    if (observed == 0u) {
                        data[index] = 1.0;
                        ++local_unobserved;
                    } else {
                        data[index] = 1.0 - data[index] / static_cast<double>(observed);
                    }
                }
            }
            unobserved.fetch_add(local_unobserved, std::memory_order_relaxed);
        });

    destination.Finalize();

    ConsensusMatrixSummary summary;
    summary.num_partitions = num_members;
    summary.unobserved_pairs = unobserved.load(std::memory_order_relaxed);
    return summary;
}

std::vector<int> consensus_components(const distance::StorageBackend& matrix, double threshold,
                                      const ConsensusOptions& options) {
    (void)options;
    const std::size_t num_items = matrix.NumSamples();
    // Ahead of contiguous_data: with fewer than two items there are no pairs,
    // so a null Data() on any backend says nothing about sparse storage.
    if (num_items < 2) {
        throw std::invalid_argument("consensus_components requires at least 2 items");
    }
    const double* data = contiguous_data(matrix, "consensus_components");
    if (!std::isfinite(threshold) || threshold < 0.0 || threshold > 1.0) {
        throw std::invalid_argument(
            "consensus_components: threshold must be a finite fraction in "
            "[0, 1]");
    }

    std::vector<std::size_t> parent(num_items);
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    std::vector<std::size_t> rank(num_items, 0);

    // Iterative find with path halving: a recursive find would risk the stack
    // on a chain of a million items.
    auto find = [&parent](std::size_t item) {
        while (parent[item] != item) {
            parent[item] = parent[parent[item]];
            item = parent[item];
        }
        return item;
    };

    // Both sides of the comparison lose the same rounding this way, so a pair
    // whose support equals the threshold merges.
    const double cutoff = 1.0 - threshold;
    std::size_t index = 0;
    chem::detail::InterruptionPoint interruption;
    for (std::size_t i = 0; i < num_items; ++i) {
        interruption.Check();
        for (std::size_t j = i + 1; j < num_items; ++j, ++index) {
            if (data[index] > cutoff) {
                continue;
            }
            std::size_t left = find(i);
            std::size_t right = find(j);
            if (left == right) {
                continue;
            }
            if (rank[left] < rank[right]) {
                std::swap(left, right);
            }
            parent[right] = left;
            if (rank[left] == rank[right]) {
                ++rank[left];
            }
        }
    }

    // Numbered by smallest member position, so the labels depend only on the
    // matrix and the threshold.
    std::vector<int> labels(num_items, -1);
    std::vector<int> label_of_root(num_items, -1);
    int next_label = 0;
    for (std::size_t i = 0; i < num_items; ++i) {
        const std::size_t root = find(i);
        if (label_of_root[root] < 0) {
            label_of_root[root] = next_label++;
        }
        labels[i] = label_of_root[root];
    }
    return labels;
}

ConsensusStrength consensus_strength(const distance::StorageBackend& matrix,
                                     const std::vector<int>& labels,
                                     const ConsensusOptions& options) {
    const std::size_t num_items = matrix.NumSamples();
    // Ahead of contiguous_data, for the reason consensus_components gives.
    if (num_items < 2) {
        throw std::invalid_argument("consensus_strength requires at least 2 items");
    }
    const double* data = contiguous_data(matrix, "consensus_strength");
    if (labels.size() != num_items) {
        throw std::invalid_argument("consensus_strength: " + std::to_string(labels.size()) +
                                    " labels for " + std::to_string(num_items) + " items");
    }
    if (options.chunk_size == 0) {
        throw std::invalid_argument("consensus_strength: chunk_size must be positive");
    }

    std::vector<int> distinct;
    distinct.reserve(labels.size());
    for (const int label : labels) {
        if (label >= 0) {
            distinct.push_back(label);
        }
    }
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());

    std::vector<std::size_t> cluster_of_item(num_items, std::numeric_limits<std::size_t>::max());
    std::vector<std::size_t> sizes(distinct.size(), 0);
    for (std::size_t i = 0; i < num_items; ++i) {
        if (labels[i] < 0) {
            continue;
        }
        const std::size_t cluster = static_cast<std::size_t>(
            std::lower_bound(distinct.begin(), distinct.end(), labels[i]) - distinct.begin());
        cluster_of_item[i] = cluster;
        ++sizes[cluster];
    }

    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> sums(num_items, 0.0);
    // More workers than rows do nothing; capping before the arithmetic keeps
    // 4 * workers from wrapping for any count the size_t interface admits.
    const std::size_t workers = std::max<std::size_t>(
        1, std::min(chem::detail::resolve_worker_count(options.num_threads, 0), num_items));
    // chunk_size is the ceiling, not the chunk: ParallelFor starts at most one
    // worker per chunk, so a matrix small enough to fit one chunk would be
    // scanned single-threaded however many threads the caller asked for.
    const std::size_t spread = (num_items + 4 * workers - 1) / (4 * workers);
    const std::size_t items_per_chunk =
        std::max<std::size_t>(1, std::min(options.chunk_size, spread));
    // The matrix's constructor validated num_items, so the offsets below are
    // taken unchecked.
    chem::detail::ParallelFor(
        0, num_items, items_per_chunk, workers,
        [&](std::size_t chunk_begin, std::size_t chunk_end) {
            chem::detail::InterruptionPoint interruption;
            for (std::size_t i = chunk_begin; i < chunk_end; ++i) {
                interruption.Check();
                const std::size_t cluster = cluster_of_item[i];
                if (cluster == std::numeric_limits<std::size_t>::max()) {
                    continue;
                }
                double total = 0.0;
                for (std::size_t j = 0; j < num_items; ++j) {
                    if (j == i || cluster_of_item[j] != cluster) {
                        continue;
                    }
                    total +=
                        1.0 - data[distance::detail::pair_to_condensed_unchecked(i, j, num_items)];
                }
                sums[i] = total;
            }
        });

    ConsensusStrength strength;
    strength.item_consensus.assign(num_items, nan_value);
    strength.cluster_consensus.assign(distinct.size(), nan_value);
    std::vector<double> cluster_totals(distinct.size(), 0.0);
    for (std::size_t i = 0; i < num_items; ++i) {
        const std::size_t cluster = cluster_of_item[i];
        if (cluster == std::numeric_limits<std::size_t>::max()) {
            continue;
        }
        const std::size_t size = sizes[cluster];
        if (size > 1) {
            strength.item_consensus[i] = sums[i] / static_cast<double>(size - 1);
            cluster_totals[cluster] += sums[i];
        }
    }
    for (std::size_t cluster = 0; cluster < distinct.size(); ++cluster) {
        const std::size_t size = sizes[cluster];
        if (size > 1) {
            strength.cluster_consensus[cluster] =
                cluster_totals[cluster] /
                (static_cast<double>(size) * static_cast<double>(size - 1));
        }
    }
    return strength;
}

} // namespace vallis::chem::cluster
