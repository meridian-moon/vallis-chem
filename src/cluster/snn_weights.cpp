/**
 * @file snn_weights.cpp
 * @brief Shared-nearest-neighbor Jaccard weights over a KNNGraph.
 */

#include "snn_weights.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "../detail/thread_pool.h"

#include "diversity_validation.h"

namespace vallis::chem::cluster::detail {

namespace {

constexpr const char* SNN_WEIGHTS_NAME = "snn_weights";

// A row costs about k * (k + 1) merge steps; a unit of roughly this many
// steps amortizes the claim without starving threads on small graphs.
constexpr std::size_t SNN_STEPS_PER_UNIT = std::size_t{1} << 16;

std::size_t shared_count(const uint32_t* a, const uint32_t* b, std::size_t width) {
    std::size_t shared = 0;
    const uint32_t* a_end = a + width;
    const uint32_t* b_end = b + width;
    while (a != a_end && b != b_end) {
        if (*a < *b) {
            ++a;
        } else if (*b < *a) {
            ++b;
        } else {
            ++shared;
            ++a;
            ++b;
        }
    }
    return shared;
}

} // namespace

WeightedGraph snn_weights(const KNNGraph& graph, double prune, std::size_t num_threads) {
    const std::size_t n = graph.NumItems();
    validate_leiden_item_count(n, SNN_WEIGHTS_NAME);
    WeightedGraph result;
    result.num_nodes = n;
    result.offsets.assign(n + 1, 0);
    if (n == 0) {
        return result;
    }
    const std::size_t k = graph.K();
    const std::size_t width = k + 1;
    const std::vector<std::size_t>& indices = graph.Indices();

    // N+(i), row i plus i itself, sorted by index for the merge and for the
    // membership test.
    std::vector<uint32_t> hood(n * width);
    for (std::size_t i = 0; i < n; ++i) {
        uint32_t* row = hood.data() + i * width;
        for (std::size_t m = 0; m < k; ++m) {
            row[m] = static_cast<uint32_t>(indices[i * k + m]);
        }
        row[k] = static_cast<uint32_t>(i);
        std::sort(row, row + width);
    }

    // A negative slot marks an arc that is not owned or was pruned. Each
    // unit writes only its own rows' slots, so the workers share no mutable
    // state, and the slots do not depend on how rows are split.
    std::vector<double> slot_weight(n * k, -1.0);
    const std::size_t rows_per_unit = std::max<std::size_t>(1, SNN_STEPS_PER_UNIT / (k * width));
    chem::detail::ParallelFor(
        0, n, rows_per_unit, capped_threads(num_threads, n),
        [&](std::size_t begin, std::size_t end) {
            for (std::size_t i = begin; i < end; ++i) {
                const uint32_t* hood_i = hood.data() + i * width;
                for (std::size_t m = 0; m < k; ++m) {
                    const std::size_t j = indices[i * k + m];
                    const uint32_t* hood_j = hood.data() + j * width;
                    // A mutual pair is owned by its smaller index; a one-way arc
                    // by the only row that names the other item.
                    const bool mutual =
                        std::binary_search(hood_j, hood_j + width, static_cast<uint32_t>(i));
                    if (mutual && j < i) {
                        continue;
                    }
                    const std::size_t shared = shared_count(hood_i, hood_j, width);
                    const double weight =
                        static_cast<double>(shared) / static_cast<double>(2 * width - shared);
                    if (weight >= prune) {
                        slot_weight[i * k + m] = weight;
                    }
                }
            }
        });
    hood = std::vector<uint32_t>();

    std::vector<std::size_t>& offsets = result.offsets;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t m = 0; m < k; ++m) {
            if (slot_weight[i * k + m] >= 0.0) {
                ++offsets[i + 1];
                ++offsets[indices[i * k + m] + 1];
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        offsets[i + 1] += offsets[i];
    }
    result.neighbors.resize(offsets[n]);
    result.weights.resize(offsets[n]);
    std::vector<std::size_t> cursor(offsets.begin(), offsets.end() - 1);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t m = 0; m < k; ++m) {
            const double weight = slot_weight[i * k + m];
            if (weight < 0.0) {
                continue;
            }
            const std::size_t j = indices[i * k + m];
            result.neighbors[cursor[i]] = static_cast<uint32_t>(j);
            result.weights[cursor[i]++] = weight;
            result.neighbors[cursor[j]] = static_cast<uint32_t>(i);
            result.weights[cursor[j]++] = weight;
        }
    }

    // Each pair is owned once, so a row names each neighbor once and sorting
    // by neighbor alone is a total order.
    std::vector<std::pair<uint32_t, double>> row;
    for (std::size_t i = 0; i < n; ++i) {
        row.clear();
        for (std::size_t e = offsets[i]; e < offsets[i + 1]; ++e) {
            row.emplace_back(result.neighbors[e], result.weights[e]);
        }
        std::sort(row.begin(), row.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t e = offsets[i]; e < offsets[i + 1]; ++e) {
            result.neighbors[e] = row[e - offsets[i]].first;
            result.weights[e] = row[e - offsets[i]].second;
        }
    }
    return result;
}

} // namespace vallis::chem::cluster::detail
