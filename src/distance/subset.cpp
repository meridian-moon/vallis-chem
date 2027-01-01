/**
 * @file subset.cpp
 * @brief Row-subset gathers over distance storage.
 */
#include "vallis/chem/distance/subset.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

#include "interruption.h"
#include "thread_pool.h"

namespace vallis::chem::distance {

namespace {

constexpr std::size_t ABSENT = static_cast<std::size_t>(-1);

/// Non-empty, in range, distinct. The duplicate set is sized by the subset, not
/// by the source, so a small subset of a huge matrix stays at subset-scaled cost.
void check_indices(const std::vector<std::size_t>& indices, std::size_t num_items) {
    if (indices.empty()) {
        throw std::invalid_argument("take_pairs requires at least one index");
    }
    std::unordered_set<std::size_t> seen;
    seen.reserve(indices.size());
    for (const std::size_t index : indices) {
        if (index >= num_items) {
            throw std::invalid_argument("take_pairs: index " + std::to_string(index) +
                                        " is out of range for " + std::to_string(num_items) +
                                        " items");
        }
        if (!seen.insert(index).second) {
            throw std::invalid_argument("take_pairs: index " + std::to_string(index) +
                                        " appears more than once");
        }
    }
}

void gather_dense(const StorageBackend& source, const std::vector<std::size_t>& indices,
                  StorageBackend& destination, std::size_t num_threads, std::size_t chunk_size) {
    const std::size_t m = indices.size();
    if (m < 2) {
        return; // one item owns no pair
    }
    // More workers than rows do nothing; capping before the arithmetic keeps
    // 4 * workers from wrapping for any count the std::size_t interface admits.
    const std::size_t workers = chem::detail::resolve_worker_count(num_threads, m);
    // chunk_size is a ceiling, not the chunk: a subset small enough to fit
    // one chunk still spreads over the workers, and the shrinking
    // upper-triangular rows stay within a bounded imbalance.
    const std::size_t spread = (m + 4 * workers - 1) / (4 * workers);
    const std::size_t rows_per_chunk = std::max<std::size_t>(1, std::min(chunk_size, spread));
    chem::detail::ParallelFor(0, m, rows_per_chunk, workers,
                              [&](std::size_t begin, std::size_t end) {
                                  chem::detail::InterruptionPoint interruption;
                                  for (std::size_t a = begin; a < end; ++a) {
                                      interruption.Check();
                                      const std::size_t source_a = indices[a];
                                      for (std::size_t b = a + 1; b < m; ++b) {
                                          // Distinct pairs land in distinct slots, which is how
                                          // pdist already writes from several threads.
                                          destination.Set(a, b, source.Get(source_a, indices[b]));
                                      }
                                  }
                              });
}

void gather_sparse(const SparseStorage& source, const std::vector<std::size_t>& indices,
                   SparseStorage& destination) {
    std::vector<std::size_t> position(source.NumSamples(), ABSENT);
    for (std::size_t a = 0; a < indices.size(); ++a) {
        position[indices[a]] = a;
    }
    // Entries() is the merged list, so its order and any superseded
    // duplicates carry over verbatim, as to_file keeps them.
    for (const auto& entry : source.Entries()) {
        const std::size_t a = position[std::get<0>(entry)];
        const std::size_t b = position[std::get<1>(entry)];
        if (a == ABSENT || b == ABSENT) {
            continue;
        }
        destination.Set(a, b, std::get<2>(entry));
    }
}

} // namespace

void take_pairs(const StorageBackend& source, const std::vector<std::size_t>& indices,
                StorageBackend& destination, std::size_t num_threads, std::size_t chunk_size) {
    check_indices(indices, source.NumSamples());
    if (destination.NumSamples() != indices.size()) {
        throw std::invalid_argument("take_pairs: destination holds " +
                                    std::to_string(destination.NumSamples()) + " items but " +
                                    std::to_string(indices.size()) + " indices were given");
    }
    if (chunk_size == 0) {
        throw std::invalid_argument("take_pairs: chunk_size must be positive");
    }
    if (&destination == &source) {
        throw std::invalid_argument(
            "take_pairs: destination must not be the source; a gather into "
            "itself would race its own reads");
    }
    // A memory-mapped destination is refused with every other backend: two
    // MMapStorage objects can map one file, which the identity check above
    // cannot see, and an unknown backend may not honour concurrent Set calls.
    // The subset is small enough to own in memory, which is what the Python
    // layer always allocates.
    const auto* sparse_source = dynamic_cast<const SparseStorage*>(&source);
    auto* sparse_destination = dynamic_cast<SparseStorage*>(&destination);
    if (sparse_source != nullptr) {
        if (sparse_destination == nullptr) {
            throw std::invalid_argument(
                "take_pairs: a sparse source needs a SparseStorage destination");
        }
    } else if (dynamic_cast<DenseStorage*>(&destination) == nullptr) {
        throw std::invalid_argument(
            "take_pairs: a dense or memory-mapped source needs a DenseStorage "
            "destination; a memory-mapped destination could share the "
            "source's file and other backends are not supported");
    }
    if (sparse_source != nullptr) {
        const double source_cutoff = sparse_source->Cutoff();
        const double destination_cutoff = sparse_destination->Cutoff();
        // A NaN cutoff is legal (nothing is ever above it) and must match itself.
        const bool same_cutoff = source_cutoff == destination_cutoff ||
                                 (std::isnan(source_cutoff) && std::isnan(destination_cutoff));
        if (!same_cutoff) {
            throw std::invalid_argument(
                "take_pairs: the sparse destination's cutoff must equal the "
                "source's; a lower one would drop entries and a higher one "
                "would claim coverage the source never had");
        }
        // Finalize() merges rather than clears, so stale entries would
        // survive the gather, and Entries() shows only merged ones: a write
        // still sitting in a thread buffer is invisible until Finalize()
        // folds it in. Finalizing first makes every earlier write visible to
        // the check; on a fresh destination it is a no-op. A dense
        // destination needs no such check: every one of its pairs is
        // overwritten.
        sparse_destination->Finalize();
        if (!sparse_destination->Entries().empty()) {
            throw std::invalid_argument("take_pairs: the sparse destination already holds entries");
        }
        gather_sparse(*sparse_source, indices, *sparse_destination);
    } else {
        gather_dense(source, indices, destination, num_threads, chunk_size);
    }
    destination.Finalize();
}

} // namespace vallis::chem::distance
