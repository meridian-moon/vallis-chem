/**
 * @file pdist.cpp
 * @brief Pairwise distance computation engine implementation.
 */

#include "vallis/chem/distance/pdist.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <memory>
#include <mutex>
#include <vector>

#include "compare_unordered.h"
#include "interruption.h"
#include "thread_pool.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/condensed_index.h"
#include "vallis/chem/distance/detail/pool_mode.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::distance {

void pdist(Comparison& comparison, StorageBackend& storage, const PDistOptions& options) {
    const std::size_t n = comparison.Size();

    // Each backend's Set() re-maps the pair through its own sample count, so a
    // storage larger than the comparison silently scatters the results across
    // the wrong slots -- Set's own range check cannot see that, because every
    // index the loop produces is in range for the oversized storage. Checked
    // before the empty-domain shortcut so the contract does not depend on how
    // many pairs there happen to be.
    if (storage.NumSamples() != n) {
        throw ComparisonError("pdist storage size does not match the comparison size");
    }

    // A SparseStorage keeps only values at or below its cutoff, which for a
    // similarity discards exactly the most similar pairs. Every SparseStorage
    // filters, whatever the sign of its cutoff, so the refusal keys on the
    // backend type rather than on the value; PDistOptions::cutoff is not read
    // by the driver at all. Only a reported similarity is refused: an ``UNKNOWN``
    // orientation is accepted so comparisons without facts keep working. Placed
    // ahead of the empty-domain shortcut and the bulk TryPDist path, which
    // writes into the same storage, for the same reason as the size check.
    if (dynamic_cast<SparseStorage*>(&storage) != nullptr &&
        comparison.Facts().is_distance == Capability::NO) {
        throw ComparisonError(
            "pdist cannot write a comparison that reports similarities into "
            "SparseStorage: its cutoff keeps only values at or below the "
            "threshold, which would discard the highest similarities. Use "
            "DenseStorage or MMapStorage, or build the comparison to report "
            "distances");
    }

    // Validates n once for the whole run, whatever the backend: the loop below
    // decodes every offset with the unchecked helper, which assumes it.
    const std::size_t total_pairs = detail::checked_condensed_pair_count(n);

    if (total_pairs == 0) {
        storage.Finalize();
        return;
    }

    // The bulk hook sees the same capped count as the generic loop below, so
    // an override that runs OpenEye code is serialised too.
    PDistOptions effective = options;
    effective.num_threads = detail::safe_worker_count(comparison, options.num_threads);

    if (comparison.TryPDist(storage, effective)) {
        storage.Finalize();
        return;
    }

    // A progress callback is called from whichever worker finished a chunk.
    // When the caller can service callbacks only on its own thread
    // (callbacks_on_calling_thread(), which a CallerPoolModeScope sets), one
    // worker, which ParallelFor runs on the calling thread, keeps every call
    // there.
    const std::size_t requested =
        options.progress && detail::callbacks_on_calling_thread() ? 1 : effective.num_threads;
    const std::size_t chunk_size = options.chunk_size > 0 ? options.chunk_size : 256;
    const std::size_t total_chunks =
        total_pairs / chunk_size + (total_pairs % chunk_size != 0 ? 1 : 0);

    // One clone per participant. A run with one worker takes every chunk on the
    // calling thread. Any other run starts exactly this many workers, each a
    // fresh thread that takes one ordinal below, so every index stays in range.
    const std::size_t participants = chem::detail::resolve_worker_count(requested, total_chunks);
    std::vector<std::unique_ptr<Comparison>> clones;
    clones.reserve(participants);
    chem::detail::InterruptionPoint cloning;
    for (std::size_t t = 0; t < participants; ++t) {
        cloning.Check();
        clones.push_back(comparison.Clone());
    }

    // Atomic counter for worker ordinal assignment
    std::atomic<std::size_t> thread_ordinal{0};

    // Progress tracking
    std::atomic<std::size_t> completed_pairs{0};
    std::mutex progress_mutex;

    chem::detail::ParallelFor(
        0, total_pairs, chunk_size, participants,
        [&](std::size_t chunk_begin, std::size_t chunk_end) {
            Comparison* local_comparison = clones.front().get();
            if (participants > 1) {
                // Each worker takes a unique ordinal on its first chunk.
                thread_local std::size_t my_ordinal =
                    thread_ordinal.fetch_add(1, std::memory_order_relaxed);
                local_comparison = clones[my_ordinal].get();
            }

            // A pair can take a second, and a chunk of them minutes.
            chem::detail::InterruptionPoint interruption;
            std::size_t i, j;
            for (std::size_t k = chunk_begin; k < chunk_end; ++k) {
                interruption.Check();
                detail::condensed_to_pair_unchecked(k, n, i, j);
                // The unordered seam, not Compare: only one triangle is stored
                // and every reader presents it as symmetric, so a directional
                // comparison would otherwise make the matrix depend on the
                // caller's input order. The base implementation forwards to
                // Compare, so this changes nothing for a comparison that does
                // not override it.
                double distance = detail::compare_unordered(*local_comparison, i, j);
                storage.Set(i, j, distance);
            }

            if (options.progress) {
                // Keep the counter update and callback together so callers
                // observe monotonically increasing progress from worker chunks.
                const std::scoped_lock lock(progress_mutex);
                std::size_t done =
                    completed_pairs.fetch_add(chunk_end - chunk_begin, std::memory_order_relaxed) +
                    (chunk_end - chunk_begin);
                options.progress(done, total_pairs);
            }
        });

    storage.Finalize();
}

} // namespace vallis::chem::distance
