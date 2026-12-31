/**
 * @file cdist.cpp
 * @brief Cross-distance computation engine implementation.
 */

#include "vallis/chem/distance/cdist.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

#include "interruption.h"
#include "thread_pool.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/detail/pool_mode.h"
#include "vallis/chem/distance/error.h"

namespace vallis::chem::distance {

void cdist(Comparison& comparison, std::size_t n_a, double* output, const CDistOptions& options) {
    const std::size_t n_total = comparison.Size();
    // Past the end, n_b below would wrap and the run write far outside output.
    if (n_a > n_total) {
        throw ComparisonError("cdist split index is out of range");
    }
    const std::size_t n_b = n_total - n_a;
    // A wrapped product would score only the pairs below it, or none, and
    // report that as the whole run.
    if (n_b != 0 && n_a > std::numeric_limits<std::size_t>::max() / n_b) {
        throw std::overflow_error("cdist: split of " + std::to_string(n_total) + " items at " +
                                  std::to_string(n_a) + " gives " + std::to_string(n_a) + " x " +
                                  std::to_string(n_b) + " pairs, more than size_t can hold");
    }
    const std::size_t total_pairs = n_a * n_b;

    // A positive cutoff zeroes every value above it, which for a similarity
    // discards exactly the most similar pairs. Only a reported similarity is
    // refused: an ``UNKNOWN`` orientation is accepted so comparisons without facts
    // keep working. Placed ahead of the empty-domain return and the bulk
    // TryCDist path, which applies the cutoff itself, so the contract does not
    // depend on how many pairs there are or which path scores them.
    if (options.cutoff > 0.0 && comparison.Facts().is_distance == Capability::NO) {
        throw ComparisonError(
            "cdist cannot apply a cutoff to a comparison that reports "
            "similarities: the cutoff zeroes values above the threshold, which "
            "would discard the highest similarities. Set cutoff to 0.0, or "
            "build the comparison to report distances");
    }

    if (total_pairs == 0) return;

    // The bulk hook sees the same capped count as the generic loop below, so
    // an override that runs OpenEye code is serialised too.
    CDistOptions effective = options;
    effective.num_threads = detail::safe_worker_count(comparison, options.num_threads);

    if (comparison.TryCDist(n_a, output, effective)) {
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

    chem::detail::ParallelFor(0, total_pairs, chunk_size, participants,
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
                                  for (std::size_t k = chunk_begin; k < chunk_end; ++k) {
                                      interruption.Check();
                                      std::size_t i = k / n_b;
                                      std::size_t j = n_a + (k % n_b);
                                      double distance = local_comparison->Compare(i, j);
                                      if (options.cutoff > 0.0 && distance > options.cutoff) {
                                          output[k] = 0.0;
                                      } else {
                                          output[k] = distance;
                                      }
                                  }

                                  if (options.progress) {
                                      // Keep the counter update and callback together so callers
                                      // observe monotonically increasing progress from worker
                                      // chunks.
                                      const std::scoped_lock lock(progress_mutex);
                                      std::size_t done =
                                          completed_pairs.fetch_add(chunk_end - chunk_begin,
                                                                    std::memory_order_relaxed) +
                                          (chunk_end - chunk_begin);
                                      options.progress(done, total_pairs);
                                  }
                              });
}

} // namespace vallis::chem::distance
