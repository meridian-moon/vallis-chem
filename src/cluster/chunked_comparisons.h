/**
 * @file chunked_comparisons.h
 * @brief Chunked Compare() work with one comparison clone per running chunk.
 */

#ifndef VALLIS_CLUSTER_SRC_CHUNKED_COMPARISONS_H
#define VALLIS_CLUSTER_SRC_CHUNKED_COMPARISONS_H

#include <algorithm>
#include <cstddef>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include "../detail/thread_pool.h"
#include "diversity_validation.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/detail/pool_mode.h"

namespace vallis::chem::cluster::detail {

// Runs chunked Compare() work with one clone per concurrently running chunk.
// A thread_local ordinal (the pdist pattern) is safe only for a single
// ParallelFor call; these entry points make one per row or candidate, so
// clones circulate through a free list instead and their number is bounded by
// the concurrency actually reached. The worker count goes through
// safe_worker_count, so an unsafe OpenEye memory-pool mode keeps an
// OpenEye-running comparison on one thread; a run with one worker stays on
// the calling thread.
class ChunkedComparisons {
public:
    ChunkedComparisons(const distance::Comparison& prototype, std::size_t n,
                       std::size_t num_threads, std::size_t chunk_size)
        : prototype_(prototype),
          num_threads_(
              capped_threads(distance::detail::safe_worker_count(prototype, num_threads), n)),
          chunk_size_(chunk_size) {
        // At most one lease is live per worker, so returning a clone never
        // allocates in normal operation.
        free_.reserve(chem::detail::resolve_worker_count(num_threads_, 0));
    }

    // body(Comparison& clone, size_t begin, size_t end) over [0, range).
    template <typename Body>
    void Run(std::size_t range, Body&& body) {
        if (range == 0) {
            return;
        }
        // Capped at the range, so that a chunk at least as wide as the range
        // is recognised below as the single chunk it is.
        const std::size_t chunk = std::min(chunk_size_, range);
        if (chunk == range) {
            // One chunk, which ParallelFor would also run here; calling the
            // body directly spares the std::function it takes, once per row
            // or candidate.
            Lease lease(*this);
            body(*lease.clone, 0, range);
            return;
        }
        chem::detail::ParallelFor(0, range, chunk, num_threads_,
                                  [&](std::size_t begin, std::size_t end) {
                                      Lease lease(*this);
                                      body(*lease.clone, begin, end);
                                  });
    }

private:
    struct Lease {
        explicit Lease(ChunkedComparisons& owner) : owner(owner), clone(owner.Acquire()) {}
        ~Lease() { owner.Release(std::move(clone)); }
        Lease(const Lease&) = delete;
        Lease& operator=(const Lease&) = delete;

        ChunkedComparisons& owner;
        std::unique_ptr<distance::Comparison> clone;
    };

    // Clone() runs under the lock: it is const, but nothing promises that a
    // const call is safe to make concurrently on the prototype.
    std::unique_ptr<distance::Comparison> Acquire() {
        std::scoped_lock lock(mutex_);
        if (free_.empty()) {
            return prototype_.Clone();
        }
        std::unique_ptr<distance::Comparison> clone = std::move(free_.back());
        free_.pop_back();
        return clone;
    }

    // Called from ~Lease, which is noexcept, so a throw here would terminate
    // the process. If the clone cannot be returned to the free list, the
    // by-value parameter still owns it (push_back has the strong guarantee)
    // and destroys it; a later Acquire clones afresh.
    void Release(std::unique_ptr<distance::Comparison> clone) noexcept {
        try {
            std::scoped_lock lock(mutex_);
            free_.push_back(std::move(clone));
        } catch (...) {
            clone.reset();
        }
    }

    const distance::Comparison& prototype_;
    std::size_t num_threads_;
    std::size_t chunk_size_;
    std::mutex mutex_;
    std::vector<std::unique_ptr<distance::Comparison>> free_;
};

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_CHUNKED_COMPARISONS_H
