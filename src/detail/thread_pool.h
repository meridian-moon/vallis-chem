#ifndef VALLIS_CHEM_SRC_DETAIL_THREAD_POOL_H
#define VALLIS_CHEM_SRC_DETAIL_THREAD_POOL_H

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace vallis::chem::detail {

inline void ParallelFor(std::size_t begin, std::size_t end, std::size_t chunk_size,
                        std::size_t num_threads,
                        const std::function<void(std::size_t, std::size_t)>& body) {
    if (end <= begin) {
        return;
    }

    // Ceiling division written to avoid the overflow in `length + chunk_size - 1`: with a
    // `chunk_size` near SIZE_MAX that addition wraps to a small number, the quotient is
    // zero, no worker is created, and every output is silently left unwritten. `length` is
    // at least one because of the empty-range return above.
    const auto length = end - begin;
    const auto actual_chunk_size = std::max<std::size_t>(chunk_size, 1);
    const auto chunk_count = (length - 1) / actual_chunk_size + 1;
    auto worker_count = num_threads;
    if (worker_count == 0) {
        worker_count = std::thread::hardware_concurrency();
    }
    worker_count = std::max<std::size_t>(worker_count, 1);
    worker_count = std::min(worker_count, chunk_count);

    std::atomic<std::size_t> next{begin};
    std::exception_ptr first_exception;
    std::mutex exception_mutex;
    std::vector<std::thread> workers;
    workers.reserve(worker_count);

    for (std::size_t worker = 0; worker < worker_count; ++worker) {
        workers.emplace_back([&]() {
            while (true) {
                const auto chunk_begin = next.fetch_add(actual_chunk_size);
                if (chunk_begin >= end) {
                    return;
                }
                // Subtract rather than add, for the same overflow reason. `chunk_begin` is
                // strictly less than `end` here, so `end - chunk_begin` cannot wrap.
                const auto chunk_end =
                    end - chunk_begin < actual_chunk_size ? end : chunk_begin + actual_chunk_size;

                try {
                    body(chunk_begin, chunk_end);
                } catch (...) {
                    std::scoped_lock lock(exception_mutex);
                    if (!first_exception) {
                        first_exception = std::current_exception();
                    }
                    return;
                }
            }
        });
    }

    for (auto& worker : workers) {
        worker.join();
    }

    if (first_exception) {
        std::rethrow_exception(first_exception);
    }
}

/// \brief Put OEChem's memory pool into thread-safe (System) mode, exactly once.
///
/// OpenEye's OESetMemPoolMode must be called at most once per process; a second
/// call is fatal. This wraps it in a single process-wide std::call_once guard,
/// defined once in libvallis_chem, so every parallel entry point can request
/// thread-safe pooling without risking a double call. Idempotent and safe to
/// call from any thread; a purely serial run never calls it.
void ensure_thread_safe_mempool();

/// \brief Run `process(i, state)` for every index in [0, count) on work-stealing threads.
///
/// Serial when `worker_count` or `count` is at most 1; otherwise min(worker_count,
/// count) threads take indices from one atomic cursor, so one slow index never
/// holds up a fixed slice of the others. `process` must write only to its own
/// index's output slot: the workers share nothing but the cursor. `State` is
/// default-constructed once per worker (once in total when serial) and handed to
/// every call that worker makes, which is where per-worker caches and scratch
/// buffers live. The memory pool is made thread-safe before any worker starts,
/// because callers reach OEChem from `process`. When calls throw, every worker
/// is joined and the exception of the lowest-numbered failing worker is
/// rethrown.
template <typename State, typename Process>
void for_each_index(std::size_t count, unsigned int worker_count, Process process) {
    const unsigned int workers =
        std::min<unsigned int>(worker_count, static_cast<unsigned int>(count));
    if (workers <= 1 || count <= 1) {
        State state;
        for (std::size_t i = 0; i < count; ++i) {
            process(i, state);
        }
        return;
    }

    ensure_thread_safe_mempool();

    std::vector<std::exception_ptr> errors(workers);
    std::atomic<std::size_t> cursor{0};
    std::vector<std::thread> threads;
    threads.reserve(workers);
    struct JoinAllGuard {
        std::vector<std::thread>& threads;
        ~JoinAllGuard() {
            for (std::thread& thread : threads) {
                if (thread.joinable()) {
                    thread.join();
                }
            }
        }
    } join_all_guard{threads};

    for (unsigned int w = 0; w < workers; ++w) {
        threads.emplace_back([&, w]() {
            State state;
            try {
                std::size_t i;
                while ((i = cursor.fetch_add(1)) < count) {
                    process(i, state);
                }
            } catch (...) {
                errors[w] = std::current_exception();
            }
        });
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    for (const std::exception_ptr& error : errors) {
        if (error) {
            std::rethrow_exception(error);
        }
    }
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_THREAD_POOL_H
