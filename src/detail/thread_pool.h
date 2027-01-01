#ifndef VALLIS_CHEM_SRC_DETAIL_THREAD_POOL_H
#define VALLIS_CHEM_SRC_DETAIL_THREAD_POOL_H

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

#include "interruption.h"
#include "vallis/chem/detail/checkpoint.h"

namespace vallis::chem::detail {

/// \brief A flag that asks a running \c ParallelFor to stop. It cannot be reset.
class CancellationToken {
public:
    // Release and acquire, not relaxed: a thread that sees the cancellation may then read
    // what the cancelling thread wrote before it, such as the reason, without joining it.
    void Cancel() noexcept { cancelled_.store(true, std::memory_order_release); }

    bool IsCancelled() const noexcept { return cancelled_.load(std::memory_order_acquire); }

    /// \brief The flag itself, for a \c StopScope.
    const std::atomic<bool>* Flag() const noexcept { return &cancelled_; }

private:
    std::atomic<bool> cancelled_{false};
};

/// \brief The number of workers \c ParallelFor uses.
///
/// \param requested The number asked for; 0 means \c std::thread::hardware_concurrency().
/// \param chunk_count The number of chunks to share out; 0 means it is not known, and sets
///     no limit.
/// \return At least 1, and at most \p chunk_count when that is not 0.
inline std::size_t resolve_worker_count(std::size_t requested, std::size_t chunk_count) {
    if (requested == 0) {
        // The standard library reports 0 when it cannot tell.
        requested = std::max<std::size_t>(1, std::thread::hardware_concurrency());
    }
    return chunk_count == 0 ? requested : std::min(requested, chunk_count);
}

/// \brief Start threads and join them all, even when one of them cannot be started.
///
/// Leaving the function with a joinable thread would call \c std::terminate, so when
/// \p spawn throws, the threads already started are joined before the exception goes on.
///
/// \param num_threads The number of threads to start.
/// \param spawn Called once for each thread; returns the \c std::thread.
/// \param on_failure Called when \p spawn throws, before the joins, so that it can tell the
///     started threads to stop. It must not throw.
/// \param before_join Called once all of them run, before the joins, which is where the
///     caller can do something while it waits. It must not throw.
/// \throws Whatever \p spawn throws; for \c std::thread that is \c std::system_error.
template <typename Spawn, typename OnFailure, typename BeforeJoin>
void launch_threads(std::size_t num_threads, Spawn&& spawn, OnFailure&& on_failure,
                    BeforeJoin&& before_join) {
    std::vector<std::thread> threads;
    threads.reserve(num_threads);

    try {
        for (std::size_t i = 0; i < num_threads; ++i) {
            threads.emplace_back(spawn());
        }
    } catch (...) {
        on_failure();
        for (auto& thread : threads) {
            thread.join();
        }
        throw;
    }

    before_join();
    for (auto& thread : threads) {
        thread.join();
    }
}

/// \brief \c launch_threads with nothing to do while it waits.
template <typename Spawn, typename OnFailure>
void launch_threads(std::size_t num_threads, Spawn&& spawn, OnFailure&& on_failure) {
    launch_threads(num_threads, std::forward<Spawn>(spawn), std::forward<OnFailure>(on_failure),
                   []() {});
}

/// \brief \c launch_threads with at most one thread for each chunk.
///
/// Workers take chunks from a shared counter, so a worker beyond the chunk count would find
/// nothing to do, and starting it can cost more than a cheap chunk does.
///
/// \param num_threads The largest number of threads to start.
/// \param total_chunks The number of chunks; 0 starts no thread.
/// \param spawn As for \c launch_threads.
/// \param on_failure As for \c launch_threads.
/// \param before_join As for \c launch_threads.
template <typename Spawn, typename OnFailure, typename BeforeJoin>
void launch_workers(std::size_t num_threads, std::size_t total_chunks, Spawn&& spawn,
                    OnFailure&& on_failure, BeforeJoin&& before_join) {
    launch_threads(std::min(num_threads, total_chunks), std::forward<Spawn>(spawn),
                   std::forward<OnFailure>(on_failure), std::forward<BeforeJoin>(before_join));
}

/// \brief \c launch_workers with nothing to do while it waits.
template <typename Spawn, typename OnFailure>
void launch_workers(std::size_t num_threads, std::size_t total_chunks, Spawn&& spawn,
                    OnFailure&& on_failure) {
    launch_workers(num_threads, total_chunks, std::forward<Spawn>(spawn),
                   std::forward<OnFailure>(on_failure), []() {});
}

/// \brief Call \p body for consecutive chunks of [begin, end), on several threads.
///
/// Every chunk has \p chunk_size indices except the last, which may have fewer. The chunk
/// boundaries depend on \p chunk_size alone, not on the number of workers; which worker
/// takes a chunk is not fixed.
///
/// A run with one worker, because one was asked for or there is one chunk, calls \p body on
/// the calling thread, in order, and starts no thread. Any other run starts
/// \c resolve_worker_count new threads for this call alone, and the calling thread only
/// waits: a \p body with \c thread_local state never meets that of an earlier call.
///
/// The first exception that \p body throws stops the other workers before their next chunk
/// and is rethrown when all of them have been joined. A thread that cannot be started stops
/// the run in the same way. Either one also cancels \p cancellation, so later calls with the
/// same token do nothing.
///
/// When the calling thread has a \c CheckpointScope, its checkpoint is called while the run
/// lasts: between chunks when the run has one worker, and by the waiting thread otherwise.
/// What it throws stops the run as an exception of \p body does. A \p body whose chunks can
/// take long makes an \c InterruptionPoint and checks it once an item, which stops it inside
/// the chunk; without one it is stopped before the next.
///
/// \param begin First index.
/// \param end One past the last index; nothing is called when it is not above \p begin.
/// \param chunk_size Indices in a chunk; 0 means 1.
/// \param num_threads The largest number of workers; 0 means
///     \c std::thread::hardware_concurrency().
/// \param body Called with the first index of a chunk and one past its last.
/// \param cancellation When not null, workers look at it before each chunk and stop once it
///     is cancelled. The function then returns normally, so the caller asks the token
///     whether the run is complete. An \c InterruptionPoint in \p body may end a chunk
///     early then.
/// \throws Whatever \p body or the checkpoint throws.
/// \throws std::system_error When a thread cannot be started.
inline void ParallelFor(std::size_t begin, std::size_t end, std::size_t chunk_size,
                        std::size_t num_threads,
                        const std::function<void(std::size_t, std::size_t)>& body,
                        CancellationToken* cancellation = nullptr) {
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
    const auto worker_count = resolve_worker_count(num_threads, chunk_count);

    CancellationToken own_token;
    auto& token = cancellation != nullptr ? *cancellation : own_token;
    // Counts chunks, not indices: every worker takes one number past the last, and
    // `chunk_size` added to an index near `end` can wrap to an index inside the range.
    // Relaxed is enough, because the joins publish what the workers wrote.
    std::atomic<std::size_t> next_chunk{0};
    std::exception_ptr first_exception;
    std::mutex exception_mutex;

    const auto stop_with_current_exception = [&]() {
        {
            const std::scoped_lock lock(exception_mutex);
            if (!first_exception) {
                first_exception = std::current_exception();
            }
        }
        token.Cancel();
    };

    const auto run_chunks = [&]() {
        InterruptionPoint interruption;
        while (!token.IsCancelled()) {
            const auto chunk = next_chunk.fetch_add(1, std::memory_order_relaxed);
            if (chunk >= chunk_count) {
                return;
            }
            const auto chunk_begin = begin + chunk * actual_chunk_size;
            // Taking the smaller of the two before adding avoids the same wrap.
            const auto chunk_end = chunk_begin + std::min(actual_chunk_size, end - chunk_begin);

            interruption.Check();
            body(chunk_begin, chunk_end);
        }
    };

    if (worker_count == 1) {
        // Not only cheaper: a caller that holds a lock while it waits, such as Python's GIL,
        // would deadlock with a worker thread whose body needs that lock.
        try {
            run_chunks();
        } catch (...) {
            // RunStopped too: it then belongs to an outer run, whose worker this thread is.
            stop_with_current_exception();
        }
    } else {
        CheckpointScope* const checkpoint = CheckpointScope::Current();
        std::size_t running = worker_count;
        std::mutex running_mutex;
        std::condition_variable all_done;

        const auto worker = [&]() {
            {
                const StopScope stop(checkpoint != nullptr ? token.Flag() : nullptr);
                try {
                    run_chunks();
                    // NOLINTNEXTLINE(bugprone-empty-catch)
                } catch (const RunStopped&) {
                    // The token is cancelled, and whoever cancelled it has the reason.
                } catch (...) {
                    stop_with_current_exception();
                }
            }
            if (checkpoint != nullptr) {
                bool last = false;
                {
                    const std::scoped_lock lock(running_mutex);
                    last = --running == 0;
                }
                if (last) {
                    all_done.notify_one();
                }
            }
        };

        // Woken by the last worker, so a run that ends normally ends at once. A cancelled
        // run is over but for the items in progress, and polling it could only lose the
        // exception of a second call.
        const auto poll_while_running = [&]() {
            if (checkpoint == nullptr) {
                return;
            }
            std::unique_lock lock(running_mutex);
            while (!all_done.wait_until(lock, checkpoint->NextCall(),
                                        [&]() { return running == 0; })) {
                lock.unlock();
                if (token.IsCancelled()) {
                    return;
                }
                try {
                    checkpoint->Poll(CheckpointScope::Clock::now());
                } catch (...) {
                    stop_with_current_exception();
                    return;
                }
                lock.lock();
            }
        };

        launch_workers(
            worker_count, chunk_count, [&worker]() { return std::thread(worker); },
            [&token]() { token.Cancel(); }, poll_while_running);
    }

    // Read without the lock: every worker has been joined.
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

/// \brief The number of workers the index loops below run on.
///
/// min(worker_count, count), or 1 when that is at most 1 (the serial path).
/// Callers that keep per-worker output size it with this.
inline unsigned int effective_worker_count(std::size_t count, unsigned int worker_count) {
    const std::size_t workers = std::min<std::size_t>(worker_count, count);
    return workers <= 1 ? 1U : static_cast<unsigned int>(workers);
}

/// \brief The one threaded loop behind for_each_index and for_each_index_by_worker.
///
/// Starts `workers` (at least 2) threads after making the memory pool
/// thread-safe. Thread `w` calls `run_worker(w, claim)`, where `claim(i)` takes
/// the next index from one shared atomic cursor into `i` and returns false once
/// [0, count) is exhausted. A worker stops at its first exception; every thread
/// is joined, then the exception of the lowest-numbered failing worker is
/// rethrown.
template <typename RunWorker>
void run_index_workers(std::size_t count, unsigned int workers, RunWorker run_worker) {
    ensure_thread_safe_mempool();

    std::vector<std::exception_ptr> errors(workers);
    std::atomic<std::size_t> cursor{0};
    const auto claim = [&cursor, count](std::size_t& i) {
        return (i = cursor.fetch_add(1)) < count;
    };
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
            try {
                run_worker(w, claim);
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
    const unsigned int workers = effective_worker_count(count, worker_count);
    if (workers == 1) {
        State state;
        for (std::size_t i = 0; i < count; ++i) {
            process(i, state);
        }
        return;
    }
    // The State lives on its worker's own stack, not in a shared array, so
    // workers never write to neighbouring cache lines.
    run_index_workers(count, workers, [&process](unsigned int, auto claim) {
        State state;
        std::size_t i;
        while (claim(i)) {
            process(i, state);
        }
    });
}

/// \brief Run `process(worker, i)` for every index in [0, count), passing the worker number.
///
/// The same loop as for_each_index (serial rule, atomic cursor, memory pool,
/// joining, lowest-numbered worker's exception), for callers whose per-worker
/// output must outlive the workers: they size a vector by
/// effective_worker_count(count, worker_count) and `process` writes only to
/// element `worker`, which lies in [0, effective_worker_count(...)). The serial
/// path passes worker 0.
template <typename Process>
void for_each_index_by_worker(std::size_t count, unsigned int worker_count, Process process) {
    const unsigned int workers = effective_worker_count(count, worker_count);
    if (workers == 1) {
        for (std::size_t i = 0; i < count; ++i) {
            process(0U, i);
        }
        return;
    }
    run_index_workers(count, workers, [&process](unsigned int worker, auto claim) {
        std::size_t i;
        while (claim(i)) {
            process(worker, i);
        }
    });
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_THREAD_POOL_H
