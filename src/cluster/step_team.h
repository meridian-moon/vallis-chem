/**
 * @file step_team.h
 * @brief A persistent team of threads that runs one barrier-separated step at a time.
 */

#ifndef VALLIS_CLUSTER_SRC_STEP_TEAM_H
#define VALLIS_CLUSTER_SRC_STEP_TEAM_H

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

#include "../detail/interruption.h"
#include "vallis/chem/detail/checkpoint.h"

namespace vallis::chem::cluster::detail {

/**
 * @brief The number of threads, the caller included, that a run of n items uses.
 *
 * :param num_threads: Requested count; 0 asks for the hardware count.
 * :param n: Item count.
 * :param hardware: What std::thread::hardware_concurrency() reported, which the
 *     standard allows to be 0.
 * :returns: 0 for no items, otherwise min(n, max(1, requested or hardware)).
 */
inline std::size_t resolve_participants(std::size_t num_threads, std::size_t n,
                                        std::size_t hardware) {
    if (n == 0) {
        return 0;
    }
    const std::size_t requested = num_threads > 0 ? num_threads : hardware;
    return std::min(n, std::max<std::size_t>(1, requested));
}

inline std::size_t resolve_participants(std::size_t num_threads, std::size_t n) {
    return resolve_participants(num_threads, n, std::thread::hardware_concurrency());
}

/**
 * @brief Work-unit size that spreads range over about four units per participant.
 *
 * A unit as large as the range would leave one thread doing all of it, so the
 * caller's ceiling only ever shrinks the unit.
 *
 * :param range: Items to divide.
 * :param participants: Threads sharing them, at least 1.
 * :param ceiling: Largest unit allowed.
 * :returns: max(1, min(ceiling, ceil(range / (4 x participants)))).
 */
inline std::size_t work_unit(std::size_t range, std::size_t participants,
                             std::size_t ceiling = std::numeric_limits<std::size_t>::max()) {
    const std::size_t workers = std::max<std::size_t>(1, participants);
    const std::size_t units = workers > std::numeric_limits<std::size_t>::max() / 4
                                  ? std::numeric_limits<std::size_t>::max()
                                  : 4 * workers;
    const std::size_t spread = range == 0 ? 0 : 1 + (range - 1) / units;
    return std::max<std::size_t>(1, std::min(ceiling, spread));
}

/**
 * @brief Threads started once, then released step by step.
 *
 * ParallelFor with more than one worker starts fresh threads on every
 * call, about 139 us per call for 14 threads, which a loop of
 * one call per item cannot afford. This team starts participants - 1 threads
 * once; Run() releases them for one step and the calling thread takes part as
 * participant 0. Idle threads spin, then yield, then sleep, so a long run of
 * serial steps does not burn a core each.
 *
 * The CheckpointScope the constructing thread has, if any, covers every step:
 * its checkpoint is called while that thread works, if the body checks an
 * InterruptionPoint, and while it waits for the others. What it throws ends
 * the step as an exception of the body does, and the InterruptionPoints of the
 * other participants then leave their loops.
 */
class StepTeam {
public:
    /** @brief Starts a thread from a body; injectable so tests can fail it. */
    using Spawn = std::function<std::thread(std::function<void()>)>;

    explicit StepTeam(std::size_t participants)
        : StepTeam(participants,
                   [](std::function<void()> body) { return std::thread(std::move(body)); }) {}

    /**
     * :raises std::system_error: If a thread fails to start; the threads already
     *     started, including any waiting for a step, are stopped and joined first.
     */
    StepTeam(std::size_t participants, const Spawn& spawn)
        : participants_(std::max<std::size_t>(1, participants)),
          checkpoint_(chem::detail::CheckpointScope::Current()) {
        threads_.reserve(participants_ - 1);
        try {
            for (std::size_t index = 1; index < participants_; ++index) {
                threads_.push_back(spawn([this, index] { WorkerLoop(index); }));
            }
        } catch (...) {
            Stop();
            throw;
        }
    }

    ~StepTeam() { Stop(); }

    StepTeam(const StepTeam&) = delete;
    StepTeam& operator=(const StepTeam&) = delete;

    std::size_t Participants() const { return participants_; }

    /**
     * @brief Run body(participant) on every participant and wait for all of them.
     *
     * :raises: The first exception any participant threw, once every participant
     *     has finished the step.
     */
    void Run(const std::function<void(std::size_t)>& body) {
        body_ = &body;
        arrived_.store(0, std::memory_order_relaxed);
        Publish();
        Execute(0);
        // Workers finish quickly, so the caller spins and yields rather than sleeps.
        std::size_t spins = 0;
        while (arrived_.load(std::memory_order_acquire) + 1 < participants_) {
            if (++spins > SPINS) {
                PollCheckpoint();
                std::this_thread::yield();
            }
        }
        body_ = nullptr;
        if (error_) {
            std::exception_ptr error = error_;
            error_ = nullptr;
            failed_.store(false, std::memory_order_relaxed);
            std::rethrow_exception(error);
        }
    }

    /** @brief True once any participant has thrown in the current step. */
    bool Failed() const { return failed_.load(std::memory_order_relaxed); }

private:
    static constexpr std::size_t SPINS = 2000;
    static constexpr std::size_t YIELDS = 2000;

    void Execute(std::size_t index) {
        try {
            (*body_)(index);
        } catch (const chem::detail::RunStopped&) {
            // A worker leaves the step because another participant's exception
            // ended it. The calling thread is told to only by an outer run.
            if (index == 0) {
                Fail();
            }
        } catch (...) {
            Fail();
        }
    }

    // Records the exception being handled, if it is the step's first.
    void Fail() {
        std::scoped_lock lock(error_mutex_);
        if (!error_) {
            error_ = std::current_exception();
        }
        failed_.store(true, std::memory_order_relaxed);
    }

    // After a failure the step only waits for its participants, and polling
    // could only lose the exception of a second call.
    void PollCheckpoint() {
        if (checkpoint_ == nullptr || Failed()) {
            return;
        }
        try {
            checkpoint_->Poll(chem::detail::CheckpointScope::Clock::now());
        } catch (...) {
            Fail();
        }
    }

    void WorkerLoop(std::size_t index) {
        const chem::detail::StopScope stop(checkpoint_ != nullptr ? &failed_ : nullptr);
        uint64_t seen = 0;
        while (true) {
            seen = WaitForGeneration(seen);
            if (stop_.load(std::memory_order_acquire)) {
                return;
            }
            Execute(index);
            arrived_.fetch_add(1, std::memory_order_acq_rel);
        }
    }

    uint64_t WaitForGeneration(uint64_t seen) {
        for (std::size_t i = 0; i < SPINS; ++i) {
            const uint64_t now = generation_.load(std::memory_order_acquire);
            if (now != seen) {
                return now;
            }
        }
        for (std::size_t i = 0; i < YIELDS; ++i) {
            const uint64_t now = generation_.load(std::memory_order_acquire);
            if (now != seen) {
                return now;
            }
            std::this_thread::yield();
        }
        std::unique_lock<std::mutex> lock(mutex_);
        wake_.wait(lock, [&] { return generation_.load(std::memory_order_acquire) != seen; });
        return generation_.load(std::memory_order_acquire);
    }

    // The increment happens under the mutex so a worker that has checked the
    // predicate but not yet slept cannot miss the notification.
    void Publish() {
        {
            std::scoped_lock lock(mutex_);
            generation_.fetch_add(1, std::memory_order_acq_rel);
        }
        wake_.notify_all();
    }

    void Stop() {
        stop_.store(true, std::memory_order_release);
        Publish();
        for (std::thread& thread : threads_) {
            if (thread.joinable()) {
                thread.join();
            }
        }
        threads_.clear();
    }

    const std::size_t participants_;
    chem::detail::CheckpointScope* const checkpoint_;
    std::vector<std::thread> threads_;
    // Each on its own cache line: idle threads poll generation_, finishing
    // threads write arrived_, and every chunk claim reads failed_.
    alignas(64) std::atomic<uint64_t> generation_{0};
    alignas(64) std::atomic<std::size_t> arrived_{0};
    alignas(64) std::atomic<bool> failed_{false};
    alignas(64) std::atomic<bool> stop_{false};
    std::mutex mutex_;
    std::condition_variable wake_;
    std::mutex error_mutex_;
    std::exception_ptr error_;
    const std::function<void(std::size_t)>* body_ = nullptr;
};

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_STEP_TEAM_H
