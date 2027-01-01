/// \file interruption.h
/// \brief How a loop notices, item by item, that its run is to stop.

#ifndef VALLIS_CHEM_SRC_DETAIL_INTERRUPTION_H
#define VALLIS_CHEM_SRC_DETAIL_INTERRUPTION_H

#include <atomic>
#include <chrono>
#include <cstdint>
#include <limits>

#include "vallis/chem/detail/checkpoint.h"

namespace vallis::chem::detail {

/// \brief Thrown on a worker thread to leave a loop whose run has been stopped.
///
/// The thread that stopped the run has the exception to report, so the pool drops this
/// one. It does not derive from \c std::exception, which keeps it out of the handlers that
/// turn a computation's errors into errors of their own.
struct RunStopped {};

/// \brief The flag that stops the loops of the calling thread, or null.
const std::atomic<bool>* current_stop_flag() noexcept;

/// \brief Gives the loops of a worker thread the flag that stops them, while it lives.
class StopScope {
public:
    /// \param stop_flag The flag, which must outlive the scope; null for none.
    explicit StopScope(const std::atomic<bool>* stop_flag) noexcept;
    ~StopScope();

    StopScope(const StopScope&) = delete;
    StopScope& operator=(const StopScope&) = delete;

private:
    const std::atomic<bool>* previous_;
};

/// \brief Lets a loop whose items can be slow stop between two of them.
///
/// The pool looks for a stop only between chunks, and a chunk can hold minutes of work.
/// Construct one before the loop, on the thread that runs it, and call \c Check() once an
/// item. On a worker of an interruptible run that looks at the run's stop flag, and on a
/// thread that has a \c CheckpointScope it calls the checkpoint when that is due. Otherwise
/// it does nothing.
class InterruptionPoint {
public:
    InterruptionPoint() noexcept
        : stop_flag_(current_stop_flag()),
          checkpoint_(CheckpointScope::Current()),
          until_look_(stop_flag_ == nullptr && checkpoint_ == nullptr ? NEVER : 1) {}

    /// \throws RunStopped On a worker whose run has been stopped.
    /// \throws Whatever the checkpoint throws.
    void Check() {
        // All that the cheapest loops can afford: comparing two fingerprints takes 30 ns, and
        // a null test and an atomic load for each add 5 percent to that.
        if (--until_look_ == 0) {
            pace_ = Look(stop_flag_, checkpoint_, pace_);
            until_look_ = pace_.stride;
        }
    }

private:
    using Clock = CheckpointScope::Clock;

    struct Pace {
        std::int64_t stride = 1;
        Clock::time_point last_look{};
    };

    static constexpr std::int64_t NEVER = std::numeric_limits<std::int64_t>::max();

    // Looks at the flag, or else calls the checkpoint if it is due, and returns the pace for
    // the next items. It is given the members by value, so that a loop can keep them in
    // registers: once their address is taken, every call in the loop writes them back.
    static Pace Look(const std::atomic<bool>* stop_flag, CheckpointScope* checkpoint, Pace pace);

    const std::atomic<bool>* stop_flag_;
    CheckpointScope* checkpoint_;
    std::int64_t until_look_;
    Pace pace_;
};

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_INTERRUPTION_H
