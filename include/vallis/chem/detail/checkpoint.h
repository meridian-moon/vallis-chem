/// \file checkpoint.h
/// \brief How a caller stops a long run from the thread that started it.

#ifndef VALLIS_CHEM_DETAIL_CHECKPOINT_H
#define VALLIS_CHEM_DETAIL_CHECKPOINT_H

#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>

namespace vallis::chem::detail {

/// \brief Called from time to time by a long run, on the thread that started it.
///
/// An exception it throws stops the run and is rethrown unchanged. An empty function
/// is never called. A batch build takes one as an argument and calls it after each chunk
/// and at least every 100 ms while it waits; \c CheckpointScope gives one to every other
/// run.
///
/// Throw a type that does not derive from \c std::exception: some of the runs report the
/// \c std::exception of a computation as an error of their own.
using Checkpoint = std::function<void()>;

/// \brief Gives the runs started on this thread a checkpoint, while the scope lives.
///
/// The parallel loops and the long serial ones call it about every \c INTERVAL, on this
/// thread only: worker threads have none, so what they start is not affected. A run that
/// ends before the first interval never calls it, and a run that ends normally does not
/// wait for the next one.
///
/// Scopes nest: the innermost is in force, and the destructor restores what the
/// constructor replaced. A scope with an empty function leaves the runs in it without a
/// checkpoint. Copy and move are deleted, because a copy's destructor would restore the
/// outer state while the original is still live, and \c operator \c new is, because a scope
/// must be destroyed on the thread that created it, in reverse order of creation.
class CheckpointScope {
public:
    using Clock = std::chrono::steady_clock;

    /// \brief The time between two calls.
    static constexpr std::chrono::milliseconds INTERVAL{50};

    explicit CheckpointScope(Checkpoint checkpoint);
    ~CheckpointScope();

    CheckpointScope(const CheckpointScope&) = delete;
    CheckpointScope& operator=(const CheckpointScope&) = delete;
    CheckpointScope(CheckpointScope&&) = delete;
    CheckpointScope& operator=(CheckpointScope&&) = delete;
    static void* operator new(std::size_t) = delete;
    static void* operator new[](std::size_t) = delete;

    /// \brief The scope in force on the calling thread, or null.
    static CheckpointScope* Current() noexcept;

    /// \brief When the checkpoint is next due.
    Clock::time_point NextCall() const noexcept { return next_call_; }

    /// \brief Call the checkpoint if it is due.
    ///
    /// \param now The current time.
    /// \throws Whatever the checkpoint throws.
    void Poll(Clock::time_point now) {
        if (now >= next_call_) {
            next_call_ = now + INTERVAL;
            checkpoint_();
        }
    }

private:
    Checkpoint checkpoint_;
    Clock::time_point next_call_;
    CheckpointScope* previous_;
    const std::atomic<bool>* previous_stop_flag_;
};

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_DETAIL_CHECKPOINT_H
