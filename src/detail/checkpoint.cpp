#include "vallis/chem/detail/checkpoint.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <utility>

#include "interruption.h"

namespace vallis::chem::detail {

namespace {

// Per thread, because a call's checkpoint must not leak to another thread's call. Kept
// here, not in a header, so that the extension modules and the library share them.
thread_local CheckpointScope* current_scope = nullptr;
thread_local const std::atomic<bool>* stop_flag = nullptr;

} // namespace

CheckpointScope::CheckpointScope(Checkpoint checkpoint)
    : checkpoint_(std::move(checkpoint)),
      next_call_(Clock::now() + INTERVAL),
      previous_(current_scope),
      previous_stop_flag_(stop_flag) {
    current_scope = checkpoint_ ? this : nullptr;
    // A scope starts a call of its own: one made from a worker's callback must not end
    // with the RunStopped that only that worker's pool understands.
    stop_flag = nullptr;
}

CheckpointScope::~CheckpointScope() {
    current_scope = previous_;
    stop_flag = previous_stop_flag_;
}

CheckpointScope* CheckpointScope::Current() noexcept { return current_scope; }

const std::atomic<bool>* current_stop_flag() noexcept { return stop_flag; }

StopScope::StopScope(const std::atomic<bool>* flag) noexcept : previous_(stop_flag) {
    stop_flag = flag;
}

StopScope::~StopScope() { stop_flag = previous_; }

InterruptionPoint::Pace InterruptionPoint::Look(const std::atomic<bool>* stop_flag,
                                                CheckpointScope* checkpoint, Pace pace) {
    // Cheap items share a look: as many as fit in WORK_PER_LOOK, by the pace of the last
    // ones. The limit bounds the wait when slow items follow cheap ones.
    constexpr std::chrono::nanoseconds WORK_PER_LOOK{16000};
    constexpr std::int64_t LIMIT = 512;
    constexpr std::int64_t GROWTH = 8;

    // Relaxed: whatever is read next is thrown away with the run.
    if (stop_flag != nullptr && stop_flag->load(std::memory_order_relaxed)) {
        // NOLINTNEXTLINE(bugprone-std-exception-baseclass)
        throw RunStopped{};
    }
    const Clock::time_point now = Clock::now();
    if (pace.last_look != Clock::time_point{}) {
        const std::int64_t elapsed = std::max<std::int64_t>(
            1, std::chrono::duration_cast<std::chrono::nanoseconds>(now - pace.last_look).count());
        pace.stride = std::clamp<std::int64_t>(pace.stride * WORK_PER_LOOK.count() / elapsed, 1,
                                               std::min(LIMIT, GROWTH * pace.stride));
    }
    pace.last_look = now;
    if (stop_flag == nullptr) {
        checkpoint->Poll(now);
    }
    return pace;
}

} // namespace vallis::chem::detail
