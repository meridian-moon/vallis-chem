#include <gtest/gtest.h>

#include "detail/thread_pool.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <limits>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

namespace vallis::chem::detail::test {

namespace {

constexpr std::size_t SIZE_LIMIT = std::numeric_limits<std::size_t>::max();

// Tells the expected exception apart from any the library itself could throw.
class BodyError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Waits for another thread, but not forever: a loop that fails to stop its workers
// should fail its test, not hang the suite.
template <typename Condition>
bool wait_until(Condition condition) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (!condition()) {
        if (std::chrono::steady_clock::now() > deadline) {
            return false;
        }
        std::this_thread::yield();
    }
    return true;
}

// Counts spawns through the same launcher ParallelFor uses, so the worker cap
// is checked deterministically rather than by racing against thread exit.
std::size_t count_launched_workers(std::size_t num_threads, std::size_t total_chunks) {
    std::size_t spawn_count = 0;
    launch_workers(
        num_threads, total_chunks,
        [&spawn_count]() {
            ++spawn_count;
            return std::thread([]() {});
        },
        []() {});
    return spawn_count;
}

} // namespace

TEST(ThreadPoolTest, ConstructDefault) {
    EXPECT_GT(resolve_worker_count(0, 0), 0u);
    EXPECT_EQ(resolve_worker_count(0, 0),
              std::max<std::size_t>(1, std::thread::hardware_concurrency()));
}

TEST(ThreadPoolTest, ConstructExplicitThreads) { EXPECT_EQ(resolve_worker_count(4, 0), 4u); }

TEST(ThreadPoolTest, ParallelForExecutesAllItems) {
    std::atomic<std::size_t> count{0};
    ParallelFor(0, 1000, 64, 4,
                [&count](std::size_t begin, std::size_t end) { count += (end - begin); });
    EXPECT_EQ(count.load(), 1000u);
}

TEST(ThreadPoolTest, ParallelForCorrectResults) {
    std::vector<int> results(100, 0);
    ParallelFor(0, 100, 10, 4, [&results](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            results[i] = static_cast<int>(i * 2);
        }
    });
    for (std::size_t i = 0; i < 100; ++i) {
        EXPECT_EQ(results[i], static_cast<int>(i * 2));
    }
}

TEST(ThreadPoolTest, CancelStopsExecution) {
    CancellationToken token;
    std::atomic<std::size_t> count{0};
    ParallelFor(
        0, 100000, 1, 2,
        [&token, &count](std::size_t, std::size_t) {
            count++;
            if (count > 100) {
                token.Cancel();
            }
        },
        &token);
    EXPECT_TRUE(token.IsCancelled());
    EXPECT_LT(count.load(), 100000u);
}

TEST(ThreadPoolTest, ExceptionPropagation) {
    EXPECT_THROW(ParallelFor(0, 100, 10, 2,
                             [](std::size_t begin, std::size_t) {
                                 if (begin == 50) {
                                     throw BodyError("test error");
                                 }
                             }),
                 BodyError);
}

TEST(ThreadPoolLaunchTest, PropagatesTheSpawnFailure) {
    std::atomic<std::size_t> spawn_count{0};
    std::atomic<bool> failure_callback_ran{false};
    std::atomic<std::size_t> threads_exited{0};

    auto spawn = [&]() {
        const std::size_t count = spawn_count.fetch_add(1);
        if (count == 2) {
            throw std::system_error(
                std::make_error_code(std::errc::resource_unavailable_try_again));
        }
        return std::thread([&threads_exited]() { threads_exited.fetch_add(1); });
    };

    try {
        launch_threads(5, spawn, [&]() { failure_callback_ran.store(true); });
        FAIL() << "Expected std::system_error";
    } catch (const std::system_error& e) {
        EXPECT_EQ(e.code(), std::errc::resource_unavailable_try_again);
    }

    EXPECT_TRUE(failure_callback_ran.load());
    EXPECT_EQ(threads_exited.load(), 2u);
    EXPECT_EQ(spawn_count.load(), 3u);
}

TEST(ThreadPoolLaunchTest, JoinsAllThreadsOnSuccess) {
    std::atomic<std::size_t> threads_exited{0};
    std::atomic<bool> failure_callback_ran{false};

    launch_threads(
        4, [&]() { return std::thread([&threads_exited]() { threads_exited.fetch_add(1); }); },
        [&]() { failure_callback_ran.store(true); });

    EXPECT_EQ(threads_exited.load(), 4u);
    EXPECT_FALSE(failure_callback_ran.load());
}

TEST(ThreadPoolLaunchTest, StartsNoMoreWorkersThanChunks) {
    EXPECT_EQ(count_launched_workers(8, 2), 2u);
}

TEST(ThreadPoolLaunchTest, StartsTheFullPoolWhenChunksAreAbundant) {
    EXPECT_EQ(count_launched_workers(4, 100), 4u);
}

TEST(ThreadPoolLaunchTest, StartsNoWorkersForZeroChunks) {
    EXPECT_EQ(count_launched_workers(8, 0), 0u);
}

TEST(ThreadPoolTest, ParallelForWithFewerChunksThanThreadsCoversTheRange) {
    std::vector<int> hits(20, 0);
    ParallelFor(0, 20, 10, 8, [&hits](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            hits[i] += 1;
        }
    });
    for (std::size_t i = 0; i < hits.size(); ++i) {
        EXPECT_EQ(hits[i], 1) << "item " << i;
    }
}

TEST(ThreadPoolTest, OneThreadRunsEveryChunkOnTheCallingThreadInOrder) {
    const std::thread::id caller = std::this_thread::get_id();
    std::vector<std::size_t> begins;
    std::set<std::thread::id> seen;
    ParallelFor(0, 10, 3, 1, [&](std::size_t begin, std::size_t) {
        begins.push_back(begin);
        seen.insert(std::this_thread::get_id());
    });
    EXPECT_EQ(seen, std::set<std::thread::id>{caller});
    EXPECT_EQ(begins, (std::vector<std::size_t>{0, 3, 6, 9}));
}

TEST(ThreadPoolTest, OneThreadPropagatesABodyException) {
    EXPECT_THROW(
        ParallelFor(0, 4, 1, 1, [](std::size_t, std::size_t) { throw std::runtime_error("boom"); }),
        std::runtime_error);
}

TEST(ThreadPoolTest, OneThreadIsCancelledAfterABodyException) {
    // ParallelFor promises that a body exception cancels the caller's token; the
    // calling-thread path must keep that promise as the worker path does.
    CancellationToken token;
    std::size_t calls = 0;
    EXPECT_THROW(ParallelFor(
                     0, 4, 1, 1,
                     [&](std::size_t, std::size_t) {
                         ++calls;
                         throw std::runtime_error("boom");
                     },
                     &token),
                 std::runtime_error);
    EXPECT_EQ(calls, 1u);
    EXPECT_TRUE(token.IsCancelled());
}

TEST(ThreadPoolTest, OneThreadDoesNoWorkAfterCancel) {
    CancellationToken token;
    token.Cancel();
    std::size_t calls = 0;
    ParallelFor(0, 4, 1, 1, [&](std::size_t, std::size_t) { ++calls; }, &token);
    EXPECT_EQ(calls, 0u);
}

TEST(ThreadPoolTest, TwoThreadsRunOffTheCallingThread) {
    const std::thread::id caller = std::this_thread::get_id();
    std::mutex mutex;
    std::set<std::thread::id> seen;
    ParallelFor(0, 8, 1, 2, [&](std::size_t, std::size_t) {
        const std::scoped_lock lock(mutex);
        seen.insert(std::this_thread::get_id());
    });
    EXPECT_EQ(seen.count(caller), 0u);
}

TEST(ThreadPoolTest, AChunkSizeNearSizeMaxCoversTheRange) {
    for (const std::size_t threads : {std::size_t{1}, std::size_t{4}}) {
        SCOPED_TRACE(testing::Message() << "threads = " << threads);
        std::mutex mutex;
        std::vector<int> hits(6, 0);
        std::size_t chunks = 0;
        ParallelFor(0, 6, SIZE_LIMIT, threads, [&](std::size_t begin, std::size_t end) {
            const std::scoped_lock lock(mutex);
            ++chunks;
            for (std::size_t i = begin; i < end; ++i) {
                hits[i] += 1;
            }
        });
        EXPECT_EQ(chunks, 1u);
        EXPECT_EQ(hits, std::vector<int>(6, 1));
    }
}

TEST(ResolveWorkerCount, IsAtLeastOneAndAtMostTheChunkCount) {
    EXPECT_EQ(resolve_worker_count(8, 3), 3u);
    EXPECT_EQ(resolve_worker_count(3, 8), 3u);
    EXPECT_EQ(resolve_worker_count(SIZE_LIMIT, 2), 2u);
    EXPECT_EQ(resolve_worker_count(0, 1), 1u);
}

TEST(ParallelFor, OneWorkerUsesTheCallingThread) {
    const std::thread::id caller = std::this_thread::get_id();
    std::mutex mutex;
    std::vector<std::thread::id> seen;
    const auto record = [&](std::size_t, std::size_t) {
        const std::scoped_lock lock(mutex);
        seen.push_back(std::this_thread::get_id());
    };

    ParallelFor(0, 10, 1, 1, record);
    EXPECT_EQ(seen, std::vector<std::thread::id>(10, caller));

    // One chunk needs one worker, however many threads were asked for.
    seen.clear();
    ParallelFor(0, 10, 10, 8, record);
    EXPECT_EQ(seen, std::vector<std::thread::id>(1, caller));
}

TEST(ParallelFor, SeveralWorkersNeverUseTheCallingThread) {
    const std::thread::id caller = std::this_thread::get_id();
    std::atomic<std::size_t> calls{0};
    std::atomic<std::size_t> calls_on_caller{0};
    ParallelFor(0, 1000, 1, 4, [&](std::size_t, std::size_t) {
        calls.fetch_add(1);
        if (std::this_thread::get_id() == caller) {
            calls_on_caller.fetch_add(1);
        }
    });
    EXPECT_EQ(calls.load(), 1000u);
    EXPECT_EQ(calls_on_caller.load(), 0u);
}

TEST(ParallelFor, StartsNoMoreWorkersThanChunks) {
    std::mutex mutex;
    std::set<std::thread::id> seen;
    ParallelFor(0, 3, 1, 8, [&](std::size_t, std::size_t) {
        const std::scoped_lock lock(mutex);
        seen.insert(std::this_thread::get_id());
    });
    EXPECT_GE(seen.size(), 1u);
    EXPECT_LE(seen.size(), 3u);
}

TEST(ParallelFor, StartsNewThreadsForEveryCall) {
    // A caller that numbers its workers with a thread_local relies on this: a
    // reused thread would keep the number it took in an earlier call.
    std::atomic<std::size_t> reused{0};
    for (int call = 1; call <= 5; ++call) {
        ParallelFor(0, 20, 1, 4, [&reused, call](std::size_t, std::size_t) {
            thread_local const int first_call = call;
            if (first_call != call) {
                reused.fetch_add(1);
            }
        });
    }
    EXPECT_EQ(reused.load(), 0u);
}

TEST(ParallelFor, CancelledTokenStopsBeforeTheNextChunk) {
    {
        CancellationToken token;
        std::vector<std::size_t> begins;
        ParallelFor(
            0, 10, 1, 1,
            [&](std::size_t begin, std::size_t) {
                begins.push_back(begin);
                if (begin == 2) {
                    token.Cancel();
                }
            },
            &token);
        EXPECT_EQ(begins, (std::vector<std::size_t>{0, 1, 2}));
    }

    // Both workers are inside a chunk when the token is cancelled, so each
    // finishes that chunk and neither takes another.
    CancellationToken token;
    std::atomic<std::size_t> calls{0};
    std::atomic<bool> timed_out{false};
    ParallelFor(
        0, 1000, 1, 2,
        [&](std::size_t begin, std::size_t) {
            calls.fetch_add(1);
            if (begin == 0) {
                if (!wait_until([&]() { return calls.load() == 2; })) {
                    timed_out.store(true);
                }
                token.Cancel();
            } else if (!wait_until([&]() { return token.IsCancelled(); })) {
                timed_out.store(true);
            }
        },
        &token);
    EXPECT_FALSE(timed_out.load());
    EXPECT_EQ(calls.load(), 2u);

    ParallelFor(0, 1000, 1, 2, [&](std::size_t, std::size_t) { calls.fetch_add(1); }, &token);
    EXPECT_EQ(calls.load(), 2u) << "a token cancelled before the call allows no chunk";
}

TEST(ParallelFor, FirstExceptionStopsTheOthersAndIsRethrown) {
    // The second worker waits for the first one's exception to cancel the run and
    // then throws as well, so the order of the two exceptions is fixed.
    CancellationToken token;
    std::atomic<std::size_t> calls{0};
    std::atomic<bool> timed_out{false};
    std::string message;
    try {
        ParallelFor(
            0, 1000, 1, 2,
            [&](std::size_t begin, std::size_t) {
                calls.fetch_add(1);
                if (begin == 0) {
                    if (!wait_until([&]() { return calls.load() == 2; })) {
                        timed_out.store(true);
                    }
                    throw BodyError("first");
                }
                if (!wait_until([&]() { return token.IsCancelled(); })) {
                    timed_out.store(true);
                }
                throw BodyError("second");
            },
            &token);
    } catch (const BodyError& e) {
        message = e.what();
    }
    EXPECT_FALSE(timed_out.load());
    EXPECT_EQ(message, "first");
    EXPECT_EQ(calls.load(), 2u);
}

TEST(ParallelFor, AnExceptionStopsTheOthersWithoutAToken) {
    std::atomic<std::size_t> calls{0};
    EXPECT_THROW(ParallelFor(0, 1000, 1, 2,
                             [&](std::size_t begin, std::size_t) {
                                 calls.fetch_add(1);
                                 if (begin == 0) {
                                     throw BodyError("stop");
                                 }
                                 std::this_thread::sleep_for(std::chrono::milliseconds(1));
                             }),
                 BodyError);
    EXPECT_LT(calls.load(), 1000u);
}

TEST(ParallelFor, ChunkSizeNearTheMaximumVisitsEveryIndex) {
    // A begin above zero matters: begin + chunk_size wraps to an index inside the range.
    for (const std::size_t begin : {std::size_t{0}, std::size_t{5}}) {
        for (const std::size_t chunk_size : {SIZE_LIMIT, SIZE_LIMIT - 1}) {
            for (const std::size_t threads : {std::size_t{1}, std::size_t{4}}) {
                SCOPED_TRACE(testing::Message() << "begin = " << begin << ", threads = " << threads
                                                << ", chunk_size = " << chunk_size);
                std::atomic<std::size_t> visits{0};
                ParallelFor(begin, begin + 10, chunk_size, threads,
                            [&](std::size_t chunk_begin, std::size_t chunk_end) {
                                EXPECT_EQ(chunk_begin, begin);
                                visits.fetch_add(chunk_end - chunk_begin);
                                // Ends a run that would otherwise go round for ever.
                                if (visits.load() > 10) {
                                    throw BodyError("visited an index twice");
                                }
                            });
                EXPECT_EQ(visits.load(), 10u);
            }
        }
    }
}

TEST(ParallelFor, RangeEndingAtTheMaximumVisitsEveryIndex) {
    const std::size_t begin = SIZE_LIMIT - 10;
    std::mutex mutex;
    std::vector<int> hits(10, 0);
    ParallelFor(begin, SIZE_LIMIT, 3, 4, [&](std::size_t chunk_begin, std::size_t chunk_end) {
        const std::scoped_lock lock(mutex);
        if (chunk_begin < begin) {
            throw BodyError("left the range");
        }
        for (std::size_t i = chunk_begin; i < chunk_end; ++i) {
            hits[i - begin] += 1;
        }
    });
    EXPECT_EQ(hits, std::vector<int>(10, 1));
}

TEST(ParallelFor, EmptyRangeCallsNothing) {
    std::atomic<std::size_t> calls{0};
    const auto count = [&](std::size_t, std::size_t) { calls.fetch_add(1); };
    ParallelFor(0, 0, 1, 4, count);
    ParallelFor(7, 7, 1, 1, count);
    ParallelFor(8, 7, 1, 4, count);
    EXPECT_EQ(calls.load(), 0u);
}

TEST(ParallelFor, ZeroChunkSizeMeansOne) {
    std::vector<std::size_t> sizes;
    ParallelFor(0, 4, 0, 1,
                [&](std::size_t begin, std::size_t end) { sizes.push_back(end - begin); });
    EXPECT_EQ(sizes, std::vector<std::size_t>(4, 1));
}

TEST(LaunchThreads, FailedStartJoinsTheStartedThreads) {
    // The started threads run until on_failure tells them to stop, so the call can
    // return only when on_failure runs before the joins.
    std::atomic<bool> stop{false};
    std::atomic<std::size_t> stopped{0};
    std::size_t spawns = 0;
    const auto spawn = [&]() {
        if (++spawns == 3) {
            throw std::system_error(
                std::make_error_code(std::errc::resource_unavailable_try_again));
        }
        return std::thread([&]() {
            if (wait_until([&]() { return stop.load(); })) {
                stopped.fetch_add(1);
            }
        });
    };
    EXPECT_THROW(launch_threads(5, spawn, [&]() { stop.store(true); }), std::system_error);
    EXPECT_EQ(spawns, 3u);
    EXPECT_EQ(stopped.load(), 2u);
}

} // namespace vallis::chem::detail::test
