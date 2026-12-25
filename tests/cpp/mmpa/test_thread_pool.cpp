#include <gtest/gtest.h>

#include <atomic>
#include <chrono>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "thread_pool.h"

namespace detail = vallis::chem::detail;

namespace {

// Counts the per-worker states the helper constructs and the calls they saw.
std::atomic<int> state_constructions{0};
std::atomic<std::size_t> calls_seen_by_states{0};

struct CountedState {
    CountedState() { ++state_constructions; }
    ~CountedState() { calls_seen_by_states += calls; }
    std::size_t calls = 0;
};

struct NoState {};

} // namespace

TEST(ForEachIndex, VisitsEveryIndexExactlyOnceForEveryWorkerCount) {
    for (const std::size_t count :
         {std::size_t{0}, std::size_t{1}, std::size_t{7}, std::size_t{1000}}) {
        for (const unsigned int workers : {1U, 2U, 8U}) {
            std::vector<std::atomic<int>> visits(count);
            detail::for_each_index<CountedState>(count, workers,
                                                 [&visits](std::size_t i, CountedState& state) {
                                                     ++visits[i];
                                                     ++state.calls;
                                                 });
            for (std::size_t i = 0; i < count; ++i) {
                EXPECT_EQ(visits[i].load(), 1)
                    << "index " << i << " of " << count << ", " << workers << " workers";
            }
        }
    }
}

TEST(ForEachIndex, ConstructsOneStatePerWorkerAndHandsItToEveryCall) {
    const auto run = [](std::size_t count, unsigned int workers) {
        state_constructions = 0;
        calls_seen_by_states = 0;
        detail::for_each_index<CountedState>(
            count, workers, [](std::size_t, CountedState& state) { ++state.calls; });
        EXPECT_EQ(calls_seen_by_states.load(), count)
            << count << " indices, " << workers << " workers";
        return state_constructions.load();
    };
    EXPECT_EQ(run(100, 1), 1);
    EXPECT_EQ(run(100, 4), 4);
    EXPECT_EQ(run(3, 8), 3); // Never more workers than indices.
    EXPECT_EQ(run(1, 8), 1); // A single index runs serially.
    EXPECT_EQ(run(0, 8), 1);
}

TEST(ForEachIndex, RethrowsAFailureOnceTheWorkersHaveStopped) {
    for (const unsigned int workers : {1U, 4U}) {
        std::atomic<std::size_t> visited{0};
        try {
            detail::for_each_index<CountedState>(50, workers,
                                                 [&visited](std::size_t i, CountedState&) {
                                                     ++visited;
                                                     if (i == 7) {
                                                         throw std::runtime_error("index 7 failed");
                                                     }
                                                 });
            ADD_FAILURE() << "the failure must propagate with " << workers << " workers";
        } catch (const std::runtime_error& error) {
            EXPECT_EQ(std::string(error.what()), "index 7 failed");
        }
        EXPECT_GE(visited.load(), 8U);
    }
}

// mmpa's for_each_index and similarity's ParallelFor share one header; neither
// may skip or repeat an index when both run with the same worker count.
TEST(ThreadPool, ForEachIndexAndParallelForAgreeOnCoverage) {
    constexpr std::size_t COUNT = 1000;
    constexpr unsigned int WORKERS = 8;

    std::vector<std::atomic<int>> per_index(COUNT);
    detail::for_each_index<NoState>(COUNT, WORKERS,
                                    [&per_index](std::size_t i, NoState&) { ++per_index[i]; });

    std::vector<std::atomic<int>> per_chunk(COUNT);
    detail::ParallelFor(0, COUNT, 1, WORKERS, [&per_chunk](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            ++per_chunk[i];
        }
    });

    for (std::size_t i = 0; i < COUNT; ++i) {
        EXPECT_EQ(per_index[i].load(), 1) << "for_each_index, index " << i;
        EXPECT_EQ(per_chunk[i].load(), 1) << "ParallelFor, index " << i;
    }
}

TEST(ForEachIndexByWorker, EffectiveWorkerCountIsCappedByTheIndicesAndOneWhenSerial) {
    EXPECT_EQ(detail::effective_worker_count(100, 4), 4U);
    EXPECT_EQ(detail::effective_worker_count(3, 8), 3U);
    EXPECT_EQ(detail::effective_worker_count(100, 1), 1U);
    EXPECT_EQ(detail::effective_worker_count(100, 0), 1U);
    EXPECT_EQ(detail::effective_worker_count(1, 8), 1U);
    EXPECT_EQ(detail::effective_worker_count(0, 8), 1U);
}

// Per-worker sinks sized by the effective count outlive the workers, which is
// what run_all_pairs and FragmentationMethod::Analyze rely on.
TEST(ForEachIndexByWorker, VisitsEveryIndexOnceAndPassesWorkerNumbersBelowTheEffectiveCount) {
    for (const std::size_t count :
         {std::size_t{0}, std::size_t{1}, std::size_t{3}, std::size_t{1000}}) {
        for (const unsigned int workers : {1U, 2U, 8U}) {
            const unsigned int effective = detail::effective_worker_count(count, workers);
            std::vector<std::vector<std::size_t>> sinks(effective);
            std::atomic<bool> worker_out_of_range{false};
            detail::for_each_index_by_worker(count, workers,
                                             [&](unsigned int worker, std::size_t i) {
                                                 if (worker >= effective) {
                                                     worker_out_of_range = true;
                                                     return;
                                                 }
                                                 sinks[worker].push_back(i);
                                             });
            EXPECT_FALSE(worker_out_of_range.load())
                << count << " indices, " << workers << " workers";

            std::vector<int> visits(count, 0);
            for (const std::vector<std::size_t>& sink : sinks) {
                for (const std::size_t i : sink) {
                    ++visits[i];
                }
            }
            for (std::size_t i = 0; i < count; ++i) {
                EXPECT_EQ(visits[i], 1)
                    << "index " << i << " of " << count << ", " << workers << " workers";
            }
        }
    }
}

// Every worker fails on its first index, and worker 0 fails last, so a rule that
// kept the first exception to arrive would report another worker.
TEST(ForEachIndexByWorker, RethrowsTheLowestNumberedFailingWorkersException) {
    for (const unsigned int workers : {2U, 8U}) {
        try {
            detail::for_each_index_by_worker(1000, workers, [](unsigned int worker, std::size_t) {
                if (worker == 0) {
                    std::this_thread::sleep_for(std::chrono::milliseconds(50));
                }
                throw std::runtime_error("worker " + std::to_string(worker));
            });
            ADD_FAILURE() << "the failure must propagate with " << workers << " workers";
        } catch (const std::runtime_error& error) {
            EXPECT_EQ(std::string(error.what()), "worker 0") << workers << " workers";
        }
    }
}
