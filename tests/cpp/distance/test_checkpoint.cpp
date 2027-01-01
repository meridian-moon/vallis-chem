/**
 * @file test_checkpoint.cpp
 * @brief A checkpoint on the calling thread stops the runs of the thread pool.
 */

#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "detail/interruption.h"
#include "detail/thread_pool.h"
#include "vallis/chem/detail/checkpoint.h"
#include "vallis/chem/distance/cdist.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/fingerprint_comparison.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::detail::test {

namespace {

using Clock = CheckpointScope::Clock;

constexpr auto MS = std::chrono::milliseconds(1);

// Not a std::exception, as the checkpoint of the Python extensions throws.
struct Stop {};

[[noreturn]] void throw_stop() {
    // NOLINTNEXTLINE(bugprone-std-exception-baseclass)
    throw Stop{};
}

// The runs below take seconds when nothing stops them, so a test that fails
// ends too.
constexpr auto LIMIT = std::chrono::milliseconds(1500);

struct SlowRun {
    std::atomic<std::size_t> started{0};
    std::atomic<std::size_t> finished{0};

    void Item() {
        started.fetch_add(1);
        std::this_thread::sleep_for(2 * MS);
        finished.fetch_add(1);
    }
};

class SlowComparison : public distance::Comparison {
public:
    SlowComparison(std::size_t n, std::atomic<std::size_t>& calls) : n_(n), calls_(&calls) {}

    double Compare(std::size_t i, std::size_t j) override {
        calls_->fetch_add(1);
        std::this_thread::sleep_for(2 * MS);
        return static_cast<double>(i + j);
    }
    bool RunsOpenEyeCode() const override { return false; }
    std::unique_ptr<distance::Comparison> Clone() const override {
        return std::make_unique<SlowComparison>(*this);
    }
    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "slow"; }

private:
    std::size_t n_;
    std::atomic<std::size_t>* calls_;
};

template <typename Run>
Clock::duration time_of(Run&& run) {
    const auto begin = Clock::now();
    run();
    return Clock::now() - begin;
}

} // namespace

TEST(CheckpointScopeTest, RestoresTheScopeItReplaced) {
    EXPECT_EQ(CheckpointScope::Current(), nullptr);
    {
        CheckpointScope outer([] {});
        EXPECT_EQ(CheckpointScope::Current(), &outer);
        {
            CheckpointScope inner([] {});
            EXPECT_EQ(CheckpointScope::Current(), &inner);
            {
                CheckpointScope none{Checkpoint{}};
                EXPECT_EQ(CheckpointScope::Current(), nullptr);
            }
            EXPECT_EQ(CheckpointScope::Current(), &inner);
        }
        EXPECT_EQ(CheckpointScope::Current(), &outer);
        std::thread([] { EXPECT_EQ(CheckpointScope::Current(), nullptr); }).join();
    }
    EXPECT_EQ(CheckpointScope::Current(), nullptr);
}

TEST(CheckpointScopeTest, IsCalledAtMostOnceAnInterval) {
    std::size_t calls = 0;
    CheckpointScope scope([&] { ++calls; });
    const auto due = scope.NextCall();
    scope.Poll(due - MS);
    EXPECT_EQ(calls, 0u);
    scope.Poll(due);
    EXPECT_EQ(calls, 1u);
    EXPECT_EQ(scope.NextCall(), due + CheckpointScope::INTERVAL);
    scope.Poll(due + MS);
    EXPECT_EQ(calls, 1u);
}

TEST(InterruptionPointTest, HidesTheStopFlagOfAWorkerInACallOfItsOwn) {
    const std::atomic<bool> stopped{true};
    const StopScope worker(&stopped);
    EXPECT_THROW(InterruptionPoint{}.Check(), RunStopped);
    {
        CheckpointScope call([] {});
        EXPECT_NO_THROW(InterruptionPoint{}.Check());
    }
    EXPECT_THROW(InterruptionPoint{}.Check(), RunStopped);
}

TEST(InterruptionPointTest, NoticesACheckpointWhileCheapItemsGoBy) {
    CheckpointScope scope(throw_stop);
    InterruptionPoint interruption;
    const auto elapsed = time_of([&] {
        EXPECT_THROW(
            {
                const auto give_up = Clock::now() + LIMIT;
                while (Clock::now() < give_up) {
                    interruption.Check();
                }
            },
            Stop);
    });
    EXPECT_GE(elapsed, CheckpointScope::INTERVAL);
    EXPECT_LT(elapsed, LIMIT);
}

class CheckpointRun : public ::testing::TestWithParam<std::size_t> {};

INSTANTIATE_TEST_SUITE_P(Workers, CheckpointRun, ::testing::Values(1, 2, 8));

TEST_P(CheckpointRun, AThrowingCheckpointStopsAParallelFor) {
    const std::size_t workers = GetParam();
    const auto caller = std::this_thread::get_id();
    std::atomic<std::size_t> checkpoint_calls{0};
    SlowRun run;
    CheckpointScope scope([&] {
        EXPECT_EQ(std::this_thread::get_id(), caller);
        checkpoint_calls.fetch_add(1);
        throw_stop();
    });
    const std::size_t items = 1000 * workers;
    const auto elapsed = time_of([&] {
        EXPECT_THROW(
            ParallelFor(0, items, 1, workers, [&](std::size_t, std::size_t) { run.Item(); }), Stop);
    });
    // The first exception ends the polling too.
    EXPECT_EQ(checkpoint_calls.load(), 1u);
    EXPECT_LT(elapsed, LIMIT);
    EXPECT_GT(run.started.load(), 0u);
    EXPECT_LT(run.started.load(), items);
    // Every worker finished its item, and none is left to start another.
    EXPECT_EQ(run.started.load(), run.finished.load());
    const std::size_t started = run.started.load();
    std::this_thread::sleep_for(10 * MS);
    EXPECT_EQ(run.started.load(), started);
}

TEST_P(CheckpointRun, AThrowingCheckpointStopsInTheMiddleOfAChunk) {
    const std::size_t workers = GetParam();
    SlowRun run;
    CheckpointScope scope(throw_stop);
    const std::size_t chunk = 1000;
    const auto elapsed = time_of([&] {
        EXPECT_THROW(ParallelFor(0, chunk * workers, chunk, workers,
                                 [&](std::size_t begin, std::size_t end) {
                                     InterruptionPoint interruption;
                                     for (std::size_t i = begin; i < end; ++i) {
                                         interruption.Check();
                                         run.Item();
                                     }
                                 }),
                     Stop);
    });
    EXPECT_LT(elapsed, LIMIT);
    EXPECT_EQ(run.started.load(), run.finished.load());
}

TEST_P(CheckpointRun, AQuietCheckpointChangesNothing) {
    const std::size_t workers = GetParam();
    std::size_t checkpoint_calls = 0;
    CheckpointScope scope([&] { ++checkpoint_calls; });
    std::vector<int> hits(100 * workers, 0);
    ParallelFor(0, hits.size(), 7, workers, [&](std::size_t begin, std::size_t end) {
        InterruptionPoint interruption;
        for (std::size_t i = begin; i < end; ++i) {
            interruption.Check();
            std::this_thread::sleep_for(2 * MS);
            ++hits[i];
        }
    });
    EXPECT_EQ(hits, std::vector<int>(hits.size(), 1));
    EXPECT_GT(checkpoint_calls, 0u);
}

TEST_P(CheckpointRun, AShortRunNeitherCallsTheCheckpointNorWaitsForIt) {
    const std::size_t workers = GetParam();
    // The fastest of a few, as a loaded machine can delay any one of them.
    auto fastest = Clock::duration::max();
    for (int i = 0; i < 20; ++i) {
        std::size_t checkpoint_calls = 0;
        const auto elapsed = time_of([&] {
            CheckpointScope scope([&] { ++checkpoint_calls; });
            ParallelFor(0, 64, 1, workers, [](std::size_t, std::size_t) {});
        });
        if (elapsed < CheckpointScope::INTERVAL) {
            EXPECT_EQ(checkpoint_calls, 0u);
        }
        fastest = std::min(fastest, elapsed);
    }
    EXPECT_LT(fastest, CheckpointScope::INTERVAL / 2);
}

TEST_P(CheckpointRun, TheFirstExceptionWins) {
    const std::size_t workers = GetParam();
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(ParallelFor(0, 100 * workers, 1, workers,
                             [](std::size_t, std::size_t) { throw std::runtime_error("body"); }),
                 std::runtime_error);
}

TEST(CheckpointParallelFor, WorkersHaveNoCheckpoint) {
    CheckpointScope scope([] {});
    std::atomic<std::size_t> with_checkpoint{0};
    ParallelFor(0, 8, 1, 4, [&](std::size_t, std::size_t) {
        with_checkpoint += CheckpointScope::Current() != nullptr;
        // A nested run on a worker: nothing polls, and nothing may be lost.
        std::atomic<std::size_t> nested{0};
        ParallelFor(0, 8, 1, 2, [&](std::size_t, std::size_t) { ++nested; });
        EXPECT_EQ(nested.load(), 8u);
    });
    EXPECT_EQ(with_checkpoint.load(), 0u);
}

TEST(CheckpointParallelFor, ANestedRunOnAWorkerStopsWithTheOuterOne) {
    // The nested run has one worker, so it is on the outer worker's thread and
    // reads the outer run's flag; the exception that reaches the caller is the
    // checkpoint's all the same.
    SlowRun run;
    CheckpointScope scope(throw_stop);
    const auto elapsed = time_of([&] {
        EXPECT_THROW(ParallelFor(0, 2, 1, 2,
                                 [&](std::size_t, std::size_t) {
                                     ParallelFor(0, 1000, 1, 1,
                                                 [&](std::size_t, std::size_t) { run.Item(); });
                                 }),
                     Stop);
    });
    EXPECT_LT(elapsed, LIMIT);
}

TEST(CheckpointParallelFor, ACancelledTokenStillReturnsNormally) {
    std::size_t checkpoint_calls = 0;
    CheckpointScope scope([&] { ++checkpoint_calls; });
    CancellationToken token;
    std::atomic<std::size_t> items{0};
    EXPECT_NO_THROW(ParallelFor(
        0, 4000, 1000, 4,
        [&](std::size_t begin, std::size_t end) {
            InterruptionPoint interruption;
            for (std::size_t i = begin; i < end; ++i) {
                interruption.Check();
                if (items.fetch_add(1) == 10) {
                    token.Cancel();
                }
                std::this_thread::sleep_for(MS);
            }
        },
        &token));
    EXPECT_LT(items.load(), 4000u);
}

// --- the drivers ---

TEST_P(CheckpointRun, StopsAPdistInTheMiddleOfAChunk) {
    const std::size_t workers = GetParam();
    std::atomic<std::size_t> calls{0};
    SlowComparison comparison(100, calls);
    distance::DenseStorage storage(100);
    distance::PDistOptions options;
    options.num_threads = workers;
    options.chunk_size = 4950 / workers + 1;
    CheckpointScope scope(throw_stop);
    const auto elapsed =
        time_of([&] { EXPECT_THROW(distance::pdist(comparison, storage, options), Stop); });
    EXPECT_LT(elapsed, LIMIT);
    EXPECT_LT(calls.load(), 4950u);
}

TEST_P(CheckpointRun, StopsACdistInTheMiddleOfAChunk) {
    const std::size_t workers = GetParam();
    std::atomic<std::size_t> calls{0};
    SlowComparison comparison(140, calls);
    std::vector<double> output(std::size_t{70} * 70);
    distance::CDistOptions options;
    options.num_threads = workers;
    options.chunk_size = output.size() / workers + 1;
    CheckpointScope scope(throw_stop);
    const auto elapsed = time_of(
        [&] { EXPECT_THROW(distance::cdist(comparison, 70, output.data(), options), Stop); });
    EXPECT_LT(elapsed, LIMIT);
    EXPECT_LT(calls.load(), output.size());
}

TEST(CheckpointDrivers, AFingerprintKernelPassesTheExceptionOnUnchanged) {
    // The kernels report a std::exception as a ComparisonError, which an
    // interruption must not become.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CC(=O)Nc1ccc(O)cc1"));
    // One worker needs well over an interval for the 12 million pairs.
    const std::vector<OEChem::OEMolBase*> mols(5000, &static_cast<OEChem::OEMolBase&>(mol));
    distance::FingerprintComparison comparison(mols);
    distance::DenseStorage storage(mols.size());
    distance::PDistOptions options;
    options.num_threads = 1;
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(distance::pdist(comparison, storage, options), Stop);
}

} // namespace vallis::chem::detail::test
