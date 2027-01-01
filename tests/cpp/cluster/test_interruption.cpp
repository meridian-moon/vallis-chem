/**
 * @file test_interruption.cpp
 * @brief A checkpoint on the calling thread stops every clustering run.
 *
 * tests/cpp/distance/test_checkpoint.cpp covers the checkpoint and the thread
 * pool. Here, each function that takes a comparison is given pairs that take a
 * fifth of a millisecond, all of them in one chunk a worker, and each long loop
 * over a matrix or over fingerprints an input that takes longer than the
 * checkpoint's interval.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include "cluster/step_team.h"
#include "detail/interruption.h"
#include "isim_test_support.h"
#include "vallis/chem/cluster/agglomerative.h"
#include "vallis/chem/cluster/bitbirch.h"
#include "vallis/chem/cluster/butina.h"
#include "vallis/chem/cluster/dbscan.h"
#include "vallis/chem/cluster/diversity_selection.h"
#include "vallis/chem/cluster/hdbscan.h"
#include "vallis/chem/cluster/jarvis_patrick.h"
#include "vallis/chem/cluster/k_medoids.h"
#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/leiden.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/cluster/sar_coherence.h"
#include "vallis/chem/cluster/set_diversity.h"
#include "vallis/chem/cluster/sphere_exclusion.h"
#include "vallis/chem/detail/checkpoint.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/facts.h"
#include "vallis/chem/distance/storage.h"

namespace {

using vallis::chem::detail::CheckpointScope;
using vallis::chem::detail::InterruptionPoint;
namespace cluster = vallis::chem::cluster;
namespace distance = vallis::chem::distance;

// Not a std::exception, as the checkpoint of the Python extensions throws.
struct Stop {};

[[noreturn]] void throw_stop() {
    // NOLINTNEXTLINE(bugprone-std-exception-baseclass)
    throw Stop{};
}

constexpr std::size_t ITEMS = 160;
constexpr std::size_t PAIRS = ITEMS * (ITEMS - 1) / 2;
constexpr std::size_t ONE_CHUNK = 1000000;

// Points on a ring, so that no algorithm finishes early on a trivial input.
double ring(std::size_t i, std::size_t j) {
    const double gap = std::abs(static_cast<double>(i) - static_cast<double>(j)) / ITEMS;
    return std::min(gap, 1.0 - gap);
}

class SlowComparison : public distance::Comparison {
public:
    explicit SlowComparison(std::atomic<std::size_t>& calls) : calls_(&calls) {}

    double Compare(std::size_t i, std::size_t j) override {
        calls_->fetch_add(1);
        std::this_thread::sleep_for(std::chrono::microseconds(200));
        return ring(i, j);
    }
    distance::Facts Facts() const override {
        distance::Facts facts;
        facts.is_distance = distance::Capability::YES;
        facts.zero_self = distance::Capability::YES;
        facts.triangle = distance::Capability::YES;
        return facts;
    }
    bool RunsOpenEyeCode() const override { return false; }
    bool IsRepeatable() const override { return true; }
    std::unique_ptr<distance::Comparison> Clone() const override {
        return std::make_unique<SlowComparison>(*this);
    }
    std::size_t Size() const override { return ITEMS; }
    std::string ComparisonName() const override { return "slow"; }

private:
    std::atomic<std::size_t>* calls_;
};

struct Case {
    std::string name;
    std::function<void(distance::Comparison&, std::size_t workers, std::size_t chunk)> run;
};

template <typename Options>
Options parallel(std::size_t workers, std::size_t chunk) {
    Options options;
    options.num_threads = workers;
    options.chunk_size = chunk;
    return options;
}

std::vector<double> ramp() {
    std::vector<double> values(ITEMS);
    for (std::size_t i = 0; i < ITEMS; ++i) {
        values[i] = static_cast<double>(i % 7);
    }
    return values;
}

cluster::Result two_halves() {
    std::vector<cluster::Label> labels(ITEMS);
    for (std::size_t i = 0; i < ITEMS; ++i) {
        labels[i] = i < ITEMS / 2 ? 0 : 1;
    }
    return {labels, cluster::labels_to_clusters(labels)};
}

std::vector<Case> cases() {
    std::vector<Case> all;
    all.push_back({"butina", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::ButinaOptions>(workers, chunk);
                       options.distance_threshold = 0.1;
                       cluster::butina(comparison, options);
                   }});
    all.push_back({"dbscan", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::DBSCANOptions>(workers, chunk);
                       options.eps = 0.1;
                       cluster::dbscan(comparison, options);
                   }});
    all.push_back({"hdbscan", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       cluster::hdbscan(comparison,
                                        parallel<cluster::HDBSCANOptions>(workers, chunk));
                   }});
    all.push_back({"single_linkage", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::AgglomerativeOptions>(workers, chunk);
                       options.linkage = cluster::AgglomerativeLinkageMethod::SINGLE;
                       cluster::agglomerative(comparison, options);
                   }});
    all.push_back({"knn_graph", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::KNNGraphOptions>(workers, chunk);
                       options.k = 5;
                       cluster::knn_graph(comparison, options);
                   }});
    all.push_back({"jarvis_patrick", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::JarvisPatrickOptions>(workers, chunk);
                       options.k = 5;
                       options.kmin = 2;
                       cluster::jarvis_patrick(comparison, options);
                   }});
    all.push_back({"leiden", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::LeidenOptions>(workers, chunk);
                       options.k = 5;
                       cluster::leiden(comparison, options);
                   }});
    all.push_back({"sphere_exclusion_input_order",
                   [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::SphereExclusionOptions>(workers, chunk);
                       options.distance_threshold = 0.001;
                       cluster::sphere_exclusion(comparison, options);
                   }});
    all.push_back(
        {"sphere_exclusion_nearest", [](auto& comparison, std::size_t workers, std::size_t chunk) {
             auto options = parallel<cluster::SphereExclusionOptions>(workers, chunk);
             options.distance_threshold = 0.001;
             options.assignment = cluster::SphereAssignment::NEAREST;
             cluster::sphere_exclusion(comparison, options);
         }});
    all.push_back({"k_medoids", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::KMedoidsOptions>(workers, chunk);
                       options.n_clusters = 4;
                       cluster::k_medoids(comparison, options);
                   }});
    all.push_back({"maxmin", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       auto options = parallel<cluster::MaxMinOptions>(workers, chunk);
                       options.count = ITEMS;
                       cluster::maxmin_select(comparison, options);
                   }});
    for (const auto method :
         {cluster::CirclesMethod::MAX_MIN, cluster::CirclesMethod::SEQUENTIAL}) {
        all.push_back(
            {method == cluster::CirclesMethod::MAX_MIN ? "circles_maxmin" : "circles_sequential",
             [method](auto& comparison, std::size_t workers, std::size_t chunk) {
                 auto options = parallel<cluster::CirclesOptions>(workers, chunk);
                 options.method = method;
                 cluster::circles(comparison, 0.001, options);
             }});
    }
    all.push_back({"vendi", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       cluster::vendi_score(comparison,
                                            parallel<cluster::VendiOptions>(workers, chunk));
                   }});
    all.push_back({"logdet", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       cluster::logdet_diversity(comparison,
                                                 parallel<cluster::LogDetOptions>(workers, chunk));
                   }});
    all.push_back(
        {"activity_landscape", [](auto& comparison, std::size_t workers, std::size_t chunk) {
             cluster::activity_landscape(
                 comparison, ramp(), parallel<cluster::ActivityLandscapeOptions>(workers, chunk));
         }});
    all.push_back({"modelability", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       std::vector<std::string> classes(ITEMS, "a");
                       classes[0] = "b";
                       cluster::modelability(
                           comparison, classes,
                           parallel<cluster::ModelabilityOptions>(workers, chunk));
                   }});
    all.push_back(
        {"modelability_one_class", [](auto& comparison, std::size_t workers, std::size_t chunk) {
             cluster::modelability(comparison, std::vector<std::string>(ITEMS, "a"),
                                   parallel<cluster::ModelabilityOptions>(workers, chunk));
         }});
    all.push_back({"report", [](auto& comparison, std::size_t workers, std::size_t chunk) {
                       cluster::report(two_halves(), comparison,
                                       parallel<cluster::ReportOptions>(workers, chunk));
                   }});
    return all;
}

using Parameters = std::tuple<Case, std::size_t>;

class InterruptedComparisonRun : public ::testing::TestWithParam<Parameters> {};

INSTANTIATE_TEST_SUITE_P(Calls, InterruptedComparisonRun,
                         ::testing::Combine(::testing::ValuesIn(cases()), ::testing::Values(1, 4)),
                         [](const ::testing::TestParamInfo<Parameters>& info) {
                             return std::get<0>(info.param).name + "_" +
                                    std::to_string(std::get<1>(info.param));
                         });

TEST_P(InterruptedComparisonRun, StopsWithTheCheckpointsException) {
    const auto& [test_case, workers] = GetParam();
    for (const std::size_t chunk : {ONE_CHUNK, PAIRS / workers}) {
        std::atomic<std::size_t> calls{0};
        SlowComparison comparison(calls);
        CheckpointScope scope(throw_stop);
        EXPECT_THROW(test_case.run(comparison, workers, chunk), Stop) << "chunk " << chunk;
        // 50 ms hold 250 pairs a worker; a loaded machine does fewer.
        EXPECT_LE(calls.load(), 1000 * workers) << "chunk " << chunk;
    }
}

// --- loops over a matrix or over fingerprints, on the calling thread ---

distance::DenseStorage random_matrix(std::size_t n) {
    // A fixed seed keeps the matrix, and so any failure, reproducible.
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(7);
    std::uniform_real_distribution<double> value(0.1, 1.0);
    distance::DenseStorage storage(n);
    double* data = storage.Data();
    for (std::size_t k = 0; k < storage.NumPairs(); ++k) {
        data[k] = value(generator);
    }
    return storage;
}

// Runs a call again until its checkpoint stops it, because an optimized build can finish one
// before the first interval has passed. It gives up after more time than that can take.
template <typename Call>
void repeat(Call&& call) {
    const auto give_up = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < give_up) {
        call();
    }
}

TEST(InterruptedMatrixRun, Agglomerative) {
    const auto storage = random_matrix(5000);
    cluster::AgglomerativeOptions options;
    options.num_threads = 1;
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::agglomerative(storage, options); }), Stop);
}

TEST(InterruptedMatrixRun, Hdbscan) {
    const auto storage = random_matrix(5000);
    cluster::HDBSCANOptions options;
    options.num_threads = 1;
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::hdbscan(storage, options); }), Stop);
}

TEST(InterruptedMatrixRun, KMedoids) {
    const auto storage = random_matrix(3000);
    cluster::KMedoidsOptions options;
    options.n_clusters = 40;
    options.num_threads = 1;
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::k_medoids(storage, options); }), Stop);
}

TEST(InterruptedMatrixRun, Report) {
    const std::size_t n = 5000;
    const auto storage = random_matrix(n);
    std::vector<cluster::Label> labels(n);
    for (std::size_t i = 0; i < n; ++i) {
        labels[i] = static_cast<cluster::Label>(i % 3);
    }
    const cluster::Result result(labels, cluster::labels_to_clusters(labels));
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::report(result, storage); }), Stop);
}

TEST(InterruptedMatrixRun, VendiEigenvalues) {
    const auto storage = random_matrix(1200);
    cluster::VendiOptions options;
    options.num_threads = 1;
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::vendi_score(storage, options); }), Stop);
}

TEST(InterruptedGraphRun, Leiden) {
    // Built outside the scope, so that only the serial engine can be stopped.
    const auto storage = random_matrix(4000);
    cluster::KNNGraphOptions graph_options;
    graph_options.k = 30;
    const cluster::KNNGraph graph = cluster::knn_graph(storage, graph_options);
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::leiden(graph, cluster::LeidenOptions{}); }), Stop);
}

TEST(InterruptedFingerprintRun, BitBirch) {
    const auto batch = isim_test::make_random_batch(4000, 1024, 11);
    cluster::BitBirchOptions options;
    options.num_threads = 1;
    CheckpointScope scope(throw_stop);
    EXPECT_THROW(repeat([&] { cluster::bitbirch(batch, options); }), Stop);
}

// --- the persistent team ---

TEST(InterruptedStepTeam, StopsAStepOnEveryParticipantAndLeavesTheTeamUsable) {
    for (const std::size_t participants : {1, 2, 8}) {
        std::size_t checkpoint_calls = 0;
        CheckpointScope scope([&] {
            if (++checkpoint_calls == 1) {
                throw_stop();
            }
        });
        cluster::detail::StepTeam team(participants);
        std::atomic<std::size_t> items{0};
        const auto step = [&](std::size_t) {
            InterruptionPoint interruption;
            for (std::size_t i = 0; i < 2000; ++i) {
                interruption.Check();
                items.fetch_add(1);
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
        };
        EXPECT_THROW(team.Run(step), Stop) << participants;
        EXPECT_LT(items.load(), 1500 * participants);
        EXPECT_FALSE(team.Failed());
        std::atomic<std::size_t> arrivals{0};
        team.Run([&](std::size_t) { arrivals.fetch_add(1); });
        EXPECT_EQ(arrivals.load(), participants);
    }
}

TEST(InterruptedStepTeam, PollsWhileTheCallerWaitsForTheOthers) {
    CheckpointScope scope(throw_stop);
    cluster::detail::StepTeam team(3);
    std::atomic<std::size_t> items{0};
    EXPECT_THROW(team.Run([&](std::size_t participant) {
        if (participant == 0) {
            return;
        }
        InterruptionPoint interruption;
        for (std::size_t i = 0; i < 2000; ++i) {
            interruption.Check();
            items.fetch_add(1);
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
    }),
                 Stop);
    EXPECT_LT(items.load(), 3000u);
}

} // namespace
