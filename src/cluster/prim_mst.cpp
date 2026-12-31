/**
 * @file prim_mst.cpp
 * @brief Dense Prim's algorithm on a persistent team of threads.
 */

#include "prim_mst.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <thread>
#include <utility>

#include "../detail/interruption.h"
#include "distance_access.h"
#include "step_team.h"
#include "threshold_graph.h"
#include "vallis/chem/distance/detail/pool_mode.h"

namespace vallis::chem::cluster::detail {

namespace {

constexpr double INFINITE_REACH = std::numeric_limits<double>::infinity();
constexpr std::size_t NO_NODE = std::numeric_limits<std::size_t>::max();

// One participant's best candidate for a step. Padded so that participants
// publishing at the same time do not share a cache line.
struct alignas(64) BestCandidate {
    double reach = INFINITE_REACH;
    std::size_t node = NO_NODE;
    std::size_t position = NO_NODE;
};

// The total order the 5.19.0 scan applied implicitly: the smallest reach, and
// among equal reaches the lowest index, which is the first one it met.
bool precedes(double reach, std::size_t node, const BestCandidate& best) {
    return reach < best.reach || (reach == best.reach && node < best.node);
}

// The domain every read passes through. -0.0 == 0.0, so the canonicalization
// changes no comparison, only the sign bit of a zero that reaches the output.
double checked_distance(double distance, bool non_negative, const std::string& caller,
                        std::size_t a, std::size_t b) {
    if (!std::isfinite(distance)) {
        throw non_finite_distance_error(caller, std::min(a, b), std::max(a, b));
    }
    if (non_negative && distance < 0.0) {
        throw negative_distance_error(caller, std::min(a, b), std::max(a, b));
    }
    return distance == 0.0 ? 0.0 : distance;
}

// read(interruption, participant, current, candidate) returns a checked
// distance. A read that can be slow checks the interruption point first; the
// step loop's own check covers one that cannot.
template <typename Read>
std::vector<HDBSCANMSTEdge> prim_kernel(std::size_t n, const PrimWeights& weights,
                                        std::size_t participants, std::size_t cutoff,
                                        const std::string& caller, Read& read) {
    std::vector<HDBSCANMSTEdge> mst;
    if (n < 2) {
        return mst;
    }
    mst.reserve(n - 1);

    // Null without core distances; the weight is the plain distance then.
    const double* const core = weights.core.empty() ? nullptr : weights.core.data();
    std::vector<double> reach(n, INFINITE_REACH);
    std::vector<std::size_t> source(n, 0);
    std::vector<std::size_t> remaining(n - 1);
    std::iota(remaining.begin(), remaining.end(), std::size_t{1});
    std::size_t current = 0;

    // The interruption point is the caller's, because a new one looks at the
    // clock for its first items and most scans are short. What the loop reads
    // is taken out of the captures first: every distance is an opaque call,
    // after which the compiler would load each captured variable again.
    auto scan = [&](chem::detail::InterruptionPoint& interruption, std::size_t participant,
                    std::size_t begin, std::size_t end, BestCandidate& best) {
        const std::size_t* const candidates = remaining.data();
        double* const reaches = reach.data();
        const double* const cores = core;
        const std::size_t from = current;
        const bool prune = weights.prune;
        for (std::size_t position = begin; position < end; ++position) {
            const std::size_t candidate = candidates[position];
            double& candidate_reach = reaches[candidate];
            // The weight is at least max(core_current, core_candidate), and
            // candidate_reach >= core_candidate always holds once set, so in
            // either case the strict-< update below could not fire.
            const bool pruned =
                prune && (cores[from] >= candidate_reach || cores[candidate] == candidate_reach);
            if (!pruned) {
                const double distance = read(interruption, participant, from, candidate);
                double weight = distance;
                if (cores != nullptr) {
                    const double quotient = distance / weights.alpha;
                    if (!std::isfinite(quotient)) {
                        throw alpha_overflow_error(caller, weights.alpha);
                    }
                    weight = std::max({cores[from], cores[candidate], quotient});
                }
                if (weight < candidate_reach) {
                    candidate_reach = weight;
                    source[candidate] = from;
                }
            }
            if (precedes(candidate_reach, candidate, best)) {
                best = BestCandidate{candidate_reach, candidate, position};
            }
        }
    };

    std::unique_ptr<StepTeam> team;
    std::vector<BestCandidate> published(participants);
    // Claimed by every participant; kept off the line holding the step's
    // read-only size and unit.
    struct StepShape {
        std::size_t size = 0;
        std::size_t unit = 1;
    };
    alignas(64) std::atomic<std::size_t> next_position{0};
    alignas(64) StepShape shape;
    std::function<void(std::size_t)> step_body;
    // The largest candidate list a step ever sees is n - 1, so below the cutoff
    // no step can take the team path and every thread started here would be
    // joined without having scanned anything. Starting them costs more than the
    // whole pass at small item counts.
    if (participants > 1 && n - 1 >= cutoff) {
        team = std::make_unique<StepTeam>(participants);
        step_body = [&](std::size_t participant) {
            BestCandidate local;
            chem::detail::InterruptionPoint interruption;
            while (!team->Failed()) {
                const std::size_t begin =
                    next_position.fetch_add(shape.unit, std::memory_order_relaxed);
                if (begin >= shape.size) {
                    break;
                }
                scan(interruption, participant, begin, std::min(begin + shape.unit, shape.size),
                     local);
            }
            published[participant] = local;
        };
    }

    chem::detail::InterruptionPoint interruption;
    for (std::size_t step = 0; step + 1 < n; ++step) {
        interruption.Check();
        const std::size_t remaining_count = remaining.size();
        BestCandidate best;
        if (participants == 1 || remaining_count < cutoff) {
            scan(interruption, 0, 0, remaining_count, best);
        } else {
            shape.size = remaining_count;
            shape.unit = work_unit(remaining_count, participants);
            next_position.store(0, std::memory_order_relaxed);
            team->Run(step_body);
            for (const BestCandidate& candidate : published) {
                if (precedes(candidate.reach, candidate.node, best)) {
                    best = candidate;
                }
            }
        }
        mst.push_back(HDBSCANMSTEdge{source[best.node], best.node, best.reach});
        // Order does not matter: the next step's choice depends only on the keys.
        remaining[best.position] = remaining.back();
        remaining.pop_back();
        current = best.node;
    }
    return mst;
}

} // namespace

std::size_t prim_participants(std::size_t num_threads, std::size_t n, std::size_t hardware) {
    return resolve_participants(num_threads, n, std::min(hardware, PRIM_DEFAULT_PARTICIPANTS));
}

std::invalid_argument alpha_overflow_error(const std::string& caller, double alpha) {
    std::ostringstream message;
    message << caller << " alpha=" << alpha
            << " is too small: a distance divided by alpha is not finite";
    return std::invalid_argument(message.str());
}

std::vector<HDBSCANMSTEdge> prim_mst(const distance::StorageBackend& storage,
                                     const PrimWeights& weights, const PrimOptions& options) {
    const std::size_t n = storage.NumSamples();
    const double* data = storage.Data();
    const bool non_negative = !weights.core.empty();
    auto read = [&](chem::detail::InterruptionPoint&, std::size_t, std::size_t a, std::size_t b) {
        return checked_distance(dense_distance(data, n, a, b), non_negative, options.caller, a, b);
    };
    const std::size_t participants =
        prim_participants(options.num_threads, n, std::thread::hardware_concurrency());
    return prim_kernel(n, weights, participants,
                       options.serial_cutoff.value_or(PRIM_SERIAL_CUTOFF_MATRIX), options.caller,
                       read);
}

std::vector<HDBSCANMSTEdge> prim_mst(distance::Comparison& comparison, const PrimWeights& weights,
                                     const PrimOptions& options) {
    const std::size_t n = comparison.Size();
    const std::size_t participants =
        prim_participants(distance::detail::safe_worker_count(comparison, options.num_threads), n,
                          std::thread::hardware_concurrency());
    // Built here, serially, before the team starts: Clone() is const, but
    // nothing promises that a const call is safe to make concurrently.
    std::vector<std::unique_ptr<distance::Comparison>> clones;
    clones.reserve(participants);
    for (std::size_t participant = 0; participant < participants; ++participant) {
        clones.push_back(comparison.Clone());
    }
    const bool non_negative = !weights.core.empty();
    auto read = [&](chem::detail::InterruptionPoint& interruption, std::size_t participant,
                    std::size_t a, std::size_t b) {
        interruption.Check();
        return checked_distance(clones[participant]->Compare(std::min(a, b), std::max(a, b)),
                                non_negative, options.caller, a, b);
    };
    return prim_kernel(n, weights, participants, options.serial_cutoff.value_or(2 * participants),
                       options.caller, read);
}

} // namespace vallis::chem::cluster::detail
