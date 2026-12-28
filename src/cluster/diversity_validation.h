/**
 * @file diversity_validation.h
 * @brief Validators shared by the set-level diversity entry points.
 *
 * Shared by the selection entry points (diversity_selection.cpp) and the set
 * diversity scores (set_diversity.cpp), so that one comparison is refused, and
 * one thread request capped, the same way everywhere.
 */

#ifndef VALLIS_CLUSTER_SRC_DIVERSITY_VALIDATION_H
#define VALLIS_CLUSTER_SRC_DIVERSITY_VALIDATION_H

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/facts.h"

namespace vallis::chem::cluster::detail {

// The facts every lazy distance path needs, decided before any pair is
// scored. cluster_report stops here: like its matrix overload, it accepts
// subset-scored and non-metric comparisons in C++ and leaves those refusals
// to the Python gate, where allow_nonmetric can lift them.
inline void validate_distance_facts(const distance::Comparison& comparison,
                                    const std::string& caller) {
    const distance::Facts facts = comparison.Facts();
    if (facts.is_distance == distance::Capability::NO) {
        throw distance::ComparisonError(caller +
                                        " requires distances, but the comparison reports "
                                        "similarities");
    }
    if (facts.zero_self == distance::Capability::NO) {
        throw distance::ComparisonError(caller +
                                        " requires a zero self-distance, but the comparison "
                                        "reports that d(x, x) is not zero");
    }
    if (facts.data_integrity == distance::DataIntegrity::NAN_PRESENT) {
        throw distance::ComparisonError(caller +
                                        " cannot rank distances the comparison declares may be "
                                        "non-finite (missing='propagate')");
    }
}

// The pre-scoring half of the Python gate's require_comparable: every refusal
// here is decided by the comparison's declared facts, before any pair is
// scored, so a count-limited call cannot succeed merely because it stopped
// short of a pair the comparison already said was bad. Unknown is accepted.
inline void validate_comparison_facts(const distance::Comparison& comparison,
                                      const std::string& caller) {
    validate_distance_facts(comparison, caller);
    if (comparison.Facts().data_integrity == distance::DataIntegrity::SUBSET_SCORED) {
        throw distance::ComparisonError(
            caller +
            " cannot rank distances scored on per-pair feature "
            "subsets (missing='ignore'); they are not mutually comparable");
    }
}

// Every comparison-built clustering path that reads a pair more than once, or
// in an order unlike a matrix fill, refuses a comparison that does not declare
// Comparison::IsRepeatable(). The precondition is a declaration rather
// than a name list because a custom C++ comparison is as able to break it as a
// built-in, and the default is a refusal because breaking it does not fail
// loudly: the run returns a plausible clustering that depends on the thread
// schedule. Every built-in comparison declares it except ROCS.
//
// ROCS keeps its own wording because it is the one refusal made on purpose
// against a comparison that may well be repeatable. The original evidence
// against it no longer holds: ROCS used to reuse one OEOverlay per clone, so a
// clone's score for a pair depended on what that clone had scored before;
// since every search builds its own overlay, it does not.
// test_comparison_repeatability.cpp measures that directly
// (ROCSScoresDoNotDependOnCloneHistory) across three fixtures and all four
// score types.
//
// What is still missing is the other half of the precondition. The instrument
// those tests use also builds whole graphs under several thread and chunk
// settings and compares them bitwise, and that half has never run for ROCS,
// because these refusals stop it before it starts. So ROCS is uncertified
// here rather than disproved, and lifting the refusal is a separate decision
// needing that evidence and a cost assessment -- two overlay searches per pair
// per pass is not free.
//
// Lifting it also means routing those paths through the unordered seam. The
// readers that a ROCS comparison can reach -- cluster_report, the SAR
// metrics, the selection and set-diversity scores, knn_graph and sphere
// exclusion away from the neighbor order -- read d(i, j) through
// detail::compare_unordered, so they agree with a pdist() matrix. The paths
// this function guards still read Compare(min(i, j), max(i, j)), which is the
// same value for every comparison in this library that does not override the
// seam, and ROCSComparison is the only one that does.
//
// :param action: What the caller cannot do, e.g. "build a threshold graph".
// :param consequence: Why repeatability matters to it, after "so ".
inline void refuse_unrepeatable(const distance::Comparison& comparison, const std::string& caller,
                                const std::string& action, const std::string& consequence) {
    if (comparison.IsRepeatable()) {
        return;
    }
    const std::string name = comparison.ComparisonName();
    if (name == "rocs") {
        throw distance::ComparisonError(
            caller + " cannot " + action +
            " from a ROCS comparison: "
            "ROCS is not certified for the repeated scoring these paths do, so " +
            consequence + "; cluster a matrix from pdist() instead");
    }
    throw distance::ComparisonError(caller + " cannot " + action + " from the '" + name +
                                    "' comparison: it does not declare repeatable scoring "
                                    "(Comparison::IsRepeatable()), so " +
                                    consequence + "; cluster a matrix from pdist() instead");
}

inline void validate_item_count(std::size_t n, const std::string& caller) {
    if (n == 0) {
        throw std::invalid_argument(caller + " requires at least one item");
    }
}

// Refused rather than passed on: ParallelFor reads a zero chunk as one item
// or pair per unit, a schedule nobody asked for, and these entry points
// document chunk_size as at least one.
inline void validate_chunk_size(std::size_t chunk_size, const std::string& caller) {
    if (chunk_size == 0) {
        throw std::invalid_argument(caller + " chunk_size must be at least one");
    }
}

// The selection entry points' order: the item count before the chunk size.
inline void validate_size_and_chunk(std::size_t n, std::size_t chunk_size,
                                    const std::string& caller) {
    validate_item_count(n, caller);
    validate_chunk_size(chunk_size, caller);
}

// A huge explicit request can cost what it asks for, so it is capped at the
// item count before ParallelFor sees it. ChunkedComparisons reserves one
// free-list slot per worker, whatever the pass, and a pass over pairs, such
// as sphere exclusion's graph build, can have more chunks than items, where
// ParallelFor would start up to one worker per chunk. For a pass over n items
// the cap does not change how many workers start, since ParallelFor already
// starts at most one per chunk. Zero passes through and
// keeps meaning hardware concurrency; n >= 1 here, so the minimum never
// manufactures a zero from a nonzero request.
inline std::size_t capped_threads(std::size_t num_threads, std::size_t n) {
    return std::min(num_threads, n);
}

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_DIVERSITY_VALIDATION_H
