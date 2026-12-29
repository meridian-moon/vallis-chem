/**
 * @file murcko_kernels.h
 * @brief Internal extraction kernel for Murcko scaffold assignment.
 *
 * src-private, following bitbirch_kernels.h and k_medoids_swap_kernel.h: not
 * installed and not in the umbrella header, but included directly by the C++
 * tests so extraction correctness is unit-tested without expanding the public
 * surface.
 */

#ifndef VALLIS_CLUSTER_SRC_MURCKO_KERNELS_H
#define VALLIS_CLUSTER_SRC_MURCKO_KERNELS_H

#include <algorithm>
#include <cstddef>
#include <optional>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "../detail/thread_pool.h"
#include "vallis/chem/cluster/murcko_scaffold.h"
#include "vallis/chem/distance/detail/pool_mode.h"
#include "vallis/chem/distance/error.h"

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::cluster::detail {

/**
 * @brief Extract one molecule's Bemis-Murcko scaffold.
 *
 * Never throws: the three outcomes are distinct in
 * the return type, which is what lets the threaded caller report the *first*
 * failing index in input order rather than whichever worker lost the race.
 *
 * :param mol: Molecule to read; it is copied and never modified.
 * :param type: Extraction level.
 * :returns: The scaffold SMILES, ``""`` for a molecule with no ring bonds, or
 *     ``std::nullopt`` when a ring-containing molecule yielded no framework or
 *     any SDK transformation step reported failure.
 */
std::optional<std::string> scaffold_of(const OEChem::OEMolBase& mol, ScaffoldType type) noexcept;

/**
 * @brief Run an index-aware extraction callable over ``count`` items.
 *
 * ``extract`` is a parameter rather than a hard-wired call to ``scaffold_of``
 * so that tests can force failures at chosen indices. No real molecule is known
 * to make ``OEGetBemisMurcko`` return nothing for a ring-containing input, so
 * without this seam the first-failing-index guarantee would ship with no
 * regression coverage at all.
 *
 * Each result is written to its own slot of a pre-sized buffer. This function
 * makes no decision about failures.
 *
 * :param count: Number of items.
 * :param num_threads: Worker threads; 0 auto-detects. Already clamped.
 * :param chunk: Items per work unit; 0 and over-large values are corrected.
 * :param extract: Callable taking an index and returning the slot's value. It
 *     is copied once and then invoked concurrently by every worker, so it must
 *     be safe to call from several threads at once -- a functor carrying
 *     mutable state would race.
 * :returns: One entry per item, in input order.
 */
template <typename Extract>
std::vector<std::optional<std::string>> extract_all(std::size_t count, std::size_t num_threads,
                                                    std::size_t chunk, Extract extract) {
    std::vector<std::optional<std::string>> raw(count);
    if (count == 0u) {
        return raw;
    }
    // ParallelFor would run a zero chunk size as chunks of one molecule; it is
    // taken as one chunk of the whole input instead, as it always was here. A
    // chunk wider than count is one chunk either way, so the cap at count does
    // not change the schedule.
    const std::size_t safe_chunk = std::min(chunk == 0u ? count : chunk, count);
    chem::detail::ParallelFor(0u, count, safe_chunk, num_threads,
                              [&](std::size_t begin, std::size_t end) {
                                  for (std::size_t i = begin; i < end; ++i) {
                                      raw[i] = extract(i);
                                  }
                              });
    return raw;
}

/** @brief Index of the first failed extraction in input order, else nullopt. */
inline std::optional<std::size_t> first_failure(
    const std::vector<std::optional<std::string>>& raw) {
    for (std::size_t i = 0; i < raw.size(); ++i) {
        if (!raw[i].has_value()) {
            return i;
        }
    }
    return std::nullopt;
}

/**
 * @brief Convert raw extraction slots into scaffolds, or report the first failure.
 *
 * Separated from murcko_scaffolds so that the failure conversion -- the
 * exception type, the index it names, and the message text -- is directly
 * testable. No real molecule is known to make the kernel fail, so without this
 * seam the branch would ship with no coverage at all.
 *
 * :param raw: Extraction slots in input order. Consumed: engaged slots are
 *     moved from.
 * :param caller: Name of the public entry point, used in the diagnostic.
 * :returns: One scaffold per slot, in input order.
 * :raises ComparisonError: If any slot is disengaged, naming the first such
 *     index in input order rather than whichever worker failed first.
 */
inline std::vector<std::string> finish_extraction(std::vector<std::optional<std::string>>&& raw,
                                                  const char* caller) {
    if (const std::optional<std::size_t> bad = first_failure(raw)) {
        throw distance::ComparisonError(std::string(caller) +
                                        " could not extract a scaffold for molecule at index " +
                                        std::to_string(*bad));
    }
    std::vector<std::string> scaffolds;
    scaffolds.reserve(raw.size());
    for (std::optional<std::string>& value : raw) {
        // first_failure found no disengaged slot, which the check cannot see.
        // NOLINTNEXTLINE(bugprone-unchecked-optional-access)
        scaffolds.push_back(std::move(*value));
    }
    return scaffolds;
}

/**
 * @brief Clamp a requested worker count to what the work and machine support.
 *
 * ``num_threads`` is an unbounded size_t on a public options struct, so an
 * oversized request arrives from Python intact. ParallelFor no longer breaks
 * on one -- detail::launch_workers starts at most one worker per chunk and
 * detail::launch_threads joins what it started before rethrowing -- but an
 * extreme request still costs what it asks for. Clamping by item count alone
 * does not bound it, because that bound only binds when the input is smaller
 * than the request, so the machine's own concurrency bounds it here.
 */
inline std::size_t effective_thread_count(std::size_t requested, std::size_t n) {
    if (requested == 0u) {
        return 0u; // 0 means "auto-detect"; ParallelFor resolves it.
    }
    const std::size_t hw = std::max<std::size_t>(1u, std::thread::hardware_concurrency());
    // Extraction is CPU-bound, so oversubscribing far past the core count buys
    // nothing. The multiple rather than hw exactly leaves room for a caller who
    // knows their machine.
    //
    // The max guards the n == 0 case, where the mins would otherwise return 0
    // and collide with the auto-detect sentinel above. For any n >= 1 the mins
    // already yield at least 1, so nothing reachable changes.
    return std::max<std::size_t>(1u, std::min({requested, n, 4u * hw}));
}

/**
 * @brief Resolve the worker count for one extraction run.
 *
 * Joins the two independent decisions -- whether the toolkit's memory pool is
 * safe to drive from threads, and how many workers this request justifies --
 * so that the join is a pure function a test can exercise at any mode.
 * Mutating the process-global mode is not an option: OESetMemPoolMode is fatal
 * on a second call, so a test that changed it could never restore it.
 *
 * :param mode: The mode the call runs under, as effective_pool_mode() reports it.
 * :param requested: The caller's MurckoOptions::num_threads.
 * :param n: Number of molecules.
 * :returns: 1 when the pool is not thread-safe, otherwise the clamped count.
 */
inline std::size_t dispatch_thread_count(unsigned int mode, std::size_t requested, std::size_t n) {
    if (!distance::detail::pool_is_thread_safe(mode)) {
        return 1u;
    }
    return effective_thread_count(requested, n);
}

} // namespace vallis::chem::cluster::detail

#endif // VALLIS_CLUSTER_SRC_MURCKO_KERNELS_H
