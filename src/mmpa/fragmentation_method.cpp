#include "vallis/chem/mmpa/fragmentation_method.h"

#include "thread_pool.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/variable_fragment_metrics.h"

#include <algorithm>
#include <atomic>
#include <exception>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vallis::chem::mmpa {

void FragmentationMethod::Clear() {
    molecules_.clear();
    index_.Clear();
    analyzed_ = false;
}

void FragmentationMethod::AddMolecule(const MoleculeRecord& record) {
    molecules_.push_back(record);
    analyzed_ = false;
}

void FragmentationMethod::Analyze(unsigned int threads) {
    analyzed_ = false;
    MemoryIndex next_index;
    // Propagate the resolved worker count so the pair enumeration (GetPairs) can
    // parallelize across constant buckets by the same opt-in count that drives
    // fragmentation. The count survives the index_ = std::move(next_index) below.
    next_index.SetPairThreadCount(threads);
    const std::size_t molecule_count = molecules_.size();

    if (threads <= 1 || molecule_count <= 1) {
        last_analyze_worker_count_ = 1;
        for (const MoleculeRecord& molecule : molecules_) {
            next_index.AddMolecule(molecule);
            for (const Fragmentation& fragmentation :
                 fragmenter_.Fragment(molecule.GetInternalId(), molecule.GetMol())) {
                next_index.AddFragmentation(fragmentation);
            }
        }
        index_ = std::move(next_index);
        analyzed_ = true;
        return;
    }

    // Validate unique internal ids BEFORE parallel fragmentation to prevent
    // concurrent modification of aliased OEMol objects. This matches the serial
    // path's duplicate-id check (AddMolecule per molecule) but fires before
    // Phase 1, guaranteeing no duplicate/aliased molecule is ever fragmented in
    // parallel. For inputs reachable via the public API the thrown exception
    // (message and lowest-index precedence) matches MemoryIndex::AddMolecule.
    std::unordered_set<unsigned int> seen_ids;
    for (const MoleculeRecord& molecule : molecules_) {
        const unsigned int internal_id = molecule.GetInternalId();
        if (!seen_ids.insert(internal_id).second) {
            throw DuplicateIdError("duplicate molecule internal id: " +
                                   std::to_string(internal_id));
        }
    }

    struct MoleculeResult {
        std::vector<Fragmentation> fragmentations;
        std::exception_ptr error;
    };
    std::vector<MoleculeResult> results(molecule_count);
    // Serial Analyze stops at the first molecule that fails. Without this the
    // parallel path would fragment the whole remaining corpus and then report
    // the very error it already had, which the up-enumeration cap turned from a
    // theoretical case into a reachable one. Workers skip every molecule above
    // the lowest failing index recorded so far; everything below it is still
    // fragmented, so the lowest failing index of the corpus is always found.
    std::atomic<std::size_t> lowest_failure{molecule_count};
    const unsigned int worker_count = chem::detail::effective_worker_count(molecule_count, threads);
    last_analyze_worker_count_ = worker_count;

    // The per-worker Fragmenter copies build OEChem objects that the workers
    // use, so the pool switches before the copies, as oemmpa did, not only
    // when the shared loop starts its threads.
    chem::detail::ensure_thread_safe_mempool();
    std::vector<Fragmenter> worker_fragmenters;
    worker_fragmenters.reserve(worker_count);
    for (unsigned int w = 0; w < worker_count; ++w) {
        worker_fragmenters.push_back(fragmenter_);
    }

    // Failures are recorded per molecule rather than thrown, so the shared
    // loop's worker-order exception rule never applies here; the rethrow below
    // picks the lowest failing index instead.
    chem::detail::for_each_index_by_worker(
        molecule_count, threads, [&](unsigned int worker, std::size_t i) {
            if (i > lowest_failure.load(std::memory_order_relaxed)) {
                return;
            }
            try {
                const MoleculeRecord& molecule = molecules_[i];
                std::vector<Fragmentation> frags = worker_fragmenters[worker].Fragment(
                    molecule.GetInternalId(), molecule.GetMol());
                for (Fragmentation& frag : frags) {
                    const detail::VariableFragmentMetrics m =
                        detail::validate_and_measure_fragmentation(frag);
                    frag.SetVariableMetrics(m.heavy_atom_count, m.heavy_bond_count,
                                            m.attachment_labels);
                }
                results[i].fragmentations = std::move(frags);
            } catch (...) {
                // No worker reads results; the main thread does, after joining
                // every worker, and the join is what orders that read.
                results[i].error = std::current_exception();
                std::size_t lowest = lowest_failure.load(std::memory_order_relaxed);
                while (i < lowest && !lowest_failure.compare_exchange_weak(
                                         lowest, i, std::memory_order_relaxed)) {
                }
            }
        });

    for (std::size_t i = 0; i < molecule_count; ++i) {
        if (results[i].error) {
            // Determinism guarantee: rethrow the exception from the lowest-index
            // failing molecule, so the thrown exception is invariant across
            // thread counts for a given input sequence. Stopping early cannot
            // weaken that: a molecule is skipped only above an index already
            // known to fail.
            std::rethrow_exception(results[i].error);
        }
    }

    for (std::size_t i = 0; i < molecule_count; ++i) {
        next_index.AddMolecule(molecules_[i]);
        for (const Fragmentation& fragmentation : results[i].fragmentations) {
            next_index.AddValidatedFragmentation(fragmentation);
        }
    }
    index_ = std::move(next_index);
    analyzed_ = true;
}

std::vector<MatchedPair> FragmentationMethod::GetPairs(const QueryOptions& options) const {
    RequireAnalyzed();
    return index_.GetPairs(options);
}

std::vector<Transform> FragmentationMethod::GetTransforms(const QueryOptions& options) const {
    RequireAnalyzed();
    return index_.GetTransforms(options);
}

std::vector<Series> FragmentationMethod::GetSeries() const { return GetSeries(false); }

std::vector<Series> FragmentationMethod::GetSeries(bool include_up_enumerated) const {
    RequireAnalyzed();
    return index_.GetSeries(include_up_enumerated);
}

Fragmenter* FragmentationMethod::GetFragmenter() { return &fragmenter_; }

void FragmentationMethod::SetFragmenter(const Fragmenter& fragmenter) {
    fragmenter_ = fragmenter;
    analyzed_ = false;
}

void FragmentationMethod::SetRingPerceptionPolicy(RingPerceptionPolicy policy) {
    // The fragmenter stays the single source of truth for the getter; the base
    // member is written too so a maintainer reading it finds no stale value.
    AnalysisMethod::SetRingPerceptionPolicy(policy);
    fragmenter_.SetRingPerceptionPolicy(policy);
    analyzed_ = false;
}

RingPerceptionPolicy FragmentationMethod::GetRingPerceptionPolicy() const {
    return fragmenter_.GetRingPerceptionPolicy();
}

void FragmentationMethod::RequireAnalyzed() const {
    if (!analyzed_) {
        throw AnalysisStateError("analysis has not been run");
    }
}

} // namespace vallis::chem::mmpa
