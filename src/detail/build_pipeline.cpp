#include "build_pipeline.h"

#include "vallis/chem/detail/checkpoint.h"
#include "vallis/chem/detail/pool_mode.h"

#include <oechem.h>
#include <oesystem.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <exception>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace vallis::chem {

BuildError::BuildError(const std::string& message, std::uint64_t record_index)
    : std::runtime_error(message), record_index_(record_index) {}

std::uint64_t BuildError::RecordIndex() const { return record_index_; }

namespace detail {

namespace {

unsigned standard_hardware_concurrency() { return std::thread::hardware_concurrency(); }

std::atomic<HardwareConcurrencyFunction> hardware_concurrency{&standard_hardware_concurrency};

/// The longest the calling thread waits between checkpoint calls.
constexpr std::chrono::milliseconds CHECKPOINT_INTERVAL{100};

/// Below this many chunks per worker, a molecule list leaves workers idle at its end.
constexpr std::size_t LIST_CHUNKS_PER_WORKER = 4;

/// How many chunks per worker the reader may run ahead of the in-order appends.
///
/// Appends go in chunk order, so one slow chunk holds back every chunk read after it.
/// Until it is appended the other workers can only take chunks the window has let the
/// reader queue, and once those are done they wait. At 2 the 8-thread Mordred and RDKit
/// builds of the benchmark prefix (240 records, chunk_size 8, where one chunk takes
/// 5.2 s of Mordred) reached 4.9x their 1-thread time; at 3 they reached 5.6x, at 4
/// 5.8x (benchmarks/results/2026-12-fingerprint-integration.md). 3 is the smallest
/// window that meets the spec's 5x; the memory bound grows by half over 2. Finished
/// chunks waiting for their turn hold rows, not molecules.
constexpr std::size_t CHUNKS_AHEAD_PER_THREAD = 3;

/// The most records a chunk reserves room for before it is read. BuildOptions::chunk_size may be
/// far larger than the input, as in a request for one chunk; past this the vector grows.
constexpr std::size_t MAX_RESERVED_RECORDS = 1024;

/// A failed record, as the summary and BuildError report it.
struct Failure {
    std::uint64_t record_index = 0;
    std::string message;
};

/// What the calling thread saw of the records, for the SKIP warning.
struct Summary {
    std::uint64_t records = 0;
    std::uint64_t skipped = 0;
    std::optional<Failure> first;
    std::optional<Failure> ended;
};

/// The SKIP warning. \p first is the summary's first failure, which every summary with a
/// skipped record has.
std::string format_summary(const char* module_name, const Summary& summary, const Failure& first) {
    std::string text = std::string(module_name) + ": " + std::to_string(summary.skipped) + " of " +
                       std::to_string(summary.records) +
                       " records were skipped (first: " + first.message + " at record " +
                       std::to_string(first.record_index) + ")";
    if (const auto& ended = summary.ended) {
        text += "; input ended at record " + std::to_string(ended->record_index) + ": " +
                ended->message;
    }
    return text;
}

/// Compute the rows of \p chunk and the identity of its records that did not fail.
void compute_chunk(const ChunkProcessor& processor, Chunk& chunk, bool raise) {
    processor.Compute(chunk, raise);
    const bool has_failure =
        std::any_of(chunk.records.begin(), chunk.records.end(),
                    [](const PipelineRecord& record) { return record.failed; });
    // Under RAISE a chunk with a failure is never appended, and its records
    // after the failure were not computed.
    if (!(raise && has_failure)) {
        chunk.identity.Reserve(chunk.records.size());
        for (const PipelineRecord& record : chunk.records) {
            if (!record.failed) {
                chunk.identity.Append(record.title, record.record_index);
            }
        }
    }
}

/// Append the computed \p chunk and count its failures, or throw BuildError for the first
/// one under RAISE. Called on the calling thread, in chunk order.
void collect_chunk(ChunkProcessor& processor, Chunk& chunk, bool raise, Summary& summary,
                   const char* module_name) {
    for (const PipelineRecord& record : chunk.records) {
        ++summary.records;
        if (!record.failed) {
            continue;
        }
        if (raise) {
            // Chunks arrive in order and a chunk's records are in index order, so the
            // first failure seen here has the lowest index of any.
            throw BuildError(std::string(module_name) + ": record " +
                                 std::to_string(record.record_index) + " failed: " + record.error,
                             record.record_index);
        }
        ++summary.skipped;
        if (!summary.first) {
            summary.first = Failure{record.record_index, record.error};
        }
        if (record.ends_input) {
            summary.ended = Failure{record.record_index, record.error};
        }
    }
    processor.Append(chunk);
}

/// Run the build without starting a thread.
///
/// Every chunk holds one record, so a failing record is reported before the input is asked
/// for the next one, which may throw.
Summary run_on_calling_thread(const RecordSource& next, ChunkProcessor& processor, bool raise,
                              const Checkpoint& checkpoint, const char* module_name) {
    Summary summary;
    bool more = true;
    while (more) {
        PipelineRecord record;
        if (!next(record)) {
            break;
        }
        more = !record.ends_input;
        Chunk chunk;
        chunk.number = summary.records;
        chunk.records.push_back(std::move(record));
        compute_chunk(processor, chunk, raise);
        collect_chunk(processor, chunk, raise, summary, module_name);
        if (checkpoint) {
            checkpoint();
        }
    }
    return summary;
}

/// The threads and shared state of one build.
///
/// One mutex guards all shared state, so there is no lock order to keep. Every change a
/// waiter's predicate reads is made under the mutex, and each condition variable has
/// one kind of waiter:
///
/// - reader_cv_: the reader, waiting for the appends to fall below the in-flight limit;
/// - worker_cv_: workers, waiting for a queued chunk or for the input to end;
/// - collector_cv_: the calling thread, waiting for the next chunk in order.
///
/// When the input or a worker fails, failed_chunk_ records the first chunk that may never
/// be finished. Under RAISE the calling thread keeps collecting the chunks before it, so a
/// failing record among them is reported ahead of the input's or the worker's exception.
///
/// The destructor stops and joins every thread, so no path out of Run, normal or
/// exceptional, leaves a thread running.
class Pipeline {
public:
    Pipeline(const RecordSource& next, ChunkProcessor& processor, std::size_t threads,
             std::size_t chunk_size, bool raise)
        : next_(next),
          processor_(processor),
          threads_(threads),
          chunk_size_(chunk_size),
          raise_(raise),
          in_flight_limit_(threads >
                                   std::numeric_limits<std::size_t>::max() / CHUNKS_AHEAD_PER_THREAD
                               ? std::numeric_limits<std::size_t>::max()
                               : CHUNKS_AHEAD_PER_THREAD * threads) {}

    ~Pipeline() { Shutdown(); }

    Pipeline(const Pipeline&) = delete;
    Pipeline& operator=(const Pipeline&) = delete;
    Pipeline(Pipeline&&) = delete;
    Pipeline& operator=(Pipeline&&) = delete;

    /// Run the build on the calling thread, which collects chunks in order.
    Summary Run(const Checkpoint& checkpoint, const char* module_name) {
        reader_ = std::thread(&Pipeline::ReadLoop, this);
        workers_.reserve(threads_);
        for (std::size_t i = 0; i < threads_; ++i) {
            workers_.emplace_back(&Pipeline::WorkLoop, this);
        }

        Summary summary;
        while (std::unique_ptr<Chunk> chunk = NextInOrder(checkpoint)) {
            collect_chunk(processor_, *chunk, raise_, summary, module_name);
            chunk.reset();
            {
                const std::scoped_lock lock(mutex_);
                ++collected_;
            }
            reader_cv_.notify_one();
            if (checkpoint) {
                checkpoint();
            }
        }
        Shutdown();
        return summary;
    }

private:
    /// Stop every thread and join it. Workers finish the chunk they hold first.
    void Shutdown() noexcept {
        {
            const std::scoped_lock lock(mutex_);
            stop_ = true;
        }
        stop_requested_.store(true, std::memory_order_relaxed);
        reader_cv_.notify_all();
        worker_cv_.notify_all();
        if (reader_.joinable()) {
            reader_.join();
        }
        for (std::thread& worker : workers_) {
            if (worker.joinable()) {
                worker.join();
            }
        }
    }

    void ReadLoop() {
        // Outside the try, so that a failure of next_ can still queue the records read
        // before it.
        std::unique_ptr<Chunk> chunk;
        try {
            std::uint64_t number = 0;
            bool more = true;
            while (more) {
                {
                    // Waiting before reading, not before queueing, keeps the chunk being
                    // read inside the limit too.
                    std::unique_lock lock(mutex_);
                    reader_cv_.wait(
                        lock, [this] { return stop_ || read_ - collected_ < in_flight_limit_; });
                    if (stop_) {
                        break;
                    }
                }
                chunk = std::make_unique<Chunk>();
                chunk->number = number++;
                chunk->records.reserve(std::min(chunk_size_, MAX_RESERVED_RECORDS));
                while (chunk->records.size() < chunk_size_) {
                    // A slow input (a Python iterable, say) should not hold up a stop
                    // for a whole chunk.
                    if (stop_requested_.load(std::memory_order_relaxed)) {
                        more = false;
                        break;
                    }
                    PipelineRecord record;
                    if (!next_(record)) {
                        more = false;
                        break;
                    }
                    const bool ends_input = record.ends_input;
                    chunk->records.push_back(std::move(record));
                    if (ends_input) {
                        more = false;
                        break;
                    }
                }
                if (chunk->records.empty()) {
                    break;
                }
                {
                    const std::scoped_lock lock(mutex_);
                    if (stop_) {
                        break;
                    }
                    queue_.push_back(std::move(chunk));
                    ++read_;
                }
                worker_cv_.notify_one();
            }
        } catch (...) {
            bool queued = false;
            {
                const std::scoped_lock lock(mutex_);
                reader_error_ = std::current_exception();
                // The records read before the failure precede it, so under RAISE a failing
                // record among them is still the one to report: queue them as a last,
                // short chunk. An exception here would end the program, since nothing
                // catches it on this thread, so a failed push loses the chunk instead.
                if (!stop_ && chunk && !chunk->records.empty()) {
                    try {
                        queue_.push_back(std::move(chunk));
                        ++read_;
                        queued = true;
                    } catch (...) { // NOLINT(bugprone-empty-catch): the chunk is lost
                    }
                }
                // Every chunk before read_ has been queued, the short one included.
                failed_chunk_ = std::min(failed_chunk_, read_);
            }
            if (queued) {
                worker_cv_.notify_one();
            }
        }
        {
            const std::scoped_lock lock(mutex_);
            reader_done_ = true;
        }
        worker_cv_.notify_all();
        collector_cv_.notify_one();
    }

    void WorkLoop() {
        // The number of the chunk this worker holds, which a failure loses.
        std::optional<std::uint64_t> held;
        try {
            while (true) {
                std::unique_ptr<Chunk> chunk;
                {
                    std::unique_lock lock(mutex_);
                    worker_cv_.wait(lock,
                                    [this] { return stop_ || !queue_.empty() || reader_done_; });
                    if (stop_ || queue_.empty()) {
                        return;
                    }
                    chunk = std::move(queue_.front());
                    queue_.pop_front();
                    held = chunk->number;
                }
                compute_chunk(processor_, *chunk, raise_);
                {
                    const std::scoped_lock lock(mutex_);
                    const std::uint64_t number = chunk->number;
                    finished_.emplace(number, std::move(chunk));
                    held.reset();
                }
                collector_cv_.notify_one();
            }
        } catch (...) {
            {
                const std::scoped_lock lock(mutex_);
                if (!worker_error_) {
                    worker_error_ = std::current_exception();
                }
                // The queue hands out chunks in order, so every chunk before the held one
                // was taken by a worker that will finish it or record its own failure.
                // Without a held chunk nothing bounds which chunks will arrive, so the
                // error is reported at once.
                failed_chunk_ = std::min(failed_chunk_, held.value_or(0));
            }
            collector_cv_.notify_one();
        }
    }

    /// Wait for the next chunk in order, calling the checkpoint at least every
    /// CHECKPOINT_INTERVAL while waiting.
    ///
    /// Once the input or a worker has failed, under RAISE it still returns the chunks
    /// before failed_chunk_, so that collect_chunk reports the lowest failing record among them;
    /// otherwise, and after those chunks, it rethrows the stored exception. Each of those
    /// chunks is queued, held by a live worker or finished, so the wait for it ends.
    ///
    /// \returns The chunk, or null once every chunk read has been collected.
    std::unique_ptr<Chunk> NextInOrder(const Checkpoint& checkpoint) {
        std::unique_lock lock(mutex_);
        const auto error_due = [this] {
            return (reader_error_ || worker_error_) && (!raise_ || collected_ >= failed_chunk_);
        };
        const auto ready = [this, &error_due] {
            return error_due() || finished_.count(collected_) != 0 ||
                   (reader_done_ && collected_ == read_);
        };
        while (!ready()) {
            if (!checkpoint) {
                collector_cv_.wait(lock, ready);
            } else if (!collector_cv_.wait_for(lock, CHECKPOINT_INTERVAL, ready)) {
                lock.unlock();
                checkpoint();
                lock.lock();
            }
        }
        const auto found = finished_.find(collected_);
        if (found != finished_.end() && !error_due()) {
            std::unique_ptr<Chunk> chunk = std::move(found->second);
            finished_.erase(found);
            return chunk;
        }
        // The input's own exception wins over a worker's, since a producer exception is
        // a calling error that should surface as itself.
        if (reader_error_) {
            std::rethrow_exception(reader_error_);
        }
        if (worker_error_) {
            std::rethrow_exception(worker_error_);
        }
        return nullptr;
    }

    const RecordSource& next_;
    ChunkProcessor& processor_;
    const std::size_t threads_;
    const std::size_t chunk_size_;
    const bool raise_;
    const std::size_t in_flight_limit_;

    std::thread reader_;
    std::vector<std::thread> workers_;

    std::mutex mutex_;
    std::condition_variable reader_cv_;
    std::condition_variable worker_cv_;
    std::condition_variable collector_cv_;

    // Guarded by mutex_.
    std::deque<std::unique_ptr<Chunk>> queue_;
    std::map<std::uint64_t, std::unique_ptr<Chunk>> finished_;
    std::uint64_t read_ = 0;      ///< Chunks the reader has queued.
    std::uint64_t collected_ = 0; ///< Chunks appended and freed; the next one to collect.
    bool reader_done_ = false;
    bool stop_ = false;
    std::exception_ptr reader_error_;
    std::exception_ptr worker_error_;
    /// The lowest chunk number a failure of the input or a worker may have lost.
    std::uint64_t failed_chunk_ = std::numeric_limits<std::uint64_t>::max();

    /// stop_, readable by the reader between records without taking the mutex.
    std::atomic<bool> stop_requested_{false};
};

} // namespace

ChunkRows::~ChunkRows() = default;

ChunkProcessor::~ChunkProcessor() = default;

HardwareConcurrencyFunction set_hardware_concurrency_function(
    HardwareConcurrencyFunction function) {
    return hardware_concurrency.exchange(function != nullptr ? function
                                                             : &standard_hardware_concurrency);
}

std::size_t resolve_thread_count(std::size_t requested) {
    if (requested != 0) {
        return requested;
    }
    return std::max<std::size_t>(1, hardware_concurrency.load()());
}

BuildOptions molecule_list_options(std::size_t molecule_count) {
    BuildOptions options;
    const std::size_t workers = resolve_thread_count(0);
    const std::size_t target_chunks = workers * LIST_CHUNKS_PER_WORKER;
    const std::size_t per_chunk =
        molecule_count == 0 ? 1 : (molecule_count - 1) / target_chunks + 1;
    options.chunk_size = std::clamp<std::size_t>(per_chunk, 1, options.chunk_size);
    // A short list has fewer chunks than workers; starting the extra workers would only
    // cost their creation.
    const std::size_t chunk_count =
        molecule_count == 0 ? 1 : (molecule_count - 1) / options.chunk_size + 1;
    options.threads = std::min(workers, chunk_count);
    return options;
}

RecordSource producer_source(RecordProducer& producer) {
    return [&producer, previous = std::optional<std::uint64_t>()](PipelineRecord& record) mutable {
        ProducedRecord produced;
        if (!producer.Next(produced)) {
            return false;
        }
        if (previous && produced.record_index <= *previous) {
            throw std::logic_error("RecordProducer record indices must increase: " +
                                   std::to_string(produced.record_index) + " follows " +
                                   std::to_string(*previous));
        }
        previous = produced.record_index;
        record.record_index = produced.record_index;
        record.title = std::move(produced.title);
        record.owned = std::move(produced.mol);
        record.mol = record.owned.get();
        record.failed = record.mol == nullptr;
        if (record.failed) {
            record.error = produced.error.empty() ? std::string("the record could not be read")
                                                  : std::move(produced.error);
            record.ends_input = produced.ends_input;
        }
        return true;
    };
}

RecordSource molecule_list_source(const std::vector<const OEChem::OEMolBase*>& mols) {
    // Checked up front: a null found by the reader thread mid-build would surface late,
    // after other molecules had been computed for nothing.
    for (const OEChem::OEMolBase* mol : mols) {
        if (mol == nullptr) {
            throw std::invalid_argument("CalculateBatch molecule pointers must not be null.");
        }
    }
    return [&mols, next = std::size_t{0}](PipelineRecord& record) mutable {
        if (next == mols.size()) {
            return false;
        }
        const OEChem::OEMolBase* mol = mols[next];
        record.record_index = next++;
        record.title = mol->GetTitle();
        record.mol = mol;
        return true;
    };
}

void run_chunks(const RecordSource& next, ChunkProcessor& processor, const BuildOptions& options,
                const Checkpoint& checkpoint, const char* module_name) {
    // A build inside a longer run, such as a comparison that computes descriptors, is
    // given no checkpoint of its own, and stops by the run's.
    CheckpointScope* const scope = checkpoint ? nullptr : CheckpointScope::Current();
    const Checkpoint outer = [scope] { scope->Poll(CheckpointScope::Clock::now()); };
    run_chunks_in_pool_mode(OESystem::OEGetMemPoolMode(), next, processor, options,
                            scope != nullptr ? outer : checkpoint, module_name);
}

void run_chunks_in_pool_mode(unsigned int pool_mode, const RecordSource& next,
                             ChunkProcessor& processor, const BuildOptions& options,
                             const Checkpoint& checkpoint, const char* module_name) {
    if (options.chunk_size == 0) {
        throw std::invalid_argument("BuildOptions.chunk_size must be positive.");
    }
    const bool raise = options.on_error == OnError::RAISE;
    Summary summary;
    if (pool_is_thread_safe(pool_mode)) {
        Pipeline pipeline(next, processor, resolve_thread_count(options.threads),
                          options.chunk_size, raise);
        summary = pipeline.Run(checkpoint, module_name);
    } else {
        // Not even one worker: a build with threads = 1 still reads on one thread, computes on
        // another and appends on a third.
        summary = run_on_calling_thread(next, processor, raise, checkpoint, module_name);
    }
    if (summary.first) {
        OESystem::OEThrow.Warning(format_summary(module_name, summary, *summary.first));
    }
}

} // namespace detail
} // namespace vallis::chem
