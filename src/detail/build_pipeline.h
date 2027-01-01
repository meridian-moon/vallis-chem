#ifndef VALLIS_CHEM_SRC_DETAIL_BUILD_PIPELINE_H
#define VALLIS_CHEM_SRC_DETAIL_BUILD_PIPELINE_H

#include "vallis/chem/build.h"
#include "vallis/chem/detail/identity.h"
#include "vallis/chem/detail/record_producer.h"

#include <oechem.h>

#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

/// \file
/// The parallel pipeline that builds a batch from a stream of molecules.
///
/// One reader thread takes records from the input, since neither OEChem streams nor a
/// Python iterable may be read from several threads. It groups them into numbered
/// chunks on a queue. Worker threads compute each chunk's rows, and the calling thread
/// appends finished chunks in chunk order, so the batch does not depend on the thread
/// count. The reader stays at most 3 * threads chunks ahead of the appends, which bounds
/// memory whether chunks are queued, being computed or waiting for their turn, and leaves
/// the other workers chunks to compute while one slow chunk holds up the appends.
///
/// Molecules are made, read and freed on all of these threads, which only a thread-safe
/// OpenEye memory pool permits. Under any other pool mode the calling thread reads, computes
/// and appends, one record at a time, and no thread is started. The batch and the errors are
/// the same.

namespace vallis::chem::detail {

/// \brief A function that reports the hardware concurrency, as
/// \c std::thread::hardware_concurrency does.
using HardwareConcurrencyFunction = unsigned (*)();

/// \brief Replace the function \c resolve_thread_count asks for the hardware concurrency.
///
/// Only tests call this, to reach the case where the standard library reports 0.
///
/// \param function The new function; null restores \c std::thread::hardware_concurrency.
/// \returns The function it replaced.
HardwareConcurrencyFunction set_hardware_concurrency_function(HardwareConcurrencyFunction function);

/// \brief Return the worker count for \c BuildOptions::threads.
///
/// \returns \p requested, or for 0 \c max(1, hardware concurrency).
std::size_t resolve_thread_count(std::size_t requested);

/// \brief Return the options the molecule-list overloads build with.
///
/// These are the default \c BuildOptions (\c OnError::SKIP) except for the chunk size
/// and thread count: a list is often shorter than one default chunk, which would leave
/// every molecule to one worker. The chunk size spreads the list over about four chunks
/// per worker, at most 256 records each, and no more workers start than there are
/// chunks. Neither changes the result.
BuildOptions molecule_list_options(std::size_t molecule_count);

/// \brief One record inside the pipeline.
struct PipelineRecord {
    std::uint64_t record_index = 0;
    std::string title;
    /// The molecule when the pipeline owns it; released once the record is computed.
    std::unique_ptr<OEChem::OEMolBase> owned;
    /// The molecule to compute, owned or borrowed from the caller; null once computed.
    const OEChem::OEMolBase* mol = nullptr;
    /// True when the record failed to parse or its compute threw.
    bool failed = false;
    /// Why the record failed.
    std::string error;
    /// True when the failed record ends the input.
    bool ends_input = false;
};

/// \brief The rows one chunk computed; the row type is known only to the processor.
class ChunkRows {
public:
    ChunkRows() = default;
    virtual ~ChunkRows();

    ChunkRows(const ChunkRows&) = delete;
    ChunkRows& operator=(const ChunkRows&) = delete;
    ChunkRows(ChunkRows&&) = delete;
    ChunkRows& operator=(ChunkRows&&) = delete;
};

/// \brief A numbered run of consecutive records.
struct Chunk {
    std::uint64_t number = 0;
    std::vector<PipelineRecord> records;
    /// One row per record that did not fail, in record order; set by the processor.
    std::unique_ptr<ChunkRows> rows;
    /// The titles and indices of the records that did not fail, in record order.
    IdentityColumns identity;
};

/// \brief Computes and appends chunks for one row type.
class ChunkProcessor {
public:
    ChunkProcessor() = default;
    virtual ~ChunkProcessor();

    ChunkProcessor(const ChunkProcessor&) = delete;
    ChunkProcessor& operator=(const ChunkProcessor&) = delete;
    ChunkProcessor(ChunkProcessor&&) = delete;
    ChunkProcessor& operator=(ChunkProcessor&&) = delete;

    /// \brief Compute every record of \p chunk; called on worker threads, concurrently
    /// for distinct chunks, or on the calling thread in a build without workers.
    ///
    /// A record whose compute throws is marked failed with the exception's message. Each
    /// record's molecule is released once it has been computed. Must not throw for a
    /// record failure.
    ///
    /// \param chunk The chunk.
    /// \param stop_at_first_failure Leave the records after the first failure uncomputed,
    ///     because the build will throw for that failure.
    virtual void Compute(Chunk& chunk, bool stop_at_first_failure) const = 0;

    /// \brief Append the rows and identity of \p chunk to the batch; called on the
    /// calling thread, in chunk order.
    virtual void Append(Chunk& chunk) = 0;
};

/// \brief Fill a record with the next input record; false at the end of the input.
using RecordSource = std::function<bool(PipelineRecord&)>;

/// \brief Run the pipeline over \p next, the type-erased core of \c run_pipeline.
///
/// Returns once every thread it started has been joined, on success and on every
/// exception path. When OpenEye's memory pool is not thread-safe it starts none:
/// \c options.threads and \c options.chunk_size then have no effect, and the checkpoint is
/// called after each record. When \p checkpoint is empty, that of the calling thread's
/// \c CheckpointScope takes its place, if there is one.
///
/// \throws BuildError: Under \c OnError::RAISE, for the failing record with the lowest
///     index, also when \p next or a worker throws for a later record.
/// \throws std::invalid_argument: When \c options.chunk_size is 0.
/// \throws Anything \p next or \p checkpoint throws, unchanged; under \c OnError::RAISE
///     only when no record before the failure failed.
void run_chunks(const RecordSource& next, ChunkProcessor& processor, const BuildOptions& options,
                const Checkpoint& checkpoint, const char* module_name);

/// \brief \c run_chunks as it runs under the memory-pool mode \p pool_mode.
///
/// \c run_chunks calls this with the mode in force. Only tests call it directly, because a
/// process can set the mode once.
///
/// \param pool_mode An \c OESystem::OEMemPoolMode word.
void run_chunks_in_pool_mode(unsigned int pool_mode, const RecordSource& next,
                             ChunkProcessor& processor, const BuildOptions& options,
                             const Checkpoint& checkpoint, const char* module_name);

/// \brief Adapt a producer to a record source, checking that its indices increase.
RecordSource producer_source(RecordProducer& producer);

/// \brief Make a record source over a caller's molecules, borrowed, titled with
/// \c GetTitle() and numbered from 0.
///
/// \throws std::invalid_argument: When a molecule pointer is null.
RecordSource molecule_list_source(const std::vector<const OEChem::OEMolBase*>& mols);

template <class Row>
class TypedChunkRows final : public ChunkRows {
public:
    std::vector<Row> rows;
};

template <class Row>
class TypedChunkProcessor final : public ChunkProcessor {
public:
    using ComputeFunction = std::function<Row(const OEChem::OEMolBase&)>;
    using AppendFunction = std::function<void(std::vector<Row>&&, const IdentityColumns&)>;

    TypedChunkProcessor(const ComputeFunction& compute, const AppendFunction& append)
        : compute_(compute), append_(append) {}

    void Compute(Chunk& chunk, bool stop_at_first_failure) const override {
        auto rows = std::make_unique<TypedChunkRows<Row>>();
        rows->rows.reserve(chunk.records.size());
        for (PipelineRecord& record : chunk.records) {
            if (!record.failed) {
                try {
                    rows->rows.push_back(compute_(*record.mol));
                } catch (const std::exception& error) {
                    record.failed = true;
                    record.error = error.what();
                } catch (...) {
                    record.failed = true;
                    record.error = "unknown error";
                }
            }
            // Freed here rather than when the chunk is appended, so finished chunks
            // waiting for their turn hold rows, not molecules.
            record.mol = nullptr;
            record.owned.reset();
            if (record.failed && stop_at_first_failure) {
                break;
            }
        }
        chunk.rows = std::move(rows);
    }

    void Append(Chunk& chunk) override {
        auto& rows = static_cast<TypedChunkRows<Row>&>(*chunk.rows).rows;
        append_(std::move(rows), chunk.identity);
    }

private:
    const ComputeFunction& compute_;
    const AppendFunction& append_;
};

/// \brief Build a batch from \p producer in parallel.
///
/// \c compute runs on worker threads, concurrently on distinct molecules, or on the calling
/// thread when OpenEye's memory pool is not thread-safe (see \c run_chunks). \c append runs
/// on the calling thread, once per chunk in input order, with the chunk's rows and the
/// titles and record indices of those rows. An exception from \c append ends the build
/// and is rethrown unchanged.
///
/// \param module_name Names the module in the \c SKIP warning and in \c BuildError.
template <class Row>
void run_pipeline(RecordProducer& producer,
                  const std::function<Row(const OEChem::OEMolBase&)>& compute,
                  const std::function<void(std::vector<Row>&&, const IdentityColumns&)>& append,
                  const BuildOptions& options, const Checkpoint& checkpoint,
                  const char* module_name) {
    TypedChunkProcessor<Row> processor(compute, append);
    run_chunks(producer_source(producer), processor, options, checkpoint, module_name);
}

/// \brief Build a batch from a caller's molecules in parallel, as the producer form does.
template <class Row>
void run_pipeline(const std::vector<const OEChem::OEMolBase*>& mols,
                  const std::function<Row(const OEChem::OEMolBase&)>& compute,
                  const std::function<void(std::vector<Row>&&, const IdentityColumns&)>& append,
                  const BuildOptions& options, const Checkpoint& checkpoint,
                  const char* module_name) {
    TypedChunkProcessor<Row> processor(compute, append);
    run_chunks(molecule_list_source(mols), processor, options, checkpoint, module_name);
}

/// \brief Make the append step that adds each chunk's rows to \p batch.
///
/// Rows go in one at a time, each with its title and record index from the chunk's
/// identity columns. \c batch.Append keeps its own strong guarantee, and an exception
/// from it ends the build and discards the batch, so no caller sees a chunk half appended.
///
/// \param batch Receives the rows; it must outlive the returned function.
/// \returns A function for the \c append parameter of \c run_pipeline.
template <class Row, class BatchT>
std::function<void(std::vector<Row>&&, const IdentityColumns&)> append_rows(BatchT& batch) {
    return [&batch](std::vector<Row>&& rows, const IdentityColumns& identity) {
        for (std::size_t row = 0; row < rows.size(); ++row) {
            batch.Append(rows[row], identity.Title(row), identity.record_indices[row]);
        }
    };
}

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_BUILD_PIPELINE_H
