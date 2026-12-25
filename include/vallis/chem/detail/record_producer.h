#ifndef VALLIS_CHEM_DETAIL_RECORD_PRODUCER_H
#define VALLIS_CHEM_DETAIL_RECORD_PRODUCER_H

#include <oechem.h>

#include <cstdint>
#include <functional>
#include <memory>
#include <string>

/// \file
/// The input side of a batch build: where records come from, and the hook a caller
/// uses to stop a build.
///
/// This header is not a stable API. It exists so that the Python layer can feed a build
/// from a Python iterable and cancel it on KeyboardInterrupt.

namespace vallis::chem::io {
class Reader;
} // namespace vallis::chem::io

namespace vallis::chem::detail {

/// \brief One record a producer hands to a build.
struct ProducedRecord {
    /// The record's position in the input.
    std::uint64_t record_index = 0;
    /// The record's title; empty for a record that failed to parse.
    std::string title;
    /// The molecule, or null when the record failed to parse.
    std::unique_ptr<OEChem::OEMolBase> mol;
    /// Why the record failed to parse; empty when \c mol is set.
    std::string error;
    /// True when the failed record ends the input, because its source cannot skip past
    /// it to the next record.
    bool ends_input = false;
};

/// \brief Where a build takes its records from.
///
/// A build calls \c Next from one thread at a time, never concurrently.
class RecordProducer {
public:
    RecordProducer() = default;
    virtual ~RecordProducer();

    RecordProducer(const RecordProducer&) = delete;
    RecordProducer& operator=(const RecordProducer&) = delete;
    RecordProducer(RecordProducer&&) = delete;
    RecordProducer& operator=(RecordProducer&&) = delete;

    /// \brief Fill \p out with the next record.
    ///
    /// Record indices must increase from one record to the next. A record that fails to
    /// parse is still a record: return true with \c mol null and \c error set.
    ///
    /// \returns False at the end of the input.
    /// \throws Anything: The build stops; an exception here is a calling error, not a
    ///     record failure. Under \c OnError::RAISE a failing record before this point,
    ///     including one this producer returned earlier in the same chunk, is still the
    ///     one reported; only when none failed does the build rethrow the exception
    ///     unchanged, as it always does under \c OnError::SKIP.
    virtual bool Next(ProducedRecord& out) = 0;
};

/// \brief Produces the records an \c io::Reader reads.
///
/// Records are read through the reader itself, so their indices continue from any
/// records the reader has already reported. Each record is read into an \c OEMol, as
/// iterating the reader does.
class ReaderProducer : public RecordProducer {
public:
    /// \brief Read from \p reader, which must outlive this producer.
    explicit ReaderProducer(io::Reader& reader);

    bool Next(ProducedRecord& out) override;

private:
    io::Reader* reader_;
};

/// \brief Called by a build after each chunk and at least every 100 ms while it waits.
///
/// An exception it throws stops the build and is rethrown unchanged. An empty function
/// is never called.
using Checkpoint = std::function<void()>;

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_DETAIL_RECORD_PRODUCER_H
