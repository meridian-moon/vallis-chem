#ifndef VALLIS_CHEM_BUILD_H
#define VALLIS_CHEM_BUILD_H

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

/// \file
/// Options and errors shared by every build of a batch from a stream of molecules
/// (\c fingerprint::Batch::FromReader, \c descriptor::Calculator::CalculateBatch and the
/// others).

namespace vallis::chem {

/// \brief What a build does with a record that fails.
enum class OnError {
    /// Leave the record out, so its record index is a gap in the batch, and report every
    /// skipped record in one warning at the end.
    SKIP,
    /// Throw a \c BuildError for the failing record with the lowest record index. When the
    /// input or a worker thread fails later in the build, a failing record before that
    /// point is still the one reported; only when none failed does the build rethrow the
    /// input's or the worker's exception.
    RAISE,
};

/// \brief How a batch is built from a stream of molecules.
struct BuildOptions {
    /// Worker threads; 0 means \c max(1, std::thread::hardware_concurrency()). When the
    /// application has given \c OESystem::OESetMemPoolMode a mode without the \c Mutexed or
    /// the \c ThreadLocal bit, OpenEye's memory pool is not thread-safe, and every build does
    /// all its work on the calling thread, whatever this says.
    std::size_t threads = 0;
    /// Records handed to a worker at a time. Must be positive.
    std::size_t chunk_size = 256;
    /// What a failing record does.
    OnError on_error = OnError::SKIP;
};

/// \brief A record failed while a batch was built under \c OnError::RAISE.
class BuildError : public std::runtime_error {
public:
    /// \brief Construct the error for one record.
    ///
    /// \param message The full message, which names the record.
    /// \param record_index The failing record's index.
    BuildError(const std::string& message, std::uint64_t record_index);

    /// \brief Return the failing record's index, its position in the input.
    std::uint64_t RecordIndex() const;

private:
    std::uint64_t record_index_;
};

} // namespace vallis::chem

#endif // VALLIS_CHEM_BUILD_H
