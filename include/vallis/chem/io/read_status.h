#pragma once

/// \file
/// Distinguishes a clean end of stream from a record that failed to parse.
///
/// The boolean Next() cannot express the difference, so a corrupt record in the
/// middle of a file is indistinguishable from the end of the file and the read
/// silently truncates. ReadResult is the additive fix: existing callers keep the
/// boolean API, and callers that care get the reason and whether the reader
/// managed to skip past the bad record.

#include <string>

namespace vallis::chem::io {

enum class ReadStatus {
    OK,            ///< A molecule was read.
    END_OF_STREAM, ///< No more records; the stream ended cleanly.
    RECORD_ERROR,  ///< One record failed. See resynchronized for whether to continue.
};

struct ReadResult {
    ReadStatus status = ReadStatus::END_OF_STREAM;

    /// Human-readable reason, populated only for RECORD_ERROR.
    std::string message;

    /// True when the reader positioned itself at the next record boundary, so
    /// the caller may keep reading. False means the stream must be abandoned.
    bool resynchronized = false;

    /// \returns True only for OK, so `if (result)` reads as "got a molecule".
    explicit operator bool() const { return status == ReadStatus::OK; }
};

inline ReadResult read_ok() { return ReadResult{ReadStatus::OK, {}, false}; }
inline ReadResult read_end() { return ReadResult{ReadStatus::END_OF_STREAM, {}, false}; }
inline ReadResult read_error(std::string message, bool resynchronized) {
    return ReadResult{ReadStatus::RECORD_ERROR, std::move(message), resynchronized};
}

} // namespace vallis::chem::io
