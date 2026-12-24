#pragma once

/// \file arrow_stream.h
/// \brief An owning handle on an Arrow C stream (`struct ArrowArrayStream`).
///
/// Tables cross vallis-chem's library boundary only through the Arrow C stream
/// interface, so callers never need Arrow's C++ headers or a matching Arrow
/// version: any Arrow implementation (pyarrow, polars, nanoarrow, another
/// Arrow C++) can produce or consume the stream.
///
/// The C interface carries no buffer sizes, so a consumer cannot check a
/// buffer against the length its array claims. A producer whose buffers, or
/// whose schema metadata's encoded key and value lengths, are shorter than
/// they claim makes every consumer of its stream (write_table and the batch
/// types' FromArrow included) read out of bounds: that is undefined
/// behaviour, as it is in Arrow's C Data Interface. FromArrow rejects what
/// can be seen without a size (missing buffers, wrong counts, negative or
/// out-of-range lengths and offsets).

#include "vallis/chem/io/detail/arrow_abi.h"

namespace vallis::chem::io {

/// \brief Move-only owner of a `struct ArrowArrayStream`.
///
/// A stream is valid while its `release` callback is set. The destructor calls
/// `release` on a valid stream, so a stream is released exactly once whichever
/// path drops it; Release() hands it to another owner instead.
///
/// Example::
///
///     io::ArrowStream stream = io::read_table("descriptors.parquet");
///     ArrowArrayStream* raw = stream.Get();
///     ArrowSchema schema;
///     if (raw->get_schema(raw, &schema) == 0) {
///         // ... inspect schema, then:
///         schema.release(&schema);
///     }
class ArrowStream {
public:
    /// \brief An empty (invalid) stream.
    ArrowStream() noexcept;

    /// \brief Take ownership of `raw`.
    ///
    /// \param raw A stream from any producer; its `release` is left null, the
    ///     C interface's way of marking a moved-from struct.
    explicit ArrowStream(ArrowArrayStream&& raw) noexcept;

    /// \brief Take `other`'s stream, leaving `other` invalid.
    ArrowStream(ArrowStream&& other) noexcept;

    /// \brief Release the stream held, if any, then take `other`'s.
    ArrowStream& operator=(ArrowStream&& other) noexcept;

    ArrowStream(const ArrowStream&) = delete;
    ArrowStream& operator=(const ArrowStream&) = delete;

    /// \brief Call the stream's `release` when it is valid.
    ~ArrowStream();

    /// \brief The struct held, for calling its callbacks.
    ///
    /// On an invalid stream the struct is empty and may be filled as an output
    /// parameter by a producer (an export function); ownership then stays here.
    /// Never fill it while the stream is valid: the stream held would leak.
    ArrowArrayStream* Get() noexcept;

    /// \brief Hand the stream to the caller, leaving this one invalid.
    ///
    /// \returns The raw struct; the caller must call its `release` (or move it
    ///     on). Its `release` is null when this stream was invalid.
    ArrowArrayStream Release() noexcept;

    /// \brief Whether a stream is held (its `release` is set).
    bool Valid() const noexcept;

private:
    void Reset() noexcept;

    ArrowArrayStream stream_;
};

} // namespace vallis::chem::io
