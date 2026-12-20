/// \file arrow_stream.cpp
/// \brief Implementation of io::ArrowStream.
///
/// Only the C stream interface is used here, no Arrow headers, so this file
/// builds with the library's default visibility and ArrowStream is exported.

#include "vallis/chem/io/arrow_stream.h"

namespace vallis::chem::io {

ArrowStream::ArrowStream() noexcept : stream_{} {}

ArrowStream::ArrowStream(ArrowArrayStream&& raw) noexcept : stream_(raw) {
    raw.release = nullptr;
}

ArrowStream::ArrowStream(ArrowStream&& other) noexcept : stream_(other.Release()) {}

ArrowStream& ArrowStream::operator=(ArrowStream&& other) noexcept {
    if (this != &other) {
        Reset();
        stream_ = other.Release();
    }
    return *this;
}

ArrowStream::~ArrowStream() { Reset(); }

ArrowArrayStream* ArrowStream::Get() noexcept { return &stream_; }

ArrowArrayStream ArrowStream::Release() noexcept {
    ArrowArrayStream out = stream_;
    stream_ = ArrowArrayStream{};
    return out;
}

bool ArrowStream::Valid() const noexcept { return stream_.release != nullptr; }

void ArrowStream::Reset() noexcept {
    if (stream_.release != nullptr) {
        // The producer's release sets release to null itself; clearing the
        // whole struct as well leaves no stale callbacks behind.
        stream_.release(&stream_);
        stream_ = ArrowArrayStream{};
    }
}

}  // namespace vallis::chem::io
