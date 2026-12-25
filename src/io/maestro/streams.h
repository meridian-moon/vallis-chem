#pragma once

/// \file streams.h
/// \brief std::istream and std::ostream adapters over OpenEye and gzip streams for
/// maeparser (not installed).

#include <cstddef>
#include <istream>
#include <memory>
#include <ostream>
#include <streambuf>
#include <string>
#include <vector>

#include <zlib.h>

#include <oechem.h>

namespace vallis::chem::io::maestro::detail {

/// Adapts OEPlatform::oeifstream to std::istream for use with maeparser.
///
/// This streambuf adapter bridges OpenEye's oeifstream to std::istream
/// so it can be passed to maeparser's Reader which requires shared_ptr<std::istream>.
class InputStreamBuf : public std::streambuf {
public:
    /// Constructs a streambuf adapter.
    ///
    /// :param ifs: The OpenEye input file stream to adapt.
    /// :param buf_size: Size of the internal buffer (default: 4096 bytes).
    explicit InputStreamBuf(OEPlatform::oeifstream& ifs, std::size_t buf_size = 4096);

protected:
    /// Refills the buffer when it's exhausted.
    ///
    /// :returns: The next character, or EOF if no more data available.
    int_type underflow() override;

private:
    OEPlatform::oeifstream& ifs_;
    std::vector<char> buffer_;
};

/// Convenience wrapper: owns the streambuf and provides std::istream interface.
///
/// This class makes it easy to use an oeifstream as a std::istream by managing
/// the streambuf internally.
class InputStreamAdapter : public std::istream {
public:
    /// Constructs an istream adapter.
    ///
    /// :param ifs: The OpenEye input file stream to adapt.
    explicit InputStreamAdapter(OEPlatform::oeifstream& ifs);

private:
    InputStreamBuf buf_;
};

/// Creates a shared_ptr<std::istream> from an oeifstream for use with maeparser.
///
/// The returned shared_ptr owns the underlying InputStreamAdapter, keeping it alive
/// as long as the maeparser Reader holds the pointer.
///
/// :param ifs: The OpenEye input file stream to adapt.
/// :returns: Shared pointer to an istream wrapping the oeifstream.
std::shared_ptr<std::istream> make_input_stream(OEPlatform::oeifstream& ifs);

/// An output stream whose backend holds data that std::ostream::flush does not reach.
///
/// ``flush`` hands the adapters' buffers to their backend (an oeofstream or zlib), which
/// buffers again; only ``Finish`` writes that through, so a backend failure such as a
/// full disk can surface there and nowhere else. A writer calls ``Finish`` once, when
/// it is done with the stream.
class FinishableOutput {
public:
    /// Writes everything still buffered through to the backend.
    ///
    /// Sets badbit on the stream when that fails.
    ///
    /// :returns: True when the stream has not failed, now or earlier.
    virtual bool Finish() = 0;

protected:
    FinishableOutput() = default;
    ~FinishableOutput() = default;
    FinishableOutput(const FinishableOutput&) = default;
    FinishableOutput& operator=(const FinishableOutput&) = default;
    FinishableOutput(FinishableOutput&&) = default;
    FinishableOutput& operator=(FinishableOutput&&) = default;
};

/// Adapts OEPlatform::oeofstream to std::ostream for use with maeparser Writer.
///
/// This streambuf adapter bridges OpenEye's oeofstream to std::ostream
/// so it can be passed to maeparser's Writer which requires shared_ptr<std::ostream>.
///
/// oeofstream keeps no error state: a write that cannot reach the file returns a short
/// count, and a flush that fails returns false. The adapter turns both into streambuf
/// failures, so the wrapping std::ostream sets badbit.
class OutputStreamBuf : public std::streambuf {
public:
    /// Constructs an output streambuf adapter.
    ///
    /// :param ofs: The OpenEye output file stream to adapt.
    /// :param buf_size: Size of the internal buffer (default: 8192 bytes).
    explicit OutputStreamBuf(OEPlatform::oeofstream& ofs, std::size_t buf_size = 8192);

    /// Hands the buffer to the oeofstream and flushes it to its file.
    ///
    /// :returns: False if either step fails.
    bool Finish();

protected:
    int overflow(int ch) override;
    std::streamsize xsputn(const char* s, std::streamsize count) override;
    /// Hands the buffer to the oeofstream without flushing the oeofstream: maeparser
    /// ends every atom row with std::endl, and a system call per row would be slow.
    int sync() override;

private:
    OEPlatform::oeofstream& ofs_;
    std::vector<char> buffer_;
    bool FlushBuffer();
};

/// Convenience wrapper: owns the streambuf and provides std::ostream interface.
class OutputStreamAdapter : public std::ostream, public FinishableOutput {
public:
    /// Constructs an ostream adapter.
    ///
    /// :param ofs: The OpenEye output file stream to adapt.
    explicit OutputStreamAdapter(OEPlatform::oeofstream& ofs);

    /// Flushes the oeofstream; it stays open, as it belongs to the caller.
    bool Finish() override;

private:
    OutputStreamBuf buf_;
};

/// Creates a shared_ptr<std::ostream> from an oeofstream for use with maeparser Writer.
///
/// :param ofs: The OpenEye output file stream to adapt.
/// :returns: Shared pointer to an ostream wrapping the oeofstream.
std::shared_ptr<std::ostream> make_output_stream(OEPlatform::oeofstream& ofs);

// --- Gzip stream adapters using zlib (universal2-safe) ---

/// Streambuf that reads from a gzip file via zlib.
///
/// A std::streambuf can only report end of file, so a read that zlib fails (corrupt
/// data, a bad CRC or length, a truncated file) ends the input as end of file would,
/// and the failure is kept for the reader to check with ``Failed``.
class GzipInputBuf : public std::streambuf {
public:
    explicit GzipInputBuf(const std::string& filename, std::size_t buf_size = 4096);
    ~GzipInputBuf() override;

    GzipInputBuf(const GzipInputBuf&) = delete;
    GzipInputBuf& operator=(const GzipInputBuf&) = delete;

    /// :returns: True once a read has failed; later reads report end of file.
    [[nodiscard]] bool Failed() const { return !error_.empty(); }

    /// :returns: The failure, with the file name and zlib's message, or an empty string.
    [[nodiscard]] const std::string& Error() const { return error_; }

protected:
    int_type underflow() override;

private:
    gzFile gz_;
    std::string filename_;
    std::vector<char> buffer_;
    std::string error_;
};

/// istream that reads from a gzip file.
class GzipInputStream : public std::istream {
public:
    explicit GzipInputStream(const std::string& filename);

    /// :returns: True once a read of the gzip data has failed.
    [[nodiscard]] bool Failed() const { return buf_.Failed(); }

    /// :returns: The failure's description, or an empty string.
    [[nodiscard]] const std::string& Error() const { return buf_.Error(); }

private:
    GzipInputBuf buf_;
};

/// Returns true if the filename has a gzip Maestro extension (.mae.gz or .maegz), in any
/// letter case, as io's format registry matches extensions.
bool is_gzip_filename(const std::string& filename);

/// Creates a stream for a gzip file, suitable for maeparser.
///
/// The pointer is typed so that its owner can check ``Failed`` after an end of file.
std::shared_ptr<GzipInputStream> make_gzip_istream(const std::string& filename);

/// Streambuf that writes to a gzip file via zlib.
///
/// A gzwrite that accepts fewer bytes than it was given is a failure, reported the way
/// std::streambuf requires, so the wrapping std::ostream sets badbit.
class GzipOutputBuf : public std::streambuf {
public:
    explicit GzipOutputBuf(const std::string& filename, std::size_t buf_size = 8192);
    ~GzipOutputBuf() override;

    GzipOutputBuf(const GzipOutputBuf&) = delete;
    GzipOutputBuf& operator=(const GzipOutputBuf&) = delete;

    /// Writes the buffer, ends the gzip stream and closes the file.
    ///
    /// Later writes fail. Calling Close again does nothing and returns true.
    ///
    /// :returns: False if the final write or gzclose fails.
    bool Close();

protected:
    int overflow(int ch) override;
    std::streamsize xsputn(const char* s, std::streamsize count) override;
    int sync() override;

private:
    gzFile gz_;
    std::vector<char> buffer_;
    bool FlushBuffer();
};

/// ostream that writes to a gzip file.
class GzipOutputStream : public std::ostream, public FinishableOutput {
public:
    explicit GzipOutputStream(const std::string& filename);
    ~GzipOutputStream() override;

    GzipOutputStream(const GzipOutputStream&) = delete;
    GzipOutputStream& operator=(const GzipOutputStream&) = delete;
    GzipOutputStream(GzipOutputStream&&) = delete;
    GzipOutputStream& operator=(GzipOutputStream&&) = delete;

    /// Closes the gzip file. zlib holds compressed data until then, so this is where a
    /// failed write of the file's tail is seen.
    bool Finish() override;

private:
    GzipOutputBuf buf_;
};

/// Creates a shared_ptr<ostream> for a gzip file, suitable for maeparser.
std::shared_ptr<std::ostream> make_gzip_ostream(const std::string& filename);

} // namespace vallis::chem::io::maestro::detail
