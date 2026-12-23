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

/// Adapts OEPlatform::oeofstream to std::ostream for use with maeparser Writer.
///
/// This streambuf adapter bridges OpenEye's oeofstream to std::ostream
/// so it can be passed to maeparser's Writer which requires shared_ptr<std::ostream>.
class OutputStreamBuf : public std::streambuf {
public:
    /// Constructs an output streambuf adapter.
    ///
    /// :param ofs: The OpenEye output file stream to adapt.
    /// :param buf_size: Size of the internal buffer (default: 8192 bytes).
    explicit OutputStreamBuf(OEPlatform::oeofstream& ofs, std::size_t buf_size = 8192);

protected:
    int overflow(int ch) override;
    std::streamsize xsputn(const char* s, std::streamsize count) override;
    int sync() override;

private:
    OEPlatform::oeofstream& ofs_;
    std::vector<char> buffer_;
    bool FlushBuffer();
};

/// Convenience wrapper: owns the streambuf and provides std::ostream interface.
class OutputStreamAdapter : public std::ostream {
public:
    /// Constructs an ostream adapter.
    ///
    /// :param ofs: The OpenEye output file stream to adapt.
    explicit OutputStreamAdapter(OEPlatform::oeofstream& ofs);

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
class GzipInputBuf : public std::streambuf {
public:
    explicit GzipInputBuf(const std::string& filename, std::size_t buf_size = 4096);
    ~GzipInputBuf() override;

    GzipInputBuf(const GzipInputBuf&) = delete;
    GzipInputBuf& operator=(const GzipInputBuf&) = delete;

protected:
    int_type underflow() override;

private:
    gzFile gz_;
    std::vector<char> buffer_;
};

/// istream that reads from a gzip file.
class GzipInputStream : public std::istream {
public:
    explicit GzipInputStream(const std::string& filename);

private:
    GzipInputBuf buf_;
};

/// Returns true if the filename has a gzip Maestro extension (.mae.gz or .maegz), in any
/// letter case, as io's format registry matches extensions.
bool is_gzip_filename(const std::string& filename);

/// Creates a shared_ptr<istream> for a gzip file, suitable for maeparser.
std::shared_ptr<std::istream> make_gzip_istream(const std::string& filename);

/// Streambuf that writes to a gzip file via zlib.
class GzipOutputBuf : public std::streambuf {
public:
    explicit GzipOutputBuf(const std::string& filename, std::size_t buf_size = 8192);
    ~GzipOutputBuf() override;

    GzipOutputBuf(const GzipOutputBuf&) = delete;
    GzipOutputBuf& operator=(const GzipOutputBuf&) = delete;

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
class GzipOutputStream : public std::ostream {
public:
    explicit GzipOutputStream(const std::string& filename);
    ~GzipOutputStream() override;

private:
    GzipOutputBuf buf_;
};

/// Creates a shared_ptr<ostream> for a gzip file, suitable for maeparser.
std::shared_ptr<std::ostream> make_gzip_ostream(const std::string& filename);

} // namespace vallis::chem::io::maestro::detail
