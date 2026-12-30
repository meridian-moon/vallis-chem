#include "streams.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstring>
#include <ios>
#include <memory>
#include <stdexcept>
#include <string>

namespace vallis::chem::io::maestro::detail {

InputStreamBuf::InputStreamBuf(OEPlatform::oeifstream& ifs, std::size_t buf_size)
    : ifs_(ifs), buffer_(buf_size) {
    setg(buffer_.data(), buffer_.data(), buffer_.data());
}

InputStreamBuf::int_type InputStreamBuf::underflow() {
    if (gptr() < egptr()) return traits_type::to_int_type(*gptr());

    // Read from oeifstream into our buffer
    oesize_t bytes_read = ifs_.read(buffer_.data(), static_cast<oesize_t>(buffer_.size()));

    if (bytes_read == 0) return traits_type::eof();

    setg(buffer_.data(), buffer_.data(), buffer_.data() + bytes_read);
    return traits_type::to_int_type(*gptr());
}

InputStreamAdapter::InputStreamAdapter(OEPlatform::oeifstream& ifs)
    : std::istream(&buf_), buf_(ifs) {}

std::shared_ptr<std::istream> make_input_stream(OEPlatform::oeifstream& ifs) {
    return std::make_shared<InputStreamAdapter>(ifs);
}

// --- Output adapter ---

OutputStreamBuf::OutputStreamBuf(OEPlatform::oeofstream& ofs, std::size_t buf_size)
    : ofs_(ofs), buffer_(buf_size + 1) {
    setp(buffer_.data(), buffer_.data() + buf_size);
}

bool OutputStreamBuf::FlushBuffer() {
    const std::ptrdiff_t n = pptr() - pbase();
    // Emptied even when the write fails, so a failed stream does not resend these bytes.
    pbump(static_cast<int>(-n));
    if (n == 0) return true;
    return ofs_.write(pbase(), static_cast<oesize_t>(n)) == static_cast<oesize_t>(n);
}

bool OutputStreamBuf::Finish() { return FlushBuffer() && ofs_.flush(); }

int OutputStreamBuf::overflow(int ch) {
    if (!FlushBuffer()) return traits_type::eof();
    if (ch != traits_type::eof()) {
        *pptr() = static_cast<char>(ch);
        pbump(1);
    }
    return traits_type::not_eof(ch);
}

std::streamsize OutputStreamBuf::xsputn(const char* s, std::streamsize count) {
    if (count > epptr() - pptr()) {
        // A short count makes std::ostream set badbit.
        if (!FlushBuffer()) return 0;
        return static_cast<std::streamsize>(ofs_.write(s, static_cast<oesize_t>(count)));
    }
    std::memcpy(pptr(), s, static_cast<std::size_t>(count));
    pbump(static_cast<int>(count));
    return count;
}

int OutputStreamBuf::sync() { return FlushBuffer() ? 0 : -1; }

OutputStreamAdapter::OutputStreamAdapter(OEPlatform::oeofstream& ofs)
    : std::ostream(&buf_), buf_(ofs) {}

bool OutputStreamAdapter::Finish() {
    if (!buf_.Finish()) setstate(std::ios::badbit);
    return !fail();
}

std::shared_ptr<std::ostream> make_output_stream(OEPlatform::oeofstream& ofs) {
    return std::make_shared<OutputStreamAdapter>(ofs);
}

// --- Gzip stream adapters using zlib ---

GzipInputBuf::GzipInputBuf(const std::string& filename, std::size_t buf_size)
    : gz_(gzopen(filename.c_str(), "rb")), filename_(filename), buffer_(buf_size) {
    if (!gz_) {
        throw std::runtime_error("Failed to open gzip file for reading: " + filename);
    }
    setg(buffer_.data(), buffer_.data(), buffer_.data());
}

GzipInputBuf::~GzipInputBuf() {
    if (gz_) gzclose(gz_);
}

GzipInputBuf::int_type GzipInputBuf::underflow() {
    if (gptr() < egptr()) return traits_type::to_int_type(*gptr());
    if (!gz_ || Failed()) return traits_type::eof();

    const int bytes = gzread(gz_, buffer_.data(), static_cast<unsigned>(buffer_.size()));
    if (bytes > 0) {
        setg(buffer_.data(), buffer_.data(), buffer_.data() + bytes);
        return traits_type::to_int_type(*gptr());
    }
    // gzread returns -1 for corrupt data or a bad CRC or length, and 0 with an error
    // state (Z_BUF_ERROR) for a truncated file; only 0 with Z_OK is the end of the file.
    int errnum = Z_OK;
    const char* message = gzerror(gz_, &errnum);
    if (bytes < 0 || errnum != Z_OK) {
        std::string reason = (message != nullptr && *message != '\0') ? message : "read failed";
        // zlib prefixes its message with the path it was opened with.
        const std::string prefix = filename_ + ": ";
        if (reason.starts_with(prefix)) reason.erase(0, prefix.size());
        error_ = "Corrupt or truncated gzip data in Maestro file '" + filename_ + "': " + reason;
    }
    return traits_type::eof();
}

GzipInputStream::GzipInputStream(const std::string& filename)
    : std::istream(&buf_), buf_(filename) {}

namespace {

bool ends_with_ignoring_case(const std::string& text, const std::string& lower_suffix) {
    if (text.size() < lower_suffix.size()) return false;
    return std::equal(lower_suffix.begin(), lower_suffix.end(),
                      text.end() - static_cast<std::ptrdiff_t>(lower_suffix.size()),
                      [](char expected, char actual) {
                          return expected == std::tolower(static_cast<unsigned char>(actual));
                      });
}

} // namespace

bool is_gzip_filename(const std::string& filename) {
    return ends_with_ignoring_case(filename, ".mae.gz") ||
           ends_with_ignoring_case(filename, ".maegz");
}

std::shared_ptr<GzipInputStream> make_gzip_istream(const std::string& filename) {
    return std::make_shared<GzipInputStream>(filename);
}

GzipOutputBuf::GzipOutputBuf(const std::string& filename, std::size_t buf_size)
    : gz_(gzopen(filename.c_str(), "wb")), buffer_(buf_size + 1) {
    if (!gz_) {
        throw std::runtime_error("Failed to open gzip file for writing: " + filename);
    }
    setp(buffer_.data(), buffer_.data() + buf_size);
}

GzipOutputBuf::~GzipOutputBuf() {
    // A destructor cannot report a failure; writers call Close through Finish first.
    (void)Close();
}

bool GzipOutputBuf::Close() {
    if (!gz_) return true;
    const bool flushed = FlushBuffer();
    // gzclose compresses and writes what zlib still holds, so it can fail too.
    const bool closed = gzclose(gz_) == Z_OK;
    gz_ = nullptr;
    return flushed && closed;
}

bool GzipOutputBuf::FlushBuffer() {
    const std::ptrdiff_t n = pptr() - pbase();
    // Emptied even when the write fails, so a failed stream does not resend these bytes.
    pbump(static_cast<int>(-n));
    if (n == 0) return true;
    return gz_ && gzwrite(gz_, pbase(), static_cast<unsigned>(n)) == static_cast<int>(n);
}

int GzipOutputBuf::overflow(int ch) {
    if (!FlushBuffer()) return traits_type::eof();
    if (ch != traits_type::eof()) {
        *pptr() = static_cast<char>(ch);
        pbump(1);
    }
    return traits_type::not_eof(ch);
}

std::streamsize GzipOutputBuf::xsputn(const char* s, std::streamsize count) {
    if (count > epptr() - pptr()) {
        // A short count makes std::ostream set badbit; gzwrite returns 0 on error.
        if (!FlushBuffer() || !gz_) return 0;
        return std::max(gzwrite(gz_, s, static_cast<unsigned>(count)), 0);
    }
    std::memcpy(pptr(), s, static_cast<std::size_t>(count));
    pbump(static_cast<int>(count));
    return count;
}

int GzipOutputBuf::sync() { return FlushBuffer() ? 0 : -1; }

GzipOutputStream::GzipOutputStream(const std::string& filename)
    : std::ostream(&buf_), buf_(filename) {}

GzipOutputStream::~GzipOutputStream() { flush(); }

bool GzipOutputStream::Finish() {
    if (!buf_.Close()) setstate(std::ios::badbit);
    return !fail();
}

std::shared_ptr<std::ostream> make_gzip_ostream(const std::string& filename) {
    return std::make_shared<GzipOutputStream>(filename);
}

} // namespace vallis::chem::io::maestro::detail