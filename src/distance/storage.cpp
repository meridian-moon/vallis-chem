/**
 * @file storage.cpp
 * @brief Implementation of storage backend classes.
 */

#include "vallis/chem/distance/storage.h"

#include "storage_overflow.h"
#include "vallis/chem/distance/condensed_index.h"
#include "vallis/chem/distance/error.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#ifdef _WIN32
// Win32 has no POSIX mmap; use CreateFileMapping + MapViewOfFile instead.
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <cerrno>
#endif

namespace vallis::chem::distance {

namespace {

/**
 * @brief Build and throw the out-of-range diagnostic for a bad Get index.
 *
 * Deliberately out of line rather than folded into check_index_range: the
 * message temporaries would otherwise force exception cleanup paths into
 * every Get, which measured a third slower on a Get-bound workload than the
 * two comparisons themselves cost. The wording follows
 * ``cluster::detail::validate_cluster_members`` in cluster/distance_access.h.
 *
 * :param backend: Storage class name, used in the message.
 * :param index: The offending index.
 * :param n: Number of samples the storage was constructed for.
 * :raises std::out_of_range: Always.
 */
[[noreturn]] void report_index_out_of_range(const char* backend, std::size_t index, std::size_t n) {
    throw std::out_of_range(std::string(backend) + " index " + std::to_string(index) +
                            " is outside the storage range of " + std::to_string(n) + " samples");
}

/**
 * @brief Refuse a Get whose indices fall outside the stored sample range.
 *
 * An out-of-range index yields a wrong answer, not a diagnosable failure, and
 * which one depends on the backend and the index. Off the diagonal,
 * DenseStorage and MMapStorage dereference the computed index, so past the end
 * they read outside the allocation -- which for MMapStorage can run past the
 * mapping -- while inside it they return whatever real pair the index collides
 * with (CondensedIndex(4, 0, 4) == 3 == CondensedIndex(4, 1, 2)). SparseStorage
 * dereferences nothing: its lookup collides the same way, or misses and
 * reports a bogus "not stored" 0.0. On the diagonal every backend returns 0.0
 * without an index. Each answers about a nonexistent item.
 *
 * :param backend: Storage class name, used in the message.
 * :param i: Index of first item.
 * :param j: Index of second item.
 * :param n: Number of samples the storage was constructed for.
 * :raises std::out_of_range: If either index is at or beyond n.
 */
inline void check_index_range(const char* backend, std::size_t i, std::size_t j, std::size_t n) {
    if (i >= n || j >= n) {
        report_index_out_of_range(backend, i >= n ? i : j, n);
    }
}

/**
 * @brief Build and throw the diagnostic for a Set aimed at the diagonal.
 *
 * Out of line for the same reason as report_index_out_of_range: Set runs once
 * per pair over the whole matrix, so the message temporaries stay off its path.
 *
 * :param backend: Storage class name, used in the message.
 * :param index: The index repeated on both sides of the pair.
 * :raises std::invalid_argument: Always.
 */
[[noreturn]] void report_diagonal_set(const char* backend, std::size_t index) {
    const std::string text = std::to_string(index);
    throw std::invalid_argument(std::string(backend) + " cannot store the diagonal pair (" + text +
                                ", " + text +
                                "); only distances between distinct items are stored");
}

/**
 * @brief Refuse a Set whose indices name no storable pair.
 *
 * Set is the write half of the range contract Get already enforces, and it
 * fails worse: Get returns a wrong answer, Set destroys a right one. Both
 * refusals below describe writes the condensed formula happily performs.
 *
 * Out of range, CondensedIndex maps the pair to some other slot, so the write
 * either replaces an unrelated distance -- CondensedIndex(5, 2, 5) == 9 ==
 * CondensedIndex(5, 3, 4) -- or, further out, leaves the allocation entirely.
 * For MMapStorage that means writing past the mapping.
 *
 * On the diagonal every index is in range yet the pair still has no slot:
 * only the upper triangle is stored and Get answers i == j from a shortcut
 * rather than from memory. CondensedIndex has no value to return for it and
 * yields a neighbour's -- CondensedIndex(5, 2, 2) == 6 == CondensedIndex(5, 1, 4).
 *
 * The range check runs first so that an out-of-range diagonal is reported as
 * the range error it also is: naming no item is the more basic complaint, and
 * it is the one the caller must fix first.
 *
 * :param backend: Storage class name, used in the message.
 * :param i: Index of first item.
 * :param j: Index of second item.
 * :param n: Number of samples the storage was constructed for.
 * :raises std::out_of_range: If either index is at or beyond n.
 * :raises std::invalid_argument: If the indices are in range but equal.
 */
inline void check_set_indices(const char* backend, std::size_t i, std::size_t j, std::size_t n) {
    check_index_range(backend, i, j, n);
    if (i == j) {
        report_diagonal_set(backend, i);
    }
}

/**
 * @brief Refuse a mapped file larger than this platform's file APIs can size.
 *
 * A byte count that fits in size_t can still exceed the signed offset the
 * resize calls take -- ftruncate takes an off_t, and the Win32 branch sets the
 * end of file from a LONGLONG -- in which case they receive it as a negative
 * size.
 *
 * Callers invoke this before opening the file so that a refused size leaves
 * nothing behind; MMapStorage creates the file it maps.
 *
 * :param bytes: Byte count derived from the sample count.
 * :param n: Number of items the backend was asked to store, used in the message.
 * :raises std::overflow_error: If bytes exceeds the platform's file size limit.
 */
void check_file_size_fits_offset(std::size_t bytes, std::size_t n) {
#ifdef _WIN32
    // The Win32 branch sizes files through a LONGLONG, a signed 64-bit value.
    // MSVC's off_t is a 32-bit long and describes none of the calls used here.
    const auto limit = static_cast<uint64_t>(std::numeric_limits<int64_t>::max());
#else
    const auto limit = static_cast<uint64_t>(std::numeric_limits<off_t>::max());
#endif
    if (static_cast<uint64_t>(bytes) > limit) {
        throw std::overflow_error("MMapStorage: sample count " + std::to_string(n) + " needs " +
                                  std::to_string(bytes) + " bytes, past the " +
                                  std::to_string(limit) + " byte file size limit on this platform");
    }
}

/// Bytes of zeros written at a time; small enough for the stack of any thread.
constexpr std::size_t ZERO_BLOCK_BYTES = std::size_t{64} * 1024;

} // namespace

namespace detail {

// Declared in storage_overflow.h, which is where its contract is written.
std::size_t checked_pair_count(std::size_t n, const char* backend) {
    // The pair count is condensed_index.h's, so the backends and the index
    // helpers agree on which n has one.
    const std::optional<std::size_t> pairs = condensed_pair_count(n);
    if (!pairs) {
        throw std::overflow_error(std::string(backend) + ": sample count " + std::to_string(n) +
                                  " has more pairs than size_t can hold");
    }
    // A pair count that fits can still have a byte count that does not, and
    // that product is the one the allocation actually uses.
    if (*pairs > std::numeric_limits<std::size_t>::max() / sizeof(double)) {
        throw std::overflow_error(std::string(backend) + ": sample count " + std::to_string(n) +
                                  " needs more than size_t bytes of storage");
    }
    return *pairs;
}

// Declared in storage_overflow.h, which is where its contract is written.
void check_condensed_product(std::size_t n, const char* backend) {
    // n * (n - 1) is twice the pair count, so it fits exactly when the pair
    // count fits and is at most SIZE_MAX / 2, the division rounding down.
    const std::optional<std::size_t> pairs = condensed_pair_count(n);
    if (!pairs || *pairs > std::numeric_limits<std::size_t>::max() / 2) {
        throw std::overflow_error(std::string(backend) + ": sample count " + std::to_string(n) +
                                  " is too large for condensed index arithmetic in size_t");
    }
}

} // namespace detail

// DenseStorage implementation

DenseStorage::DenseStorage(std::size_t n)
    : n_(n), data_(detail::checked_pair_count(n, "DenseStorage"), 0.0) {}

void DenseStorage::Set(std::size_t i, std::size_t j, double value) {
    check_set_indices("DenseStorage", i, j, n_);

    // Ensure i < j for upper triangle storage
    if (i > j) {
        std::swap(i, j);
    }
    assert(i < j && "Set requires i < j after swap");

    std::size_t index = CondensedIndex(n_, i, j);
    data_[index] = value;
}

double DenseStorage::Get(std::size_t i, std::size_t j) const {
    // Checked ahead of the diagonal shortcut: Get(1000, 1000) on a two-sample
    // matrix names no real item either.
    check_index_range("DenseStorage", i, j, n_);

    // Diagonal is always zero
    if (i == j) {
        return 0.0;
    }

    // Ensure i < j for upper triangle storage
    if (i > j) {
        std::swap(i, j);
    }

    std::size_t index = CondensedIndex(n_, i, j);
    return data_[index];
}

std::size_t DenseStorage::NumSamples() const { return n_; }

std::size_t DenseStorage::NumPairs() const { return data_.size(); }

double* DenseStorage::Data() { return data_.data(); }

const double* DenseStorage::Data() const { return data_.data(); }

std::size_t DenseStorage::CondensedIndex(std::size_t n, std::size_t i, std::size_t j) {
    // Formula: n * i - i * (i + 1) / 2 + j - i - 1
    // This matches scipy.spatial.distance.squareform condensed indexing
    assert(i < j && "CondensedIndex requires i < j");
    return n * i - i * (i + 1) / 2 + j - i - 1;
}

// MMapStorage implementation

#ifdef _WIN32

namespace {

// Format a human-readable message from GetLastError() for diagnostics.
std::string win32_error_message(DWORD code) {
    LPSTR buf = nullptr;
    DWORD len = FormatMessageA(
        FORMAT_MESSAGE_ALLOCATE_BUFFER | FORMAT_MESSAGE_FROM_SYSTEM | FORMAT_MESSAGE_IGNORE_INSERTS,
        nullptr, code, MAKELANGID(LANG_NEUTRAL, SUBLANG_DEFAULT), reinterpret_cast<LPSTR>(&buf), 0,
        nullptr);
    std::string msg = (len && buf) ? std::string(buf, len) : "Unknown error";
    if (buf) {
        LocalFree(buf);
    }
    while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) {
        msg.pop_back();
    }
    return msg + " (code " + std::to_string(code) + ")";
}

/**
 * @brief Write zeros over the bytes [begin, end) of a file.
 *
 * :param file: Handle open for writing; its file pointer is moved.
 * :param begin: First byte to write.
 * :param end: One past the last byte to write.
 * :returns: ERROR_SUCCESS, or the error of the call that failed.
 */
DWORD write_zeros(HANDLE file, std::size_t begin, std::size_t end) {
    const std::array<char, ZERO_BLOCK_BYTES> zeros{};
    LARGE_INTEGER offset;
    offset.QuadPart = static_cast<LONGLONG>(begin);
    if (!SetFilePointerEx(file, offset, nullptr, FILE_BEGIN)) {
        return GetLastError();
    }
    while (begin < end) {
        const DWORD count = static_cast<DWORD>(std::min(end - begin, zeros.size()));
        DWORD written = 0;
        if (!WriteFile(file, zeros.data(), count, &written, nullptr)) {
            return GetLastError();
        }
        if (written == 0) {
            return ERROR_WRITE_FAULT;
        }
        begin += written;
    }
    return ERROR_SUCCESS;
}

} // namespace

MMapStorage::MMapStorage(const std::string& path, std::size_t n, MMapOpenMode mode)
    : n_(n),
      num_pairs_(detail::checked_pair_count(n, "MMapStorage")),
      file_size_(num_pairs_ * sizeof(double)),
      file_handle_(INVALID_HANDLE_VALUE) {
    // Ahead of CreateFileA, so a size this platform cannot represent leaves no
    // file behind.
    check_file_size_fits_offset(file_size_, n);

    // CREATE_ALWAYS would truncate; OPEN_ALWAYS keeps existing contents,
    // matching the POSIX O_RDWR|O_CREAT behavior used on other platforms.
    DWORD disposition = OPEN_ALWAYS;
    if (mode == MMapOpenMode::CREATE_EXCLUSIVE) {
        disposition = CREATE_NEW;
    } else if (mode == MMapOpenMode::EXISTING_ONLY) {
        disposition = OPEN_EXISTING;
    }
    // FILE_SHARE_DELETE lets the file be renamed, linked and unlinked while it
    // is mapped, as POSIX allows: pdist publishes a new output that way.
    HANDLE fh =
        CreateFileA(path.c_str(), GENERIC_READ | GENERIC_WRITE, FILE_SHARE_READ | FILE_SHARE_DELETE,
                    nullptr, disposition, FILE_ATTRIBUTE_NORMAL, nullptr);
    // OPEN_ALWAYS sets the last error on success too, to say whether the file
    // was there.
    const DWORD open_error = GetLastError();
    if (fh == INVALID_HANDLE_VALUE) {
        throw StorageError("MMapStorage: Failed to open file " + path + ": " +
                           win32_error_message(open_error));
    }
    file_handle_ = fh;
    const bool created =
        mode == MMapOpenMode::CREATE_EXCLUSIVE ||
        (mode == MMapOpenMode::CREATE_OR_OPEN && open_error != ERROR_ALREADY_EXISTS);
    created_ = created;

    std::size_t existing_size = 0;
    bool resized = false;

    // No destructor runs when this constructor throws, so every failure from
    // here on goes through this: it releases the handles, removes a file this
    // call created and gives an extended one its former size back. The caller
    // passes the error, because the calls in here replace the last one.
    const auto abandon = [&](const char* step, DWORD error) {
        // A mapped file cannot be cut, so the mapping goes first.
        if (data_ != nullptr) {
            UnmapViewOfFile(data_);
        }
        if (mapping_handle_ != nullptr) {
            CloseHandle(mapping_handle_);
        }
        bool restored = true;
        if (!created && resized && existing_size < file_size_) {
            LARGE_INTEGER old_size;
            old_size.QuadPart = static_cast<LONGLONG>(existing_size);
            restored = SetFilePointerEx(fh, old_size, nullptr, FILE_BEGIN) && SetEndOfFile(fh);
        }
        CloseHandle(fh);
        bool removed = true;
        if (created) {
            removed = DeleteFileA(path.c_str()) != 0;
        }
        return StorageError(std::string("MMapStorage: Failed to ") + step + " " + path + ": " +
                            win32_error_message(error) +
                            (restored ? "" : "; its former size could not be restored") +
                            (removed ? "" : "; the partly written file could not be removed"));
    };

    LARGE_INTEGER size_on_disk;
    if (!GetFileSizeEx(fh, &size_on_disk)) {
        const DWORD error = GetLastError();
        throw abandon("stat file", error);
    }
    existing_size = static_cast<std::size_t>(size_on_disk.QuadPart);

    if (existing_size != file_size_) {
        LARGE_INTEGER new_size;
        new_size.QuadPart = static_cast<LONGLONG>(file_size_);
        if (!SetFilePointerEx(fh, new_size, nullptr, FILE_BEGIN) || !SetEndOfFile(fh)) {
            const DWORD error = GetLastError();
            throw abandon("resize file", error);
        }
        resized = true;
    }

    // A zero-length mapping fails on POSIX and Win32; no pairs need no memory.
    if (file_size_ == 0) {
        return;
    }

    const DWORD size_high =
        static_cast<DWORD>((static_cast<uint64_t>(file_size_) >> 32) & 0xFFFFFFFFu);
    const DWORD size_low = static_cast<DWORD>(static_cast<uint64_t>(file_size_) & 0xFFFFFFFFu);
    mapping_handle_ = CreateFileMappingA(fh, nullptr, PAGE_READWRITE, size_high, size_low, nullptr);
    if (mapping_handle_ == nullptr) {
        const DWORD error = GetLastError();
        throw abandon("create file mapping", error);
    }

    data_ = static_cast<double*>(
        MapViewOfFile(mapping_handle_, FILE_MAP_READ | FILE_MAP_WRITE, 0, 0, file_size_));
    if (data_ == nullptr) {
        const DWORD error = GetLastError();
        throw abandon("map view of file", error);
    }

    // As in the POSIX branch below, which says why it is written, not mapped,
    // why it follows the mapping and why the added bytes go first.
    if (existing_size < file_size_) {
        DWORD error = write_zeros(fh, existing_size, file_size_);
        if (error == ERROR_SUCCESS) {
            error = write_zeros(fh, 0, existing_size);
        }
        if (error != ERROR_SUCCESS) {
            throw abandon("write zeros to file", error);
        }
    }
}

MMapStorage::~MMapStorage() {
    if (data_ != nullptr) {
        UnmapViewOfFile(data_);
    }
    if (mapping_handle_ != nullptr) {
        CloseHandle(mapping_handle_);
    }
    if (file_handle_ != INVALID_HANDLE_VALUE && file_handle_ != nullptr) {
        CloseHandle(file_handle_);
    }
}

#else // !_WIN32

namespace detail {

// Declared in storage_overflow.h, which is where its contract is written.
int write_zeros(int fd, std::size_t begin, std::size_t end) {
    const std::array<char, ZERO_BLOCK_BYTES> zeros{};
    while (begin < end) {
        const std::size_t count = std::min(end - begin, zeros.size());
        const ssize_t written = pwrite(fd, zeros.data(), count, static_cast<off_t>(begin));
        if (written == -1) {
            if (errno == EINTR) {
                continue;
            }
            return errno;
        }
        if (written == 0) {
            // Not expected of a file, and trying again could go on for ever.
            return EIO;
        }
        begin += static_cast<std::size_t>(written);
    }
    return 0;
}

} // namespace detail

MMapStorage::MMapStorage(const std::string& path, std::size_t n, MMapOpenMode mode)
    : n_(n),
      num_pairs_(detail::checked_pair_count(n, "MMapStorage")),
      file_size_(num_pairs_ * sizeof(double)) {
    // Ahead of open(O_CREAT), so a size this platform cannot represent leaves
    // no file behind.
    check_file_size_fits_offset(file_size_, n);

    // O_EXCL first, because only that tells a file this call created, which a
    // failure below removes, from one that was there. EXISTING_ONLY leaves out
    // O_CREAT, so it cannot create a file, nor the target of a dangling link.
    bool created = false;
    if (mode == MMapOpenMode::EXISTING_ONLY) {
        fd_ = open(path.c_str(), O_RDWR);
    } else {
        fd_ = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0644);
        created = fd_ != -1;
        if (!created && errno == EEXIST && mode == MMapOpenMode::CREATE_OR_OPEN) {
            fd_ = open(path.c_str(), O_RDWR | O_CREAT, 0644);
        }
    }
    if (fd_ == -1) {
        const int error = errno;
        throw StorageError("MMapStorage: Failed to open file " + path + ": " +
                           std::strerror(error));
    }
    created_ = created;

    std::size_t existing_size = 0;
    bool resized = false;

    // No destructor runs when this constructor throws, so every failure from
    // here on goes through this: it releases the descriptor and the mapping,
    // removes a file this call created and gives an extended one its former
    // size back. The caller passes the error, because the calls in here can
    // replace errno.
    const auto abandon = [&](const char* step, int error) {
        if (data_ != nullptr) {
            munmap(data_, file_size_);
        }
        bool restored = true;
        bool removed = true;
        if (created) {
            removed = unlink(path.c_str()) == 0;
        } else if (resized && existing_size < file_size_) {
            restored = ftruncate(fd_, static_cast<off_t>(existing_size)) == 0;
        }
        close(fd_);
        return StorageError(std::string("MMapStorage: Failed to ") + step + " " + path + ": " +
                            std::strerror(error) +
                            (restored ? "" : "; its former size could not be restored") +
                            (removed ? "" : "; the partly written file could not be removed"));
    };

    // Check existing file size
    struct stat st;
    if (fstat(fd_, &st) == -1) {
        const int error = errno;
        throw abandon("stat file", error);
    }
    existing_size = static_cast<std::size_t>(st.st_size);

    // Resize file if needed. check_file_size_fits_offset has shown that the
    // size fits an off_t.
    if (existing_size != file_size_) {
        if (ftruncate(fd_, static_cast<off_t>(file_size_)) == -1) {
            const int error = errno;
            throw abandon("resize file", error);
        }
        resized = true;
    }

    // A zero-length mapping fails on POSIX and Win32; no pairs need no memory.
    if (file_size_ == 0) {
        return;
    }

    // Memory map the file
    void* mapping = mmap(nullptr, file_size_, PROT_READ | PROT_WRITE, MAP_SHARED, fd_, 0);
    if (mapping == MAP_FAILED) {
        const int error = errno;
        throw abandon("mmap file", error);
    }
    data_ = static_cast<double*>(mapping);

    // A new or extended file is zero-filled across the whole mapping, not only
    // the bytes the resize added; a file that was already this size, or was
    // truncated to it, keeps its bytes.
    //
    // The zeros are written, not stored through the mapping: the resize leaves
    // a hole, and a store that finds no disk space for it raises SIGBUS, while
    // a write reports ENOSPC. They follow the mapping, so that a size no
    // address space can map is refused before the disk is filled for it. The
    // added bytes go first, so that a full disk leaves the old values alone.
    if (existing_size < file_size_) {
        int error = detail::write_zeros(fd_, existing_size, file_size_);
        if (error == 0) {
            error = detail::write_zeros(fd_, 0, existing_size);
        }
        if (error != 0) {
            throw abandon("write zeros to file", error);
        }
    }
}

MMapStorage::~MMapStorage() {
    if (data_ != nullptr) {
        munmap(data_, file_size_);
    }
    if (fd_ != -1) {
        close(fd_);
    }
}

#endif // _WIN32

void MMapStorage::Set(std::size_t i, std::size_t j, double value) {
    check_set_indices("MMapStorage", i, j, n_);

    // Ensure i < j for upper triangle storage
    if (i > j) {
        std::swap(i, j);
    }
    assert(i < j && "Set requires i < j after swap");

    std::size_t index = CondensedIndex(n_, i, j);
    data_[index] = value;
}

double MMapStorage::Get(std::size_t i, std::size_t j) const {
    check_index_range("MMapStorage", i, j, n_);

    // Diagonal is always zero
    if (i == j) {
        return 0.0;
    }

    // Ensure i < j for upper triangle storage
    if (i > j) {
        std::swap(i, j);
    }

    std::size_t index = CondensedIndex(n_, i, j);
    return data_[index];
}

std::size_t MMapStorage::NumSamples() const { return n_; }

std::size_t MMapStorage::NumPairs() const { return num_pairs_; }

double* MMapStorage::Data() { return data_; }

const double* MMapStorage::Data() const { return data_; }

bool MMapStorage::Created() const { return created_; }

std::size_t MMapStorage::CondensedIndex(std::size_t n, std::size_t i, std::size_t j) {
    // Formula: n * i - i * (i + 1) / 2 + j - i - 1
    // This matches scipy.spatial.distance.squareform condensed indexing
    assert(i < j && "CondensedIndex requires i < j");
    return n * i - i * (i + 1) / 2 + j - i - 1;
}

// SparseStorage implementation

SparseStorage::SparseStorage(std::size_t n, double cutoff) : n_(n), cutoff_(cutoff) {
    // No byte check bounds n here, because nothing is allocated per pair, and
    // the condensed formulas this backend shares multiply before they divide.
    detail::check_condensed_product(n, "SparseStorage");
}

void SparseStorage::Set(std::size_t i, std::size_t j, double value) {
    // Checked ahead of the cutoff shortcut: whether a call names a real pair
    // must not depend on the value it carries.
    check_set_indices("SparseStorage", i, j, n_);

    // Only store values at or below cutoff
    if (value > cutoff_) {
        return;
    }

    // Ensure i < j for consistent storage
    if (i > j) {
        std::swap(i, j);
    }
    assert(i < j && "Set requires i < j after swap");

    std::thread::id tid = std::this_thread::get_id();

    std::unique_lock<std::shared_mutex> lock(buffers_mutex_);
    thread_buffers_[tid].emplace_back(i, j, value);
}

double SparseStorage::Get(std::size_t i, std::size_t j) const {
    // Sparse lookups miss safely, but an out-of-range pair must still refuse
    // rather than answer 0.0 -- "not stored" and "not an item" differ.
    check_index_range("SparseStorage", i, j, n_);

    // Diagonal is always zero
    if (i == j) {
        return 0.0;
    }

    // Ensure i < j for consistent lookup
    if (i > j) {
        std::swap(i, j);
    }

    std::size_t index = CondensedIndex(n_, i, j);
    auto it = lookup_.find(index);
    if (it != lookup_.end()) {
        return it->second;
    }
    return 0.0;
}

std::size_t SparseStorage::NumSamples() const { return n_; }

std::size_t SparseStorage::NumPairs() const { return n_ * (n_ - 1) / 2; }

double SparseStorage::Cutoff() const { return cutoff_; }

double* SparseStorage::Data() { return nullptr; }

const double* SparseStorage::Data() const { return nullptr; }

void SparseStorage::Finalize() {
    // Merge all per-thread buffers into merged_entries_
    std::unique_lock<std::shared_mutex> lock(buffers_mutex_);

    for (auto& [tid, buffer] : thread_buffers_) {
        merged_entries_.insert(merged_entries_.end(), buffer.begin(), buffer.end());
    }

    // Build lookup map for fast Get() access
    for (const auto& [i, j, value] : merged_entries_) {
        std::size_t index = CondensedIndex(n_, i, j);
        lookup_[index] = value;
    }

    // Clear thread buffers to free memory
    thread_buffers_.clear();
}

const std::vector<std::tuple<std::size_t, std::size_t, double>>& SparseStorage::Entries() const {
    return merged_entries_;
}

std::size_t SparseStorage::CondensedIndex(std::size_t n, std::size_t i, std::size_t j) {
    // Formula: n * i - i * (i + 1) / 2 + j - i - 1
    // This matches scipy.spatial.distance.squareform condensed indexing
    assert(i < j && "CondensedIndex requires i < j");
    return n * i - i * (i + 1) / 2 + j - i - 1;
}

} // namespace vallis::chem::distance
