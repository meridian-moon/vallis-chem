/**
 * @file storage.h
 * @brief Storage backend interface for distance matrices.
 */

#ifndef VALLIS_DISTANCE_STORAGE_H
#define VALLIS_DISTANCE_STORAGE_H

#include <cstddef>
#include <shared_mutex>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace vallis::chem::distance {

/**
 * @brief Abstract base class for storing pairwise distance matrices.
 *
 * StorageBackend defines the interface for storing and retrieving pairwise
 * distances in various formats (dense, sparse, memory-mapped, etc.).
 * All implementations use condensed distance matrix indexing where only
 * the upper triangle (i < j) is stored.
 */
class StorageBackend {
public:
    virtual ~StorageBackend() = default;

    /**
     * @brief Store a distance value for a pair of items.
     *
     * Handles symmetry automatically: Set(i, j, v) and Set(j, i, v) store the
     * same pair. The diagonal is refused rather than stored -- Get answers
     * i == j from a shortcut, so the pair owns no slot to write.
     *
     * :param i: Index of first item (must differ from j).
     * :param j: Index of second item (must differ from i).
     * :param value: Distance value to store.
     * :raises std::out_of_range: If either index is at or beyond NumSamples().
     * :raises std::invalid_argument: If the indices are in range but equal.
     */
    virtual void Set(std::size_t i, std::size_t j, double value) = 0;

    /**
     * @brief Retrieve a distance value for a pair of items.
     *
     * Handles symmetry automatically: Get(i, j) == Get(j, i).
     * Diagonal elements (i == j) return 0.0 for in-range indices; an
     * out-of-range diagonal raises, per the clause below.
     *
     * :param i: Index of first item.
     * :param j: Index of second item.
     * :returns: Distance value between items i and j.
     * :raises std::out_of_range: If either index is at or beyond NumSamples(),
     *     including on the diagonal.
     */
    virtual double Get(std::size_t i, std::size_t j) const = 0;

    /**
     * @brief Get the number of items in the dataset.
     *
     * :returns: Number of items N.
     */
    virtual std::size_t NumSamples() const = 0;

    /**
     * @brief Get the number of pairwise distances stored.
     *
     * :returns: Number of pairs, equal to N * (N - 1) / 2.
     */
    virtual std::size_t NumPairs() const = 0;

    /**
     * @brief Get a pointer to the raw distance data.
     *
     * For backends that store data contiguously in memory, this returns
     * a pointer to the condensed distance array. For backends that don't
     * support this (e.g., sparse), returns nullptr.
     *
     * :returns: Pointer to raw data, or nullptr if not supported.
     */
    virtual double* Data() = 0;

    /**
     * @brief Get a const pointer to the raw distance data.
     *
     * :returns: Const pointer to raw data, or nullptr if not supported.
     */
    virtual const double* Data() const = 0;

    /**
     * @brief Finalize the storage backend after all data has been written.
     *
     * Some backends (e.g., sparse) may need post-processing after all
     * distances have been stored. Default implementation is a no-op.
     */
    virtual void Finalize() {}
};

/**
 * @brief Dense storage backend using condensed distance matrix indexing.
 *
 * DenseStorage stores all N*(N-1)/2 pairwise distances in a contiguous
 * array using scipy-style condensed indexing. For items i and j where i < j,
 * the distance is stored at index: n * i - i * (i + 1) / 2 + j - i - 1.
 *
 * Example::
 *
 *     DenseStorage storage(4);  // 4 items, 6 pairs
 *     storage.Set(0, 1, 1.5);
 *     storage.Set(1, 2, 2.5);
 *     double dist = storage.Get(0, 1);  // Returns 1.5
 */
class DenseStorage : public StorageBackend {
public:
    /**
     * @brief Construct a DenseStorage for n items.
     *
     * :param n: Number of items in the dataset.
     * :raises std::overflow_error: If n names more pairs than size_t can hold,
     *     or more pair bytes than size_t can address. The message names n and
     *     which of the two limits it crossed.
     */
    explicit DenseStorage(std::size_t n);

    void Set(std::size_t i, std::size_t j, double value) override;
    double Get(std::size_t i, std::size_t j) const override;
    std::size_t NumSamples() const override;
    std::size_t NumPairs() const override;
    double* Data() override;
    const double* Data() const override;

private:
    /**
     * @brief Calculate the condensed index for a pair (i, j) where i < j.
     *
     * :param n: Total number of items.
     * :param i: Index of first item (must be less than j).
     * :param j: Index of second item (must be greater than i).
     * :returns: Condensed index in the range [0, n*(n-1)/2).
     */
    static std::size_t CondensedIndex(std::size_t n, std::size_t i, std::size_t j);

    std::size_t n_;            ///< Number of items
    std::vector<double> data_; ///< Condensed distance array
};

/**
 * @brief How MMapStorage opens its file.
 *
 * The names avoid CREATE_NEW and OPEN_EXISTING, which <windows.h> defines as
 * macros.
 */
enum class MMapOpenMode {
    /// Open the file, creating it when the path names nothing. The default.
    CREATE_OR_OPEN,
    /// Create the file; refuse a path that names anything. On POSIX
    /// (O_CREAT | O_EXCL) that includes a dangling symbolic link, whose target
    /// is not created. On Windows (CREATE_NEW) an existing file is refused,
    /// but a dangling symbolic link or other reparse point may be followed
    /// and its target created. The file is one this call made when it was
    /// created; a caller that removes it after a failed run does so by name,
    /// and takes whatever file holds the name then.
    CREATE_EXCLUSIVE,
    /// Open an existing file, following a symbolic link; refuse a path that
    /// names no file, and create nothing.
    EXISTING_ONLY
};

/**
 * @brief Memory-mapped storage backend using condensed distance matrix indexing.
 *
 * MMapStorage uses the same condensed indexing as DenseStorage but backs the
 * data with a memory-mapped file for out-of-core operation. The file persists
 * after the object is destroyed, allowing data to be reused across sessions.
 * The operating system writes the data back when it chooses to; there is no
 * flush, so a power loss can lose it.
 *
 * Example::
 *
 *     MMapStorage storage("distances.bin", 4);  // 4 items, 6 pairs
 *     storage.Set(0, 1, 1.5);
 *     storage.Set(1, 2, 2.5);
 *     double dist = storage.Get(0, 1);  // Returns 1.5
 */
class MMapStorage : public StorageBackend {
public:
    /**
     * @brief Construct a memory-mapped storage backend.
     *
     * Creates or opens a file at path and maps it into memory. A file of the
     * matrix's size is reused as it is. A smaller or missing file is extended
     * to that size and the whole mapping is zero-filled. A larger file is
     * truncated to that size and keeps its leading bytes. With fewer than two
     * items there are no pairs: the file is sized to 0 bytes, nothing is
     * mapped, and Data() returns nullptr.
     *
     * The zeros are written to the file, so a disk or quota too small for a
     * new or extended file is a StorageError here. Disk space can still run
     * out later, which on POSIX ends the process with SIGBUS, when a file that
     * was not extended has holes, or when the file system compresses the zeros
     * or copies blocks on write.
     *
     * When the constructor fails, it removes the file if it created it, and the
     * message says so when the file cannot be removed. The removal is by name:
     * a process that deletes the new file and creates its own under the same
     * name before then loses that file. A file that existed before stays. One
     * that was being extended gets its former size back, and its values are
     * intact unless the failure came in the last step, which overwrites them
     * with zeros; the message says so when the former size cannot be given
     * back. One that was cut stays cut.
     *
     * :param path: File path for the memory-mapped file.
     * :param n: Number of items.
     * :param mode: Whether the file may, must or must not exist already.
     * :raises std::overflow_error: If n names more pairs than size_t can hold,
     *     more pair bytes than size_t can address, or more bytes than this
     *     platform's file size limit. The message names n and which limit it
     *     crossed, and the refusal happens before the file is created.
     * :raises StorageError: If opening, sizing, mapping or filling the file
     *     fails, or the path names something that mode refuses. The message
     *     names the path and the operating system's error.
     */
    MMapStorage(const std::string& path, std::size_t n,
                MMapOpenMode mode = MMapOpenMode::CREATE_OR_OPEN);
    ~MMapStorage() override;

    MMapStorage(const MMapStorage&) = delete;
    MMapStorage& operator=(const MMapStorage&) = delete;

    void Set(std::size_t i, std::size_t j, double value) override;
    double Get(std::size_t i, std::size_t j) const override;
    std::size_t NumSamples() const override;
    std::size_t NumPairs() const override;
    double* Data() override;
    const double* Data() const override;

    /**
     * @brief Return whether the constructor created the file.
     *
     * The answer comes from the open itself (O_EXCL on POSIX, OPEN_ALWAYS or
     * CREATE_NEW on Windows), so a file another process creates just before
     * it, or a symbolic link at the path, is reported as existing. It is
     * always true for MMapOpenMode::CREATE_EXCLUSIVE and always false for
     * MMapOpenMode::EXISTING_ONLY. It says nothing about what the path names
     * later: another process can replace the file, so a removal by path is
     * safe only for a name no one else uses.
     *
     * :returns: True if the path named nothing when the file was opened.
     */
    bool Created() const;

private:
    /**
     * @brief Calculate the condensed index for a pair (i, j) where i < j.
     *
     * :param n: Total number of items.
     * :param i: Index of first item (must be less than j).
     * :param j: Index of second item (must be greater than i).
     * :returns: Condensed index in the range [0, n*(n-1)/2).
     */
    static std::size_t CondensedIndex(std::size_t n, std::size_t i, std::size_t j);

    std::size_t n_;         ///< Number of items
    std::size_t num_pairs_; ///< Number of pairs
    std::size_t file_size_; ///< Size of the mapped file in bytes
    // No path is kept: pdist publishes a new output under another name while
    // the mapping stays open, so a stored path would name the wrong file.
    bool created_ = false; ///< Whether the constructor created the file
#ifdef _WIN32
    // HANDLE is void* in <windows.h>; use void* here so public consumers of
    // this header don't need to pull in <windows.h>.
    void* file_handle_;              ///< Win32 file HANDLE
    void* mapping_handle_ = nullptr; ///< Win32 file-mapping HANDLE
#else
    int fd_ = -1; ///< File descriptor
#endif
    double* data_ = nullptr; ///< Pointer to mapped memory
};

/**
 * @brief Sparse storage backend that stores only distances at or below a cutoff.
 *
 * SparseStorage filters distances during Set() operations, storing only values
 * at or below the specified cutoff threshold. It uses per-thread buffers for
 * thread-safe concurrent writes, which are merged during Finalize() for efficient
 * lookups.
 *
 * Example::
 *
 *     SparseStorage storage(4, 0.5);  // 4 items, cutoff = 0.5
 *     storage.Set(0, 1, 0.3);  // Stored (below cutoff)
 *     storage.Set(0, 2, 0.8);  // Ignored (above cutoff)
 *     storage.Finalize();
 *     double dist = storage.Get(0, 1);  // Returns 0.3
 *     double dist2 = storage.Get(0, 2);  // Returns 0.0 (not stored)
 */
class SparseStorage : public StorageBackend {
public:
    /**
     * @brief Construct a SparseStorage for n items with cutoff threshold.
     *
     * :param n: Number of items in the dataset.
     * :param cutoff: Maximum distance value to store (inclusive).
     * :raises std::overflow_error: If n * (n - 1) exceeds what size_t can
     *     represent: the condensed index arithmetic forms that product. The
     *     message names n.
     */
    SparseStorage(std::size_t n, double cutoff);
    ~SparseStorage() override = default;

    void Set(std::size_t i, std::size_t j, double value) override;
    double Get(std::size_t i, std::size_t j) const override;
    std::size_t NumSamples() const override;
    std::size_t NumPairs() const override;

    /**
     * @brief Return the maximum distance retained by this sparse storage.
     *
     * :returns: Sparse distance cutoff.
     */
    double Cutoff() const;

    double* Data() override;
    const double* Data() const override;
    void Finalize() override;

    /**
     * @brief Access merged entries after Finalize().
     *
     * :returns: Vector of tuples (i, j, value) for all stored distances.
     */
    const std::vector<std::tuple<std::size_t, std::size_t, double>>& Entries() const;

private:
    /**
     * @brief Calculate the condensed index for a pair (i, j) where i < j.
     *
     * :param n: Total number of items.
     * :param i: Index of first item (must be less than j).
     * :param j: Index of second item (must be greater than i).
     * :returns: Condensed index in the range [0, n*(n-1)/2).
     */
    static std::size_t CondensedIndex(std::size_t n, std::size_t i, std::size_t j);

    std::size_t n_; ///< Number of items
    double cutoff_; ///< Maximum distance value to store

    /// Per-thread buffers for concurrent Set() calls
    std::shared_mutex buffers_mutex_;
    std::unordered_map<std::thread::id, std::vector<std::tuple<std::size_t, std::size_t, double>>>
        thread_buffers_;

    /// Merged results after Finalize()
    std::vector<std::tuple<std::size_t, std::size_t, double>> merged_entries_;
    std::unordered_map<std::size_t, double> lookup_; ///< condensed index -> value
};

} // namespace vallis::chem::distance

#endif // VALLIS_DISTANCE_STORAGE_H
