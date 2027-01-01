#include <gtest/gtest.h>

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <array>
#include <cerrno>
#include <csignal>
#include <cstring>
#include <functional>
#endif

#include "distance/storage_overflow.h"
#include "distance_test_support.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/storage.h"

using namespace vallis::chem::distance;
using vallis::chem::distance::detail::check_condensed_product;
using vallis::chem::distance::detail::checked_pair_count;
#ifndef _WIN32
using vallis::chem::distance::detail::write_zeros;
#endif
using vallis::chem::distance::test::TempFile;

TEST(DenseStorageTest, ConstructorSetsSize) {
    DenseStorage storage(5);
    EXPECT_EQ(storage.NumSamples(), 5);
    EXPECT_EQ(storage.NumPairs(), 10); // 5*4/2
}

TEST(DenseStorageTest, SetAndGet) {
    DenseStorage storage(4);
    storage.Set(0, 1, 0.5);
    storage.Set(0, 2, 0.8);
    storage.Set(1, 3, 0.2);
    EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.5);
    EXPECT_DOUBLE_EQ(storage.Get(0, 2), 0.8);
    EXPECT_DOUBLE_EQ(storage.Get(1, 3), 0.2);
}

TEST(DenseStorageTest, GetSymmetric) {
    DenseStorage storage(4);
    storage.Set(0, 1, 0.5);
    EXPECT_DOUBLE_EQ(storage.Get(1, 0), 0.5);
}

TEST(DenseStorageTest, GetDiagonalIsZero) {
    DenseStorage storage(4);
    EXPECT_DOUBLE_EQ(storage.Get(0, 0), 0.0);
    EXPECT_DOUBLE_EQ(storage.Get(2, 2), 0.0);
}

TEST(DenseStorageTest, DataPointerNotNull) {
    DenseStorage storage(4);
    EXPECT_NE(storage.Data(), nullptr);
}

TEST(DenseStorageTest, DataPointerMatchesCondensedIndex) {
    DenseStorage storage(4); // N=4, pairs=6
    storage.Set(0, 1, 1.0);
    storage.Set(0, 2, 2.0);
    storage.Set(0, 3, 3.0);
    storage.Set(1, 2, 4.0);
    storage.Set(1, 3, 5.0);
    storage.Set(2, 3, 6.0);
    const double* data = storage.Data();
    // Condensed order: (0,1), (0,2), (0,3), (1,2), (1,3), (2,3)
    EXPECT_DOUBLE_EQ(data[0], 1.0);
    EXPECT_DOUBLE_EQ(data[1], 2.0);
    EXPECT_DOUBLE_EQ(data[2], 3.0);
    EXPECT_DOUBLE_EQ(data[3], 4.0);
    EXPECT_DOUBLE_EQ(data[4], 5.0);
    EXPECT_DOUBLE_EQ(data[5], 6.0);
}

TEST(DenseStorageTest, InitializedToZero) {
    DenseStorage storage(4);
    for (std::size_t i = 0; i < storage.NumPairs(); ++i) {
        EXPECT_DOUBLE_EQ(storage.Data()[i], 0.0);
    }
}

TEST(DenseStorageTest, GetOutOfRangeThrows) {
    DenseStorage storage(2);
    EXPECT_THROW(storage.Get(0, 2), std::out_of_range);
    EXPECT_THROW(storage.Get(1, 1399), std::out_of_range);
    EXPECT_THROW(storage.Get(500, 1399), std::out_of_range);
}

TEST(DenseStorageTest, GetOutOfRangeDiagonalThrows) {
    // The diagonal shortcut used to answer 0.0 for an index naming no item.
    DenseStorage storage(2);
    EXPECT_THROW(storage.Get(1000, 1000), std::out_of_range);
}

TEST(DenseStorageTest, GetOutOfRangeMessageNamesIndexAndCount) {
    DenseStorage storage(2);
    try {
        storage.Get(1, 1399);
        FAIL() << "Expected std::out_of_range";
    } catch (const std::out_of_range& e) {
        EXPECT_STREQ(e.what(), "DenseStorage index 1399 is outside the storage range of 2 samples");
    }
}

TEST(DenseStorageTest, SetOutOfRangeThrowsRatherThanAliasingAnotherPair) {
    // CondensedIndex(5, 2, 5) == 9 == CondensedIndex(5, 3, 4): just past the
    // end, the computed index lands on a real pair, so the write used to
    // succeed and replace a distance the caller never named.
    DenseStorage storage(5);
    storage.Set(3, 4, 0.25);
    EXPECT_THROW(storage.Set(2, 5, 0.99), std::out_of_range);
    EXPECT_DOUBLE_EQ(storage.Get(3, 4), 0.25);
}

TEST(DenseStorageTest, SetFarOutOfRangeThrowsRatherThanWritingPastTheBuffer) {
    // Far past the end there is no pair to collide with: the index leaves the
    // allocation and the write corrupts whatever follows it, undiagnosed.
    DenseStorage storage(5);
    EXPECT_THROW(storage.Set(0, 5000, 1.0), std::out_of_range);
}

TEST(DenseStorageTest, SetOutOfRangeMessageNamesIndexAndCount) {
    DenseStorage storage(2);
    try {
        storage.Set(1, 1399, 0.5);
        FAIL() << "Expected std::out_of_range";
    } catch (const std::out_of_range& e) {
        EXPECT_STREQ(e.what(), "DenseStorage index 1399 is outside the storage range of 2 samples");
    }
}

TEST(DenseStorageTest, SetDiagonalThrowsRatherThanAliasingAnotherPair) {
    // CondensedIndex(5, 2, 2) == 6 == CondensedIndex(5, 1, 4). Get answers the
    // diagonal 0.0 without consulting storage, so the diagonal owns no slot to
    // write; the condensed formula hands the write a neighbour's slot instead.
    DenseStorage storage(5);
    storage.Set(1, 4, 0.75);
    EXPECT_THROW(storage.Set(2, 2, 0.99), std::invalid_argument);
    EXPECT_DOUBLE_EQ(storage.Get(1, 4), 0.75);
}

TEST(DenseStorageTest, SetDiagonalMessageNamesTheIndex) {
    DenseStorage storage(5);
    try {
        storage.Set(3, 3, 0.5);
        FAIL() << "Expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(),
                     "DenseStorage cannot store the diagonal pair (3, 3); "
                     "only distances between distinct items are stored");
    }
}

TEST(MMapStorageTest, CreateAndWrite) {
    const TempFile file("mmap.bin");
    const auto& path = file.Path();
    {
        MMapStorage storage(path.string(), 4);
        storage.Set(0, 1, 0.5);
        storage.Set(2, 3, 0.8);
        EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.5);
        EXPECT_DOUBLE_EQ(storage.Get(2, 3), 0.8);
        EXPECT_NE(storage.Data(), nullptr);
    }
    EXPECT_TRUE(std::filesystem::exists(path));
}

// pdist removes the file after a failed run only when this says the open made
// it, so a file that was there, whoever put it there, is never reported.
TEST(MMapStorageTest, CreatedReportsWhetherTheOpenMadeTheFile) {
    const TempFile file("mmap_created.bin");
    {
        const MMapStorage storage(file.String(), 4);
        EXPECT_TRUE(storage.Created());
    }
    {
        const MMapStorage storage(file.String(), 4);
        EXPECT_FALSE(storage.Created());
    }
    {
        const MMapStorage storage(file.String(), 1);
        EXPECT_FALSE(storage.Created());
    }
    ASSERT_TRUE(std::filesystem::remove(file.Path()));
    const MMapStorage storage(file.String(), 1);
    EXPECT_TRUE(storage.Created());
}

#ifndef _WIN32
// O_EXCL does not follow a symbolic link, so a dangling one is a path that
// names something: the open goes on to create the target, and the link is
// what a removal by path would delete.
TEST(MMapStorageTest, ADanglingSymlinkIsNotReportedAsCreated) {
    const TempFile target("mmap_symlink_target.bin");
    const TempFile link("mmap_symlink.bin");
    std::filesystem::create_symlink(target.Path(), link.Path());
    {
        const MMapStorage storage(link.String(), 4);
        EXPECT_FALSE(storage.Created());
    }
    EXPECT_TRUE(std::filesystem::is_symlink(link.Path()));
    EXPECT_EQ(std::filesystem::file_size(target.Path()), 6 * sizeof(double));
}
#endif

namespace {

void write_bytes(const std::filesystem::path& path, const std::string& bytes) {
    std::ofstream out(path, std::ios::binary);
    out << bytes;
}

std::string read_bytes(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

} // namespace

// pdist computes a new output under a hidden name it creates this way, and
// removes that name after a failed run, so the open must never take a file
// that was already there.
TEST(MMapStorageTest, ACreateExclusiveOpenMakesANewFile) {
    const TempFile file("mmap_exclusive_new.bin");
    const MMapStorage storage(file.String(), 4, MMapOpenMode::CREATE_EXCLUSIVE);
    EXPECT_TRUE(storage.Created());
    EXPECT_EQ(std::filesystem::file_size(file.Path()), 6 * sizeof(double));
}

TEST(MMapStorageTest, ACreateExclusiveOpenRefusesAnExistingFileAndLeavesIt) {
    const TempFile file("mmap_exclusive_existing.bin");
    write_bytes(file.Path(), "kept");
    EXPECT_THROW(MMapStorage(file.String(), 4, MMapOpenMode::CREATE_EXCLUSIVE), StorageError);
    EXPECT_EQ(read_bytes(file.Path()), "kept");
}

// pdist opens an existing output this way, so a file that goes between its
// check and the open is not created at the path behind its back.
TEST(MMapStorageTest, AnExistingOnlyOpenRefusesAMissingFileAndCreatesNothing) {
    const TempFile file("mmap_existing_missing.bin");
    EXPECT_THROW(MMapStorage(file.String(), 4, MMapOpenMode::EXISTING_ONLY), StorageError);
    EXPECT_FALSE(std::filesystem::exists(file.Path()));
}

TEST(MMapStorageTest, AnExistingOnlyOpenUsesTheFileInPlace) {
    const TempFile file("mmap_existing_present.bin");
    {
        MMapStorage storage(file.String(), 4);
        storage.Set(0, 1, 0.5);
    }
    const MMapStorage storage(file.String(), 4, MMapOpenMode::EXISTING_ONLY);
    EXPECT_FALSE(storage.Created());
    EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.5);
}

#ifndef _WIN32
TEST(MMapStorageTest, NeitherStrictOpenCreatesTheTargetOfADanglingSymlink) {
    const TempFile target("mmap_strict_symlink_target.bin");
    const TempFile link("mmap_strict_symlink.bin");
    std::filesystem::create_symlink(target.Path(), link.Path());
    EXPECT_THROW(MMapStorage(link.String(), 4, MMapOpenMode::CREATE_EXCLUSIVE), StorageError);
    EXPECT_THROW(MMapStorage(link.String(), 4, MMapOpenMode::EXISTING_ONLY), StorageError);
    EXPECT_TRUE(std::filesystem::is_symlink(link.Path()));
    EXPECT_FALSE(std::filesystem::exists(target.Path()));
}
#endif

TEST(MMapStorageTest, PersistsAfterDestruction) {
    const TempFile file("mmap_persist.bin");
    const auto& path = file.Path();
    {
        MMapStorage storage(path.string(), 4);
        storage.Set(0, 1, 0.5);
        storage.Set(1, 2, 0.9);
    }
    {
        MMapStorage storage(path.string(), 4);
        EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.5);
        EXPECT_DOUBLE_EQ(storage.Get(1, 2), 0.9);
    }
}

TEST(MMapStorageTest, GetOutOfRangeThrows) {
    const TempFile file("mmap_range.bin");
    const auto& path = file.Path();
    {
        MMapStorage storage(path.string(), 2);
        EXPECT_THROW(storage.Get(0, 2), std::out_of_range);
        EXPECT_THROW(storage.Get(1000, 1000), std::out_of_range);
    }
}

TEST(MMapStorageTest, SetOutOfRangeThrows) {
    // The mapping is sized for exactly NumPairs doubles, so an unchecked write
    // past the end is a write past the mapping, not merely past a vector.
    const TempFile file("mmap_set_range.bin");
    const auto& path = file.Path();
    {
        MMapStorage storage(path.string(), 2);
        EXPECT_THROW(storage.Set(0, 2, 1.0), std::out_of_range);
        // Out of range on the diagonal is reported as a range error: the
        // indices name no item at all, which is the more basic complaint.
        EXPECT_THROW(storage.Set(1000, 1000, 1.0), std::out_of_range);
        EXPECT_THROW(storage.Set(1, 1, 1.0), std::invalid_argument);
    }
}

// Fewer than two samples own no pair, so the file is sized to 0 bytes, and a
// zero-length mapping is an error on POSIX and Win32 alike. The constructor
// used to truncate the file and only then fail to map it, so the caller lost
// both the matrix and whatever the file held before.
TEST(MMapStorageTest, NoPairsCreatesAnEmptyFile) {
    for (const std::size_t n : {std::size_t{0}, std::size_t{1}}) {
        SCOPED_TRACE("n = " + std::to_string(n));
        const TempFile file("mmap_no_pairs.bin");
        const auto& path = file.Path();
        {
            MMapStorage storage(path.string(), n);
            EXPECT_EQ(storage.NumSamples(), n);
            EXPECT_EQ(storage.NumPairs(), 0u);
            EXPECT_EQ(storage.Data(), nullptr);
            // Every pair index is refused, and the in-range diagonal is
            // answered without the mapping, so nothing reads the null pointer.
            EXPECT_THROW(storage.Get(0, 1), std::out_of_range);
            EXPECT_THROW(storage.Set(0, 1, 1.0), std::out_of_range);
            if (n == 1) {
                EXPECT_DOUBLE_EQ(storage.Get(0, 0), 0.0);
                EXPECT_THROW(storage.Set(0, 0, 1.0), std::invalid_argument);
            }
        }
        EXPECT_TRUE(std::filesystem::exists(path));
        EXPECT_EQ(std::filesystem::file_size(path), 0u);
        // On Windows a file with an open handle cannot be deleted, so this
        // also shows the destructor released it.
        EXPECT_TRUE(std::filesystem::remove(path));
    }
}

TEST(MMapStorageTest, NoPairsEmptiesAnExistingFile) {
    for (const std::size_t n : {std::size_t{0}, std::size_t{1}}) {
        SCOPED_TRACE("n = " + std::to_string(n));
        const TempFile file("mmap_no_pairs_existing.bin");
        const auto& path = file.Path();
        {
            std::ofstream stale(path, std::ios::binary | std::ios::trunc);
            stale << "stale";
        }
        ASSERT_EQ(std::filesystem::file_size(path), 5u);
        {
            MMapStorage storage(path.string(), n);
            EXPECT_EQ(storage.NumSamples(), n);
            EXPECT_EQ(storage.NumPairs(), 0u);
        }
        EXPECT_EQ(std::filesystem::file_size(path), 0u);
        EXPECT_TRUE(std::filesystem::remove(path));
    }
}

TEST(MMapStorageTest, ASmallerFileIsExtendedAndZeroFilled) {
    const TempFile file("mmap_extend.bin");
    {
        MMapStorage storage(file.String(), 2);
        storage.Set(0, 1, 0.5);
    }
    // The one value it holds belongs to another matrix, so it goes as well.
    MMapStorage storage(file.String(), 4);
    EXPECT_EQ(std::filesystem::file_size(file.Path()), 6 * sizeof(double));
    for (std::size_t k = 0; k < storage.NumPairs(); ++k) {
        EXPECT_EQ(storage.Data()[k], 0.0) << "pair " << k;
    }
}

TEST(MMapStorageTest, ALargerFileIsCutAndKeepsItsLeadingValues) {
    const TempFile file("mmap_cut.bin");
    {
        MMapStorage storage(file.String(), 4);
        for (std::size_t k = 0; k < storage.NumPairs(); ++k) {
            storage.Data()[k] = static_cast<double>(k + 1);
        }
    }
    const MMapStorage storage(file.String(), 3);
    EXPECT_EQ(std::filesystem::file_size(file.Path()), 3 * sizeof(double));
    EXPECT_EQ(storage.Get(0, 1), 1.0);
    EXPECT_EQ(storage.Get(0, 2), 2.0);
    EXPECT_EQ(storage.Get(1, 2), 3.0);
}

TEST(MMapStorageTest, AFileThatCannotBeOpenedIsAStorageError) {
    const TempFile missing("no_such_directory");
    const std::string path = (missing.Path() / "matrix.bin").string();
    try {
        const MMapStorage storage(path, 4);
        FAIL() << "Expected StorageError";
    } catch (const StorageError& e) {
        const std::string expected = "MMapStorage: Failed to open file " + path + ": ";
        EXPECT_EQ(std::string(e.what()).substr(0, expected.size()), expected);
        EXPECT_GT(std::string(e.what()).size(), expected.size()) << "names no reason";
    }
    EXPECT_FALSE(std::filesystem::exists(missing.Path()));
}

TEST(MMapStorageTest, ASizeTheSystemRefusesIsAStorageError) {
    // The largest count whose byte count fits a file offset: just under 8 EiB.
    // Some file systems refuse the size and the others give a file with no
    // blocks, which no address space can map, so nothing is ever written.
    const TempFile file("mmap_huge.bin");
    const std::string path = file.String();
    try {
        const MMapStorage storage(path, 1518500250);
        FAIL() << "Expected StorageError";
    } catch (const StorageError& e) {
        EXPECT_NE(std::string(e.what()).find(path), std::string::npos) << e.what();
    }
    EXPECT_FALSE(std::filesystem::exists(path));
}

#ifndef _WIN32

namespace {

/// The file size cap of run_under_a_file_size_cap, and a sample count whose
/// file is 8 times as large.
constexpr rlim_t FILE_SIZE_CAP = 100001;
constexpr std::size_t N_PAST_THE_CAP = 448; // 100128 pairs, 801024 bytes

/// Runs \p body in a child process whose files may not grow past
/// FILE_SIZE_CAP, and returns the text it gives back, "<no cap>" when the cap
/// cannot be set, or a text in angle brackets that says what went wrong.
///
/// A write past the cap fails with EFBIG the way one on a full disk fails
/// with ENOSPC, and no portable test can fill a disk. The cap is a limit of
/// the whole process, so a child keeps it off the test runner's own output.
/// SIGXFSZ, which would end the child, is ignored there. The child starts no
/// thread, calls no gtest code and leaves with _exit, so the runner's atexit
/// handlers and buffered output do not run twice.
std::string run_under_a_file_size_cap(const std::function<std::string()>& body) {
    std::array<int, 2> pipe_fds{};
    if (pipe(pipe_fds.data()) != 0) {
        const int error = errno;
        return std::string("<pipe failed: ") + std::strerror(error) + ">";
    }
    const pid_t pid = fork();
    if (pid == -1) {
        const int error = errno;
        close(pipe_fds[0]);
        close(pipe_fds[1]);
        return std::string("<fork failed: ") + std::strerror(error) + ">";
    }
    if (pid == 0) {
        close(pipe_fds[0]);
        std::string text = "<no cap>";
        rlimit limit{};
        if (std::signal(SIGXFSZ, SIG_IGN) != SIG_ERR && getrlimit(RLIMIT_FSIZE, &limit) == 0) {
            limit.rlim_cur = FILE_SIZE_CAP;
            if (setrlimit(RLIMIT_FSIZE, &limit) == 0) {
                try {
                    text = body();
                } catch (const std::exception& e) {
                    text = std::string("<unexpected exception: ") + e.what() + ">";
                }
            }
        }
        std::size_t sent = 0;
        while (sent < text.size()) {
            const ssize_t count = write(pipe_fds[1], text.data() + sent, text.size() - sent);
            if (count == -1 && errno == EINTR) {
                continue;
            }
            if (count <= 0) {
                _exit(1);
            }
            sent += static_cast<std::size_t>(count);
        }
        _exit(0);
    }

    close(pipe_fds[1]);
    std::string text;
    std::array<char, 256> buffer{};
    for (;;) {
        const ssize_t count = read(pipe_fds[0], buffer.data(), buffer.size());
        if (count == -1 && errno == EINTR) {
            continue;
        }
        if (count <= 0) {
            break;
        }
        text.append(buffer.data(), static_cast<std::size_t>(count));
    }
    close(pipe_fds[0]);
    int status = 0;
    while (waitpid(pid, &status, 0) == -1) {
        if (errno != EINTR) {
            return "<waitpid failed>";
        }
    }
    if (WIFSIGNALED(status)) {
        return "<child ended by signal " + std::to_string(WTERMSIG(status)) + ">";
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        return "<child could not send its result>";
    }
    return text;
}

/// The message of the StorageError that MMapStorage(path, n) throws, or a
/// text in angle brackets when it throws none.
std::string storage_error_of(const std::string& path, std::size_t n) {
    try {
        const MMapStorage storage(path, n);
    } catch (const StorageError& e) {
        return e.what();
    }
    return "<threw nothing>";
}

} // namespace

TEST(MMapStorageTest, AFileThatCannotBeFilledIsAStorageErrorAndIsRemoved) {
    const TempFile file("mmap_capped.bin");
    const std::string path = file.String();
    const std::string message =
        run_under_a_file_size_cap([&] { return storage_error_of(path, N_PAST_THE_CAP); });
    if (message == "<no cap>") {
        GTEST_SKIP() << "the file size limit cannot be set here";
    }
    // macOS and Linux refuse the size already; another system may refuse
    // only the write.
    EXPECT_TRUE(message.starts_with("MMapStorage: Failed to resize file " + path + ": ") ||
                message.starts_with("MMapStorage: Failed to write zeros to file " + path + ": "))
        << message;
    EXPECT_TRUE(message.ends_with(std::string(": ") + std::strerror(EFBIG))) << message;
    EXPECT_FALSE(std::filesystem::exists(file.Path()));
}

TEST(MMapStorageTest, AnExistingFileSurvivesAFailedExtension) {
    const TempFile file("mmap_capped_existing.bin");
    const std::string path = file.String();
    {
        MMapStorage storage(path, 3);
        for (std::size_t k = 0; k < storage.NumPairs(); ++k) {
            storage.Data()[k] = static_cast<double>(k + 1);
        }
    }
    const std::string message =
        run_under_a_file_size_cap([&] { return storage_error_of(path, N_PAST_THE_CAP); });
    if (message == "<no cap>") {
        GTEST_SKIP() << "the file size limit cannot be set here";
    }
    EXPECT_TRUE(message.ends_with(std::string(": ") + std::strerror(EFBIG))) << message;

    ASSERT_TRUE(std::filesystem::exists(file.Path()));
    ASSERT_EQ(std::filesystem::file_size(file.Path()), 3 * sizeof(double));
    const MMapStorage storage(path, 3);
    for (std::size_t k = 0; k < storage.NumPairs(); ++k) {
        EXPECT_EQ(storage.Data()[k], static_cast<double>(k + 1)) << "pair " << k;
    }
}

TEST(MMapStorageTest, ZerosPastTheCapAreTheWritesErrorAfterAShortWrite) {
    // The write that crosses the cap is cut short at it, and only the next one
    // fails: the file ends exactly at the cap if the short write was continued.
    const TempFile file("zeros_capped.bin");
    const std::string path = file.String();
    const std::string result = run_under_a_file_size_cap([&] {
        const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0644);
        if (fd == -1) {
            return std::string("<open failed>");
        }
        const int error = write_zeros(fd, 0, 2 * FILE_SIZE_CAP);
        close(fd);
        return std::to_string(error);
    });
    if (result == "<no cap>") {
        GTEST_SKIP() << "the file size limit cannot be set here";
    }
    EXPECT_EQ(result, std::to_string(EFBIG));
    ASSERT_TRUE(std::filesystem::exists(file.Path()));
    EXPECT_EQ(std::filesystem::file_size(file.Path()), FILE_SIZE_CAP);
}

#endif // !_WIN32

TEST(MMapStorageTest, AnExistingFileSurvivesARefusedSize) {
    // Just under 8 EiB, as in ASizeTheSystemRefusesIsAStorageError, and just
    // under 16 PiB, which APFS lets a file grow to and no address space maps
    // without a hint, so that the file is extended before the mapping fails
    // and must get its former size back.
    for (const std::size_t n : {std::size_t{1518500250}, std::size_t{67108864}}) {
        SCOPED_TRACE(testing::Message() << "n = " << n);
        const TempFile file("mmap_huge_existing.bin");
        {
            MMapStorage storage(file.String(), 2);
            storage.Set(0, 1, 0.5);
        }
        EXPECT_THROW(MMapStorage(file.String(), n), StorageError);
        ASSERT_TRUE(std::filesystem::exists(file.Path()));
        ASSERT_EQ(std::filesystem::file_size(file.Path()), sizeof(double));
        const MMapStorage storage(file.String(), 2);
        EXPECT_EQ(storage.Get(0, 1), 0.5);
    }
}

TEST(MMapStorageTest, ANewFileLargerThanTheZeroBufferIsAllZeros) {
    const TempFile file("mmap_zeros.bin");
    const MMapStorage storage(file.String(), 1000); // 499500 pairs, 4.0 MB
    EXPECT_EQ(std::filesystem::file_size(file.Path()), storage.NumPairs() * sizeof(double));
    std::size_t nonzero = 0;
    for (std::size_t k = 0; k < storage.NumPairs(); ++k) {
        nonzero += storage.Data()[k] != 0.0 ? 1 : 0;
    }
    EXPECT_EQ(nonzero, 0u);
}

TEST(SparseStorageTest, StoresOnlyBelowCutoff) {
    SparseStorage storage(4, 0.5); // cutoff = 0.5
    storage.Set(0, 1, 0.3);        // below cutoff, stored
    storage.Set(0, 2, 0.8);        // above cutoff, ignored
    storage.Set(1, 2, 0.5);        // at cutoff, stored
    storage.Finalize();
    auto& entries = storage.Entries();
    EXPECT_EQ(entries.size(), 2);
}

TEST(SparseStorageTest, DataReturnsNullptr) {
    SparseStorage storage(4, 0.5);
    EXPECT_EQ(storage.Data(), nullptr);
}

TEST(SparseStorageTest, GetReturnsStoredValues) {
    SparseStorage storage(4, 0.5);
    storage.Set(0, 1, 0.3);
    storage.Finalize();
    EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.3);
}

TEST(SparseStorageTest, GetReturnsZeroForUnstored) {
    SparseStorage storage(4, 0.5);
    storage.Finalize();
    EXPECT_DOUBLE_EQ(storage.Get(0, 1), 0.0);
}

TEST(SparseStorageTest, GetOutOfRangeThrowsRatherThanMissing) {
    // "Not stored" answers 0.0; "not an item" must not borrow that answer.
    SparseStorage storage(4, 0.5);
    storage.Finalize();
    EXPECT_THROW(storage.Get(0, 4), std::out_of_range);
    EXPECT_THROW(storage.Get(1000, 1000), std::out_of_range);
}

TEST(SparseStorageTest, SetOutOfRangeThrowsWhicheverSideOfTheCutoff) {
    // The cutoff shortcut returns before anything is stored. Checking the
    // indices behind it would make the diagnosis depend on the value the bad
    // call happened to carry: below the cutoff a refusal, above it silence.
    SparseStorage storage(4, 0.5);
    EXPECT_THROW(storage.Set(0, 4, 0.3), std::out_of_range);
    EXPECT_THROW(storage.Set(0, 4, 0.9), std::out_of_range);
    EXPECT_THROW(storage.Set(2, 2, 0.3), std::invalid_argument);
    EXPECT_THROW(storage.Set(2, 2, 0.9), std::invalid_argument);
}

TEST(SparseStorageTest, SetOutOfRangeStoresNothing) {
    // A refused Set must not leave a half-written entry behind for Finalize to
    // pick up -- an entry whose condensed index collides with a real pair.
    SparseStorage storage(4, 0.5);
    EXPECT_THROW(storage.Set(0, 4, 0.3), std::out_of_range);
    storage.Finalize();
    EXPECT_EQ(storage.Entries().size(), 0u);
}

// Sample counts whose derived buffer length wraps. DenseStorage and
// MMapStorage both size their storage from n * (n - 1) / 2 doubles, and a
// large enough n used to wrap one of those two multiplications and report a
// NumSamples() the buffer cannot back: DenseStorage(SIZE_MAX) constructed with
// NumPairs() == 1.
//
// The boundary values are tested against checked_pair_count rather than
// against a constructor, because the only run that matters is the one where
// the guard has regressed, and then most of these counts are not an assertion
// failure but a dead machine: 6074001001 wraps to 3327948884 pairs, which an
// unguarded DenseStorage zero-fills as 26.6 GB of memory and an unguarded
// MMapStorage writes to disk; 2147483649 has a byte count that wraps to
// exactly 8 GiB, which an unguarded MMapStorage writes. A test that is
// OOM-killed has reported nothing, and no destructor of ours runs to clean up
// after it. Constructing is reserved for the few counts that stay cheap even
// unguarded; those cases prove the wiring, and the helper cases prove the
// arithmetic.

namespace {

/// Runs `call` and returns the message of the std::overflow_error it threw, or
/// a sentinel no expectation below can match. gtest has no message matcher
/// without gmock, and EXPECT_THROW discards the exception it catches.
template <typename Call>
std::string overflow_message(Call call) {
    try {
        call();
    } catch (const std::overflow_error& error) {
        return error.what();
    } catch (...) {
        return "<threw some other exception type>";
    }
    return "<threw nothing>";
}

/// Largest n accepted: 2305843008139952128 pairs, 18446744065119617024 bytes,
/// both inside size_t.
constexpr std::size_t LARGEST_ACCEPTED_N = 2147483648ULL;

/// Largest n whose pair count fits in size_t (18446744070963499500). Its byte
/// count does not, so it is refused -- but by the byte check, which is what
/// distinguishes an exact predicate from one that divides SIZE_MAX by n and
/// doubles, losing the remainder.
constexpr std::size_t LARGEST_REPRESENTABLE_PAIRS_N = 6074001000ULL;

/// Smallest n whose pair count exceeds size_t, one past the count above.
constexpr std::size_t SMALLEST_WRAPPING_PAIRS_N = 6074001001ULL;

/// Smallest n whose pair count fits in size_t while its byte count does not:
/// 2305843010287435776 pairs, whose byte count wraps to 8 GiB.
constexpr std::size_t SMALLEST_WRAPPING_BYTES_N = 2147483649ULL;

/// Smallest n whose byte count fits in size_t but exceeds the signed file
/// offset the resize calls take: 9223372043074251000 bytes.
constexpr std::size_t SMALLEST_UNMAPPABLE_N = 1518500251ULL;

/// Largest n whose n * (n - 1) fits in size_t: 4294967296 * 4294967295 is
/// 18446744069414584320. Every condensed formula forms a product no larger
/// than that before dividing.
constexpr std::size_t LARGEST_CONDENSED_PRODUCT_N = 4294967296ULL;

/// Smallest n whose n * (n - 1) does not fit: the product would be
/// 18446744078004518912.
constexpr std::size_t SMALLEST_WRAPPING_PRODUCT_N = 4294967297ULL;

} // namespace

// The arithmetic. Nothing below this point until the wiring tests constructs
// a backend, so no sample count here can allocate anything.

TEST(CheckedPairCountTest, CountsNoPairsBelowTwoSamples) {
    // n - 1 underflows at n == 0, which the early return is there to avoid.
    EXPECT_EQ(checked_pair_count(0, "DenseStorage"), 0u);
    EXPECT_EQ(checked_pair_count(1, "DenseStorage"), 0u);
    EXPECT_EQ(checked_pair_count(2, "DenseStorage"), 1u);
    EXPECT_EQ(checked_pair_count(5, "DenseStorage"), 10u);
}

TEST(CheckedPairCountTest, AcceptsTheLargestSampleCountWhoseByteCountFits) {
    // The byte boundary itself: 2305843008139952128 pairs come to
    // 18446744065119617024 bytes, the largest byte count any sample count
    // reaches while still fitting size_t. One more sample crosses it, which
    // the refusal test below pins. Nothing constructs a backend for this
    // count -- accepting it means asking for 18 exabytes.
    EXPECT_EQ(checked_pair_count(LARGEST_ACCEPTED_N, "DenseStorage"), 2305843008139952128ULL);
}

TEST(CheckedPairCountTest, AcceptsTheSmallestSampleCountNoFileCanHold) {
    // Past the signed offset the file APIs size files with, but that is
    // MMapStorage's complaint, not this helper's: both of its checks pass.
    EXPECT_EQ(checked_pair_count(SMALLEST_UNMAPPABLE_N, "MMapStorage"), 1152921505384281375ULL);
}

TEST(CheckedPairCountTest, RefusesTheSmallestSampleCountWhoseByteCountWraps) {
    EXPECT_EQ(
        overflow_message([] { checked_pair_count(SMALLEST_WRAPPING_BYTES_N, "DenseStorage"); }),
        "DenseStorage: sample count 2147483649 needs more than size_t "
        "bytes of storage");
}

TEST(CheckedPairCountTest, RefusesTheLargestRepresentablePairCountAtTheByteCheck) {
    // The pair count here is the largest any sample count reaches while still
    // fitting size_t, so a predicate that discarded the remainder of its
    // division would refuse this n for having too many pairs. The refusal is
    // right; the reason would not be.
    EXPECT_EQ(
        overflow_message([] { checked_pair_count(LARGEST_REPRESENTABLE_PAIRS_N, "DenseStorage"); }),
        "DenseStorage: sample count 6074001000 needs more than size_t "
        "bytes of storage");
}

TEST(CheckedPairCountTest, RefusesTheSmallestSampleCountWhosePairCountWraps) {
    EXPECT_EQ(
        overflow_message([] { checked_pair_count(SMALLEST_WRAPPING_PAIRS_N, "DenseStorage"); }),
        "DenseStorage: sample count 6074001001 has more pairs than "
        "size_t can hold");
}

TEST(CheckedPairCountTest, RefusesTheLargestSampleCountThereIs) {
    EXPECT_EQ(overflow_message([] {
                  checked_pair_count(std::numeric_limits<std::size_t>::max(), "DenseStorage");
              }),
              "DenseStorage: sample count 18446744073709551615 has more pairs "
              "than size_t can hold");
}

TEST(CheckedPairCountTest, NamesTheBackendItWasGiven) {
    EXPECT_EQ(
        overflow_message([] { checked_pair_count(SMALLEST_WRAPPING_PAIRS_N, "MMapStorage"); }),
        "MMapStorage: sample count 6074001001 has more pairs than "
        "size_t can hold");
}

TEST(CondensedProductTest, AcceptsCountsWhoseProductFits) {
    for (const std::size_t n :
         {std::size_t{0}, std::size_t{1}, std::size_t{2}, LARGEST_CONDENSED_PRODUCT_N}) {
        EXPECT_EQ(overflow_message([n] { check_condensed_product(n, "SparseStorage"); }),
                  "<threw nothing>")
            << "n = " << n;
    }
}

TEST(CondensedProductTest, RefusesTheSmallestSampleCountWhoseProductWraps) {
    EXPECT_EQ(overflow_message(
                  [] { check_condensed_product(SMALLEST_WRAPPING_PRODUCT_N, "SparseStorage"); }),
              "SparseStorage: sample count 4294967297 is too large for condensed "
              "index arithmetic in size_t");
}

TEST(CondensedProductTest, RefusesTheLargestSampleCountThereIs) {
    EXPECT_EQ(overflow_message([] {
                  check_condensed_product(std::numeric_limits<std::size_t>::max(), "SparseStorage");
              }),
              "SparseStorage: sample count 18446744073709551615 is too large for "
              "condensed index arithmetic in size_t");
}

TEST(CondensedProductTest, TheBoundaryIsWhereTheProductStopsFitting) {
    if (sizeof(std::size_t) != 8) {
        GTEST_SKIP() << "the boundary constants are for a 64-bit size_t";
    }
    const std::size_t fits = LARGEST_CONDENSED_PRODUCT_N;
    EXPECT_EQ(fits * (fits - 1), 18446744069414584320ULL);
    // One more and the product wraps: dividing it back by n no longer gives n - 1.
    const std::size_t wraps = SMALLEST_WRAPPING_PRODUCT_N;
    EXPECT_NE((wraps * (wraps - 1)) / wraps, wraps - 1);
}

// The wiring. Each case below constructs a backend, so each uses a sample
// count that stays cheap even if the guard it is testing is removed.

TEST(StorageOverflowTest, DenseRefusesASampleCountWhosePairCountWraps) {
    // Unguarded this allocates one double: SIZE_MAX * (SIZE_MAX - 1) wraps to
    // 2, so the buffer is a single pair while NumSamples() reports SIZE_MAX.
    // That is the cheapest possible regression and the reason this count, not
    // one of the large ones, is the one constructed here.
    const std::size_t n = std::numeric_limits<std::size_t>::max();
    EXPECT_EQ(overflow_message([n] { DenseStorage storage(n); }),
              "DenseStorage: sample count 18446744073709551615 has more pairs "
              "than size_t can hold");
}

TEST(StorageOverflowTest, MMapRefusesASampleCountWhosePairCountWraps) {
    // Unguarded this creates and maps an 8-byte file, for the same wrap as
    // above.
    const TempFile file("overflow_pairs.bin");
    const std::string path = file.String();
    const std::size_t n = std::numeric_limits<std::size_t>::max();
    EXPECT_EQ(overflow_message([&path, n] { MMapStorage storage(path, n); }),
              "MMapStorage: sample count 18446744073709551615 has more pairs "
              "than size_t can hold");
    EXPECT_FALSE(std::filesystem::exists(path));
}

TEST(StorageOverflowTest, MMapRefusesAByteCountPastTheFileOffsetLimit) {
    // This n passes both size_t checks. What it exceeds is the signed offset
    // the resize call takes, which would receive the byte count as a negative
    // size -- and be refused for it, so unguarded this costs an empty file
    // rather than the 9 exabytes the count asks for. It is the only test of
    // this third refusal, which has no arithmetic half: the limit it compares
    // against is the platform's.
    const TempFile file("overflow_offset.bin");
    const std::string path = file.String();
    const std::string message =
        overflow_message([&path] { MMapStorage storage(path, SMALLEST_UNMAPPABLE_N); });
    EXPECT_NE(message.find("MMapStorage: sample count 1518500251 needs "
                           "9223372043074251000 bytes"),
              std::string::npos)
        << "message was: " << message;
    // The limit that completes the sentence is the platform's, so only the
    // wording around it is asserted here.
    EXPECT_NE(message.find(" byte file size limit"), std::string::npos)
        << "message was: " << message;
    EXPECT_FALSE(std::filesystem::exists(path));
}

TEST(StorageOverflowTest, SparseRefusesASampleCountWhoseProductWraps) {
    // SparseStorage allocates nothing per pair, so these counts stay cheap even
    // with the guard removed.
    EXPECT_EQ(overflow_message([] { SparseStorage storage(SMALLEST_WRAPPING_PRODUCT_N, 0.5); }),
              "SparseStorage: sample count 4294967297 is too large for condensed "
              "index arithmetic in size_t");
    EXPECT_EQ(overflow_message(
                  [] { SparseStorage storage(std::numeric_limits<std::size_t>::max(), 0.5); }),
              "SparseStorage: sample count 18446744073709551615 is too large for "
              "condensed index arithmetic in size_t");
}

TEST(StorageOverflowTest, SparseAtTheLargestCountCountsAndIndexesEveryPair) {
    SparseStorage storage(LARGEST_CONDENSED_PRODUCT_N, 0.5);
    EXPECT_EQ(storage.NumSamples(), LARGEST_CONDENSED_PRODUCT_N);
    // 2^31 * (2^32 - 1).
    EXPECT_EQ(storage.NumPairs(), 9223372034707292160ULL);
    const std::size_t last = LARGEST_CONDENSED_PRODUCT_N - 1;
    storage.Set(0, 1, 0.125);
    storage.Set(last - 1, last, 0.25);
    storage.Finalize();
    // The first and last condensed offsets, 0 and NumPairs() - 1, must not collide.
    EXPECT_EQ(storage.Get(0, 1), 0.125);
    EXPECT_EQ(storage.Get(last - 1, last), 0.25);
}
