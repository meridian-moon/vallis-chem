#include "file_replace.h"

#include <atomic>
#include <cerrno>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <random>
#include <sstream>
#include <system_error>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <share.h>
#include <sys/stat.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace vallis::chem::detail {

namespace {

/// Create the file `file.name` if nothing is there yet. Returns 0 or the errno value of the
/// failure (EEXIST when the name is taken).
int create_new(Access access, NewFile& file) {
#ifdef _WIN32
    (void)access;
    int opened = -1;
    const errno_t error =
        _wsopen_s(&opened, filesystem_path(file.name).c_str(),
                  _O_CREAT | _O_EXCL | _O_WRONLY | _O_BINARY, _SH_DENYNO, _S_IREAD | _S_IWRITE);
    if (error != 0) {
        return error;
    }
    _close(opened);
#else
    mode_t mode = S_IRUSR | S_IWUSR;
    if (access == Access::DEFAULT) {
        mode |= S_IRGRP | S_IWGRP | S_IROTH | S_IWOTH;
    }
    do {
        file.descriptor = ::open(file.name.c_str(), O_CREAT | O_EXCL | O_WRONLY | O_CLOEXEC, mode);
    } while (file.descriptor == -1 && errno == EINTR);
    if (file.descriptor == -1) {
        return errno;
    }
#endif
    return 0;
}

#ifndef _WIN32
/// Errors the tests inject into the directory sync after a rename (0 for
/// none), set through the test namespace below. A real failure of either call
/// cannot be provoked portably from a test.
std::atomic<int> injected_directory_open_error{0};
std::atomic<int> injected_directory_sync_error{0};

/// open(2) a directory for fsync, retrying on EINTR. Returns -1 with errno set
/// on failure.
int open_directory(const char* directory) noexcept {
    if (const int injected = injected_directory_open_error.load(); injected != 0) {
        errno = injected;
        return -1;
    }
    int descriptor = -1;
    do {
        descriptor = ::open(directory, O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    } while (descriptor == -1 && errno == EINTR);
    return descriptor;
}

/// fsync(2) a directory's descriptor, retrying on EINTR. Returns -1 with errno
/// set on failure.
int sync_directory(int descriptor) noexcept {
    if (const int injected = injected_directory_sync_error.load(); injected != 0) {
        errno = injected;
        return -1;
    }
    int result = -1;
    do {
        result = ::fsync(descriptor);
    } while (result == -1 && errno == EINTR);
    return result;
}
#endif

} // namespace

std::filesystem::path filesystem_path(const std::string& path) {
    return {std::u8string(path.begin(), path.end())};
}

std::string temporary_path(const std::string& path) {
    static std::atomic<std::uint32_t> counter{0};
    std::random_device device;
    // Multiplying by an odd constant is a bijection on 32 bits, so distinct
    // counter values still give distinct names if the device repeats.
    const std::uint32_t mixed =
        static_cast<std::uint32_t>(device()) ^ (counter.fetch_add(1) * 0x9E3779B9U);
    std::ostringstream name;
    name << path << '.' << std::hex << std::setw(8) << std::setfill('0') << mixed << ".tmp";
    return name.str();
}

int create_beside(const std::string& path, Access access, NewFile& file) {
    constexpr int ATTEMPTS = 8;
    int error = EEXIST;
    for (int attempt = 0; attempt < ATTEMPTS && error == EEXIST; ++attempt) {
        file.name = temporary_path(path);
        error = create_new(access, file);
    }
    return error;
}

#ifndef _WIN32
std::optional<std::filesystem::perms> new_file_permissions(const std::string& path) {
    NewFile probe;
    if (create_beside(path, Access::DEFAULT, probe) != 0) {
        return std::nullopt;
    }
    struct stat info{};
    const bool known = ::fstat(probe.descriptor, &info) == 0;
    ::close(probe.descriptor);
    ::unlink(probe.name.c_str());
    if (!known) {
        return std::nullopt;
    }
    return static_cast<std::filesystem::perms>(info.st_mode) & std::filesystem::perms::all;
}

std::string sync_directory_of(const std::string& path) {
    std::filesystem::path directory;
    try {
        directory = filesystem_path(path).parent_path();
        if (directory.empty()) {
            directory = ".";
        }
    } catch (const std::exception& error) {
        return error.what();
    }
    const int descriptor = open_directory(directory.c_str());
    if (descriptor == -1) {
        const int error = errno;
        if (error == EACCES || error == EPERM) {
            return {};
        }
        return "open: " + std::generic_category().message(error);
    }
    const int result = sync_directory(descriptor);
    const int error = errno;
    ::close(descriptor);
    if (result == 0 || error == EINVAL || error == ENOTSUP || error == EOPNOTSUPP) {
        return {};
    }
    return "fsync: " + std::generic_category().message(error);
}

// Fault injection for the tests, which declare these themselves; they are not
// part of the public API.
namespace test {

/// Make every directory open in sync_directory_of fail with `error` (an errno
/// value), or behave normally again when it is 0.
void SetDirectoryOpenErrorForTesting(int error) noexcept {
    injected_directory_open_error.store(error);
}

/// Make every directory fsync in sync_directory_of fail with `error` (an errno
/// value), or behave normally again when it is 0.
void SetDirectorySyncErrorForTesting(int error) noexcept {
    injected_directory_sync_error.store(error);
}

} // namespace test
#endif

} // namespace vallis::chem::detail
