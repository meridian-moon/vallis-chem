#pragma once

/// \file maestro_test_support.h
/// \brief Temporary directories and forced write failures for the Maestro reader and
/// writer tests.

#include <gtest/gtest.h>

#include <filesystem>
#include <string>
#include <system_error>

#if !defined(_WIN32)
#include <sys/resource.h>
#include <csignal>
#endif

namespace vallis::chem::io::maestro::test {

/// A directory named after the running test, removed when the test ends even if an
/// assertion returns early.
///
/// ctest runs each test in its own process, in parallel under -j, so the name carries
/// both the suite and the test: several suites share test names (``WithConfig``).
class ScopedTestDir {
public:
    explicit ScopedTestDir(const std::string& prefix)
        : path_(std::filesystem::temp_directory_path() / (prefix + test_label())) {
        std::filesystem::remove_all(path_);
        std::filesystem::create_directories(path_);
    }
    ~ScopedTestDir() {
        std::error_code ec;
        std::filesystem::remove_all(path_, ec);
    }
    ScopedTestDir(const ScopedTestDir&) = delete;
    ScopedTestDir& operator=(const ScopedTestDir&) = delete;
    ScopedTestDir(ScopedTestDir&&) = delete;
    ScopedTestDir& operator=(ScopedTestDir&&) = delete;

    [[nodiscard]] const std::filesystem::path& Path() const { return path_; }

    /// :returns: The path of ``name`` inside the directory, as a string.
    [[nodiscard]] std::string File(const std::string& name) const {
        return (path_ / name).string();
    }

private:
    static std::string test_label() {
        const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
        return std::string(info->test_suite_name()) + "_" + info->name();
    }

    std::filesystem::path path_;
};

#if !defined(_WIN32)
/// Makes every write that would grow a file fail, for as long as the object lives.
///
/// A soft RLIMIT_FSIZE of zero makes write(2) fail with EFBIG on macOS and Linux alike,
/// which is the only portable way to make a file stream's flush fail: there is no
/// /dev/full on macOS. SIGXFSZ, which would otherwise end the process, is ignored
/// meanwhile. Both are process-wide, so the destructor restores them for the tests
/// that follow in the same process.
class NoFileGrowth {
public:
    NoFileGrowth() {
        if (getrlimit(RLIMIT_FSIZE, &saved_) != 0) return;
        saved_handler_ = std::signal(SIGXFSZ, SIG_IGN);
        rlimit limit = saved_;
        limit.rlim_cur = 0;
        active_ = setrlimit(RLIMIT_FSIZE, &limit) == 0;
    }
    ~NoFileGrowth() {
        if (active_) setrlimit(RLIMIT_FSIZE, &saved_);
        if (saved_handler_ != SIG_ERR) std::signal(SIGXFSZ, saved_handler_);
    }
    NoFileGrowth(const NoFileGrowth&) = delete;
    NoFileGrowth& operator=(const NoFileGrowth&) = delete;
    NoFileGrowth(NoFileGrowth&&) = delete;
    NoFileGrowth& operator=(NoFileGrowth&&) = delete;

    /// :returns: True when the limit is in force.
    [[nodiscard]] bool Active() const { return active_; }

private:
    rlimit saved_{};
    void (*saved_handler_)(int) = SIG_ERR;
    bool active_ = false;
};
#endif

} // namespace vallis::chem::io::maestro::test
