#ifndef VALLIS_MMPA_TEST_TEMPORARY_FILE_SUPPORT_H
#define VALLIS_MMPA_TEST_TEMPORARY_FILE_SUPPORT_H

/// \file
/// Test-only temporary input file shared by the reader tests of
/// test_input_files.cpp and the Analyzer's file loader tests.

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>
#include <system_error>

namespace vallis::chem::mmpa::test {

/// \brief A file under the temporary directory, removed when the test ends.
///
/// The name carries the test's suite and name, because ctest runs each test
/// in its own process and several can run at once.
class TemporaryFile {
public:
    TemporaryFile(const std::string& extension, const std::string& contents) {
        const ::testing::TestInfo* info = ::testing::UnitTest::GetInstance()->current_test_info();
        path_ = std::filesystem::temp_directory_path() /
                ("mmpa_" + std::string(info->test_suite_name()) + "_" + info->name() + extension);
        // Binary mode, so the bytes the test wrote, CRs included, are the file.
        std::ofstream output(path_, std::ios::binary);
        output << contents;
    }

    TemporaryFile(const TemporaryFile&) = delete;
    TemporaryFile& operator=(const TemporaryFile&) = delete;

    ~TemporaryFile() {
        std::error_code ignored;
        std::filesystem::remove(path_, ignored);
    }

    std::string Path() const { return path_.string(); }

private:
    std::filesystem::path path_;
};

} // namespace vallis::chem::mmpa::test

#endif // VALLIS_MMPA_TEST_TEMPORARY_FILE_SUPPORT_H
