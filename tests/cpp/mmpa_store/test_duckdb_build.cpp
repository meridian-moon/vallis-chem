// Checks on the private static DuckDB that cmake/VallisDuckDB.cmake builds:
// the pinned version, core_functions linked in and loaded at startup, and no
// other extension reachable, so a missing function fails instead of fetching
// an extension over the network.

#include <gtest/gtest.h>

#include <duckdb.hpp>

#include <algorithm>
#include <cctype>
#include <memory>
#include <string>

namespace vallis::chem::mmpa::test {
namespace {

// The settings every store connection applies (spec, "Build" > "DuckDB").
void DisableExtensionAutoload(duckdb::Connection& connection) {
    for (const char* statement :
         {"SET autoinstall_known_extensions=false", "SET autoload_known_extensions=false"}) {
        const auto result = connection.Query(statement);
        ASSERT_FALSE(result->HasError()) << result->GetError();
    }
}

std::string Lowercase(std::string text) {
    std::ranges::transform(text, text.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

TEST(DuckDBBuild, VersionIsPinned) { EXPECT_STREQ(duckdb::DuckDB::LibraryVersion(), "v1.5.4"); }

TEST(DuckDBBuild, MedianWorksWithAutoloadOff) {
    duckdb::DuckDB database(nullptr);
    duckdb::Connection connection(database);
    DisableExtensionAutoload(connection);

    const auto result = connection.Query("select median(x) from (values (1.0),(2.0),(10.0)) t(x)");
    ASSERT_FALSE(result->HasError()) << result->GetError();
    ASSERT_EQ(result->RowCount(), 1U);
    EXPECT_DOUBLE_EQ(result->GetValue(0, 0).GetValue<double>(), 2.0);
}

TEST(DuckDBBuild, ParquetIsNotBuilt) {
    duckdb::DuckDB database(nullptr);
    duckdb::Connection connection(database);
    DisableExtensionAutoload(connection);

    const auto result = connection.Query("select * from read_parquet('x.parquet')");
    ASSERT_TRUE(result->HasError());
    // A catalog error means read_parquet does not exist; a built parquet
    // extension would fail on the missing file instead (an IO error).
    EXPECT_EQ(result->GetErrorType(), duckdb::ExceptionType::CATALOG) << result->GetError();
    EXPECT_EQ(Lowercase(result->GetError()).find("download"), std::string::npos)
        << result->GetError();
}

} // namespace
} // namespace vallis::chem::mmpa::test
