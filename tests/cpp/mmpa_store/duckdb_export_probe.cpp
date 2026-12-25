// A shared library that links the private static DuckDB through
// vallis_link_duckdb_private and exports two C functions.
// tests/python/test_duckdb_exports.py checks that it exports nothing else, in
// particular no DuckDB symbol, which is what lets a library built this way
// share a process with the pip duckdb package.

#include <duckdb.hpp>

#include <exception>

#define VALLIS_PROBE_API extern "C" __attribute__((visibility("default")))

VALLIS_PROBE_API const char* vallis_probe_library_version() {
    return duckdb::DuckDB::LibraryVersion();
}

// Running a query pulls most of the DuckDB archives into the library, so the
// export check covers far more than the version string's object file. Returns
// -1 on any failure.
VALLIS_PROBE_API double vallis_probe_median() {
    try {
        duckdb::DuckDB database(nullptr);
        duckdb::Connection connection(database);
        const auto result =
            connection.Query("select median(x) from (values (1.0),(2.0),(10.0)) t(x)");
        if (result->HasError()) {
            return -1.0;
        }
        return result->GetValue(0, 0).GetValue<double>();
    } catch (const std::exception&) {
        return -1.0;
    }
}
