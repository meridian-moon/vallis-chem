add_executable(vallis_chem_duckdb_build_tests
    test_duckdb_build.cpp
)

vallis_link_duckdb_private(vallis_chem_duckdb_build_tests)
target_link_libraries(vallis_chem_duckdb_build_tests
    PRIVATE
        GTest::gtest_main
)

# A per-test timeout keeps a hung test from stalling ctest indefinitely.
gtest_discover_tests(vallis_chem_duckdb_build_tests PROPERTIES TIMEOUT 60)

# A shared library holding the private DuckDB, whose exports
# tests/python/test_duckdb_exports.py checks. The check reads exports with nm,
# which a Windows toolchain does not provide.
if(NOT WIN32)
    add_library(vallis_chem_duckdb_export_probe SHARED duckdb_export_probe.cpp)
    # Everything except the functions marked for export stays internal, as in
    # a library that links DuckDB through vallis_link_duckdb_private.
    set_target_properties(vallis_chem_duckdb_export_probe PROPERTIES
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
    )
    vallis_link_duckdb_private(vallis_chem_duckdb_export_probe)
endif()
