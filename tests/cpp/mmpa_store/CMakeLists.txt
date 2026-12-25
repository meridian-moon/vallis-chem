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

# The store's own suite. The tests also open store files with DuckDB directly,
# so the executable links a private DuckDB of its own; the store library's
# copy is hidden inside it. series_fixture_support.h and
# series_network_support.h are shared with tests/cpp/mmpa.
add_executable(vallis_chem_mmpa_store_tests
    test_duckdb_store.cpp
    test_series_query.cpp
)
target_include_directories(vallis_chem_mmpa_store_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/tests/cpp/mmpa
)
target_compile_definitions(vallis_chem_mmpa_store_tests
    PRIVATE
        VALLIS_MMPA_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/mmpa"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)
vallis_link_duckdb_private(vallis_chem_mmpa_store_tests)
target_link_libraries(vallis_chem_mmpa_store_tests
    PRIVATE
        vallis_chem_mmpa_store
        GTest::gtest_main
)
gtest_discover_tests(vallis_chem_mmpa_store_tests PROPERTIES TIMEOUT 300)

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

    # libvallis_chem_mmpa_store holds the private DuckDB; exporting any of its
    # symbols would let the pip duckdb package's copy bind to ours.
    add_test(NAME vallis_chem_mmpa_store_exports_no_duckdb
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/check_exported_symbols.py
            $<TARGET_FILE:vallis_chem_mmpa_store>)
endif()
