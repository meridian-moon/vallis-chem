add_executable(vallis_chem_select_tests
    test_glob_match.cpp
    test_selection.cpp
    test_spatial_index.cpp
)

target_compile_definitions(vallis_chem_select_tests
    PRIVATE
        VALLIS_SELECT_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

# test_selection.cpp starts std::threads; some Linux toolchains need -pthread.
find_package(Threads REQUIRED)

target_link_libraries(vallis_chem_select_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
        Threads::Threads
)

gtest_discover_tests(vallis_chem_select_tests DISCOVERY_TIMEOUT 60)
