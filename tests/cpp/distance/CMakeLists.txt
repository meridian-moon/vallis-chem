add_executable(vallis_chem_distance_tests
    test_thread_pool.cpp
)

# test_thread_pool.cpp tests src/detail/thread_pool.h, which is not part of the
# public headers.
target_include_directories(vallis_chem_distance_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(vallis_chem_distance_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_distance_tests DISCOVERY_TIMEOUT 60)
