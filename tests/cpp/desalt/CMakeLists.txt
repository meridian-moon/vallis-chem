add_executable(vallis_chem_desalt_tests
    test_desalter.cpp
)

target_compile_definitions(vallis_chem_desalt_tests
    PRIVATE
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_chem_desalt_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

# A per-test timeout keeps a hung test from stalling ctest indefinitely.
gtest_discover_tests(vallis_chem_desalt_tests PROPERTIES TIMEOUT 60)
