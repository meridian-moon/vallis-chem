add_executable(vallis_chem_sequence_tests
    test_align.cpp
    test_align_with_breaks.cpp
    test_differences.cpp
    test_fasta.cpp
    test_identity.cpp
    test_matrices.cpp
    test_residue_codes.cpp
)

target_compile_definitions(vallis_chem_sequence_tests
    PRIVATE
        VALLIS_SEQUENCE_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_chem_sequence_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_sequence_tests)
