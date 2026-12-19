add_executable(vallis_chem_molannotation_tests
    test_align.cpp
    test_aligner.cpp
    test_annotation.cpp
    test_annotation_set.cpp
    test_attach.cpp
    test_chain_breaks.cpp
    test_codec.cpp
    test_construct.cpp
    test_differences.cpp
    test_header.cpp
    test_header_recovery.cpp
    test_interactions.cpp
    test_json.cpp
    test_kinds.cpp
    test_merge.cpp
    test_motifs.cpp
    test_query.cpp
    test_registry.cpp
    test_residue_codes.cpp
    test_resolve.cpp
    test_sequence_map.cpp
    test_target.cpp
    test_value.cpp
)

target_compile_definitions(vallis_chem_molannotation_tests
    PRIVATE
        VALLIS_MOLANNOTATION_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

# The codec declarations are private to libvallis_chem.
target_include_directories(vallis_chem_molannotation_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/MolAnnotation
)

target_link_libraries(vallis_chem_molannotation_tests
    PRIVATE
        vallis_chem
        nlohmann_json::nlohmann_json
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_molannotation_tests)
