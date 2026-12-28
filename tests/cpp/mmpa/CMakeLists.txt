add_executable(vallis_chem_mmpa_tests
    test_errors.cpp
    test_molecule_record.cpp
    test_load_report.cpp
    test_input_files.cpp
    test_mmpa.cpp
    test_data_objects.cpp
    test_pair_scoring.cpp
    test_statistics.cpp
    test_delta_statistics.cpp
    test_quantiles.cpp
    test_kramer.cpp
    test_query_options.cpp
    test_fragmentation_strategy.cpp
    test_fragmenter.cpp
    test_fragment_smiles.cpp
    test_ring_perception.cpp
    test_stereo_enumeration.cpp
    test_environment_fingerprint.cpp
    test_mcs_common.cpp
    test_memory_index.cpp
    test_thread_pool.cpp
    test_series.cpp
    test_series_network.cpp
    test_analyzer.cpp
    test_transform_application.cpp
    test_queries.cpp
    test_analysis_workflow.cpp
    test_rule_selection.cpp
    test_wizepairz.cpp
    test_arrow.cpp
)

# Tests reach the private headers src/mmpa/mcs_common.h and
# src/detail/thread_pool.h by bare name.
target_include_directories(vallis_chem_mmpa_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/mmpa
        ${PROJECT_SOURCE_DIR}/src/detail
)

target_compile_definitions(vallis_chem_mmpa_tests
    PRIVATE
        VALLIS_MMPA_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/mmpa"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_chem_mmpa_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

# A per-test timeout keeps a hung test from stalling ctest indefinitely.
gtest_discover_tests(vallis_chem_mmpa_tests PROPERTIES TIMEOUT 300)

# A second compilation of the mmpa sources with the WizePairZ prefilter
# compiled out, so the parity test below can compare two real builds. It links
# libvallis_chem for everything outside mmpa (desalt, in particular); the
# executable's own copies of the mmpa symbols take precedence over the shared
# library's. Test-only: never installed or exported.
set(_vallis_chem_mmpa_no_prefilter_sources ${VALLIS_CHEM_mmpa_SOURCES})
list(TRANSFORM _vallis_chem_mmpa_no_prefilter_sources PREPEND "${PROJECT_SOURCE_DIR}/")
add_library(vallis_chem_mmpa_no_prefilter STATIC ${_vallis_chem_mmpa_no_prefilter_sources})
set_target_properties(vallis_chem_mmpa_no_prefilter PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(vallis_chem_mmpa_no_prefilter
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/mmpa
        ${PROJECT_SOURCE_DIR}/src/detail
)
target_compile_definitions(vallis_chem_mmpa_no_prefilter
    PRIVATE
        VALLIS_MMPA_DISABLE_WIZEPAIRZ_PREFILTER
        $<$<PLATFORM_ID:Windows>:NOGDI>
)
target_link_libraries(vallis_chem_mmpa_no_prefilter
    PUBLIC
        vallis_chem
    PRIVATE
        OpenEye::OEMedChem
)

add_executable(vallis_chem_mmpa_prefilter_dump prefilter_parity_dump.cpp)
target_link_libraries(vallis_chem_mmpa_prefilter_dump PRIVATE vallis_chem)

add_executable(vallis_chem_mmpa_prefilter_dump_disabled prefilter_parity_dump.cpp)
target_link_libraries(vallis_chem_mmpa_prefilter_dump_disabled
    PRIVATE
        vallis_chem_mmpa_no_prefilter
)

add_test(NAME WizePairZPrefilterParity
    COMMAND ${CMAKE_COMMAND}
        -DENABLED_EXE=$<TARGET_FILE:vallis_chem_mmpa_prefilter_dump>
        -DDISABLED_EXE=$<TARGET_FILE:vallis_chem_mmpa_prefilter_dump_disabled>
        -DFIXTURE=${PROJECT_SOURCE_DIR}/tests/data/mmpa/surechembl_mmp_fixture.smi
        -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/prefilter_parity.cmake
)
