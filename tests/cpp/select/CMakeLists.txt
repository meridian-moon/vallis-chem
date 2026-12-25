add_executable(vallis_chem_select_tests
    test_atom_bond_set.cpp
    test_atom_property.cpp
    test_atom_type_predicate.cpp
    test_capping_predicate.cpp
    test_component_predicate.cpp
    test_distance_predicate.cpp
    test_expansion_predicate.cpp
    test_glob_match.cpp
    test_residue_selector.cpp
    test_secondary_structure.cpp
    test_selection_core.cpp
    test_spatial_index.cpp
    test_tagger.cpp
)

target_compile_definitions(vallis_chem_select_tests
    PRIVATE
        VALLIS_SELECT_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

# test_tagger.cpp starts std::threads; some Linux toolchains need -pthread.
find_package(Threads REQUIRED)

target_link_libraries(vallis_chem_select_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
        Threads::Threads
)

gtest_discover_tests(vallis_chem_select_tests DISCOVERY_TIMEOUT 60)
