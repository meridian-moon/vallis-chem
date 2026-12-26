add_executable(vallis_chem_hierarchy_tests
    test_near.cpp
    test_residue_renumbering.cpp
    test_residue_table.cpp
    test_select_residues.cpp
)

target_compile_definitions(vallis_chem_hierarchy_tests
    PRIVATE
        VALLIS_HIERARCHY_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
)

target_link_libraries(vallis_chem_hierarchy_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_hierarchy_tests DISCOVERY_TIMEOUT 60)
