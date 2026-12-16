add_executable(vallis_chem_molhealth_tests
    test_allen_table.cpp
    test_atom_integrity.cpp
    test_clashes.cpp
    test_context.cpp
    test_error_macro.cpp
    test_index.cpp
    test_json.cpp
    test_ligand_bond_lengths.cpp
    test_ligand_planarity.cpp
    test_ligand_suite.cpp
    test_measure.cpp
    test_normalization.cpp
    test_planar_groups.cpp
    test_plane_fit.cpp
    test_sasa.cpp
    test_result.cpp
    test_allen_matcher.cpp
    test_small_molecules.cpp
    test_suite.cpp
    test_working_copy.cpp
    test_valence.cpp
)

# Tests reach MolHealth's private headers under src/MolHealth (ligand/,
# data/allen_1987.h, geometry/plane_fit.h) as well as the public API, and the
# shared helpers in tests/cpp.
target_include_directories(vallis_chem_molhealth_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/MolHealth
        ${CMAKE_CURRENT_SOURCE_DIR}/..
)

target_compile_definitions(vallis_chem_molhealth_tests
    PRIVATE
        VALLIS_MOLHEALTH_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_chem_molhealth_tests
    PRIVATE
        vallis_chem
        nlohmann_json::nlohmann_json
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_molhealth_tests)
