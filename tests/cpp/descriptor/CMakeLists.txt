add_executable(vallis_chem_descriptor_tests
    test_arrow.cpp
    test_atom_descriptor.cpp
    test_calculate_from_reader.cpp
    test_column_request.cpp
    test_compute_context.cpp
    test_descriptor.cpp
    test_descriptor_arrow.cpp
    test_descriptor_batch.cpp
    test_descriptor_calculator.cpp
    test_descriptor_schema.cpp
    test_descriptor_selection.cpp
    test_descriptor_set.cpp
    test_descriptor_source.cpp
    test_descriptor_statistics.cpp
    test_descriptor_value.cpp
    test_input_normalization.cpp
    test_kallisto_batch_arrow.cpp
    test_kallisto_data.cpp
    test_kallisto_descriptors.cpp
    test_kallisto_geometry.cpp
    test_linear_algebra.cpp
    test_molecular_properties.cpp
    test_mordred.cpp
    test_mordred_pruning_equivalence.cpp
    test_mordred_schema.cpp
    test_rdkit_descriptors.cpp
    test_rdkit_pruning_equivalence.cpp
    test_rdkit_schema.cpp
    test_rdkit_stereogenicity.cpp
    test_ring_search.cpp
)

# linear_algebra.h is internal to the library; the test reaches into
# src/detail to cover the solver and pseudo-inverse directly, as oefp's did. The
# shared helpers live in tests/cpp.
target_include_directories(vallis_chem_descriptor_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/detail
        ${CMAKE_CURRENT_SOURCE_DIR}/..
)

# test_descriptor_source.cpp checks the property columns against OEMolProp
# itself, which libvallis_chem links privately.
target_link_libraries(vallis_chem_descriptor_tests
    PRIVATE
        vallis_chem
        OpenEye::OEMolProp
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_descriptor_tests DISCOVERY_TIMEOUT 60)

# A separate executable: its molecule takes long enough that the whole run needs
# its own time limit and a label to select or exclude it by.
add_executable(vallis_chem_descriptor_slow_molecule_tests test_slow_molecule.cpp)

target_compile_definitions(vallis_chem_descriptor_slow_molecule_tests
    PRIVATE VALLIS_DESCRIPTOR_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/descriptor")

target_link_libraries(vallis_chem_descriptor_slow_molecule_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

add_test(NAME vallis_chem_descriptor_slow_molecule_tests
    COMMAND vallis_chem_descriptor_slow_molecule_tests)
set_tests_properties(vallis_chem_descriptor_slow_molecule_tests
    PROPERTIES TIMEOUT 120 LABELS slow)
