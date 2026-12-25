add_executable(vallis_chem_grid_tests
    test_fixtures.cpp
    test_grid_ops.cpp
    test_grid_ops_characterization.cpp
    test_input_validation.cpp
    test_interpolation.cpp
    test_map_io.cpp
    test_symop.cpp
    test_unit_cell.cpp
)

target_compile_definitions(vallis_chem_grid_tests
    PRIVATE
        VALLIS_GRID_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/grid"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_chem_grid_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

# Standalone: prints pin_values.h. Deliberately not part of vallis_chem_grid_tests
# and not registered with ctest -- it writes the golden file the tests read.
add_executable(vallis_chem_grid_pin_generator generate_pins.cpp)
target_compile_definitions(vallis_chem_grid_pin_generator
    PRIVATE
        $<$<PLATFORM_ID:Windows>:NOGDI>
)
target_link_libraries(vallis_chem_grid_pin_generator PRIVATE vallis_chem)

# A per-test timeout keeps a hung test from stalling ctest indefinitely; the
# slowest grid test takes a few seconds in a Debug build.
gtest_discover_tests(vallis_chem_grid_tests PROPERTIES TIMEOUT 60)
