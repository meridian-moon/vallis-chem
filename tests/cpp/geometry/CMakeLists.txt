add_executable(vallis_chem_geometry_tests
    test_neighbor_grid.cpp
    test_sasa.cpp
    test_superpose.cpp
    test_svd3.cpp
)

target_link_libraries(vallis_chem_geometry_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

# A query that loops over its whole cube would not finish, so the timeout turns
# it into a failure.
gtest_discover_tests(vallis_chem_geometry_tests PROPERTIES TIMEOUT 60)
