add_executable(vallis_chem_similarity_tests
    test_compare.cpp
    test_descriptor_compare.cpp
    test_descriptor_numeric_compare.cpp
    test_metric.cpp
    test_metric_properties.cpp
)

target_link_libraries(vallis_chem_similarity_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_similarity_tests DISCOVERY_TIMEOUT 60)
