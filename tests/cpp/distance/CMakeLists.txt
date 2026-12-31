add_executable(vallis_chem_distance_tests
    test_cdist.cpp
    test_checkpoint.cpp
    test_comparison_repeatability.cpp
    test_condensed_index.cpp
    test_descriptor_comparison.cpp
    test_descriptor_statistics.cpp
    test_facts.cpp
    test_fingerprint_comparison.cpp
    test_matrix.cpp
    test_mcs_comparison.cpp
    test_metric_table.cpp
    test_pdist.cpp
    test_pool_mode.cpp
    test_rmsd_comparison.cpp
    test_rocs_comparison.cpp
    test_storage.cpp
    test_subset.cpp
    test_thread_pool.cpp
    test_umbrella_header.cpp
    test_unordered_seam.cpp
    test_worker_gate.cpp
)

# test_thread_pool.cpp and test_checkpoint.cpp test headers of src/detail, and test_storage.cpp,
# test_unordered_seam.cpp, test_metric_table.cpp, test_descriptor_statistics.cpp,
# test_fingerprint_comparison.cpp, test_pool_mode.cpp, test_rocs_comparison.cpp and
# test_mcs_comparison.cpp include headers of src/distance; none of them is part
# of the public headers.
target_include_directories(vallis_chem_distance_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(vallis_chem_distance_tests
    PRIVATE
        vallis_chem
        # The ROCS and repeatability tests build conformers with Omega.
        OpenEye::OEOmega2
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_distance_tests DISCOVERY_TIMEOUT 60)
