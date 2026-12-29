# Only the tests of the parts of the cluster module ported so far; the other
# imported files in this directory join the list as their code is ported.
add_executable(vallis_chem_cluster_tests
    agglomerative_oracle.cpp
    test_agglomerative_clustering.cpp
    test_agglomerative_row_cache.cpp
    test_bitbirch_clustering.cpp
    test_bitbirch_kernels.cpp
    test_butina_clustering.cpp
    test_butina_golden.cpp
    test_dbscan_clustering.cpp
    test_hdbscan_clustering.cpp
    test_jarvis_patrick.cpp
    test_kmedoids_clustering.cpp
    test_kmedoids_streaming.cpp
    test_knn_graph.cpp
    test_leiden.cpp
    test_murcko_scaffold.cpp
    test_positions.cpp
    test_prim_mst.cpp
    test_snn_weights.cpp
    test_sphere_exclusion.cpp
    test_step_team.cpp
    test_streaming_clustering.cpp
    test_streaming_core_distances.cpp
    test_streaming_hdbscan.cpp
    test_streaming_single_linkage.cpp
    test_streaming_threshold_graph.cpp
    test_worker_gate.cpp
)

# Most of these tests include headers of src/cluster, none of which is part of
# the public headers.
target_include_directories(vallis_chem_cluster_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(vallis_chem_cluster_tests
    PRIVATE
        vallis_chem
        # test_streaming_clustering.cpp builds conformers for ROCS with Omega.
        OpenEye::OEOmega2
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_cluster_tests DISCOVERY_TIMEOUT 60)
