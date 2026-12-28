add_executable(vallis_chem_fingerprint_tests
    test_annotation.cpp
    test_arrow.cpp
    test_atom_pair.cpp
    test_batch.cpp
    test_count.cpp
    test_count_batch.cpp
    test_count_batch64.cpp
    test_fingerprint.cpp
    test_from_reader.cpp
    test_identity.cpp
    test_morgan.cpp
    test_openeye_generator.cpp
    test_openeye_interop.cpp
    test_sparse.cpp
    test_sparse_batch.cpp
    test_topological_torsions.cpp
)

# test_from_reader.cpp drives the build pipeline's internal concurrency hook
# (src/detail/build_pipeline.h), which is not part of the public headers. The
# shared helpers live in tests/cpp.
target_include_directories(vallis_chem_fingerprint_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/detail
        ${CMAKE_CURRENT_SOURCE_DIR}/..
)

target_link_libraries(vallis_chem_fingerprint_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_fingerprint_tests DISCOVERY_TIMEOUT 60)
