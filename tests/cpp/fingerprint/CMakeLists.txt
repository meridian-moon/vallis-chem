add_executable(vallis_chem_fingerprint_tests
    test_annotation.cpp
    test_atom_pair.cpp
    test_batch.cpp
    test_count.cpp
    test_count_batch.cpp
    test_fingerprint.cpp
    test_identity.cpp
    test_morgan.cpp
    test_openeye_interop.cpp
    test_sparse.cpp
    test_sparse_batch.cpp
    test_topological_torsions.cpp
)

target_link_libraries(vallis_chem_fingerprint_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

gtest_discover_tests(vallis_chem_fingerprint_tests)
