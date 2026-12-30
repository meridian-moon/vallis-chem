add_executable(vallis_chem_io_tests
    test_registry.cpp
    test_registry_macro.cpp
    test_extension_matching.cpp
    test_oechem_handler.cpp
    test_cube_handler.cpp
    test_fchk_handler.cpp
    test_mmcif_handler.cpp
    test_mol_range.cpp
    test_pipeline.cpp
    test_exceptions.cpp
    test_serialize.cpp
    test_read_status.cpp
    test_table.cpp
    structure/test_structure.cpp
    structure/test_cif_table.cpp
    structure/test_pdb_records_core.cpp
    structure/test_pdb_records_crystal.cpp
    structure/test_pdb_records_entity.cpp
    structure/test_pdb_records_het.cpp
    structure/test_pdb_records_annot.cpp
    structure/test_pdb_records_remark.cpp
    structure/test_pdb_records_fixtures.cpp
    structure/test_mmcif_read.cpp
    structure/test_mmcif_read_meta.cpp
    structure/test_mmcif_write.cpp
    structure/test_oemol_to.cpp
    structure/test_reader_parity.cpp
    structure/test_oemol_from.cpp
    structure/test_renumber.cpp
    structure/test_chains.cpp
    structure/test_assembly.cpp
    structure/test_symmetry.cpp
    structure/test_roundtrip.cpp
    support/fixtures.cpp
    maestro/test_mol.cpp
    maestro/test_ct_reader.cpp
    maestro/test_ct_writer.cpp
    maestro/test_converter.cpp
    maestro/test_tag_converter.cpp
    maestro/test_bounded_queue.cpp
    maestro/test_residue_classifier.cpp
    maestro/test_maestro_reader.cpp
    maestro/test_maestro_writer.cpp
    maestro/test_write_maestro.cpp
    maestro/test_design_unit_reader.cpp
    maestro/test_threaded_reader.cpp
    maestro/test_read_status.cpp
    maestro/test_maestro_handler.cpp
    maestro/test_gzip_input.cpp
)

target_link_libraries(vallis_chem_io_tests
    PRIVATE
        vallis_chem
        GTest::gtest_main
)

# OEQuacpac was linked here to work around an earlier shared-build link failure
# (OEAddExplicitHydrogens itself is defined in OEChem). Link its imported
# target, which carries its own dependencies, rather than a machine-specific
# dylib path.
if(TARGET OpenEye::OEQuacpac)
    target_link_libraries(vallis_chem_io_tests PRIVATE OpenEye::OEQuacpac)
endif()

target_include_directories(vallis_chem_io_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
# The mmCIF writer tests parse written text with gemmi directly (spec 9.4
# item 3) and include the internal carrier table, which uses gemmi types.
target_include_directories(vallis_chem_io_tests PRIVATE ${gemmi_SOURCE_DIR}/include)
# maestro/test_mol.cpp parses the Maestro fixtures with maeparser directly,
# independent of the reader under test. libvallis_chem hides its own copy of
# maeparser, so the tests link the static library themselves; its headers
# include Boost's. Boost::headers goes last so its -isystem directory follows
# googletest's.
target_link_libraries(vallis_chem_io_tests PRIVATE maeparser Boost::headers)

target_compile_definitions(vallis_chem_io_tests PRIVATE
    VALLIS_IO_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data")

# The threaded Maestro reader tests hang, rather than fail, if a worker thread misses
# its shutdown, so they get a timeout of their own; ctest's default is 25 minutes.
set(VALLIS_IO_THREADED_TESTS "ThreadedReaderTest.*:MaestroReaderTest.AbandonedThreadedReaderShutsDown")
gtest_discover_tests(vallis_chem_io_tests
    TEST_FILTER "-${VALLIS_IO_THREADED_TESTS}"
    DISCOVERY_TIMEOUT 60)
gtest_discover_tests(vallis_chem_io_tests
    TEST_FILTER "${VALLIS_IO_THREADED_TESTS}"
    DISCOVERY_TIMEOUT 60
    PROPERTIES TIMEOUT 30)
