cmake_minimum_required(VERSION 3.26)

if(POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()
if(POLICY CMP0169)
    cmake_policy(SET CMP0169 OLD)
endif()
# FindBoost stays available for find_package(Boost): the Windows wheel job
# points BOOST_ROOT at Boost's unbuilt source tree, which has no
# BoostConfig.cmake. FindBoost still prefers BoostConfig.cmake where one exists.
if(POLICY CMP0167)
    cmake_policy(SET CMP0167 OLD)
endif()

project(vallis_chem VERSION 0.11.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# MSVC reads sources in the system code page and converts string literals,
# \u escapes included, to it as well, so the trademark sign (\u2122) in the
# FilterItLogS description became the single cp1252 byte 0x99. The sources
# are UTF-8, and the strings reach Python as UTF-8.
if(MSVC)
    add_compile_options(/utf-8)
endif()

# Options
option(VALLIS_CHEM_BUILD_TESTS "Build tests" ON)
option(VALLIS_CHEM_BUILD_PYTHON "Build Python bindings" ON)
option(VALLIS_CHEM_UNIVERSAL2 "Build universal2 binary for macOS" OFF)
option(VALLIS_CHEM_USE_STABLE_ABI "Use Python stable ABI" ON)
option(VALLIS_CHEM_BUILD_BENCHMARKS "Build benchmarks" OFF)

if(APPLE AND VALLIS_CHEM_UNIVERSAL2)
    set(CMAKE_OSX_ARCHITECTURES "x86_64;arm64" CACHE STRING "Build architectures" FORCE)
elseif(APPLE)
    unset(CMAKE_OSX_ARCHITECTURES CACHE)
endif()

if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum macOS version")
endif()

# Dependencies
include(FetchContent)

FetchContent_Declare(
    cmake_openeye
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.3.0
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(cmake_openeye)
list(APPEND CMAKE_MODULE_PATH "${cmake_openeye_SOURCE_DIR}")

# gemmi supplies the CIF tokenizer (gemmi/cif.hpp + bundled PEGTL), which is
# header-only, and the space-group tables of its src/symmetry.cpp, which
# vallis_chem_gemmi_symmetry below compiles; gemmi's own library is never built.
# Populate without add_subdirectory so gemmi's own targets and options stay out
# of the build.
FetchContent_Declare(
    gemmi
    GIT_REPOSITORY https://github.com/project-gemmi/gemmi.git
    GIT_TAG v0.7.5
    GIT_SHALLOW TRUE
)
FetchContent_GetProperties(gemmi)
if(NOT gemmi_POPULATED)
    FetchContent_Populate(gemmi)
endif()

# nlohmann/json is header-only and used by health's JSON writer and by
# annotation's JSON reader and writer.
FetchContent_Declare(
    nlohmann_json
    GIT_REPOSITORY https://github.com/nlohmann/json.git
    GIT_TAG v3.11.3
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(nlohmann_json)

# select's parser and spatial index use PEGTL and nanoflann, both header-only
# and linked PRIVATE: no public or detail header includes them. Neither
# project has an option to skip its install rules, which would put its
# headers and CMake package into this project's install prefix, so each is
# added EXCLUDE_FROM_ALL, which leaves its install script out of ours.
# (FetchContent_Declare's own EXCLUDE_FROM_ALL needs CMake 3.28.)
FetchContent_Declare(
    pegtl
    GIT_REPOSITORY https://github.com/taocpp/PEGTL.git
    GIT_TAG 3.2.7
    GIT_SHALLOW TRUE
)
FetchContent_GetProperties(pegtl)
if(NOT pegtl_POPULATED)
    FetchContent_Populate(pegtl)
    add_subdirectory("${pegtl_SOURCE_DIR}" "${pegtl_BINARY_DIR}" EXCLUDE_FROM_ALL)
endif()

# nanoflann builds its examples and unit tests by default, which would add
# its tests to this project's ctest run. No FORCE: a parent project that has
# already set either keeps its choice.
set(NANOFLANN_BUILD_EXAMPLES OFF CACHE BOOL "Build nanoflann's examples")
set(NANOFLANN_BUILD_TESTS OFF CACHE BOOL "Build nanoflann's unit tests")
FetchContent_Declare(
    nanoflann
    GIT_REPOSITORY https://github.com/jlblancoc/nanoflann.git
    GIT_TAG v1.5.5
    GIT_SHALLOW TRUE
)
FetchContent_GetProperties(nanoflann)
if(NOT nanoflann_POPULATED)
    FetchContent_Populate(nanoflann)
    add_subdirectory("${nanoflann_SOURCE_DIR}" "${nanoflann_BINARY_DIR}" EXCLUDE_FROM_ALL)
endif()

# io's Maestro reader and writer parse with maeparser, built static and linked
# PRIVATE into libvallis_chem; no installed header includes it. Hidden
# visibility keeps maeparser's symbols out of libvallis_chem's exports.
# maeparser installs its library, headers and CMake package unconditionally,
# so it is added EXCLUDE_FROM_ALL like PEGTL and nanoflann above, which keeps
# those files out of this project's install prefix and the wheel.
# The first two options are forced because this build depends on them; a parent
# project keeps its choice of building maeparser's tests, as for nanoflann.
set(MAEPARSER_USE_BOOST_IOSTREAMS OFF CACHE BOOL "Build maeparser with boost::iostreams" FORCE)
set(MAEPARSER_BUILD_SHARED_LIBS OFF CACHE BOOL "Build maeparser as a shared library" FORCE)
set(MAEPARSER_BUILD_TESTS OFF CACHE BOOL "Build maeparser's unit tests")
FetchContent_Declare(
    maeparser
    GIT_REPOSITORY https://github.com/schrodinger/maeparser.git
    GIT_TAG v1.3.2
    GIT_SHALLOW TRUE
)
FetchContent_GetProperties(maeparser)
if(NOT maeparser_POPULATED)
    FetchContent_Populate(maeparser)
    add_subdirectory("${maeparser_SOURCE_DIR}" "${maeparser_BINARY_DIR}" EXCLUDE_FROM_ALL)
endif()
set_target_properties(maeparser PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)
# maeparser v1.3.2 applies STATIC_MAEPARSER PRIVATE in a static build, so a
# Windows consumer of its headers would take the dllimport branch of
# MaeParserConfig.hpp and fail to link. PUBLIC passes it to every consumer.
target_compile_definitions(maeparser PUBLIC STATIC_MAEPARSER)

# maeparser includes Boost's algorithm, dynamic_bitset and spirit headers
# unconditionally, even with Boost iostreams off, so its sources and any source
# that includes its headers need Boost's include directory. Only headers are
# used; no Boost library is linked. Boost::headers (defined by BoostConfig and
# FindBoost alike) is imported, so its directory comes in as -isystem; a raw
# -I would put a package manager's whole include tree, such as
# /opt/homebrew/include, ahead of this project's and the fetched headers.
find_package(Boost REQUIRED)
target_link_libraries(maeparser PRIVATE Boost::headers)

if(VALLIS_CHEM_BUILD_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
    # SWIG 4.4.0 picks Python 3.13-only C API calls from the header version
    # instead of Py_LIMITED_API, so its stable-ABI wrapper does not compile
    # against Python 3.13+ headers. 4.4.1 fixed it (swig/swig#3283). The
    # floor holds without the stable ABI too, because vallis-bio's modules
    # %import these interfaces and both repositories must use the same SWIG.
    find_package(SWIG 4.4.1)
    # The bindings below are skipped when SWIG is missing, and wheel builds
    # force VALLIS_CHEM_BUILD_PYTHON ON, so a too-old SWIG would otherwise
    # produce a wheel with no extension. Fail here instead, as oemmpa does.
    if(NOT SWIG_FOUND)
        message(FATAL_ERROR
            "VALLIS_CHEM_BUILD_PYTHON is ON but no suitable SWIG was found "
            "(4.4.1 or newer is required; SWIG 4.4.0, which "
            "Ubuntu 26.04 ships, is too old). Install a newer SWIG (pip install "
            "swig==4.5.1) and pass -DSWIG_EXECUTABLE=<path>, deleting "
            "CMakeCache.txt first if an older SWIG is cached, or configure "
            "with -DVALLIS_CHEM_BUILD_PYTHON=OFF for a C++-only build.")
    endif()
else()
    # FindOpenEyePython needs an interpreter even for a C++-only build.
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
endif()

# libvallis_chem is shared and must load the same OpenEye libraries as the
# openeye-toolkits wheel that Python imports, so the wheel is required and
# OPENEYE_USE_SHARED (which FindOpenEyePython sets on POSIX) must end up ON.
find_package(OpenEyePython REQUIRED)
if(NOT OPENEYE_USE_SHARED)
    message(FATAL_ERROR
        "vallis-chem must link the shared OpenEye libraries from the "
        "openeye-toolkits wheel; install openeye-toolkits into Python3_EXECUTABLE")
endif()

find_package(OpenEye REQUIRED)

# The descriptor module's Mordred-compatible properties need OEMolProp, which
# FindOpenEye does not provide. Prefer the wheel's versioned shared library,
# as FindOpenEye does for its own targets.
if(NOT TARGET OpenEye::OEMolProp)
    set(_VALLIS_CHEM_OPENEYE_SEARCH_PATHS
        ${OPENEYE_LIB_DIR}
        ${OPENEYE_RUNTIME_LIB_DIR}
        ${OPENEYE_ROOT}/lib
        ${OE_DIR}/lib
        $ENV{OPENEYE_ROOT}/lib
        $ENV{OE_DIR}/lib
    )
    if(OPENEYE_INCLUDE_DIR)
        get_filename_component(_VALLIS_CHEM_OPENEYE_DEFAULT_LIB_DIR
            "${OPENEYE_INCLUDE_DIR}/../lib" ABSOLUTE)
        list(APPEND _VALLIS_CHEM_OPENEYE_SEARCH_PATHS "${_VALLIS_CHEM_OPENEYE_DEFAULT_LIB_DIR}")
    endif()
    if(OPENEYE_USE_SHARED)
        foreach(_VALLIS_CHEM_OEMOLPROP_SEARCH_PATH IN LISTS _VALLIS_CHEM_OPENEYE_SEARCH_PATHS)
            if(_VALLIS_CHEM_OEMOLPROP_SEARCH_PATH)
                file(GLOB _VALLIS_CHEM_VERSIONED_OEMOLPROP
                    "${_VALLIS_CHEM_OEMOLPROP_SEARCH_PATH}/liboemolprop-*.dylib"
                    "${_VALLIS_CHEM_OEMOLPROP_SEARCH_PATH}/liboemolprop-*.so"
                    "${_VALLIS_CHEM_OEMOLPROP_SEARCH_PATH}/oemolprop-*.dll"
                )
                if(_VALLIS_CHEM_VERSIONED_OEMOLPROP)
                    list(GET _VALLIS_CHEM_VERSIONED_OEMOLPROP 0 OEMOLPROP_LIBRARY)
                    break()
                endif()
            endif()
        endforeach()
    endif()
    if(NOT OEMOLPROP_LIBRARY)
        find_library(OEMOLPROP_LIBRARY
            NAMES oemolprop
            PATHS ${_VALLIS_CHEM_OPENEYE_SEARCH_PATHS}
            NO_DEFAULT_PATH
        )
    endif()
    if(NOT OEMOLPROP_LIBRARY)
        message(FATAL_ERROR
            "OpenEye OEMolProp library is required for Mordred-compatible descriptors.")
    endif()
    # A Windows shared build links the wheel's DLL the way FindOpenEye links
    # its own targets: a SHARED IMPORTED target whose import library is
    # generated from the DLL's export table. The SDK's oemolprop.lib is a
    # static archive and cannot be mixed with the other toolkits' DLLs.
    if(WIN32 AND OPENEYE_USE_SHARED)
        if(NOT OEMOLPROP_LIBRARY MATCHES "\\.dll$")
            message(FATAL_ERROR
                "A Windows shared build links OEMolProp from the openeye-toolkits "
                "wheel, but no oemolprop-*.dll was found (found ${OEMOLPROP_LIBRARY}).")
        endif()
        openeye_generate_import_library(
            DLL "${OEMOLPROP_LIBRARY}"
            OUTPUT_DIR "${OPENEYE_IMPLIB_DIR}"
            OUTPUT_VARIABLE _VALLIS_CHEM_OEMOLPROP_IMPLIB
        )
        add_library(OpenEye::OEMolProp SHARED IMPORTED)
        set_target_properties(OpenEye::OEMolProp PROPERTIES
            IMPORTED_IMPLIB "${_VALLIS_CHEM_OEMOLPROP_IMPLIB}"
        )
    else()
        add_library(OpenEye::OEMolProp UNKNOWN IMPORTED)
    endif()
    set_target_properties(OpenEye::OEMolProp PROPERTIES
        IMPORTED_LOCATION "${OEMOLPROP_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${OPENEYE_INCLUDE_DIR}"
        INTERFACE_LINK_LIBRARIES "OpenEye::OEChem"
    )
endif()

# The distance module's ROCS comparison overlays shapes with OEShape.
# FindOpenEye defines the target only when it finds the library and the ones
# it depends on (OEBio, OEGrid, OEOpt, OEMolPotential, OEHermite).
if(NOT TARGET OpenEye::OEShape)
    message(FATAL_ERROR
        "OpenEye OEShape library is required for the distance module's ROCS comparison.")
endif()

# The cluster module's Murcko scaffolds come from OEMedChem's Bemis-Murcko
# regions, and the mmpa module's OEMedChem analysis method is always built
# (oemmpa treated OEMedChem as optional).
if(NOT TARGET OpenEye::OEMedChem)
    message(FATAL_ERROR
        "OpenEye OEMedChem library is required for the cluster module's Murcko scaffolds "
        "and the mmpa module's oemedchem method.")
endif()

# Private static Arrow for table I/O (io) and the descriptor module's Arrow code.
include(cmake/VallisArrow.cmake)

# Private static DuckDB for the mmpa store library.
include(cmake/VallisDuckDB.cmake)

# The mmCIF reader needs zlib. FindOpenEye defines ZLIB::ZLIB everywhere
# except a Windows shared build, where OpenEye's zlib stays inside
# oeplatform.dll and nothing reaches the link line. Fetch the zlib release
# FindOpenEye uses for static Windows builds and link it statically into
# vallis_chem; SKIP_INSTALL_ALL keeps zlib's own files out of the wheel.
if(WIN32 AND NOT TARGET ZLIB::ZLIB)
    set(ZLIB_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(SKIP_INSTALL_ALL ON CACHE BOOL "" FORCE)
    FetchContent_Declare(
        zlib
        GIT_REPOSITORY https://github.com/madler/zlib.git
        GIT_TAG v1.3.1
        GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(zlib)
    # zlib 1.3.1 sets its include directories per directory, not on the target.
    target_include_directories(zlibstatic INTERFACE
        $<BUILD_INTERFACE:${zlib_SOURCE_DIR}>
        $<BUILD_INTERFACE:${zlib_BINARY_DIR}>
    )
    add_library(ZLIB::ZLIB ALIAS zlibstatic)
endif()

# Library
#
# Each module in VALLIS_CHEM_MODULES contributes the sources listed in
# VALLIS_CHEM_<module>_SOURCES. All modules build into one shared library so
# every extension and downstream package shares one copy of each static (the
# io format registry in particular).
set(VALLIS_CHEM_MODULES io health select annotation fingerprint descriptor similarity distance
    cluster grid desalt geometry hierarchy mmpa)

set(VALLIS_CHEM_io_SOURCES
    src/io/format_registry.cpp
    src/io/oechem_handler.cpp
    src/io/arrow_stream.cpp
    src/io/table.cpp
    src/io/mol_range.cpp
    src/io/read.cpp
    src/io/write.cpp
    src/io/serialize.cpp
    src/io/pipeline.cpp
    src/io/chains.cpp
    src/io/chain_copies.cpp
    src/io/assembly.cpp
    src/io/symmetry.cpp
    src/io/cube_grid.cpp
    src/io/cube_reader.cpp
    src/io/cube_writer.cpp
    src/io/cube_handler.cpp
    src/io/fchk_reader.cpp
    src/io/fchk_handler.cpp
    src/io/mmcif_handler.cpp
    src/io/structure/structure.cpp
    src/io/structure/pdb_format.cpp
    src/io/structure/pdb_records.cpp
    src/io/structure/pdb_records_crystal.cpp
    src/io/structure/pdb_records_entity.cpp
    src/io/structure/pdb_records_seq.cpp
    src/io/structure/pdb_records_het.cpp
    src/io/structure/pdb_records_annot.cpp
    src/io/structure/pdb_records_remark.cpp
    src/io/structure/cif_table.cpp
    src/io/structure/mmcif_carriers.cpp
    src/io/structure/mmcif_read.cpp
    src/io/structure/mmcif_read_meta.cpp
    src/io/structure/mmcif_write.cpp
    src/io/structure/mmcif_write_meta.cpp
    src/io/structure/oemol_to.cpp
    src/io/structure/oemol_from.cpp
    src/io/structure/renumber.cpp
    src/io/structure/chains.cpp
    src/io/maestro/mol.cpp
    src/io/maestro/ct_reader.cpp
    src/io/maestro/ct_writer.cpp
    src/io/maestro/converter.cpp
    src/io/maestro/streams.cpp
    src/io/maestro/residue_classifier.cpp
    src/io/maestro/tag_converter.cpp
    src/io/maestro/maestro_reader.cpp
    src/io/maestro/maestro_writer.cpp
    src/io/maestro/maestro_design_unit_reader.cpp
    src/io/maestro/maestro_handler.cpp
    # Serves annotation's write_json as well as write_table, and is listed here, with
    # its first user.
    src/detail/file_replace.cpp
)

set(VALLIS_CHEM_health_SOURCES
    src/health/assessment.cpp
    src/health/assessments/atom_integrity.cpp
    src/health/assessments/clashes.cpp
    src/health/assessments/ligand_bond_lengths.cpp
    src/health/assessments/ligand_planarity.cpp
    src/health/assessments/valence.cpp
    src/health/common.cpp
    src/health/context.cpp
    src/health/data/allen_1987.cpp
    src/health/geometry/measure.cpp
    src/health/geometry/plane_fit.cpp
    src/health/index.cpp
    src/health/json.cpp
    src/health/ligand/allen_matcher.cpp
    src/health/ligand/atom_labels.cpp
    src/health/ligand/planar_groups.cpp
    src/health/ligand/small_molecules.cpp
    src/health/ligand/working_copy.cpp
    src/health/result.cpp
    src/health/suite.cpp
)

set(VALLIS_CHEM_fingerprint_SOURCES
    src/fingerprint/arrow.cpp
    src/fingerprint/atom_pair.cpp
    src/fingerprint/batch.cpp
    src/fingerprint/bit_mapping.cpp
    src/fingerprint/count.cpp
    src/fingerprint/count_batch.cpp
    src/fingerprint/count_batch64.cpp
    src/fingerprint/count_rows.cpp
    src/fingerprint/fingerprint.cpp
    src/fingerprint/morgan.cpp
    src/fingerprint/openeye.cpp
    src/fingerprint/openeye_generator.cpp
    src/fingerprint/sparse.cpp
    src/fingerprint/sparse_batch.cpp
    src/fingerprint/topological_torsion.cpp
    # Row identity, the build pipeline and the Arrow C data interface export serve
    # every batch type, fingerprint and descriptor alike, and the checkpoint serves
    # every module that uses the thread pool; they are listed here, with their first
    # user. The export includes no Arrow headers, so it builds here and not in
    # vallis_chem_arrow_objects.
    src/detail/arrow_export.cpp
    src/detail/build_pipeline.cpp
    src/detail/chain_names.cpp
    src/detail/checkpoint.cpp
    src/detail/identity.cpp
    src/detail/record_producer.cpp
    # The thread pool's memory-pool switch stays out of mmpa's list, its only caller
    # today, because tests/cpp/mmpa compiles that list a second time and the
    # switch's std::once_flag must have one definition per process.
    src/detail/thread_pool.cpp
)

# The Arrow sources (VALLIS_CHEM_<module>_ARROW_SOURCES) build separately;
# see vallis_chem_arrow_objects below. src/detail/linear_algebra.cpp serves
# descriptor and similarity alike and is listed here, with its first user.
set(VALLIS_CHEM_descriptor_SOURCES
    src/descriptor/arrow.cpp
    src/descriptor/atom_batch.cpp
    src/descriptor/batch.cpp
    src/descriptor/calculator.cpp
    src/descriptor/column_request.cpp
    src/descriptor/compute_context.cpp
    src/descriptor/input_normalization.cpp
    src/descriptor/kallisto.cpp
    src/descriptor/kallisto_data.cpp
    src/descriptor/kallisto_geometry.cpp
    src/descriptor/mordred.cpp
    src/descriptor/mordred_schema.cpp
    src/descriptor/properties.cpp
    src/descriptor/rdkit.cpp
    src/descriptor/rdkit_schema.cpp
    src/descriptor/rdkit_stereogenicity.cpp
    src/descriptor/row.cpp
    src/descriptor/schema.cpp
    src/descriptor/selection.cpp
    src/descriptor/source.cpp
    src/descriptor/statistics.cpp
    src/descriptor/stereo.cpp
    src/descriptor/value.cpp
    src/detail/linear_algebra.cpp
)

# Each module's sources that include Arrow headers; they build in
# vallis_chem_arrow_objects below. io's table.cpp holds the exported
# read_table/write_table and calls the Arrow code in table_arrow.cpp.
set(VALLIS_CHEM_io_ARROW_SOURCES
    src/io/table_arrow.cpp
)

set(VALLIS_CHEM_similarity_SOURCES
    src/similarity/compare.cpp
    src/similarity/descriptor_compare.cpp
    src/similarity/metric.cpp
)

set(VALLIS_CHEM_distance_SOURCES
    src/distance/cdist.cpp
    src/distance/compare_unordered.cpp
    src/distance/cross_matrix.cpp
    src/distance/descriptor_build.cpp
    src/distance/descriptor_comparison.cpp
    src/distance/descriptor_statistics.cpp
    src/distance/fingerprint_comparison.cpp
    src/distance/matrix.cpp
    src/distance/mcs_comparison.cpp
    src/distance/metric_table.cpp
    src/distance/pdist.cpp
    src/distance/pool_mode.cpp
    src/distance/rmsd_comparison.cpp
    src/distance/rocs_comparison.cpp
    src/distance/storage.cpp
    src/distance/subset.cpp
)

set(VALLIS_CHEM_cluster_SOURCES
    src/cluster/agglomerative.cpp
    src/cluster/agglomerative_row_cache.cpp
    src/cluster/bitbirch.cpp
    src/cluster/bitbirch_kernels.cpp
    src/cluster/bitbirch_tree.cpp
    src/cluster/butina.cpp
    src/cluster/cluster_metrics.cpp
    src/cluster/cluster_report.cpp
    src/cluster/consensus.cpp
    src/cluster/dbscan.cpp
    src/cluster/diversity_selection.cpp
    src/cluster/hdbscan.cpp
    src/cluster/hdbscan_linkage.cpp
    src/cluster/hdbscan_tree.cpp
    src/cluster/isim_kernels.cpp
    src/cluster/isim_report.cpp
    src/cluster/jarvis_patrick.cpp
    src/cluster/k_medoids.cpp
    src/cluster/knn_graph.cpp
    src/cluster/leiden.cpp
    src/cluster/leiden_engine.cpp
    src/cluster/murcko_scaffold.cpp
    src/cluster/partition_agreement.cpp
    src/cluster/positions.cpp
    src/cluster/prim_mst.cpp
    src/cluster/report_common.cpp
    src/cluster/representative.cpp
    src/cluster/sar_coherence.cpp
    src/cluster/set_diversity.cpp
    src/cluster/snn_weights.cpp
    src/cluster/sphere_exclusion.cpp
    src/cluster/streaming_core_distances.cpp
    src/cluster/symmetric_eigen.cpp
    src/cluster/threshold_graph.cpp
    src/cluster/types.cpp
)

set(VALLIS_CHEM_select_SOURCES
    src/select/atom_bond_set.cpp
    src/select/context.cpp
    src/select/custom_predicates.cpp
    src/select/parser.cpp
    src/select/predicate.cpp
    src/select/residue_selector.cpp
    src/select/select.cpp
    src/select/selection.cpp
    src/select/spatial_index.cpp
    src/select/tagger.cpp
)

set(VALLIS_CHEM_annotation_SOURCES
    src/annotation/align.cpp
    src/annotation/align_runs.cpp
    src/annotation/annotation.cpp
    src/annotation/annotation_set.cpp
    src/annotation/attach.cpp
    src/annotation/chain_breaks.cpp
    src/annotation/codec.cpp
    src/annotation/construct.cpp
    src/annotation/differences.cpp
    src/annotation/header.cpp
    src/annotation/interactions.cpp
    src/annotation/interval_index.cpp
    src/annotation/json_read.cpp
    src/annotation/json_write.cpp
    src/annotation/kinds/connection.cpp
    src/annotation/kinds/interaction.cpp
    src/annotation/kinds/missing.cpp
    src/annotation/kinds/region.cpp
    src/annotation/kinds/segment.cpp
    src/annotation/kinds/site.cpp
    src/annotation/kinds/variant.cpp
    src/annotation/motifs.cpp
    src/annotation/registry.cpp
    src/annotation/renumber.cpp
    src/annotation/resolve.cpp
    src/annotation/sequence_map.cpp
    src/annotation/set_index.cpp
    src/annotation/target.cpp
    src/annotation/value.cpp
)

set(VALLIS_CHEM_grid_SOURCES
    src/grid/grid.cpp
    src/grid/grid_ops.cpp
    src/grid/map_io.cpp
    src/grid/symop.cpp
    src/grid/unit_cell.cpp
)

set(VALLIS_CHEM_desalt_SOURCES
    src/desalt/bundled_patterns.cpp
    src/desalt/desalter.cpp
)

set(VALLIS_CHEM_geometry_SOURCES
    src/geometry/neighbor_grid.cpp
    src/geometry/sasa.cpp
    src/geometry/superpose.cpp
    src/geometry/svd3.cpp
)

set(VALLIS_CHEM_hierarchy_SOURCES
    src/hierarchy/near.cpp
    src/hierarchy/residue_key.cpp
    src/hierarchy/residue_renumbering.cpp
    src/hierarchy/residue_table.cpp
    src/hierarchy/select_residues.cpp
)

set(VALLIS_CHEM_mmpa_SOURCES
    src/mmpa/analyzer.cpp
    src/mmpa/arrow.cpp
    src/mmpa/database_summary.cpp
    src/mmpa/delta_statistics.cpp
    src/mmpa/dmcss_method.cpp
    src/mmpa/environment_fingerprint.cpp
    src/mmpa/fragment_smiles.cpp
    src/mmpa/fragmentation.cpp
    src/mmpa/fragmentation_method.cpp
    src/mmpa/fragmentation_settings.cpp
    src/mmpa/fragmentation_strategy.cpp
    src/mmpa/fragmenter.cpp
    src/mmpa/input_files.cpp
    src/mmpa/kramer.cpp
    src/mmpa/load_report.cpp
    src/mmpa/matched_pair.cpp
    src/mmpa/mcs_common.cpp
    src/mmpa/memory_index.cpp
    src/mmpa/molecule_record.cpp
    src/mmpa/oe_med_chem_method.cpp
    src/mmpa/opportunity.cpp
    src/mmpa/pair_query.cpp
    src/mmpa/pair_scoring.cpp
    src/mmpa/query_environment.cpp
    src/mmpa/query_options.cpp
    src/mmpa/ring_perception.cpp
    src/mmpa/rule_environment_statistics.cpp
    src/mmpa/rule_selection.cpp
    src/mmpa/series.cpp
    src/mmpa/series_network.cpp
    src/mmpa/series_query.cpp
    src/mmpa/statistics.cpp
    src/mmpa/transform.cpp
    src/mmpa/transform_application.cpp
    src/mmpa/transform_query.cpp
    src/mmpa/uncertainty.cpp
    src/mmpa/wize_pair_z_method.cpp
)

# Internal libraries compiled into libvallis_chem that are not modules: they
# have no SWIG extension and no Python package, and no public header exposes
# them.
set(VALLIS_CHEM_INTERNAL_SOURCES
    src/detail/sequence/align.cpp
    src/detail/sequence/differences.cpp
    src/detail/sequence/fasta.cpp
    src/detail/sequence/identity.cpp
    src/detail/sequence/matrices.cpp
    src/detail/sequence/residue_codes.cpp
)

set(VALLIS_CHEM_SOURCES)
set(VALLIS_CHEM_ARROW_SOURCES)
foreach(_module IN LISTS VALLIS_CHEM_MODULES)
    list(APPEND VALLIS_CHEM_SOURCES ${VALLIS_CHEM_${_module}_SOURCES})
    list(APPEND VALLIS_CHEM_ARROW_SOURCES ${VALLIS_CHEM_${_module}_ARROW_SOURCES})
endforeach()
list(APPEND VALLIS_CHEM_SOURCES ${VALLIS_CHEM_INTERNAL_SOURCES})

# Sources that include Arrow headers compile apart, with hidden visibility.
# libvallis_chem exports its API through default visibility, and Arrow code
# instantiated in these files (templates and inline functions from Arrow's
# headers) would otherwise be exported with it; vallis_link_arrow_private
# hides only the symbols that come from the Arrow archives. The functions
# these files define are therefore not exported either, which is why a
# public function backed by Arrow is defined in an ordinary source that calls
# into these (io's table.cpp and table_arrow.cpp).
add_library(vallis_chem_arrow_objects OBJECT ${VALLIS_CHEM_ARROW_SOURCES})
set_target_properties(vallis_chem_arrow_objects PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)
target_include_directories(vallis_chem_arrow_objects
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(vallis_chem_arrow_objects
    PRIVATE
        OpenEye::OEChem
        OpenEye::OEGraphSim
        OpenEye::OEMolProp
        VallisArrow::parquet
        VallisArrow::arrow
)

# io's crystal symmetry reads gemmi's space-group tables, which src/symmetry.cpp
# of gemmi defines. gemmi marks its API with explicit default visibility
# (GEMMI_DLL), which the hidden presets do not override, so it is built into a
# static library that is linked with its symbols hidden, as Arrow is (see
# vallis_link_arrow_private): -load_hidden on macOS, --exclude-libs,ALL on
# Linux (which vallis_link_arrow_private sets too). On Windows
# WINDOWS_EXPORT_ALL_SYMBOLS exports the target's own objects only. Only
# src/io/space_group.cpp includes gemmi's symmetry header, behind
# src/io/space_group.h, which names no gemmi type.
add_library(vallis_chem_gemmi_symmetry STATIC
    ${gemmi_SOURCE_DIR}/src/symmetry.cpp
    src/io/space_group.cpp
)
set_target_properties(vallis_chem_gemmi_symmetry PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)
target_include_directories(vallis_chem_gemmi_symmetry PRIVATE ${gemmi_SOURCE_DIR}/include)

add_library(vallis_chem SHARED ${VALLIS_CHEM_SOURCES}
    $<TARGET_OBJECTS:vallis_chem_arrow_objects>)

# The library sits beside the extensions in site-packages/vallis/chem/, two
# levels below the openeye package. Under scikit-build the wheel is the only
# consumer, so the RPATH names relative directories alone: an absolute build
# machine path would leak into the wheel. Other builds append the absolute
# OpenEye runtime directory so build-tree binaries (tests, benchmarks) load
# before anything is installed.
if(APPLE)
    set(_VALLIS_CHEM_ORIGIN "@loader_path")
else()
    set(_VALLIS_CHEM_ORIGIN "$ORIGIN")
endif()
set(_VALLIS_CHEM_RPATH
    "${_VALLIS_CHEM_ORIGIN};${_VALLIS_CHEM_ORIGIN}/../../openeye/libs/${OpenEyePython_PLATFORM}")
if(NOT SKBUILD)
    list(APPEND _VALLIS_CHEM_RPATH "${OPENEYE_RUNTIME_LIB_DIR}")
endif()

set_target_properties(vallis_chem PROPERTIES
    OUTPUT_NAME vallis_chem
    POSITION_INDEPENDENT_CODE ON
    INSTALL_NAME_DIR "@rpath"
    INSTALL_RPATH "${_VALLIS_CHEM_RPATH}"
    # Installing then rewrites nothing; a rewrite would invalidate the arm64
    # code signature on macOS.
    BUILD_WITH_INSTALL_RPATH TRUE
    # The wheel ships libvallis_chem's import library for vallis-bio on Windows.
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

target_include_directories(vallis_chem
    PRIVATE
        ${gemmi_SOURCE_DIR}/include
)

# The health module's private headers (ligand/, data/allen_1987.h, geometry/plane_fit.h)
# are included relative to src/health, as they were in oehealth's src/. The
# directory is set on health's sources alone so io sources cannot resolve
# those relative includes by accident.
set_property(SOURCE ${VALLIS_CHEM_health_SOURCES} APPEND PROPERTY
    INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/health")

# oefp's private headers (thread_pool.h, linear_algebra.h) live in src/detail
# and are included by bare name, as they were in oefp's src/. The same scoping
# applies: only the modules imported from oefp, distance, which shares the
# thread pool, and mmpa, whose ThreadSupport.h merged into thread_pool.h, see
# that directory.
set_property(SOURCE
    ${VALLIS_CHEM_fingerprint_SOURCES}
    ${VALLIS_CHEM_descriptor_SOURCES}
    ${VALLIS_CHEM_similarity_SOURCES}
    ${VALLIS_CHEM_distance_SOURCES}
    ${VALLIS_CHEM_mmpa_SOURCES}
    APPEND PROPERTY INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/detail")

# oemmpa's MCSCommon.h became the private src/mmpa/mcs_common.h, which is
# included by bare name; only mmpa's sources (and its tests) see that directory.
set_property(SOURCE ${VALLIS_CHEM_mmpa_SOURCES}
    APPEND PROPERTY INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/mmpa")

# gemmi bundles PEGTL 2.8.3 in tao::pegtl, and select's parser uses PEGTL 3,
# whose entities share those names; moving PEGTL 3 into its own namespace
# keeps the two apart inside libvallis_chem. The define is set on parser.cpp
# alone because PEGTL 2 reads TAO_PEGTL_NAMESPACE differently (as a name
# nested in tao), so a target-wide define would also move gemmi's copy.
set_property(SOURCE src/select/parser.cpp APPEND PROPERTY
    COMPILE_DEFINITIONS TAO_PEGTL_NAMESPACE=vallis_select_pegtl)

target_include_directories(vallis_chem
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

target_link_libraries(vallis_chem
    PUBLIC
        OpenEye::OEChem
        OpenEye::OEGrid
        OpenEye::OEBio
        # fingerprint/openeye.h includes oegraphsim.h.
        OpenEye::OEGraphSim
    PRIVATE
        # The descriptor module's Mordred-compatible properties.
        OpenEye::OEMolProp
        # The mmCIF reader verifies gzip input with zlib (see the ZLIB::ZLIB
        # block above). BUILD_INTERFACE keeps install(EXPORT) working on
        # Windows, where ZLIB::ZLIB aliases the unexported FetchContent target
        # zlibstatic.
        $<BUILD_INTERFACE:ZLIB::ZLIB>
        # The health module's ligand working copy uses QuacPac's hypervalent
        # normalization.
        OpenEye::OEQuacpac
        # The distance module's ROCS comparison; no public header includes
        # oeshape.h.
        OpenEye::OEShape
        # The cluster module's Murcko scaffolds and the mmpa module's oemedchem
        # analysis method; no public header includes oemedchem.h.
        OpenEye::OEMedChem
        # The BUILD_INTERFACE wrapper keeps the header-only json target out of
        # the installed export set.
        $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
        # select's parser (PEGTL 3) and spatial index (nanoflann); both are
        # header-only and never reach an installed header.
        taocpp::pegtl
        nanoflann::nanoflann
        # io's Maestro reader and writer; see the maeparser block above.
        maeparser
)

vallis_link_arrow_private(vallis_chem)

# BUILD_INTERFACE keeps the static library out of install(EXPORT), as for zlib.
target_link_libraries(vallis_chem PRIVATE $<BUILD_INTERFACE:vallis_chem_gemmi_symmetry>)
if(APPLE)
    target_link_options(vallis_chem PRIVATE
        "LINKER:-load_hidden,$<TARGET_FILE:vallis_chem_gemmi_symmetry>")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(vallis_chem PRIVATE "LINKER:--exclude-libs,ALL")
endif()

# The Maestro sources include maeparser's headers, which include Boost's.
# Linked last so Boost's -isystem directory follows every other dependency's.
target_link_libraries(vallis_chem PRIVATE Boost::headers)

# GCC 8's libstdc++ keeps std::filesystem in a separate archive; GCC 9 folded
# it into libstdc++ proper. grid's map I/O uses std::filesystem, and a shared
# object may leave symbols unresolved that an executable may not, so without
# this a GCC 8 wheel links and then fails at import with an undefined
# std::filesystem symbol. PUBLIC because grid's detail header exposes
# std::filesystem::path to whatever links libvallis_chem.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
    target_link_libraries(vallis_chem PUBLIC stdc++fs)
endif()

# OpenEye pulls in windows.h, whose wingdi.h defines an ERROR macro that breaks
# Severity::ERROR and Status::ERROR where health's .cpp files name them after
# OpenEye's headers. NOGDI is PRIVATE so downstream targets keep GDI;
# health/result.h protects itself from the macro.
target_compile_definitions(vallis_chem PRIVATE $<$<PLATFORM_ID:Windows>:NOGDI>)

# The mmpa DuckDB store is a library of its own, so that libvallis_chem does
# not link DuckDB. Its sources compile with hidden visibility, as
# vallis_link_duckdb_private requires: the DuckDB code they instantiate from
# DuckDB's headers stays out of the exports, and DuckDBStore exports itself
# (VALLIS_MMPA_STORE_EXPORT in duckdb_store.h). duckdb_store.cpp keeps
# vallis-chem's own declarations at default visibility, so the mmpa exception
# types keep one identity across libraries. It sits beside libvallis_chem, so
# it shares that library's RPATH.
add_library(vallis_chem_mmpa_store SHARED src/mmpa_store/duckdb_store.cpp)
set_target_properties(vallis_chem_mmpa_store PROPERTIES
    OUTPUT_NAME vallis_chem_mmpa_store
    POSITION_INDEPENDENT_CODE ON
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
    INSTALL_NAME_DIR "@rpath"
    INSTALL_RPATH "${_VALLIS_CHEM_RPATH}"
    BUILD_WITH_INSTALL_RPATH TRUE
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)
target_link_libraries(vallis_chem_mmpa_store PUBLIC vallis_chem)
vallis_link_duckdb_private(vallis_chem_mmpa_store)
target_compile_definitions(vallis_chem_mmpa_store PRIVATE $<$<PLATFORM_ID:Windows>:NOGDI>)

# Python bindings
if(VALLIS_CHEM_BUILD_PYTHON)
    add_subdirectory(swig)
endif()

# Build SDK
#
# vallis-bio compiles against vallis-chem's headers, %imports its SWIG
# interfaces and links the libvallis_chem that the extensions load, so all
# three are staged inside the Python package, where the vallis.chem path
# helpers find them in an editable checkout and in a wheel alike. A C++-only
# build has no package to stage into, hence no SDK.
#
# An editable build stages into the checkout's python/vallis/chem/_sdk. A
# wheel build (SKBUILD) stages into the build tree and installs that as
# vallis/chem/_sdk, so files left in the checkout's _sdk cannot reach the
# wheel.
if(VALLIS_CHEM_BUILD_PYTHON)
    include(CMakePackageConfigHelpers)

    if(SKBUILD)
        set(VALLIS_CHEM_SDK_DIR "${CMAKE_CURRENT_BINARY_DIR}/sdk-stage")
    else()
        set(VALLIS_CHEM_SDK_DIR "${CMAKE_CURRENT_SOURCE_DIR}/python/vallis/chem/_sdk")
    endif()
    set(_VALLIS_CHEM_SDK_CONFIG_DIR "${CMAKE_CURRENT_BINARY_DIR}/sdk")

    set(VALLIS_CHEM_SDK_LIBRARY_NAME
        "${CMAKE_SHARED_LIBRARY_PREFIX}vallis_chem${CMAKE_SHARED_LIBRARY_SUFFIX}")
    set(VALLIS_CHEM_SDK_STORE_LIBRARY_NAME
        "${CMAKE_SHARED_LIBRARY_PREFIX}vallis_chem_mmpa_store${CMAKE_SHARED_LIBRARY_SUFFIX}")
    # Matches the install name INSTALL_NAME_DIR gives the library on macOS,
    # so consumers record @rpath/libvallis_chem.dylib and find it through
    # their own rpath.
    if(APPLE)
        set(VALLIS_CHEM_SDK_SONAME "@rpath/${VALLIS_CHEM_SDK_LIBRARY_NAME}")
        set(VALLIS_CHEM_SDK_STORE_SONAME "@rpath/${VALLIS_CHEM_SDK_STORE_LIBRARY_NAME}")
    else()
        set(VALLIS_CHEM_SDK_SONAME "${VALLIS_CHEM_SDK_LIBRARY_NAME}")
        set(VALLIS_CHEM_SDK_STORE_SONAME "${VALLIS_CHEM_SDK_STORE_LIBRARY_NAME}")
    endif()

    configure_file(
        cmake/VallisChemConfig.cmake.in
        "${_VALLIS_CHEM_SDK_CONFIG_DIR}/VallisChemConfig.cmake"
        @ONLY
    )
    # vallis-bio's SWIG modules %import these interfaces and its extensions
    # share this library's statics, so only the exact same version is
    # compatible.
    write_basic_package_version_file(
        "${_VALLIS_CHEM_SDK_CONFIG_DIR}/VallisChemConfigVersion.cmake"
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY ExactVersion
    )

    # Runs on every build but copies only changed files, so a staged file
    # keeps its timestamp until its source changes and vallis-bio rebuilds
    # only when vallis-chem's headers or interfaces do. The prune steps drop
    # staged headers, header directories and interfaces deleted from include/
    # and swig/, and the detail/ headers that cmake/sdk_withheld_headers.txt
    # keeps out of the SDK.
    #
    # scikit-build-core reuses build/{wheel_tag} between local wheel builds,
    # so a wheel build clears its staging directory first; nothing consumes
    # those timestamps, and a file dropped from the SDK must not linger.
    set(_VALLIS_CHEM_SDK_CLEAN_COMMAND)
    if(SKBUILD)
        set(_VALLIS_CHEM_SDK_CLEAN_COMMAND
            COMMAND ${CMAKE_COMMAND} -E rm -rf "${VALLIS_CHEM_SDK_DIR}")
    endif()
    add_custom_target(vallis_chem_sdk ALL
        ${_VALLIS_CHEM_SDK_CLEAN_COMMAND}
        COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/include" "${VALLIS_CHEM_SDK_DIR}/include"
        COMMAND ${CMAKE_COMMAND}
            "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/include"
            "-DSTAGED_DIR=${VALLIS_CHEM_SDK_DIR}/include"
            "-DWITHHELD_LIST=${CMAKE_CURRENT_SOURCE_DIR}/cmake/sdk_withheld_headers.txt"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/VallisChemPruneSdk.cmake"
        COMMAND ${CMAKE_COMMAND}
            "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/swig"
            "-DSTAGED_DIR=${VALLIS_CHEM_SDK_DIR}/swig"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/VallisChemPruneSdk.cmake"
        COMMAND ${CMAKE_COMMAND} -E make_directory "${VALLIS_CHEM_SDK_DIR}/swig"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/openeye_typemaps.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/io.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/io_maestro.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/health.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/select.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/annotation.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/fingerprint.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/descriptor.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/similarity.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/grid.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/desalt.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/geometry.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/hierarchy.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/distance.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/distance_in.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/cluster.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/mmpa.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/sequence_in.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/std_optional.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/storage_buffer.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/arrow_in.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/build_in.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/common_in.i"
            "${VALLIS_CHEM_SDK_DIR}/swig/"
        COMMAND ${CMAKE_COMMAND} -E make_directory "${VALLIS_CHEM_SDK_DIR}/cmake"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${_VALLIS_CHEM_SDK_CONFIG_DIR}/VallisChemConfig.cmake"
            "${_VALLIS_CHEM_SDK_CONFIG_DIR}/VallisChemConfigVersion.cmake"
            "${VALLIS_CHEM_SDK_DIR}/cmake/"
        COMMENT "Staging the vallis-chem SDK in ${VALLIS_CHEM_SDK_DIR}"
        VERBATIM
    )
    # The extensions put libvallis_chem beside the package; the SDK's config
    # is only usable once that copy exists.
    add_dependencies(vallis_chem_sdk _io_python _health_python _select_python
        _annotation_python _fingerprint_python _descriptor_python _similarity_python
        _grid_python _desalt_python _geometry_python _hierarchy_python _distance_python
        _cluster_python _mmpa_python)
endif()

# Tests
if(VALLIS_CHEM_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Benchmarks
if(VALLIS_CHEM_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks/io)
endif()

# Install
install(TARGETS vallis_chem vallis_chem_mmpa_store
    EXPORT vallis_chem-targets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)

install(DIRECTORY include/vallis DESTINATION include)

install(EXPORT vallis_chem-targets
    FILE VallisChemTargets.cmake
    NAMESPACE VallisChem::
    DESTINATION lib/cmake/vallis_chem
)

# Wheel contents. The "python" component is all scikit-build-core installs
# (pyproject sets install.components), so the C++ development rules above stay
# out of the wheel. Targets come from install(TARGETS) and the SDK from the
# build tree's staging directory. A wheel build writes nothing into the
# checkout's python/vallis/chem (see swig/CMakeLists.txt and "Build SDK"),
# so stale editable artifacts there can neither reach the wheel nor be
# replaced by release copies.
if(VALLIS_CHEM_BUILD_PYTHON)
    # _mmpa_ext loads the store library from beside it, as every extension
    # loads libvallis_chem. openeye_add_swig_module's own install rule for it
    # has no component, so scikit-build-core would leave it out.
    install(TARGETS vallis_chem vallis_chem_mmpa_store
        LIBRARY DESTINATION vallis/chem COMPONENT python
        RUNTIME DESTINATION vallis/chem COMPONENT python
        ARCHIVE DESTINATION vallis/chem/_sdk/lib COMPONENT python
    )

    # Pure-Python sources, minus everything generated or staged by the build.
    # The proxies, _build_info.py and _sdk are installed from the build tree
    # by their own rules.
    install(DIRECTORY python/vallis/chem/
        DESTINATION vallis/chem
        COMPONENT python
        FILES_MATCHING
        PATTERN "_sdk" EXCLUDE
        PATTERN "__pycache__" EXCLUDE
        PATTERN "_io.py" EXCLUDE
        PATTERN "_health.py" EXCLUDE
        PATTERN "_select.py" EXCLUDE
        PATTERN "_annotation.py" EXCLUDE
        PATTERN "_fingerprint.py" EXCLUDE
        PATTERN "_descriptor.py" EXCLUDE
        PATTERN "_similarity.py" EXCLUDE
        PATTERN "_grid.py" EXCLUDE
        PATTERN "_desalt.py" EXCLUDE
        PATTERN "_geometry.py" EXCLUDE
        PATTERN "_hierarchy.py" EXCLUDE
        PATTERN "_distance.py" EXCLUDE
        PATTERN "_cluster.py" EXCLUDE
        PATTERN "_mmpa.py" EXCLUDE
        PATTERN "_build_info.py" EXCLUDE
        PATTERN "*.py"
        PATTERN "py.typed"
    )

    install(DIRECTORY ${VALLIS_CHEM_SDK_DIR}/
        DESTINATION vallis/chem/_sdk
        COMPONENT python
    )
endif()
