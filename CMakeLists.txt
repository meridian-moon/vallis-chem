cmake_minimum_required(VERSION 3.26)

if(POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()
if(POLICY CMP0169)
    cmake_policy(SET CMP0169 OLD)
endif()

project(vallis_chem VERSION 0.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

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

# gemmi supplies the CIF tokenizer only (gemmi/cif.hpp + bundled PEGTL), which
# is header-only; its compiled library is never built. Populate without
# add_subdirectory so gemmi's own targets and options stay out of the build.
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

# nlohmann/json is header-only and used only by MolHealth's JSON writer.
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
# its tests to this project's ctest run.
set(NANOFLANN_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(NANOFLANN_BUILD_TESTS OFF CACHE BOOL "" FORCE)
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
# VALLIS_CHEM_<Module>_SOURCES. All modules build into one shared library so
# every extension and downstream package shares one copy of each static (the
# MolIO format registry in particular).
set(VALLIS_CHEM_MODULES MolIO MolHealth select MolAnnotation)

set(VALLIS_CHEM_MolIO_SOURCES
    src/MolIO/format_registry.cpp
    src/MolIO/oechem_handler.cpp
    src/MolIO/mol_range.cpp
    src/MolIO/read.cpp
    src/MolIO/write.cpp
    src/MolIO/serialize.cpp
    src/MolIO/pipeline.cpp
    src/MolIO/cube_grid.cpp
    src/MolIO/cube_reader.cpp
    src/MolIO/cube_writer.cpp
    src/MolIO/cube_handler.cpp
    src/MolIO/fchk_reader.cpp
    src/MolIO/fchk_handler.cpp
    src/MolIO/mmcif_handler.cpp
    src/MolIO/structure/structure.cpp
    src/MolIO/structure/pdb_format.cpp
    src/MolIO/structure/pdb_records.cpp
    src/MolIO/structure/pdb_records_crystal.cpp
    src/MolIO/structure/pdb_records_entity.cpp
    src/MolIO/structure/pdb_records_seq.cpp
    src/MolIO/structure/pdb_records_het.cpp
    src/MolIO/structure/pdb_records_annot.cpp
    src/MolIO/structure/pdb_records_remark.cpp
    src/MolIO/structure/cif_table.cpp
    src/MolIO/structure/mmcif_carriers.cpp
    src/MolIO/structure/mmcif_read.cpp
    src/MolIO/structure/mmcif_read_meta.cpp
    src/MolIO/structure/mmcif_write.cpp
    src/MolIO/structure/mmcif_write_meta.cpp
    src/MolIO/structure/oemol_to.cpp
    src/MolIO/structure/oemol_from.cpp
)

set(VALLIS_CHEM_MolAnnotation_SOURCES
    src/MolAnnotation/align.cpp
    src/MolAnnotation/aligner.cpp
    src/MolAnnotation/annotation.cpp
    src/MolAnnotation/annotation_set.cpp
    src/MolAnnotation/attach.cpp
    src/MolAnnotation/blosum62.cpp
    src/MolAnnotation/chain_breaks.cpp
    src/MolAnnotation/codec.cpp
    src/MolAnnotation/construct.cpp
    src/MolAnnotation/differences.cpp
    src/MolAnnotation/header.cpp
    src/MolAnnotation/interactions.cpp
    src/MolAnnotation/interval_index.cpp
    src/MolAnnotation/json_read.cpp
    src/MolAnnotation/json_write.cpp
    src/MolAnnotation/kinds/connection.cpp
    src/MolAnnotation/kinds/interaction.cpp
    src/MolAnnotation/kinds/missing.cpp
    src/MolAnnotation/kinds/region.cpp
    src/MolAnnotation/kinds/segment.cpp
    src/MolAnnotation/kinds/site.cpp
    src/MolAnnotation/kinds/variant.cpp
    src/MolAnnotation/motifs.cpp
    src/MolAnnotation/registry.cpp
    src/MolAnnotation/residue_codes.cpp
    src/MolAnnotation/resolve.cpp
    src/MolAnnotation/sequence_map.cpp
    src/MolAnnotation/set_index.cpp
    src/MolAnnotation/target.cpp
    src/MolAnnotation/value.cpp
)

set(VALLIS_CHEM_MolHealth_SOURCES
    src/MolHealth/assessment.cpp
    src/MolHealth/assessments/atom_integrity.cpp
    src/MolHealth/assessments/clashes.cpp
    src/MolHealth/assessments/ligand_bond_lengths.cpp
    src/MolHealth/assessments/ligand_planarity.cpp
    src/MolHealth/assessments/valence.cpp
    src/MolHealth/common.cpp
    src/MolHealth/context.cpp
    src/MolHealth/data/allen_1987.cpp
    src/MolHealth/geometry/measure.cpp
    src/MolHealth/geometry/neighbor_grid.cpp
    src/MolHealth/geometry/plane_fit.cpp
    src/MolHealth/geometry/sasa.cpp
    src/MolHealth/index.cpp
    src/MolHealth/json.cpp
    src/MolHealth/ligand/allen_matcher.cpp
    src/MolHealth/ligand/atom_labels.cpp
    src/MolHealth/ligand/planar_groups.cpp
    src/MolHealth/ligand/small_molecules.cpp
    src/MolHealth/ligand/working_copy.cpp
    src/MolHealth/result.cpp
    src/MolHealth/suite.cpp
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

set(VALLIS_CHEM_SOURCES)
foreach(_module IN LISTS VALLIS_CHEM_MODULES)
    list(APPEND VALLIS_CHEM_SOURCES ${VALLIS_CHEM_${_module}_SOURCES})
endforeach()

add_library(vallis_chem SHARED ${VALLIS_CHEM_SOURCES})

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

# MolHealth's private headers (ligand/, data/allen_1987.h, geometry/plane_fit.h)
# are included relative to src/MolHealth, as they were in oehealth's src/. The
# directory is set on MolHealth's sources alone so MolIO sources cannot resolve
# those relative includes by accident.
set_property(SOURCE ${VALLIS_CHEM_MolHealth_SOURCES} APPEND PROPERTY
    INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/MolHealth")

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
    PRIVATE
        # The mmCIF reader verifies gzip input with zlib (see the ZLIB::ZLIB
        # block above). BUILD_INTERFACE keeps install(EXPORT) working on
        # Windows, where ZLIB::ZLIB aliases the unexported FetchContent target
        # zlibstatic.
        $<BUILD_INTERFACE:ZLIB::ZLIB>
        # MolHealth's ligand working copy uses QuacPac's hypervalent
        # normalization.
        OpenEye::OEQuacpac
        # The BUILD_INTERFACE wrapper keeps the header-only json target out of
        # the installed export set.
        $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
        # select's parser (PEGTL 3) and spatial index (nanoflann); both are
        # header-only and never reach an installed header.
        taocpp::pegtl
        nanoflann::nanoflann
)

# OpenEye pulls in windows.h, whose wingdi.h defines an ERROR macro that breaks
# Severity::ERROR and Status::ERROR where MolHealth's .cpp files name them after
# OpenEye's headers. NOGDI is PRIVATE so downstream targets keep GDI;
# MolHealth/result.h protects itself from the macro.
target_compile_definitions(vallis_chem PRIVATE $<$<PLATFORM_ID:Windows>:NOGDI>)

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
    # Matches the install name INSTALL_NAME_DIR gives the library on macOS,
    # so consumers record @rpath/libvallis_chem.dylib and find it through
    # their own rpath.
    if(APPLE)
        set(VALLIS_CHEM_SDK_SONAME "@rpath/${VALLIS_CHEM_SDK_LIBRARY_NAME}")
    else()
        set(VALLIS_CHEM_SDK_SONAME "${VALLIS_CHEM_SDK_LIBRARY_NAME}")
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
    # only when vallis-chem's headers or interfaces do. The prune step drops
    # staged headers deleted from include/.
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
        COMMAND ${CMAKE_COMMAND}
            "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/include"
            "-DSTAGED_DIR=${VALLIS_CHEM_SDK_DIR}/include"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/VallisChemPruneSdk.cmake"
        COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/include" "${VALLIS_CHEM_SDK_DIR}/include"
        COMMAND ${CMAKE_COMMAND} -E make_directory "${VALLIS_CHEM_SDK_DIR}/swig"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/openeye_typemaps.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/MolIO.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/MolHealth.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/select.i"
            "${CMAKE_CURRENT_SOURCE_DIR}/swig/MolAnnotation.i"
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
    add_dependencies(vallis_chem_sdk _MolIO_python _MolHealth_python _select_python
        _MolAnnotation_python)
endif()

# Tests
if(VALLIS_CHEM_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Benchmarks
if(VALLIS_CHEM_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks/MolIO)
endif()

# Install
install(TARGETS vallis_chem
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
    install(TARGETS vallis_chem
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
        PATTERN "_MolIO.py" EXCLUDE
        PATTERN "_MolHealth.py" EXCLUDE
        PATTERN "_select.py" EXCLUDE
        PATTERN "_MolAnnotation.py" EXCLUDE
        PATTERN "_build_info.py" EXCLUDE
        PATTERN "*.py"
        PATTERN "py.typed"
    )

    install(DIRECTORY ${VALLIS_CHEM_SDK_DIR}/
        DESTINATION vallis/chem/_sdk
        COMPONENT python
    )
endif()
