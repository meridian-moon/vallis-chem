include(OpenEyeSWIG)

# Ask SWIG for the files each .i includes, so editing a public header or
# openeye_typemaps.i regenerates the wrappers.
set(SWIG_USE_SWIG_DEPENDENCIES TRUE)

# Every extension, libvallis_chem and _build_info.py land in this one
# directory: openeye_add_swig_module copies its first LINK_LIBS target beside
# the extension, so separate directories would leave several copies of the
# library, and with them several io format registries. A wheel build
# (SKBUILD) copies them into the build tree instead, so it leaves the
# checkout's editable debug copies alone; the wheel installs from the build
# targets anyway.
if(SKBUILD)
    set(VALLIS_CHEM_PYTHON_OUTPUT_DIR "${CMAKE_BINARY_DIR}/python/vallis/chem")
else()
    set(VALLIS_CHEM_PYTHON_OUTPUT_DIR "${CMAKE_SOURCE_DIR}/python/vallis/chem")
endif()

# Each openeye_add_swig_module call rewrites the shared _build_info.py, so all
# calls pass the same list (oeio's and oehealth's merged) and the file does
# not depend on which extension was built last. The runtime reads OpenEye
# dependencies from the extensions alone, so a library that only
# libvallis_chem links (OEMolProp, found in the top-level CMakeLists.txt, and
# OEShape with the OEHermite, OEMedChem, OESheffield and OEZap it loads)
# reaches the alias cache only through this list.
set(VALLIS_CHEM_EXPECTED_LIB_VARS
    OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
    OEMATH_LIBRARY OEZSTD_LIBRARY OEBIO_LIBRARY OEGRID_LIBRARY
    OEQUACPAC_LIBRARY OESZYBKI_LIBRARY OEMMFF_LIBRARY OEFF_LIBRARY
    OESMIRNOFF_LIBRARY OEAMBER_LIBRARY OEAM1BCC_LIBRARY OEAM1_LIBRARY
    OEMOLPOTENTIAL_LIBRARY OEOPT_LIBRARY OEMOLPROP_LIBRARY
    OESHAPE_LIBRARY OEHERMITE_LIBRARY OEMEDCHEM_LIBRARY OESHEFFIELD_LIBRARY
    OEZAP_LIBRARY
)

# openeye_add_swig_module assumes the extension sits directly in
# site-packages/<pkg>/; ours sit in site-packages/vallis/chem/, one level
# deeper below the openeye package.
if(APPLE)
    set(_VALLIS_CHEM_SWIG_ORIGIN "@loader_path")
else()
    set(_VALLIS_CHEM_SWIG_ORIGIN "$ORIGIN")
endif()
set(VALLIS_CHEM_EXTENSION_RPATH
    "${_VALLIS_CHEM_SWIG_ORIGIN};${_VALLIS_CHEM_SWIG_ORIGIN}/../../openeye/libs/${OpenEyePython_PLATFORM}")

# SWIG's stdint.i typedefs int64_t as long long unless SWIGWORDSIZE64 is
# defined. On 64-bit Linux int64_t is long, so without the define a wrapped
# std::vector<std::int64_t> is generated as std::vector<long long> and fails
# to compile. macOS and Windows use long long, so they need no define.
set(VALLIS_CHEM_SWIG_PLATFORM_FLAGS)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    list(APPEND VALLIS_CHEM_SWIG_PLATFORM_FLAGS "-DSWIGWORDSIZE64")
endif()

# Module naming. Each .i declares %module(package="vallis.chem") _<module>, so
# a cross-repository %import resolves base classes to the proxy
# vallis.chem._<module>. The compiled extension is _<module>_ext: SWIG's
# default low-level name, __<module>, is name-mangled inside the proxy's class
# bodies and the import fails.
#
# NAME _<module> keeps the target name _<module>_python and makes
# openeye_add_swig_module copy the proxy to _<module>.py. It also passes
# -module __<module>, which overrides the %module name for this one SWIG run;
# that only renames the intermediate proxy in the build tree (__<module>.py),
# because -interface fixes the extension name the proxy imports. The
# generated proxy and wrapper are otherwise identical to a -module _<module>
# run. OUTPUT_NAME must match -interface, since the extension's init function
# is PyInit_<interface>.
openeye_add_swig_module(
    NAME _io
    SWIG_FILE io.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_io_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_io_python PROPERTIES
    OUTPUT_NAME _io_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _health
    SWIG_FILE health.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_health_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
    # windows.h, reached through OpenEye's headers, pulls in wingdi.h, whose
    # ERROR macro breaks the wrapper's uses of Severity::ERROR and
    # Status::ERROR. NOGDI keeps wingdi.h out, as for vallis_chem.
    COMPILE_DEFS $<$<PLATFORM_ID:Windows>:NOGDI>
)
set_target_properties(_health_python PROPERTIES
    OUTPUT_NAME _health_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _fingerprint
    SWIG_FILE fingerprint.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_fingerprint_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_fingerprint_python PROPERTIES
    OUTPUT_NAME _fingerprint_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _descriptor
    SWIG_FILE descriptor.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_descriptor_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_descriptor_python PROPERTIES
    OUTPUT_NAME _descriptor_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _similarity
    SWIG_FILE similarity.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_similarity_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_similarity_python PROPERTIES
    OUTPUT_NAME _similarity_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _select
    SWIG_FILE select.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_select_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_select_python PROPERTIES
    OUTPUT_NAME _select_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _annotation
    SWIG_FILE annotation.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_annotation_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
    COMPILE_DEFS $<$<PLATFORM_ID:Windows>:NOGDI>
)
set_target_properties(_annotation_python PROPERTIES
    OUTPUT_NAME _annotation_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _grid
    SWIG_FILE grid.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen" "-interface" "_grid_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_grid_python PROPERTIES
    OUTPUT_NAME _grid_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _desalt
    SWIG_FILE desalt.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_desalt_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_desalt_python PROPERTIES
    OUTPUT_NAME _desalt_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _geometry
    SWIG_FILE geometry.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_geometry_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_geometry_python PROPERTIES
    OUTPUT_NAME _geometry_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _hierarchy
    SWIG_FILE hierarchy.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_hierarchy_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_hierarchy_python PROPERTIES
    OUTPUT_NAME _hierarchy_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _distance
    SWIG_FILE distance.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_distance_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_distance_python PROPERTIES
    OUTPUT_NAME _distance_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

openeye_add_swig_module(
    NAME _cluster
    SWIG_FILE cluster.i
    LINK_LIBS vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_cluster_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
)
set_target_properties(_cluster_python PROPERTIES
    OUTPUT_NAME _cluster_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)

# mmpa also links the DuckDB store library. EXTRA_INSTALL_TARGETS copies that
# library beside the extension, which finds it there through @loader_path or
# $ORIGIN, as it finds libvallis_chem.
openeye_add_swig_module(
    NAME _mmpa
    SWIG_FILE mmpa.i
    LINK_LIBS vallis_chem vallis_chem_mmpa_store
    PYTHON_OUTPUT_DIR ${VALLIS_CHEM_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_CHEM_USE_STABLE_ABI}
    SWIG_FLAGS ${VALLIS_CHEM_SWIG_PLATFORM_FLAGS} "-doxygen" "-interface" "_mmpa_ext"
        "-I${CMAKE_SOURCE_DIR}/include" "-I${CMAKE_CURRENT_SOURCE_DIR}"
    EXPECTED_LIB_VARS ${VALLIS_CHEM_EXPECTED_LIB_VARS}
    EXTRA_INSTALL_TARGETS vallis_chem_mmpa_store
    COMPILE_DEFS $<$<PLATFORM_ID:Windows>:NOGDI>
)
set_target_properties(_mmpa_python PROPERTIES
    OUTPUT_NAME _mmpa_ext
    INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}"
)
# The mmpa wrapper exceeds COFF's default section limit (MSVC error C1128).
target_compile_options(_mmpa_python PRIVATE $<$<CXX_COMPILER_ID:MSVC>:/bigobj>)

# openeye_add_swig_module writes _build_info.py at configure time but copies it
# beside an extension only when that extension links, so a configure that changes
# nothing else would leave the editable copy stale.
if(NOT SKBUILD)
    file(MAKE_DIRECTORY "${VALLIS_CHEM_PYTHON_OUTPUT_DIR}")
    file(COPY_FILE "${CMAKE_CURRENT_BINARY_DIR}/_build_info.py"
        "${VALLIS_CHEM_PYTHON_OUTPUT_DIR}/_build_info.py" ONLY_IF_DIFFERENT)
endif()

# Wheel contents. The proxies are installed from the build tree under their
# final names; the editable copies in python/vallis/chem are not used.
install(TARGETS _io_python _health_python _select_python _annotation_python
    _fingerprint_python _descriptor_python _similarity_python _grid_python
    _desalt_python _geometry_python _hierarchy_python _distance_python _cluster_python
    _mmpa_python
    LIBRARY DESTINATION vallis/chem COMPONENT python
    RUNTIME DESTINATION vallis/chem COMPONENT python
)
foreach(_module IN ITEMS io health select annotation fingerprint descriptor similarity grid desalt
    geometry hierarchy distance cluster mmpa)
    install(FILES "${CMAKE_CURRENT_BINARY_DIR}/__${_module}.py"
        DESTINATION vallis/chem
        RENAME "_${_module}.py"
        COMPONENT python
    )
endforeach()
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/_build_info.py"
    DESTINATION vallis/chem
    COMPONENT python
)
