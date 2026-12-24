# Private static Arrow C++ (IPC and Parquet) for vallis-chem.
#
# Builds Arrow with ExternalProject at a pinned release and defines:
#
#   VallisArrow::arrow    imported static libarrow (links VallisArrow::bundled);
#                         needs C++20 in the sources that include its headers
#   VallisArrow::parquet  imported static libparquet (links VallisArrow::arrow)
#   VallisArrow::bundled  imported libarrow_bundled_dependencies (thrift, zstd,
#                         lz4, snappy, zlib, mimalloc, simdjson, uriparser)
#   vallis_link_arrow_private(<target>)
#                         links both PRIVATE into <target> and keeps every Arrow
#                         symbol out of <target>'s exports
#
# Arrow is private to the library that links it: data crosses the library
# boundary only through the Arrow C Data Interface (include/vallis/chem/io/
# detail/arrow_abi.h), so the process may hold any other Arrow (pyarrow's) at
# the same time.
#
# The install prefix is VALLIS_ARROW_PREFIX (default <build>/_deps/arrow-install).
# A build leaves vallis-arrow-options.txt there, which lists the release, the
# options and the compilers it was built with. When a prefix holds this Arrow
# version and that file matches what this configure would build, for example in a
# prefix restored from a CI cache, it is used as is and no Arrow build step is
# added. Any other prefix is rebuilt, and the configure output says why.
#
# Include this file from any project, at file scope: it enables C, which Arrow
# needs. It locates nothing relative to the including project.

include_guard(GLOBAL)

include(ExternalProject)
# Without this a project that enables only CXX would leave the C compiler to
# Arrow, and the options file could not say which one built its C dependencies.
enable_language(C)
find_package(Threads REQUIRED)

# Chosen 2026-12-18: the newest Apache Arrow release tag.
set(VALLIS_ARROW_TAG "apache-arrow-26.0.1")
set(VALLIS_ARROW_SHA256 "1fee09a4b032cd814ad8ce27365499a42d4fd78ab64870045453b3dd0343e64a")

string(REGEX REPLACE "^apache-arrow-" "" VALLIS_ARROW_VERSION "${VALLIS_ARROW_TAG}")

set(VALLIS_ARROW_PREFIX "${CMAKE_BINARY_DIR}/_deps/arrow-install" CACHE PATH
    "Install prefix of the private static Arrow build")

set(_vallis_arrow_include_dir "${VALLIS_ARROW_PREFIX}/include")
# With an MSVC toolchain Arrow names its static libraries arrow_static.lib and
# parquet_static.lib (BuildUtils.cmake), so they cannot clash with a shared
# build's import libraries. The merged arrow_bundled_dependencies keeps its name.
if(MSVC)
    set(_vallis_arrow_static_suffix "_static")
else()
    set(_vallis_arrow_static_suffix "")
endif()
set(_vallis_arrow_lib "${VALLIS_ARROW_PREFIX}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}arrow${_vallis_arrow_static_suffix}${CMAKE_STATIC_LIBRARY_SUFFIX}")
set(_vallis_parquet_lib "${VALLIS_ARROW_PREFIX}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}parquet${_vallis_arrow_static_suffix}${CMAKE_STATIC_LIBRARY_SUFFIX}")
set(_vallis_arrow_bundled_lib "${VALLIS_ARROW_PREFIX}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}arrow_bundled_dependencies${CMAKE_STATIC_LIBRARY_SUFFIX}")

# Arrow's own options. Its headers need C++20, which it sets itself.
set(_vallis_arrow_cmake_args
    -DCMAKE_BUILD_TYPE=Release
    -DCMAKE_INSTALL_LIBDIR=lib
    -DARROW_IPC=ON
    -DARROW_PARQUET=ON
    -DARROW_COMPUTE=OFF
    -DARROW_ACERO=OFF
    -DARROW_DATASET=OFF
    -DARROW_JSON=OFF
    -DARROW_CSV=OFF
    -DARROW_FLIGHT=OFF
    -DARROW_GANDIVA=OFF
    -DARROW_S3=OFF
    -DARROW_GCS=OFF
    -DARROW_HDFS=OFF
    -DARROW_JEMALLOC=OFF
    -DARROW_MIMALLOC=ON
    -DARROW_SIMD_LEVEL=NONE
    -DARROW_RUNTIME_SIMD_LEVEL=MAX
    -DARROW_WITH_ZSTD=ON
    -DARROW_WITH_LZ4=ON
    -DARROW_WITH_SNAPPY=ON
    -DARROW_WITH_ZLIB=ON
    -DARROW_DEPENDENCY_SOURCE=BUNDLED
    -DARROW_BUILD_STATIC=ON
    -DARROW_BUILD_SHARED=OFF
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON
    -DCMAKE_C_VISIBILITY_PRESET=hidden
    -DCMAKE_CXX_VISIBILITY_PRESET=hidden
    -DCMAKE_VISIBILITY_INLINES_HIDDEN=ON
    -DARROW_BUILD_TESTS=OFF
    -DARROW_BUILD_BENCHMARKS=OFF
    -DARROW_BUILD_EXAMPLES=OFF
    -DARROW_BUILD_UTILITIES=OFF
    -DARROW_TESTING=OFF
    -DPARQUET_BUILD_EXECUTABLES=OFF
    -DPARQUET_BUILD_EXAMPLES=OFF
    -DPARQUET_REQUIRE_ENCRYPTION=OFF
)
if(APPLE)
    list(APPEND _vallis_arrow_cmake_args
         -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET})
endif()

# What the options file records: the options above, and the parts of the setup
# that change the libraries without being one of them. No directory appears in it,
# because build trees that share a prefix would then reject each other's build;
# the compilers are named by id and version instead of by path. CMake detects the
# version once per build tree: after a compiler is upgraded in place, an older tree
# and a new one that share a prefix reject each other's build until the older one
# is configured with cmake --fresh.
set(_vallis_arrow_options ${_vallis_arrow_cmake_args})
list(TRANSFORM _vallis_arrow_options REPLACE "^-D" "")
list(APPEND _vallis_arrow_options
    "ARROW_TAG=${VALLIS_ARROW_TAG}"
    "CMAKE_SYSTEM_NAME=${CMAKE_SYSTEM_NAME}"
    "CMAKE_SYSTEM_PROCESSOR=${CMAKE_SYSTEM_PROCESSOR}"
    "CMAKE_C_COMPILER_ID=${CMAKE_C_COMPILER_ID}"
    "CMAKE_C_COMPILER_VERSION=${CMAKE_C_COMPILER_VERSION}"
    "CMAKE_CXX_COMPILER_ID=${CMAKE_CXX_COMPILER_ID}"
    "CMAKE_CXX_COMPILER_VERSION=${CMAKE_CXX_COMPILER_VERSION}"
)
if(APPLE)
    # Joined with commas, so a universal2 build's two stay one entry.
    list(JOIN CMAKE_OSX_ARCHITECTURES "," _vallis_arrow_archs)
    list(APPEND _vallis_arrow_options "CMAKE_OSX_ARCHITECTURES=${_vallis_arrow_archs}")
endif()

# Arrow builds Boost.Locale for Thrift. CMake 4.5 rejects Boost.Locale's
# source_group(TREE) call, which names a header outside the tree root
# (CMake 4.4 accepted it). source_group only sorts files into IDE folders,
# so it becomes a no-op from Boost.Locale's project() on. The libraries are the
# same either way, so the options file does not mention it.
if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.5)
    set(_vallis_arrow_locale_hook "${CMAKE_BINARY_DIR}/_deps/arrow/boost_locale_hook.cmake")
else()
    set(_vallis_arrow_locale_hook "")
endif()
list(SORT _vallis_arrow_options)

# Decide whether the prefix can be used as is. Arrow writes its version into
# ArrowConfigVersion.cmake, which tells a build of this release from one left by
# an older pin.
set(_vallis_arrow_options_file "${VALLIS_ARROW_PREFIX}/vallis-arrow-options.txt")
set(_vallis_arrow_version_file "${VALLIS_ARROW_PREFIX}/lib/cmake/Arrow/ArrowConfigVersion.cmake")
set(_vallis_arrow_version_line "")
if(EXISTS "${_vallis_arrow_version_file}" AND EXISTS "${_vallis_arrow_lib}"
   AND EXISTS "${_vallis_parquet_lib}" AND EXISTS "${_vallis_arrow_bundled_lib}")
    file(STRINGS "${_vallis_arrow_version_file}" _vallis_arrow_version_line
         REGEX "set\\(PACKAGE_VERSION \"${VALLIS_ARROW_VERSION}\"\\)")
endif()

set(_vallis_arrow_rebuild_reason "")
if(NOT _vallis_arrow_version_line)
    set(_vallis_arrow_rebuild_reason "it holds no complete build of this version")
elseif(NOT EXISTS "${_vallis_arrow_options_file}")
    set(_vallis_arrow_rebuild_reason
        "the build there has no vallis-arrow-options.txt to say how it was built")
else()
    file(STRINGS "${_vallis_arrow_options_file}" _vallis_arrow_found_options)
    set(_vallis_arrow_only_found "")
    foreach(_vallis_arrow_option IN LISTS _vallis_arrow_found_options)
        if(NOT _vallis_arrow_option IN_LIST _vallis_arrow_options)
            list(APPEND _vallis_arrow_only_found "${_vallis_arrow_option}")
        endif()
    endforeach()
    set(_vallis_arrow_only_wanted "")
    foreach(_vallis_arrow_option IN LISTS _vallis_arrow_options)
        if(NOT _vallis_arrow_option IN_LIST _vallis_arrow_found_options)
            list(APPEND _vallis_arrow_only_wanted "${_vallis_arrow_option}")
        endif()
    endforeach()
    if(_vallis_arrow_only_found OR _vallis_arrow_only_wanted)
        list(JOIN _vallis_arrow_only_found " " _vallis_arrow_only_found)
        list(JOIN _vallis_arrow_only_wanted " " _vallis_arrow_only_wanted)
        set(_vallis_arrow_rebuild_reason
            "the options differ: the build there has [${_vallis_arrow_only_found}], this one needs [${_vallis_arrow_only_wanted}]")
    endif()
endif()

if(NOT _vallis_arrow_rebuild_reason)
    message(STATUS "Arrow ${VALLIS_ARROW_VERSION}: using the build in ${VALLIS_ARROW_PREFIX}")
else()
    message(STATUS "Arrow ${VALLIS_ARROW_VERSION}: building into ${VALLIS_ARROW_PREFIX}: ${_vallis_arrow_rebuild_reason}")

    list(APPEND _vallis_arrow_cmake_args
        -DCMAKE_INSTALL_PREFIX=${VALLIS_ARROW_PREFIX}
        -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
    )
    if(_vallis_arrow_locale_hook)
        file(WRITE "${_vallis_arrow_locale_hook}" "function(source_group)\nendfunction()\n")
        list(APPEND _vallis_arrow_cmake_args
             -DCMAKE_PROJECT_boost_locale_INCLUDE=${_vallis_arrow_locale_hook})
    endif()
    if(APPLE AND CMAKE_OSX_ARCHITECTURES)
        # A universal2 build passes "x86_64;arm64"; protect the semicolon.
        string(REPLACE ";" "$<SEMICOLON>" _vallis_arrow_archs "${CMAKE_OSX_ARCHITECTURES}")
        list(APPEND _vallis_arrow_cmake_args -DCMAKE_OSX_ARCHITECTURES=${_vallis_arrow_archs})
    endif()

    # Written only when the list changes, because the rebuild below depends on it.
    set(_vallis_arrow_new_options_file "${CMAKE_BINARY_DIR}/_deps/arrow/vallis-arrow-options.txt")
    list(JOIN _vallis_arrow_options "\n" _vallis_arrow_options_text)
    file(CONFIGURE OUTPUT "${_vallis_arrow_new_options_file}"
         CONTENT "${_vallis_arrow_options_text}\n" @ONLY)

    ExternalProject_Add(vallis_arrow_ep
        URL "https://github.com/apache/arrow/archive/refs/tags/${VALLIS_ARROW_TAG}.tar.gz"
        URL_HASH "SHA256=${VALLIS_ARROW_SHA256}"
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
        PREFIX "${CMAKE_BINARY_DIR}/_deps/arrow"
        SOURCE_SUBDIR cpp
        INSTALL_DIR "${VALLIS_ARROW_PREFIX}"
        CMAKE_GENERATOR "${CMAKE_GENERATOR}"
        CMAKE_ARGS ${_vallis_arrow_cmake_args}
        BUILD_BYPRODUCTS "${_vallis_arrow_lib}" "${_vallis_parquet_lib}" "${_vallis_arrow_bundled_lib}"
        LOG_CONFIGURE TRUE
        LOG_BUILD TRUE
        LOG_INSTALL TRUE
        LOG_OUTPUT_ON_FAILURE TRUE
    )

    # A rebuild starts by removing the prefix's options file, so an interrupted one
    # is never reused, and Arrow's build tree, whose objects would survive a change
    # of compiler version. It ends by recording the options. The options file goes
    # again before the install, because another build tree that shares the prefix may
    # have finished its own build there since this one started.
    ExternalProject_Add_Step(vallis_arrow_ep discard_previous
        COMMAND ${CMAKE_COMMAND} -E rm -f "${_vallis_arrow_options_file}"
        COMMAND ${CMAKE_COMMAND} -E rm -rf <BINARY_DIR>
        COMMAND ${CMAKE_COMMAND} -E make_directory <BINARY_DIR>
        DEPENDEES patch
        DEPENDERS configure
        DEPENDS "${_vallis_arrow_new_options_file}"
    )
    ExternalProject_Add_Step(vallis_arrow_ep discard_options
        COMMAND ${CMAKE_COMMAND} -E rm -f "${_vallis_arrow_options_file}"
        DEPENDEES build
        DEPENDERS install
    )
    ExternalProject_Add_Step(vallis_arrow_ep record_options
        COMMAND ${CMAKE_COMMAND} -E copy
            "${_vallis_arrow_new_options_file}" "${_vallis_arrow_options_file}"
        DEPENDEES install
    )

    # ExternalProject skips every step whose stamp is in this build tree, also when
    # the prefix has changed since. Dropping the first step's stamp reruns it and
    # all that follow. A rebuild that was interrupted has neither an options file
    # nor an install stamp; it keeps its stamps and resumes. Multi-config
    # generators keep the stamps in a directory per configuration.
    ExternalProject_Get_Property(vallis_arrow_ep STAMP_DIR)
    file(GLOB _vallis_arrow_stale_stamps
         "${STAMP_DIR}/vallis_arrow_ep-install"
         "${STAMP_DIR}/*/vallis_arrow_ep-install")
    if(_vallis_arrow_stale_stamps OR EXISTS "${_vallis_arrow_options_file}")
        file(GLOB _vallis_arrow_discard_stamps
             "${STAMP_DIR}/vallis_arrow_ep-discard_previous"
             "${STAMP_DIR}/*/vallis_arrow_ep-discard_previous")
        list(APPEND _vallis_arrow_stale_stamps ${_vallis_arrow_discard_stamps})
        # Before CMake 3.30, file(REMOVE) without a file is an error. There is none
        # when this build tree has never built Arrow.
        if(_vallis_arrow_stale_stamps)
            file(REMOVE ${_vallis_arrow_stale_stamps})
        endif()
    endif()
endif()

# Imported targets refuse include directories that do not exist yet.
file(MAKE_DIRECTORY "${_vallis_arrow_include_dir}")

add_library(VallisArrow::bundled STATIC IMPORTED GLOBAL)
set_target_properties(VallisArrow::bundled PROPERTIES
    IMPORTED_LOCATION "${_vallis_arrow_bundled_lib}"
    INTERFACE_LINK_LIBRARIES "Threads::Threads;${CMAKE_DL_LIBS}"
)

# Arrow's export macros mark classes with explicit default visibility, which
# -fvisibility=hidden does not override, so a consumer's own instantiations of
# Arrow templates would be exported. Defining the macros empty, as Arrow's
# Windows static build does, lets the consumer's hidden visibility apply.
add_library(VallisArrow::arrow STATIC IMPORTED GLOBAL)
set_target_properties(VallisArrow::arrow PROPERTIES
    IMPORTED_LOCATION "${_vallis_arrow_lib}"
    INTERFACE_INCLUDE_DIRECTORIES "${_vallis_arrow_include_dir}"
    INTERFACE_COMPILE_DEFINITIONS "ARROW_STATIC;ARROW_EXPORT=;ARROW_COMPUTE_EXPORT="
    # Arrow's public headers use C++20.
    INTERFACE_COMPILE_FEATURES "cxx_std_20"
    INTERFACE_LINK_LIBRARIES "VallisArrow::bundled"
)

add_library(VallisArrow::parquet STATIC IMPORTED GLOBAL)
set_target_properties(VallisArrow::parquet PROPERTIES
    IMPORTED_LOCATION "${_vallis_parquet_lib}"
    INTERFACE_COMPILE_DEFINITIONS "PARQUET_STATIC;PARQUET_EXPORT="
    INTERFACE_LINK_LIBRARIES "VallisArrow::arrow;VallisArrow::bundled"
)

if(TARGET vallis_arrow_ep)
    foreach(_vallis_arrow_target IN ITEMS VallisArrow::bundled VallisArrow::arrow VallisArrow::parquet)
        add_dependencies(${_vallis_arrow_target} vallis_arrow_ep)
    endforeach()
endif()

# Link Arrow and Parquet PRIVATE into <target> and keep the archives' symbols
# out of its exports.
#
# This covers symbols defined in the Arrow archives. Arrow code instantiated in
# <target>'s own sources (templates and inline functions from Arrow headers)
# follows those sources' visibility, so sources that include Arrow headers must
# compile with -fvisibility=hidden (CXX_VISIBILITY_PRESET hidden and
# VISIBILITY_INLINES_HIDDEN ON, on the target or on an OBJECT library holding
# just those sources).
function(vallis_link_arrow_private target)
    target_link_libraries(${target} PRIVATE VallisArrow::parquet VallisArrow::arrow)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        # ELF exports every default-visibility symbol of a linked archive
        # member; this demotes all of them to local.
        target_link_options(${target} PRIVATE "LINKER:--exclude-libs,ALL")
    elseif(APPLE)
        # Arrow marks its API, and lz4 and zstd mark theirs, with explicit
        # default visibility, which the hidden presets do not override, so ld64
        # would export them. -load_hidden is ld64's --exclude-libs. Link
        # options precede the libraries on the command line, so every archive
        # member is resolved, as hidden, from these entries; the plain archive
        # entries that follow have nothing left to supply.
        foreach(_vallis_arrow_imported IN ITEMS VallisArrow::parquet VallisArrow::arrow VallisArrow::bundled)
            target_link_options(${target} PRIVATE
                "LINKER:-load_hidden,$<TARGET_FILE:${_vallis_arrow_imported}>")
        endforeach()
    endif()
endfunction()
