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
# When that prefix already holds this Arrow version, for example restored from a
# CI cache, it is used as is and no Arrow build step is added.
#
# Include this file from any project; it locates nothing relative to the
# including project.

include_guard(GLOBAL)

include(ExternalProject)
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

# Arrow writes its version into ArrowConfigVersion.cmake, which tells a usable
# prefix from a stale one left by an older pin.
set(_vallis_arrow_prebuilt FALSE)
set(_vallis_arrow_version_file "${VALLIS_ARROW_PREFIX}/lib/cmake/Arrow/ArrowConfigVersion.cmake")
if(EXISTS "${_vallis_arrow_version_file}" AND EXISTS "${_vallis_arrow_lib}"
   AND EXISTS "${_vallis_parquet_lib}" AND EXISTS "${_vallis_arrow_bundled_lib}")
    file(STRINGS "${_vallis_arrow_version_file}" _vallis_arrow_version_line
         REGEX "set\\(PACKAGE_VERSION \"${VALLIS_ARROW_VERSION}\"\\)")
    if(_vallis_arrow_version_line)
        set(_vallis_arrow_prebuilt TRUE)
    endif()
endif()

if(_vallis_arrow_prebuilt)
    message(STATUS "Arrow ${VALLIS_ARROW_VERSION}: using the build in ${VALLIS_ARROW_PREFIX}")
else()
    message(STATUS "Arrow ${VALLIS_ARROW_VERSION}: building into ${VALLIS_ARROW_PREFIX}")

    # Arrow's own options. Its headers need C++20, which it sets itself.
    set(_vallis_arrow_cmake_args
        -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_INSTALL_PREFIX=${VALLIS_ARROW_PREFIX}
        -DCMAKE_INSTALL_LIBDIR=lib
        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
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
    # Arrow builds Boost.Locale for Thrift. CMake 4.5 rejects Boost.Locale's
    # source_group(TREE) call, which names a header outside the tree root
    # (CMake 4.4 accepted it). source_group only sorts files into IDE folders,
    # so it becomes a no-op from Boost.Locale's project() on.
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.5)
        set(_vallis_arrow_locale_hook "${CMAKE_BINARY_DIR}/_deps/arrow/boost_locale_hook.cmake")
        file(WRITE "${_vallis_arrow_locale_hook}" "function(source_group)\nendfunction()\n")
        list(APPEND _vallis_arrow_cmake_args
             -DCMAKE_PROJECT_boost_locale_INCLUDE=${_vallis_arrow_locale_hook})
    endif()
    # The including project may enable only CXX; Arrow then finds its own C
    # compiler.
    if(CMAKE_C_COMPILER)
        list(APPEND _vallis_arrow_cmake_args -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER})
    endif()
    if(APPLE)
        list(APPEND _vallis_arrow_cmake_args
             -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET})
        if(CMAKE_OSX_ARCHITECTURES)
            # A universal2 build passes "x86_64;arm64"; protect the semicolon.
            string(REPLACE ";" "$<SEMICOLON>" _vallis_arrow_archs "${CMAKE_OSX_ARCHITECTURES}")
            list(APPEND _vallis_arrow_cmake_args -DCMAKE_OSX_ARCHITECTURES=${_vallis_arrow_archs})
        endif()
    endif()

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
