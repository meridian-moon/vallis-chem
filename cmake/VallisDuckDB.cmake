# Private static DuckDB for vallis-chem's mmpa store.
#
# Builds DuckDB with ExternalProject at a pinned release and defines:
#
#   VallisDuckDB::duckdb  imported static libduckdb_static, which holds DuckDB's
#                         vendored libraries (fmt, re2, zstd, mbedtls and the
#                         rest); links the two archives below
#   VallisDuckDB::core_functions
#                         imported static libcore_functions_extension, the one
#                         extension built (median and the other functions the
#                         store's SQL needs)
#   VallisDuckDB::extension_loader
#                         imported static libduckdb_generated_extension_loader,
#                         which loads core_functions when a database opens
#   vallis_link_duckdb_private(<target>)
#                         links them PRIVATE into <target> and keeps every
#                         DuckDB symbol out of <target>'s exports
#
# DuckDB is private to the library that links it, so the process may hold any
# other DuckDB (the pip duckdb package's) at the same time.
#
# No other extension is built and autoloading and autoinstalling extensions
# default to off, so a function from a missing extension fails with DuckDB's
# error instead of a download.
#
# The install prefix is VALLIS_DUCKDB_PREFIX (default <build>/_deps/duckdb-install).
# When that prefix already holds this DuckDB version, for example restored from
# a CI cache, it is used as is and no DuckDB build step is added.
#
# Include this file from any project; it locates nothing relative to the
# including project.

include_guard(GLOBAL)

include(ExternalProject)
find_package(Threads REQUIRED)

# Chosen 2026-12-24: oemmpa 6.0.0's tested DuckDB.
set(VALLIS_DUCKDB_TAG "v1.5.4")
set(VALLIS_DUCKDB_SHA256 "99c36e4bf415f295e19ed67401adb72e075e63e6a0dc3a14312c986e29781fd0")
# The tag's commit. The source archive has no git metadata, and DuckDB's CMake
# would otherwise ask git for it, which inside this build tree reports the
# including project's commit.
set(VALLIS_DUCKDB_COMMIT "08e34c447b")

string(REGEX REPLACE "^v" "" VALLIS_DUCKDB_VERSION "${VALLIS_DUCKDB_TAG}")

set(VALLIS_DUCKDB_PREFIX "${CMAKE_BINARY_DIR}/_deps/duckdb-install" CACHE PATH
    "Install prefix of the private static DuckDB build")

set(_vallis_duckdb_include_dir "${VALLIS_DUCKDB_PREFIX}/include")
set(_vallis_duckdb_archives duckdb_static core_functions_extension
    duckdb_generated_extension_loader)
foreach(_vallis_duckdb_archive IN LISTS _vallis_duckdb_archives)
    set(_vallis_duckdb_${_vallis_duckdb_archive}_lib
        "${VALLIS_DUCKDB_PREFIX}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}${_vallis_duckdb_archive}${CMAKE_STATIC_LIBRARY_SUFFIX}")
endforeach()

# DuckDB writes its version, with the tag's "v", into DuckDBConfigVersion.cmake,
# which tells a usable prefix from a stale one left by an older pin. The install
# step below copies it last, so it also marks a complete install.
set(_vallis_duckdb_prebuilt FALSE)
set(_vallis_duckdb_version_file "${VALLIS_DUCKDB_PREFIX}/lib/cmake/DuckDB/DuckDBConfigVersion.cmake")
if(EXISTS "${_vallis_duckdb_version_file}"
   AND EXISTS "${_vallis_duckdb_include_dir}/duckdb.hpp"
   AND EXISTS "${_vallis_duckdb_duckdb_static_lib}"
   AND EXISTS "${_vallis_duckdb_core_functions_extension_lib}"
   AND EXISTS "${_vallis_duckdb_duckdb_generated_extension_loader_lib}")
    file(STRINGS "${_vallis_duckdb_version_file}" _vallis_duckdb_version_line
         REGEX "set\\(PACKAGE_VERSION \"${VALLIS_DUCKDB_TAG}\"\\)")
    if(_vallis_duckdb_version_line)
        set(_vallis_duckdb_prebuilt TRUE)
    endif()
endif()

if(_vallis_duckdb_prebuilt)
    message(STATUS "DuckDB ${VALLIS_DUCKDB_VERSION}: using the build in ${VALLIS_DUCKDB_PREFIX}")
else()
    message(STATUS "DuckDB ${VALLIS_DUCKDB_VERSION}: building into ${VALLIS_DUCKDB_PREFIX}")

    set(_vallis_duckdb_build_dir "${CMAKE_BINARY_DIR}/_deps/duckdb/src/vallis_duckdb_ep-build")
    # The archives land here whatever the generator, so the install step can
    # name them; a multi-config generator would otherwise add a Release/.
    set(_vallis_duckdb_archive_dir "${_vallis_duckdb_build_dir}/vallis-archives")

    # DuckDB's own options. Its headers need C++11, which it sets itself.
    set(_vallis_duckdb_cmake_args
        -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_INSTALL_PREFIX=${VALLIS_DUCKDB_PREFIX}
        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
        -DOVERRIDE_GIT_DESCRIBE=${VALLIS_DUCKDB_TAG}-0-g${VALLIS_DUCKDB_COMMIT}
        -DBUILD_SHELL=OFF
        -DBUILD_UNITTESTS=OFF
        -DBUILD_BENCHMARKS=OFF
        # core_functions supplies median, which the store's SQL calls.
        # DuckDB's base configuration adds parquet to every build; skipping
        # it leaves core_functions the only extension.
        -DBUILD_EXTENSIONS=core_functions
        -DSKIP_EXTENSIONS=parquet
        # Left OFF, core_functions is linked in and loaded when a database
        # opens.
        -DDISABLE_BUILTIN_EXTENSIONS=OFF
        -DENABLE_EXTENSION_AUTOLOADING=OFF
        -DENABLE_EXTENSION_AUTOINSTALL=OFF
        # DuckDB's default, as in its release builds: jemalloc is the allocator
        # on 64-bit Linux and is not built elsewhere. It is compiled into
        # libduckdb_static with its symbols renamed (duckdb_je_).
        -DENABLE_JEMALLOC=ON
        -DENABLE_SANITIZER=OFF
        -DENABLE_UBSAN=OFF
        # Off, the Windows objects carry no __declspec(dllexport) (with
        # DUCKDB_STATIC_BUILD below), so a DLL that links them exports nothing
        # of DuckDB's.
        -DEXPORT_DLL_SYMBOLS=OFF
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON
        -DCMAKE_C_VISIBILITY_PRESET=hidden
        -DCMAKE_CXX_VISIBILITY_PRESET=hidden
        -DCMAKE_VISIBILITY_INLINES_HIDDEN=ON
        -DCMAKE_ARCHIVE_OUTPUT_DIRECTORY=${_vallis_duckdb_archive_dir}
        -DCMAKE_ARCHIVE_OUTPUT_DIRECTORY_RELEASE=${_vallis_duckdb_archive_dir}
    )
    # DuckDB's winapi.hpp marks its API dllexport or dllimport unless
    # DUCKDB_STATIC_BUILD is defined; consumers define it too
    # (VallisDuckDB::duckdb below). DuckDB sets CMAKE_MSVC_RUNTIME_LIBRARY to
    # the static runtime after project(), which a cache entry cannot override,
    # so the patch step switches it to the DLL runtime that vallis-chem's
    # libraries use; mixing the two fails to link (LNK2038).
    if(MSVC)
        set(_vallis_duckdb_msvc_hook "${CMAKE_BINARY_DIR}/_deps/duckdb/static_build_hook.cmake")
        file(WRITE "${_vallis_duckdb_msvc_hook}" "add_compile_definitions(DUCKDB_STATIC_BUILD)\n")
        list(APPEND _vallis_duckdb_cmake_args
             -DCMAKE_PROJECT_DuckDB_INCLUDE=${_vallis_duckdb_msvc_hook})
        set(_vallis_duckdb_runtime_patch "${CMAKE_BINARY_DIR}/_deps/duckdb/msvc_runtime_patch.cmake")
        file(WRITE "${_vallis_duckdb_runtime_patch}" [=[
file(READ "${SOURCE_DIR}/CMakeLists.txt" _contents)
set(_static [[set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")]])
set(_dll [[set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")]])
string(FIND "${_contents}" "${_dll}" _patched)
if(_patched EQUAL -1)
    string(FIND "${_contents}" "${_static}" _found)
    if(_found EQUAL -1)
        message(FATAL_ERROR "DuckDB's CMAKE_MSVC_RUNTIME_LIBRARY line changed; update VallisDuckDB.cmake")
    endif()
    string(REPLACE "${_static}" "${_dll}" _contents "${_contents}")
    file(WRITE "${SOURCE_DIR}/CMakeLists.txt" "${_contents}")
endif()
]=])
        set(_vallis_duckdb_patch_command
            PATCH_COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=<SOURCE_DIR> -P ${_vallis_duckdb_runtime_patch})
    else()
        set(_vallis_duckdb_patch_command)
    endif()
    # The including project may enable only CXX; DuckDB then finds its own C
    # compiler.
    if(CMAKE_C_COMPILER)
        list(APPEND _vallis_duckdb_cmake_args -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER})
    endif()
    if(APPLE)
        list(APPEND _vallis_duckdb_cmake_args
             -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET})
        if(CMAKE_OSX_ARCHITECTURES)
            # A universal2 build passes "x86_64;arm64"; protect the semicolon.
            string(REPLACE ";" "$<SEMICOLON>" _vallis_duckdb_archs "${CMAKE_OSX_ARCHITECTURES}")
            list(APPEND _vallis_duckdb_cmake_args -DCMAKE_OSX_ARCHITECTURES=${_vallis_duckdb_archs})
        endif()
    endif()

    set(_vallis_duckdb_installed_libs)
    set(_vallis_duckdb_built_libs)
    foreach(_vallis_duckdb_archive IN LISTS _vallis_duckdb_archives)
        list(APPEND _vallis_duckdb_installed_libs "${_vallis_duckdb_${_vallis_duckdb_archive}_lib}")
        list(APPEND _vallis_duckdb_built_libs
             "${_vallis_duckdb_archive_dir}/${CMAKE_STATIC_LIBRARY_PREFIX}${_vallis_duckdb_archive}${CMAKE_STATIC_LIBRARY_SUFFIX}")
    endforeach()

    # Only the three archives are built: DuckDB's default targets add its
    # shared library, a loadable core_functions and a platform probe, none of
    # which is used here. DuckDB's install rules cover the shared library, so
    # the install step copies the headers and archives itself, and the version
    # file last. The job count is explicit because a logged step runs outside
    # make's job server, where a nested make falls back to one job.
    cmake_host_system_information(RESULT _vallis_duckdb_jobs QUERY NUMBER_OF_LOGICAL_CORES)
    ExternalProject_Add(vallis_duckdb_ep
        URL "https://github.com/duckdb/duckdb/archive/refs/tags/${VALLIS_DUCKDB_TAG}.tar.gz"
        URL_HASH "SHA256=${VALLIS_DUCKDB_SHA256}"
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
        PREFIX "${CMAKE_BINARY_DIR}/_deps/duckdb"
        BINARY_DIR "${_vallis_duckdb_build_dir}"
        INSTALL_DIR "${VALLIS_DUCKDB_PREFIX}"
        ${_vallis_duckdb_patch_command}
        CMAKE_GENERATOR "${CMAKE_GENERATOR}"
        CMAKE_ARGS ${_vallis_duckdb_cmake_args}
        BUILD_COMMAND ${CMAKE_COMMAND} --build <BINARY_DIR> --config Release
            --parallel ${_vallis_duckdb_jobs} --target ${_vallis_duckdb_archives}
        INSTALL_COMMAND
            ${CMAKE_COMMAND} -E make_directory <INSTALL_DIR>/lib/cmake/DuckDB
            COMMAND ${CMAKE_COMMAND} -E copy_directory <SOURCE_DIR>/src/include <INSTALL_DIR>/include
            COMMAND ${CMAKE_COMMAND} -E copy ${_vallis_duckdb_built_libs} <INSTALL_DIR>/lib
            COMMAND ${CMAKE_COMMAND} -E copy <BINARY_DIR>/DuckDBConfigVersion.cmake
                <INSTALL_DIR>/lib/cmake/DuckDB
        BUILD_BYPRODUCTS ${_vallis_duckdb_installed_libs}
        LOG_CONFIGURE TRUE
        LOG_BUILD TRUE
        LOG_INSTALL TRUE
        LOG_OUTPUT_ON_FAILURE TRUE
    )
endif()

# Imported targets refuse include directories that do not exist yet.
file(MAKE_DIRECTORY "${_vallis_duckdb_include_dir}")

if(WIN32)
    # DuckDB's system libraries on Windows (src/CMakeLists.txt).
    set(_vallis_duckdb_system_libs ws2_32 rstrtmgr bcrypt)
else()
    set(_vallis_duckdb_system_libs ${CMAKE_DL_LIBS})
endif()

# The archives depend on each other in a cycle: the core opens databases
# through the loader, the loader loads core_functions, and both call into the
# core. GNU ld reads each archive once, so there core_functions links the core
# again, and CMake repeats the cycle on the link line. ld64 and link.exe search
# every archive until nothing new resolves, and ld64 warns about the repeated
# archives, so elsewhere the cycle is left open.
if(APPLE OR WIN32)
    set(_vallis_duckdb_core_functions_deps "")
else()
    set(_vallis_duckdb_core_functions_deps "VallisDuckDB::duckdb")
endif()
add_library(VallisDuckDB::duckdb STATIC IMPORTED GLOBAL)
set_target_properties(VallisDuckDB::duckdb PROPERTIES
    IMPORTED_LOCATION "${_vallis_duckdb_duckdb_static_lib}"
    INTERFACE_INCLUDE_DIRECTORIES "${_vallis_duckdb_include_dir}"
    # Windows only: DuckDB's headers declare its API dllimport without it.
    INTERFACE_COMPILE_DEFINITIONS "DUCKDB_STATIC_BUILD"
    INTERFACE_LINK_LIBRARIES
        "VallisDuckDB::extension_loader;VallisDuckDB::core_functions;Threads::Threads;${_vallis_duckdb_system_libs}"
)

add_library(VallisDuckDB::core_functions STATIC IMPORTED GLOBAL)
set_target_properties(VallisDuckDB::core_functions PROPERTIES
    IMPORTED_LOCATION "${_vallis_duckdb_core_functions_extension_lib}"
    INTERFACE_LINK_LIBRARIES "${_vallis_duckdb_core_functions_deps}"
)

add_library(VallisDuckDB::extension_loader STATIC IMPORTED GLOBAL)
set_target_properties(VallisDuckDB::extension_loader PROPERTIES
    IMPORTED_LOCATION "${_vallis_duckdb_duckdb_generated_extension_loader_lib}"
    INTERFACE_LINK_LIBRARIES "VallisDuckDB::core_functions"
)

if(TARGET vallis_duckdb_ep)
    foreach(_vallis_duckdb_target IN ITEMS VallisDuckDB::duckdb VallisDuckDB::core_functions
                                           VallisDuckDB::extension_loader)
        add_dependencies(${_vallis_duckdb_target} vallis_duckdb_ep)
    endforeach()
endif()

# Link DuckDB PRIVATE into <target> and keep the archives' symbols out of its
# exports.
#
# This covers symbols defined in the DuckDB archives. DuckDB code instantiated
# in <target>'s own sources (templates and inline functions from DuckDB
# headers) follows those sources' visibility, so <target> must compile with
# -fvisibility=hidden (CXX_VISIBILITY_PRESET hidden and
# VISIBILITY_INLINES_HIDDEN ON) and export its API explicitly. On Windows
# nothing needs hiding: the archives carry no dllexport.
function(vallis_link_duckdb_private target)
    target_link_libraries(${target} PRIVATE VallisDuckDB::duckdb)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        # ELF exports every default-visibility symbol of a linked archive
        # member; this demotes all of them to local.
        target_link_options(${target} PRIVATE "LINKER:--exclude-libs,ALL")
    elseif(APPLE)
        # DuckDB's extension entry points and its vendored zstd and yyjson
        # carry explicit default visibility, which the hidden presets do not
        # override, so ld64 would export them (over 200 symbols in a probe
        # library). -load_hidden is ld64's --exclude-libs. Link options
        # precede the libraries on the command line, so every archive member
        # is resolved, as hidden, from these entries; the plain archive
        # entries that follow have nothing left to supply.
        foreach(_vallis_duckdb_imported IN ITEMS VallisDuckDB::duckdb VallisDuckDB::core_functions
                                                 VallisDuckDB::extension_loader)
            target_link_options(${target} PRIVATE
                "LINKER:-load_hidden,$<TARGET_FILE:${_vallis_duckdb_imported}>")
        endforeach()
    endif()
endfunction()
