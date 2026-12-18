# Standalone probe: a shared library holding a private static Arrow.
#
# Build from the repository root:
#   cmake -S tests/arrow_probe -B build/arrow-probe -G Ninja -DCMAKE_BUILD_TYPE=Release
#   cmake --build build/arrow-probe
# then run tests/arrow_probe/test_probe.py. Needs no OpenEye toolkit.

cmake_minimum_required(VERSION 3.26)

project(vallis_arrow_probe LANGUAGES C CXX)

if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum macOS version")
endif()

set(VALLIS_REPO_ROOT "${CMAKE_CURRENT_LIST_DIR}/../..")
include("${VALLIS_REPO_ROOT}/cmake/VallisArrow.cmake")

add_library(vallis_arrow_probe SHARED probe.cpp)
# Everything except the two functions marked for export stays internal.
set_target_properties(vallis_arrow_probe PROPERTIES
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)
target_include_directories(vallis_arrow_probe PRIVATE "${VALLIS_REPO_ROOT}/include")
vallis_link_arrow_private(vallis_arrow_probe)
