# The parity benchmark compares fingerprint distances with oecluster's, so it
# needs an oecluster source tree. Without one the io benchmarks still build.
if(NOT VALLIS_CHEM_OECLUSTER_SOURCE_DIR)
    message(STATUS "Set VALLIS_CHEM_OECLUSTER_SOURCE_DIR to build the fingerprint parity benchmark")
    return()
endif()

set(OECLUSTER_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(OECLUSTER_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
set(OECLUSTER_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
add_subdirectory("${VALLIS_CHEM_OECLUSTER_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/_deps/oecluster")

add_executable(vallis_chem_fingerprint_bench_cluster
    benchmark_cluster_fingerprint.cpp
)

target_link_libraries(vallis_chem_fingerprint_bench_cluster
    PRIVATE
        vallis_chem
        oecluster
)
