include(FetchContent)

FetchContent_Declare(
    benchmark
    GIT_REPOSITORY https://github.com/google/benchmark.git
    GIT_TAG v1.9.1
    GIT_SHALLOW TRUE
)
set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
set(BENCHMARK_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(benchmark)

# Data generation utility
add_executable(vallis_chem_molio_generate_bench_data cpp/generate_bench_data.cpp)
target_link_libraries(vallis_chem_molio_generate_bench_data PRIVATE vallis_chem)

# C++ benchmarks
add_executable(vallis_chem_molio_bench_read cpp/bench_read.cpp)
target_link_libraries(vallis_chem_molio_bench_read PRIVATE vallis_chem benchmark::benchmark_main)

add_executable(vallis_chem_molio_bench_pipeline cpp/bench_pipeline.cpp)
target_link_libraries(vallis_chem_molio_bench_pipeline PRIVATE vallis_chem benchmark::benchmark_main)

add_executable(vallis_chem_molio_bench_registry cpp/bench_registry.cpp)
target_link_libraries(vallis_chem_molio_bench_registry PRIVATE vallis_chem benchmark::benchmark_main)
