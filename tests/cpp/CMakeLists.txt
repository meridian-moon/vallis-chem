include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.18.0
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(googletest)

include(GoogleTest)

add_subdirectory(io)
add_subdirectory(health)
add_subdirectory(select)
add_subdirectory(annotation)
add_subdirectory(sequence)
add_subdirectory(fingerprint)
add_subdirectory(descriptor)
add_subdirectory(similarity)
add_subdirectory(distance)
add_subdirectory(cluster)
add_subdirectory(grid)
add_subdirectory(desalt)
add_subdirectory(geometry)
add_subdirectory(hierarchy)
add_subdirectory(mmpa)
add_subdirectory(mmpa_store)

# libvallis_chem links private static copies of Arrow and maeparser (with
# Boost headers); none of their symbols, nor those of Arrow's bundled
# dependencies, may be exported, or they would clash with other copies (such
# as pyarrow's) in the same process. The test name predates maeparser and is
# kept so test IDs stay stable. The script reads exports with nm, which a
# Windows toolchain does not provide.
if(NOT WIN32)
    add_test(NAME vallis_chem_exports_no_arrow
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/check_exported_symbols.py
            $<TARGET_FILE:vallis_chem>)
endif()
