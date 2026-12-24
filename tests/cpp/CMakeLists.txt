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
add_subdirectory(grid)
add_subdirectory(desalt)
add_subdirectory(geometry)
add_subdirectory(hierarchy)

# libvallis_chem links a private static Arrow; none of its symbols, nor those
# of Arrow's bundled dependencies, may be exported, or they would clash with
# another Arrow (pyarrow's) in the same process. The script reads exports with
# nm, which a Windows toolchain does not provide.
if(NOT WIN32)
    add_test(NAME vallis_chem_exports_no_arrow
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/check_exported_symbols.py
            $<TARGET_FILE:vallis_chem>)
endif()
