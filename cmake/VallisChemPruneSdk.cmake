# Removes staged SDK files and directories whose source no longer exists,
# because copy_directory_if_different and copy_if_different only add and
# update. Directories count too, so a renamed module leaves no empty header
# directory behind.
#
# Usage: cmake -DSOURCE_DIR=<include> -DSTAGED_DIR=<_sdk/include> -P VallisChemPruneSdk.cmake

if(NOT EXISTS "${STAGED_DIR}")
    return()
endif()

file(GLOB_RECURSE _staged_entries RELATIVE "${STAGED_DIR}" LIST_DIRECTORIES true
    "${STAGED_DIR}/*")
foreach(_entry IN LISTS _staged_entries)
    # REMOVE_RECURSE ignores an entry already removed with its parent.
    if(NOT EXISTS "${SOURCE_DIR}/${_entry}")
        file(REMOVE_RECURSE "${STAGED_DIR}/${_entry}")
    endif()
endforeach()
