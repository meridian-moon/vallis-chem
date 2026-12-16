# Removes staged SDK headers whose source no longer exists, because
# copy_directory_if_different only adds and updates files.
#
# Usage: cmake -DSOURCE_DIR=<include> -DSTAGED_DIR=<_sdk/include> -P VallisChemPruneSdk.cmake

if(NOT EXISTS "${STAGED_DIR}")
    return()
endif()

file(GLOB_RECURSE _staged_files RELATIVE "${STAGED_DIR}" "${STAGED_DIR}/*")
foreach(_file IN LISTS _staged_files)
    if(NOT EXISTS "${SOURCE_DIR}/${_file}")
        file(REMOVE "${STAGED_DIR}/${_file}")
    endif()
endforeach()
