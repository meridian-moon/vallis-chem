# Removes staged SDK files and directories whose source no longer exists, or
# that the SDK withholds, because copy_directory_if_different and
# copy_if_different only add and update. Directories count too, so a renamed
# module, or a directory whose headers are all withheld, leaves no empty header
# directory behind.
#
# Usage: cmake -DSOURCE_DIR=<include> -DSTAGED_DIR=<_sdk/include>
#              [-DWITHHELD_LIST=<file>] -P VallisChemPruneSdk.cmake
#
# WITHHELD_LIST names a file of paths relative to SOURCE_DIR, one per line,
# with # comments (sdk_withheld_headers.txt).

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

if(WITHHELD_LIST)
    file(STRINGS "${WITHHELD_LIST}" _withheld REGEX "^[^#]")
    foreach(_header IN LISTS _withheld)
        file(REMOVE "${STAGED_DIR}/${_header}")
        # Drop the directories this leaves empty, up to the staging root.
        cmake_path(GET _header PARENT_PATH _directory)
        while(_directory)
            file(GLOB _remaining "${STAGED_DIR}/${_directory}/*")
            if(_remaining)
                break()
            endif()
            file(REMOVE_RECURSE "${STAGED_DIR}/${_directory}")
            cmake_path(GET _directory PARENT_PATH _directory)
        endwhile()
    endforeach()
endif()
