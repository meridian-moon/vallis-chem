# Removes staged SDK files and directories whose source no longer exists,
# because copy_directory_if_different and copy_if_different only add and
# update. Directories count too, so a renamed module leaves no empty header
# directory behind.
#
# Usage: cmake -DSOURCE_DIR=<include> -DSTAGED_DIR=<_sdk/include> -P VallisChemPruneSdk.cmake
#
# Run it after the copy: it also removes the withheld headers below, which the
# copy stages along with the rest of include/.

if(NOT EXISTS "${STAGED_DIR}")
    return()
endif()

# oefp's Arrow API declares arrow:: types, and the SDK ships no Arrow headers,
# so these headers stay out of it until that API is removed.
set(_withheld_entries
    vallis/chem/descriptor/arrow.h
    vallis/chem/descriptor/atom_arrow.h
)
foreach(_entry IN LISTS _withheld_entries)
    file(REMOVE "${STAGED_DIR}/${_entry}")
endforeach()

file(GLOB_RECURSE _staged_entries RELATIVE "${STAGED_DIR}" LIST_DIRECTORIES true
    "${STAGED_DIR}/*")
foreach(_entry IN LISTS _staged_entries)
    # REMOVE_RECURSE ignores an entry already removed with its parent.
    if(NOT EXISTS "${SOURCE_DIR}/${_entry}")
        file(REMOVE_RECURSE "${STAGED_DIR}/${_entry}")
    endif()
endforeach()
