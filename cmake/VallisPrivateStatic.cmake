# Shared pieces of the private static third-party builds (VallisArrow.cmake,
# VallisDuckDB.cmake). Defines:
#
#   vallis_private_static_toolchain_args(<list_var>)
#                         appends to <list_var> the ExternalProject CMake
#                         arguments that build a dependency with the including
#                         project's C compiler and macOS deployment target and
#                         architectures
#   vallis_link_static_private(<target> LINK <lib>... HIDE <imported>...)
#                         links the LINK libraries PRIVATE into <target> and
#                         keeps every symbol of the HIDE archives out of
#                         <target>'s exports
#
# Include this file from any project; it locates nothing relative to the
# including project.

include_guard(GLOBAL)

function(vallis_private_static_toolchain_args list_var)
    set(_args ${${list_var}})
    # The including project may enable only CXX; the dependency then finds its
    # own C compiler.
    if(CMAKE_C_COMPILER)
        list(APPEND _args -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER})
    endif()
    if(APPLE)
        list(APPEND _args -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET})
        if(CMAKE_OSX_ARCHITECTURES)
            # A universal2 build passes "x86_64;arm64"; protect the semicolon.
            string(REPLACE ";" "$<SEMICOLON>" _archs "${CMAKE_OSX_ARCHITECTURES}")
            list(APPEND _args -DCMAKE_OSX_ARCHITECTURES=${_archs})
        endif()
    endif()
    set(${list_var} ${_args} PARENT_SCOPE)
endfunction()

# HIDE names every imported static archive whose members can reach the link,
# including those that LINK pulls in only through INTERFACE_LINK_LIBRARIES.
#
# This covers symbols defined in the archives. Code instantiated in <target>'s
# own sources (templates and inline functions from the dependency's headers)
# follows those sources' visibility, so they must compile with
# -fvisibility=hidden (CXX_VISIBILITY_PRESET hidden and
# VISIBILITY_INLINES_HIDDEN ON).
function(vallis_link_static_private target)
    cmake_parse_arguments(PARSE_ARGV 1 _arg "" "" "LINK;HIDE")
    target_link_libraries(${target} PRIVATE ${_arg_LINK})
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        # ELF exports every default-visibility symbol of a linked archive
        # member; this demotes all of them to local.
        target_link_options(${target} PRIVATE "LINKER:--exclude-libs,ALL")
    elseif(APPLE)
        # Symbols the archives mark with explicit default visibility are not
        # covered by the hidden presets they were built with, so ld64 would
        # export them. -load_hidden is ld64's --exclude-libs. Link options
        # precede the libraries on the command line, so every archive member
        # is resolved, as hidden, from these entries; the plain archive entries
        # that follow have nothing left to supply.
        foreach(_imported IN LISTS _arg_HIDE)
            target_link_options(${target} PRIVATE "LINKER:-load_hidden,$<TARGET_FILE:${_imported}>")
        endforeach()
    endif()
endfunction()
