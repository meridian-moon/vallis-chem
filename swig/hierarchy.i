// swig/hierarchy.i
// SWIG interface file for the vallis.chem.hierarchy Python bindings
%module(package="vallis.chem") _hierarchy

// C++ methods are PascalCase; Python sees them as snake_case. Free functions
// keep their names.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/hierarchy.h"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
%}

%include "openeye_typemaps.i"

%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_optional.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::out_of_range (a residue index the table does not have) becomes
// IndexError and std::invalid_argument becomes ValueError; every other C++
// exception becomes RuntimeError. The generic handler comes last because the
// other two are also std::exceptions.
%exception {
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::out_of_range& e) {
        SWIG_exception(SWIG_IndexError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

// ============================================================================
// Version macros
// ============================================================================
// hierarchy shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Results by value
// ============================================================================
// Every vector comes back as a Python list and every object as a copy, so no
// Python object points into a table or a residue that may be collected first.
//
// The list typemaps name the functions and members they apply to: annotation.i
// %imports this file, and wraps std::vector<std::string> as a class. SWIG reads
// a vector member by value here, and by reference in an interface that has read
// std_vector.i, so the members have both forms.
%fragment("VallisHierarchyLists", "header", fragment="SWIG_From_char",
          fragment="SWIG_From_size_t", fragment="SWIG_From_std_string") %{
#include <cstddef>
#include <vector>

namespace {

template <typename T, typename Convert>
PyObject* vallis_hierarchy_list(const std::vector<T>& values, Convert convert) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(values.size()));
    if (list == nullptr) {
        return nullptr;
    }
    for (std::size_t i = 0; i < values.size(); ++i) {
        PyObject* item = convert(values[i]);
        if (item == nullptr) {
            Py_DECREF(list);
            return nullptr;
        }
        PyList_SetItem(list, static_cast<Py_ssize_t>(i), item);
    }
    return list;
}

}  // namespace
%}

%typemap(out, fragment="VallisHierarchyLists")
    std::vector<std::size_t> vallis::chem::hierarchy::ResidueTable::ResiduesInChain,
    std::vector<std::size_t> vallis::chem::hierarchy::ResidueTable::Find,
    std::vector<std::size_t> vallis::chem::hierarchy::ResidueTable::FindAtoms,
    std::vector<std::size_t> vallis::chem::hierarchy::Residue::atom_indices,
    std::vector<std::size_t> vallis::chem::hierarchy::Residue::alternate_residues {
    const std::vector<std::size_t>& indices = $1;
    $result = vallis_hierarchy_list(
        indices, [](std::size_t index) { return SWIG_From_size_t(index); });
    if ($result == nullptr) {
        SWIG_fail;
    }
}

%typemap(out, fragment="VallisHierarchyLists")
    std::vector<std::string> vallis::chem::hierarchy::ResidueTable::Chains {
    const std::vector<std::string>& chains = $1;
    $result = vallis_hierarchy_list(
        chains, [](const std::string& chain) { return SWIG_From_std_string(chain); });
    if ($result == nullptr) {
        SWIG_fail;
    }
}

%typemap(out, fragment="VallisHierarchyLists")
    const std::vector<std::size_t>& vallis::chem::hierarchy::Residue::atom_indices,
    const std::vector<std::size_t>& vallis::chem::hierarchy::Residue::alternate_residues {
    $result = vallis_hierarchy_list(
        *$1, [](std::size_t index) { return SWIG_From_size_t(index); });
    if ($result == nullptr) {
        SWIG_fail;
    }
}

%typemap(out, fragment="VallisHierarchyLists")
    std::vector<char> vallis::chem::hierarchy::Residue::alt_locs {
    const std::vector<char>& alt_locs = $1;
    $result = vallis_hierarchy_list(
        alt_locs, [](char alt_loc) { return SWIG_From_char(alt_loc); });
    if ($result == nullptr) {
        SWIG_fail;
    }
}

%typemap(out, fragment="VallisHierarchyLists")
    const std::vector<char>& vallis::chem::hierarchy::Residue::alt_locs {
    $result = vallis_hierarchy_list(
        *$1, [](char alt_loc) { return SWIG_From_char(alt_loc); });
    if ($result == nullptr) {
        SWIG_fail;
    }
}

%typemap(out, fragment="VallisHierarchyLists")
    const std::vector<vallis::chem::hierarchy::Residue>& vallis::chem::hierarchy::ResidueTable::Residues {
    $result = vallis_hierarchy_list(*$1, [](const vallis::chem::hierarchy::Residue& residue) {
        return SWIG_NewPointerObj(new vallis::chem::hierarchy::Residue(residue),
                                  $descriptor(vallis::chem::hierarchy::Residue*),
                                  SWIG_POINTER_OWN);
    });
    if ($result == nullptr) {
        SWIG_fail;
    }
}

%typemap(out) const vallis::chem::hierarchy::ResidueKey& {
    $result = SWIG_NewPointerObj(new vallis::chem::hierarchy::ResidueKey(*$1),
                                 $descriptor(vallis::chem::hierarchy::ResidueKey*),
                                 SWIG_POINTER_OWN);
}

%typemap(out) std::pair<int, int> vallis::chem::hierarchy::residue_order {
    const std::pair<int, int>& order = $1;
    $result = Py_BuildValue("(ii)", order.first, order.second);
}

VALLIS_OPTIONAL_VALUE(std::size_t)

// ============================================================================
// Wrapped API
// ============================================================================
// The hash specialization is for C++ containers; the ordering operator has no
// Python spelling SWIG can wrap.
%ignore std::hash;
%ignore vallis::chem::hierarchy::ResidueKey::operator<;

// A Residue is a record read from a table, so Python gets it read-only. The
// natural form returns the members through the copying typemaps above.
%nodefaultctor vallis::chem::hierarchy::Residue;
%immutable vallis::chem::hierarchy::Residue::key;
%immutable vallis::chem::hierarchy::Residue::atom_indices;
%immutable vallis::chem::hierarchy::Residue::alt_locs;
%immutable vallis::chem::hierarchy::Residue::alternate_residues;
%naturalvar vallis::chem::hierarchy::Residue::key;
%naturalvar vallis::chem::hierarchy::Residue::atom_indices;
%naturalvar vallis::chem::hierarchy::Residue::alt_locs;
%naturalvar vallis::chem::hierarchy::Residue::alternate_residues;

%include "vallis/chem/hierarchy/residue_key.h"
%include "vallis/chem/hierarchy/residue_table.h"
