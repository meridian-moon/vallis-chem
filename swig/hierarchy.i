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
%include "sequence_in.i"

// hierarchy shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here. It precedes the
// %import below, which reads it too: SWIG reads a file once, and a file first
// read under %import wraps nothing here.
%include "vallis/chem/io/version.h"

// Selector and the sets of it belong to the select extension, which alone wraps
// them. The import comes after the library files above, for the same reason, and
// before %exception, because select.i installs its own.
%import "select.i"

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
    std::vector<std::size_t> vallis::chem::hierarchy::select_residues,
    std::vector<std::size_t> vallis::chem::hierarchy::residues_near,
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

%typemap(out, fragment="VallisHierarchyLists")
    const std::vector<vallis::chem::hierarchy::RenumberedResidue>&
        vallis::chem::hierarchy::ResidueRenumbering::Residues {
    $result = vallis_hierarchy_list(
        *$1, [](const vallis::chem::hierarchy::RenumberedResidue& residue) {
            return SWIG_NewPointerObj(new vallis::chem::hierarchy::RenumberedResidue(residue),
                                      $descriptor(vallis::chem::hierarchy::RenumberedResidue*),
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
VALLIS_OPTIONAL_OBJECT(vallis::chem::hierarchy::ResidueKey)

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

%extend vallis::chem::hierarchy::ResidueKey {
%pythoncode %{
def __hash__(self):
    """Hash of what ``==`` compares, so that keys can be in a dict or a set.

    That is the chain, the number, the insertion code as
    :func:`normalize_insertion_code` gives it, and the component. The name does not
    count, so the residues at a microheterogeneous position are one key.

    The fields can be assigned. Do not change one that counts while the key is in a
    dict or a set, which would no longer find it.
    """
    code = normalize_insertion_code(self.insertion_code)
    return hash((self.chain, self.number, code, self.component))
%}
}

%include "vallis/chem/hierarchy/residue_table.h"

// std_set.i's check takes any iterable of Selector objects. An empty str or bytes
// is one, so text is refused first; so is an iterator, which the check would use
// up and leave empty for the conversion.
%typemap(typecheck, precedence=SWIG_TYPECHECK_SET, fragment="StdSequenceTraits")
    const std::set<vallis::chem::select::Selector>& selectors {
    using Selectors = std::set<vallis::chem::select::Selector>;
    $1 = !PyUnicode_Check($input) && !PyBytes_Check($input) && !PyIter_Check($input) &&
         SWIG_IsOK(swig::asptr($input, static_cast<Selectors**>(nullptr)));
}

%include "vallis/chem/hierarchy/select_residues.h"

// Named for this one function; an interface that %imports this one keeps its own.
%clear const std::set<vallis::chem::select::Selector>& selectors;

// residues_near takes its atom indices from any iterable of integers, numpy
// arrays included; the converter is needed by this one argument only.
%{
namespace {

// Integers go through __index__, so numpy integers convert like Python ints; a
// float is refused rather than truncated.
bool vallis_atom_index_from(PyObject* item, std::size_t& out) {
    PyObject* index = PyNumber_Index(item);
    if (index == nullptr) {
        PyErr_Clear();
        return false;
    }
    out = PyLong_AsSize_t(index);
    Py_DECREF(index);
    return PyErr_Occurred() == nullptr;
}

}  // namespace
%}

%typemap(in) const std::vector<std::size_t>& atom_indices (std::vector<std::size_t> items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, "int", [&](PyObject* item) {
            std::size_t index = 0;
            if (!vallis_atom_index_from(item, index)) {
                return false;
            }
            items.push_back(index);
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
// The two overloads of residues_near differ in their number of arguments alone, so
// the check passes everything and the conversion reports what is wrong.
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR)
    const std::vector<std::size_t>& atom_indices {
    $1 = 1;
}
// The typemaps std_vector.i brings through select.i free a converted copy; this
// copy lives in the typemap's own local.
%typemap(freearg) const std::vector<std::size_t>& atom_indices ""

%include "vallis/chem/hierarchy/near.h"

// An interface that %imports this one lacks the helpers above.
%clear const std::vector<std::size_t>& atom_indices;

// ============================================================================
// Renumbering
// ============================================================================
// from is a Python keyword.
%rename(from_) vallis::chem::hierarchy::RenumberedResidue::from;

// The natural form returns the keys as copies, so residue.to.number = 5 changes
// the copy only; assign a whole key.
%naturalvar vallis::chem::hierarchy::RenumberedResidue::from;
%naturalvar vallis::chem::hierarchy::RenumberedResidue::to;

// Python has no aggregate initialization, so a constructor takes the fields, by
// position or by keyword. SWIG supports keywords for one signature only, so the
// defaults must not become overloads.
%feature("kwargs") vallis::chem::hierarchy::RenumberedResidue::RenumberedResidue;
%feature("compactdefaultargs") vallis::chem::hierarchy::RenumberedResidue::RenumberedResidue;
%extend vallis::chem::hierarchy::RenumberedResidue {
    RenumberedResidue(const vallis::chem::hierarchy::ResidueKey& from_ =
                          vallis::chem::hierarchy::ResidueKey(),
                      const vallis::chem::hierarchy::ResidueKey& to =
                          vallis::chem::hierarchy::ResidueKey(),
                      bool polymer = true) {
        return new vallis::chem::hierarchy::RenumberedResidue{from_, to, polymer};
    }
}

%typemap(in) std::vector<vallis::chem::hierarchy::RenumberedResidue> residues {
    std::vector<vallis::chem::hierarchy::RenumberedResidue> items;
    if (!vallis_sequence_in($input, "$symname", $argnum, "RenumberedResidue", [&](PyObject* item) {
            void* residue = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(
                    item, &residue, $descriptor(vallis::chem::hierarchy::RenumberedResidue*), 0)) ||
                residue == nullptr) {
                return false;
            }
            items.push_back(*static_cast<vallis::chem::hierarchy::RenumberedResidue*>(residue));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
// The other constructor takes no argument, so the check passes everything and the
// conversion reports what is wrong.
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR)
    std::vector<vallis::chem::hierarchy::RenumberedResidue> residues {
    $1 = 1;
}

%include "vallis/chem/hierarchy/residue_renumbering.h"

// An interface that %imports this one lacks the helper above.
%clear std::vector<vallis::chem::hierarchy::RenumberedResidue> residues;
