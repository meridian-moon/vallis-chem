// swig/sequence_in.i
// Python iterables in, Python lists out: the vector conversions shared by the
// fingerprint, descriptor and similarity interfaces.
//
// No std::vector of a non-primitive type is wrapped as a class. A wrapped
// vector's __getitem__, front, back and iterators hand Python pointers into
// the vector's buffer, which the next append or resize frees. Python passes
// any iterable instead; it is copied into a vector that lives only for the
// call, so no Python object refers into it. Results come back as Python lists.
//
// Each interface %includes this file before its %import lines: SWIG reads a
// file once, and a file first read under %import contributes its macros and
// typemaps but not the helper functions below, which every module's wrappers
// call.

%{
#include <cstddef>
#include <map>
#include <new>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

// Copies the items of any Python iterable into a C++ vector through APPEND,
// which converts one item and returns false when it cannot. The extensions use
// the stable ABI, which has no PySequence_Fast macros, so the items are read
// through the iterator protocol. A str or bytes is refused rather than read as
// a sequence of characters. On every path the iterator and the current item
// are released; a failed allocation becomes MemoryError, and an item that does
// not convert becomes a TypeError naming its position.
template <typename Append>
bool vallis_sequence_in(PyObject* input, const char* symname, int argnum,
                        const char* element_name, Append append) {
    if (PyUnicode_Check(input) || PyBytes_Check(input)) {
        PyErr_Format(PyExc_TypeError, "argument %d of %s must be an iterable of %s, not %R",
                     argnum, symname, element_name, reinterpret_cast<PyObject*>(Py_TYPE(input)));
        return false;
    }
    PyObject* iterator = PyObject_GetIter(input);
    if (!iterator) {
        return false;
    }
    Py_ssize_t index = 0;
    PyObject* item = nullptr;
    try {
        while ((item = PyIter_Next(iterator)) != nullptr) {
            if (!append(item)) {
                if (!PyErr_Occurred()) {
                    PyErr_Format(PyExc_TypeError,
                                 "argument %d of %s must be an iterable of %s; item %zd is %R",
                                 argnum, symname, element_name, index,
                                 reinterpret_cast<PyObject*>(Py_TYPE(item)));
                }
                break;
            }
            Py_DECREF(item);
            item = nullptr;
            ++index;
        }
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
    }
    Py_XDECREF(item);
    Py_DECREF(iterator);
    return !PyErr_Occurred();
}

// The helpers below are inline so a module that does not use one of them
// compiles without an unused-function warning.
inline bool vallis_is_sequence_argument(PyObject* input) {
    return (PySequence_Check(input) || PyIter_Check(input)) && !PyUnicode_Check(input) &&
           !PyBytes_Check(input);
}

inline bool vallis_string_from(PyObject* item, std::string& out) {
    if (!PyUnicode_Check(item)) {
        return false;
    }
    Py_ssize_t size = 0;
    const char* data = PyUnicode_AsUTF8AndSize(item, &size);
    if (!data) {
        return false;
    }
    out.assign(data, static_cast<std::size_t>(size));
    return true;
}

// Copies a dict of strings into a map. Any other object, and a key or value that
// is not a str, is a TypeError.
inline bool vallis_string_map_from(PyObject* input, const char* symname, int argnum,
                                   std::map<std::string, std::string>& out) {
    if (!PyDict_Check(input)) {
        PyErr_Format(PyExc_TypeError, "argument %d of %s must be a dict of str, not %R", argnum,
                     symname, reinterpret_cast<PyObject*>(Py_TYPE(input)));
        return false;
    }
    PyObject* key = nullptr; // borrowed, as is the value
    PyObject* value = nullptr;
    Py_ssize_t position = 0;
    try {
        while (PyDict_Next(input, &position, &key, &value)) {
            std::string from;
            std::string to;
            if (!vallis_string_from(key, from) || !vallis_string_from(value, to)) {
                if (!PyErr_Occurred()) {
                    PyErr_Format(PyExc_TypeError,
                                 "argument %d of %s must be a dict of str; it maps %R to %R",
                                 argnum, symname, key, value);
                }
                return false;
            }
            out.emplace(std::move(from), std::move(to));
        }
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
        return false;
    }
    return true;
}

inline bool vallis_double_from(PyObject* item, double& out) {
    const double value = PyFloat_AsDouble(item);
    if (value == -1.0 && PyErr_Occurred()) {
        PyErr_Clear();
        return false;
    }
    out = value;
    return true;
}

template <typename T, typename Convert>
PyObject* vallis_list_from(const std::vector<T>& values, Convert convert) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(values.size()));
    if (!list) {
        return nullptr;
    }
    for (std::size_t index = 0; index < values.size(); ++index) {
        PyObject* item = convert(values[index]);
        if (!item) {
            Py_DECREF(list);
            return nullptr;
        }
        PyList_SetItem(list, static_cast<Py_ssize_t>(index), item);
    }
    return list;
}

inline PyObject* vallis_str(const std::string& value) {
    return PyUnicode_FromStringAndSize(value.data(), static_cast<Py_ssize_t>(value.size()));
}

}  // namespace
%}

// A numeric or string vector: copied in from any iterable, returned as a list.
// The by-value and const-reference forms share one conversion. IN_CONVERT
// reads `item` into `value` and returns false when it cannot; OUT_CONVERT
// turns `value` into a new reference.
%define VALLIS_VALUE_VECTOR(TYPE, NAME, IN_CONVERT, OUT_CONVERT)
%typemap(in) const std::vector< TYPE >& (std::vector< TYPE > items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            TYPE value{};
            if (!IN_CONVERT) {
                return false;
            }
            items.push_back(std::move(value));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(in) std::vector< TYPE > {
    std::vector< TYPE > items;
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            TYPE value{};
            if (!IN_CONVERT) {
                return false;
            }
            items.push_back(std::move(value));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) const std::vector< TYPE >&, std::vector< TYPE > {
    $1 = vallis_is_sequence_argument($input);
}
// The imported std_vector.i typemaps free a converted copy; these copies live
// in the typemap's own locals.
%typemap(freearg) const std::vector< TYPE >&, std::vector< TYPE > ""
%typemap(out) std::vector< TYPE > {
    $result = vallis_list_from(static_cast< const std::vector< TYPE >& >($1), [](const TYPE& value) {
        return OUT_CONVERT;
    });
    if (!$result) {
        SWIG_fail;
    }
}
%typemap(out) const std::vector< TYPE >& {
    $result = vallis_list_from(*$1, [](const TYPE& value) { return OUT_CONVERT; });
    if (!$result) {
        SWIG_fail;
    }
}
%enddef

// Chain ids: a dict of new names by old ones, and any iterable of str, but not a
// single str, whose characters would be taken for chains.
%define VALLIS_CHAIN_ARGUMENTS
%typemap(in) const std::map< std::string, std::string >& names
        (std::map< std::string, std::string > items) {
    if (!vallis_string_map_from($input, "$symname", $argnum, items)) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(freearg) const std::map< std::string, std::string >& names ""
%typemap(in) const std::set< std::string >& chains (std::set< std::string > items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, "str", [&](PyObject* item) {
            std::string value;
            if (!vallis_string_from(item, value)) {
                return false;
            }
            items.insert(std::move(value));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(freearg) const std::set< std::string >& chains ""
%enddef

// A vector of wrapped objects, copied in item by item from any iterable.
// Python never gets a pointer into the vector.
%define VALLIS_OBJECT_VECTOR_IN(TYPE, NAME)
%typemap(in) const std::vector< TYPE >& (std::vector< TYPE > items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element, $descriptor(TYPE*), 0)) || !element) {
                return false;
            }
            items.push_back(*static_cast<TYPE*>(element));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(in) std::vector< TYPE > {
    std::vector< TYPE > items;
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element, $descriptor(TYPE*), 0)) || !element) {
                return false;
            }
            items.push_back(*static_cast<TYPE*>(element));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) const std::vector< TYPE >&, std::vector< TYPE > {
    $1 = vallis_is_sequence_argument($input);
}
%typemap(freearg) const std::vector< TYPE >&, std::vector< TYPE > ""
%enddef

// Every batch's identity accessors, Titles and RecordIndices, return copies as
// lists: the record indices are a const reference into the batch, which a
// wrapped vector would keep pointing at. The typemaps match these two method
// names only.
%define VALLIS_IDENTITY_OUT
%typemap(out) std::vector< std::string > Titles {
    $result = vallis_list_from(static_cast< const std::vector< std::string >& >($1),
                               [](const std::string& value) { return vallis_str(value); });
    if (!$result) {
        SWIG_fail;
    }
}
%typemap(out) const std::vector< std::uint64_t >& RecordIndices {
    $result = vallis_list_from(*$1, [](std::uint64_t value) {
        return PyLong_FromUnsignedLongLong(static_cast<unsigned long long>(value));
    });
    if (!$result) {
        SWIG_fail;
    }
}
%enddef
