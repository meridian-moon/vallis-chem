// swig/std_optional.i
// std::optional<T> as T or None, in both directions.
//
// %include this file and instantiate a macro for each T the interface uses,
// before the declarations that use it:
//
//   VALLIS_OPTIONAL_VALUE(T)   int, double, char, std::size_t or std::string
//   VALLIS_OPTIONAL_OBJECT(T)  a struct or class wrapped by any extension
//
// Both cover return values, by-value and const-reference parameters, and data
// members. An argument converts as a plain T argument does (so an int accepts a
// bool, and an integer out of range raises OverflowError unless the function is
// overloaded or has a default argument), except that a char must be a
// one-character str. Another type raises TypeError. An object comes back as a
// copy that Python owns.
//
// std::vector<std::optional<std::size_t>> comes back as a list of int and None
// without a macro. A data member of that type also needs %naturalvar.
//
// The C++ helpers are fragments, not %{ %} blocks, so an interface that first
// reads this file through an %import of another one still gets them.

%include "std_string.i"

// SWIG applies %naturalvar only to a class it knows, and without it Python would
// get a data member as an opaque pointer.
namespace std {
template <typename T> class optional {};
}

%fragment("VallisOptionalObject", "header") %{
#include <optional>
%}

%fragment("VallisOptionalValue", "header",
          fragment="VallisOptionalObject",
          fragment="SWIG_AsVal_int", fragment="SWIG_From_int",
          fragment="SWIG_AsVal_double", fragment="SWIG_From_double",
          fragment="SWIG_AsVal_char", fragment="SWIG_From_char",
          fragment="SWIG_AsVal_size_t", fragment="SWIG_From_size_t",
          fragment="SWIG_AsVal_std_string", fragment="SWIG_From_std_string") %{
#include <cstddef>
#include <string>
#include <utility>

namespace {

// Each overload returns a SWIG result code. They are inline so a module that
// does not use one of them compiles without an unused-function warning.
inline int vallis_value_from(PyObject* object, int& value) {
    return SWIG_AsVal_int(object, &value);
}
inline int vallis_value_from(PyObject* object, double& value) {
    return SWIG_AsVal_double(object, &value);
}
inline int vallis_value_from(PyObject* object, std::size_t& value) {
    return SWIG_AsVal_size_t(object, &value);
}
inline int vallis_value_from(PyObject* object, std::string& value) {
    return SWIG_AsVal_std_string(object, &value);
}
// SWIG's own conversion would also take an int, and an empty str as '\0'.
inline int vallis_value_from(PyObject* object, char& value) {
    if (!PyUnicode_Check(object) || PyUnicode_GetLength(object) != 1) {
        return SWIG_TypeError;
    }
    return SWIG_AsVal_char(object, &value);
}

inline PyObject* vallis_value_to(int value) { return SWIG_From_int(value); }
inline PyObject* vallis_value_to(double value) { return SWIG_From_double(value); }
inline PyObject* vallis_value_to(char value) { return SWIG_From_char(value); }
inline PyObject* vallis_value_to(std::size_t value) { return SWIG_From_size_t(value); }
inline PyObject* vallis_value_to(const std::string& value) { return SWIG_From_std_string(value); }

template <typename T>
int vallis_optional_from(PyObject* object, std::optional<T>& optional) {
    if (object == Py_None) {
        optional.reset();
        return SWIG_OK;
    }
    T value{};
    const int result = vallis_value_from(object, value);
    if (SWIG_IsOK(result)) {
        optional = std::move(value);
    }
    return result;
}

template <typename T>
PyObject* vallis_optional_to(const std::optional<T>& optional) {
    if (!optional.has_value()) {
        return SWIG_Py_Void();
    }
    return vallis_value_to(*optional);
}

}  // namespace
%}

%define VALLIS_OPTIONAL_VALUE(T)
%naturalvar std::optional< T >;
%template() std::optional< T >;

%typemap(in, fragment="VallisOptionalValue") std::optional< T > {
    std::optional< T > optional;
    const int result = vallis_optional_from($input, optional);
    if (!SWIG_IsOK(result)) {
        SWIG_exception_fail(SWIG_ArgError(result),
                            "in method '$symname', argument $argnum must be " #T " or None");
    }
    $1 = optional;
}
%typemap(in, fragment="VallisOptionalValue") const std::optional< T >& (std::optional< T > optional) {
    const int result = vallis_optional_from($input, optional);
    if (!SWIG_IsOK(result)) {
        SWIG_exception_fail(SWIG_ArgError(result),
                            "in method '$symname', argument $argnum must be " #T " or None");
    }
    $1 = &optional;
}

%typemap(out, fragment="VallisOptionalValue") std::optional< T > {
    $result = vallis_optional_to(static_cast< const std::optional< T >& >($1));
}
%typemap(out, fragment="VallisOptionalValue") const std::optional< T >& {
    $result = vallis_optional_to(*$1);
}

// Overloads are tried in the order of these precedences, which are those of T
// itself. SWIG drops one of two overloads that share a precedence.
#if #T == "int"
VALLIS_OPTIONAL_TYPECHECK(T, SWIG_TYPECHECK_INTEGER)
#elif #T == "std::size_t"
VALLIS_OPTIONAL_TYPECHECK(T, SWIG_TYPECHECK_SIZE)
#elif #T == "double"
VALLIS_OPTIONAL_TYPECHECK(T, SWIG_TYPECHECK_DOUBLE)
#elif #T == "char"
VALLIS_OPTIONAL_TYPECHECK(T, SWIG_TYPECHECK_CHAR)
#elif #T == "std::string"
VALLIS_OPTIONAL_TYPECHECK(T, SWIG_TYPECHECK_STDSTRING)
#else
#error "VALLIS_OPTIONAL_VALUE takes int, double, char, std::size_t or std::string"
#endif
%enddef

%define VALLIS_OPTIONAL_TYPECHECK(T, PRECEDENCE)
%typemap(typecheck, precedence=PRECEDENCE, fragment="VallisOptionalValue")
    std::optional< T >, const std::optional< T >& {
    std::optional< T > optional;
    $1 = SWIG_IsOK(vallis_optional_from($input, optional)) ? 1 : 0;
}
%enddef

%define VALLIS_OPTIONAL_OBJECT(T)
%naturalvar std::optional< T >;
%template() std::optional< T >;

%typemap(in, fragment="VallisOptionalObject") std::optional< T > {
    std::optional< T > optional;
    if ($input != Py_None) {
        void* object = nullptr;
        const int result = SWIG_ConvertPtr($input, &object, $descriptor(T*), 0);
        if (!SWIG_IsOK(result) || object == nullptr) {
            SWIG_exception_fail(SWIG_TypeError,
                                "in method '$symname', argument $argnum must be " #T " or None");
        }
        optional = *static_cast< T* >(object);
    }
    $1 = optional;
}
%typemap(in, fragment="VallisOptionalObject") const std::optional< T >& (std::optional< T > optional) {
    if ($input != Py_None) {
        void* object = nullptr;
        const int result = SWIG_ConvertPtr($input, &object, $descriptor(T*), 0);
        if (!SWIG_IsOK(result) || object == nullptr) {
            SWIG_exception_fail(SWIG_TypeError,
                                "in method '$symname', argument $argnum must be " #T " or None");
        }
        optional = *static_cast< T* >(object);
    }
    $1 = &optional;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER)
    std::optional< T >, const std::optional< T >& {
    void* object = nullptr;
    $1 = $input == Py_None ||
         (SWIG_IsOK(SWIG_ConvertPtr($input, &object, $descriptor(T*), 0)) && object != nullptr);
}

%typemap(out, fragment="VallisOptionalObject") std::optional< T > {
    const std::optional< T >& optional = $1;
    $result = optional.has_value()
                  ? SWIG_NewPointerObj(new T(*optional), $descriptor(T*), SWIG_POINTER_OWN)
                  : SWIG_Py_Void();
}
%typemap(out, fragment="VallisOptionalObject") const std::optional< T >& {
    $result = $1->has_value()
                  ? SWIG_NewPointerObj(new T(**$1), $descriptor(T*), SWIG_POINTER_OWN)
                  : SWIG_Py_Void();
}
%enddef

%fragment("VallisOptionalIndexList", "header", fragment="VallisOptionalValue") %{
#include <vector>

namespace {

inline PyObject* vallis_optional_index_list(const std::vector<std::optional<std::size_t>>& values) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(values.size()));
    if (list == nullptr) {
        return nullptr;
    }
    for (std::size_t i = 0; i < values.size(); ++i) {
        PyObject* item = vallis_optional_to(values[i]);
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

%typemap(out, fragment="VallisOptionalIndexList") std::vector< std::optional< std::size_t > > {
    $result = vallis_optional_index_list(
        static_cast< const std::vector< std::optional< std::size_t > >& >($1));
    if ($result == nullptr) {
        SWIG_fail;
    }
}
%typemap(out, fragment="VallisOptionalIndexList") const std::vector< std::optional< std::size_t > >& {
    $result = vallis_optional_index_list(*$1);
    if ($result == nullptr) {
        SWIG_fail;
    }
}
