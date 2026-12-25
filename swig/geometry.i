// swig/geometry.i
// SWIG interface file for the vallis.chem.geometry Python bindings
%module(package="vallis.chem") _geometry

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper.
%{
#include "vallis/chem/geometry.h"

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>
%}

%include "stdint.i"
%include "exception.i"

// ============================================================================
// Exception handling
// ============================================================================
// Bad input becomes ValueError, carrying the C++ message; every other C++
// exception becomes RuntimeError.
%exception {
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

// ============================================================================
// Points and index lists
// ============================================================================
// The converters are a fragment, not a %{ %} block, so that an interface that
// %imports this one gets them wherever it uses the typemaps.
%fragment("VallisGeometryPoints", "header") %{
#include <array>
#include <cstddef>
#include <vector>

// Fills point from a sequence of three real numbers. On failure returns false
// with ValueError set.
static bool vallis_as_point(PyObject* object, std::array<double, 3>& point) {
    const bool is_text = PyUnicode_Check(object) || PyBytes_Check(object);
    if (is_text || !PySequence_Check(object) || PySequence_Size(object) != 3) {
        PyErr_Clear();
        PyErr_SetString(PyExc_ValueError, "a point must be a sequence of three numbers");
        return false;
    }
    for (Py_ssize_t axis = 0; axis < 3; ++axis) {
        PyObject* item = PySequence_GetItem(object, axis);
        const double value = item == nullptr ? -1.0 : PyFloat_AsDouble(item);
        Py_XDECREF(item);
        if (PyErr_Occurred()) {
            PyErr_Clear();
            PyErr_SetString(PyExc_ValueError, "a point must be a sequence of three numbers");
            return false;
        }
        point[static_cast<std::size_t>(axis)] = value;
    }
    return true;
}

// Fills points from a sequence of points. On failure returns false with
// ValueError set.
static bool vallis_as_points(PyObject* object, std::vector<std::array<double, 3>>& points) {
    const Py_ssize_t size = PySequence_Check(object) ? PySequence_Size(object) : -1;
    if (size < 0) {
        PyErr_Clear();
        PyErr_SetString(PyExc_ValueError, "points must be a sequence of points");
        return false;
    }
    points.resize(static_cast<std::size_t>(size));
    for (Py_ssize_t i = 0; i < size; ++i) {
        PyObject* item = PySequence_GetItem(object, i);
        if (item == nullptr) {
            return false;
        }
        const bool converted = vallis_as_point(item, points[static_cast<std::size_t>(i)]);
        Py_DECREF(item);
        if (!converted) {
            return false;
        }
    }
    return true;
}
%}

%typemap(in, fragment="VallisGeometryPoints")
    const std::array<double, 3>& (std::array<double, 3> point) {
    if (!vallis_as_point($input, point)) {
        SWIG_fail;
    }
    $1 = &point;
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_DOUBLE_ARRAY) const std::array<double, 3>& {
    $1 = PySequence_Check($input) ? 1 : 0;
}

%typemap(in, fragment="VallisGeometryPoints")
    const std::vector<std::array<double, 3>>& (std::vector<std::array<double, 3>> points) {
    if (!vallis_as_points($input, points)) {
        SWIG_fail;
    }
    $1 = &points;
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_DOUBLE_ARRAY)
    const std::vector<std::array<double, 3>>& {
    $1 = PySequence_Check($input) ? 1 : 0;
}

%typemap(out) std::vector<std::size_t> {
    const std::vector<std::size_t>& indices = $1;
    $result = PyList_New(static_cast<Py_ssize_t>(indices.size()));
    if ($result == nullptr) {
        SWIG_fail;
    }
    for (std::size_t i = 0; i < indices.size(); ++i) {
        PyObject* index = PyLong_FromSize_t(indices[i]);
        if (index == nullptr) {
            Py_DECREF($result);
            SWIG_fail;
        }
        PyList_SetItem($result, static_cast<Py_ssize_t>(i), index);
    }
}

// ============================================================================
// Version macros
// ============================================================================
// geometry shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Python naming
// ============================================================================
// Methods are snake_case in Python; classes keep their C++ names.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// ============================================================================
// Array input
// ============================================================================
// The proxy passes its arguments through numpy, so arrays convert like lists.
// numpy converts strings and complex numbers to float without an error, so the
// dtype is checked rather than forced; the typemaps above check the elements
// of an object array.
%pythoncode %{
def _real_array(values, message):
    import numpy

    try:
        array = numpy.asarray(values)
    except (TypeError, ValueError) as error:
        raise ValueError(message) from error
    if array.dtype.kind not in "biufO":
        raise ValueError(message)
    return array


def _point_list(points):
    message = "points must be a sequence of 3-sequences of numbers or an (n, 3) array"
    array = _real_array(points, message)
    if array.ndim == 1 and array.size == 0:
        return []
    if array.ndim != 2 or array.shape[1] != 3:
        raise ValueError(message)
    return array.tolist()


def _point(center):
    message = "center must be three numbers"
    array = _real_array(center, message)
    if array.shape != (3,):
        raise ValueError(message)
    return array.tolist()
%}

%pythonprepend vallis::chem::geometry::NeighborGrid::NeighborGrid %{
    points = _point_list(points)
%}

%pythonprepend vallis::chem::geometry::NeighborGrid::Candidates %{
    center = _point(center)
%}

// ============================================================================
// Wrapped API
// ============================================================================
%include "vallis/chem/geometry/neighbor_grid.h"
