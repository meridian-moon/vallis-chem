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

// Fills rotation from three rows of three real numbers. On failure returns false
// with ValueError set.
%fragment("VallisGeometryRotation", "header", fragment="VallisGeometryPoints") %{
static bool vallis_as_rotation(PyObject* object,
                               std::array<std::array<double, 3>, 3>& rotation) {
    std::vector<std::array<double, 3>> rows;
    if (!vallis_as_points(object, rows) || rows.size() != rotation.size()) {
        PyErr_Clear();
        PyErr_SetString(PyExc_ValueError, "a rotation must be three rows of three numbers");
        return false;
    }
    for (std::size_t row = 0; row < rotation.size(); ++row) {
        rotation[row] = rows[row];
    }
    return true;
}
%}

// SWIG passes a data member that is an array of numbers by value.
%typemap(in, fragment="VallisGeometryPoints") std::array<double, 3> {
    if (!vallis_as_point($input, $1)) {
        SWIG_fail;
    }
}

%typemap(in, fragment="VallisGeometryRotation") std::array<std::array<double, 3>, 3> {
    if (!vallis_as_rotation($input, $1)) {
        SWIG_fail;
    }
}

// Points and rotations come back as lists, copies of the C++ value.
%typemap(out) std::array<double, 3> {
    const std::array<double, 3>& point = $1;
    $result = Py_BuildValue("[ddd]", point[0], point[1], point[2]);
}

%typemap(out) std::array<std::array<double, 3>, 3> {
    const std::array<std::array<double, 3>, 3>& m = $1;
    $result = Py_BuildValue("[[ddd][ddd][ddd]]", m[0][0], m[0][1], m[0][2], m[1][0], m[1][1],
                            m[1][2], m[2][0], m[2][1], m[2][2]);
}

%typemap(out) const vallis::chem::geometry::RigidTransform& {
    $result = SWIG_NewPointerObj(new vallis::chem::geometry::RigidTransform(*$1),
                                 $descriptor(vallis::chem::geometry::RigidTransform*),
                                 SWIG_POINTER_OWN);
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


def _point_list(points, name="points"):
    message = f"{name} must be a sequence of 3-sequences of numbers or an (n, 3) array"
    array = _real_array(points, message)
    if array.ndim == 1 and array.size == 0:
        return []
    if array.ndim != 2 or array.shape[1] != 3:
        raise ValueError(message)
    return array.tolist()


def _point(point, name="center"):
    message = f"{name} must be three numbers"
    array = _real_array(point, message)
    if array.shape != (3,):
        raise ValueError(message)
    return array.tolist()


def _number_list(values, name):
    message = f"{name} must be a sequence of numbers"
    array = _real_array(values, message)
    if array.ndim != 1:
        raise ValueError(message)
    return array.tolist()


def _number(value, name):
    message = f"{name} must be a number"
    array = _real_array(value, message)
    if array.ndim != 0:
        raise ValueError(message)
    try:
        return float(array.item())
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(message) from error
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

// ============================================================================
// Superposition
// ============================================================================
// The natural form returns the members through the copying typemaps above, so
// transform.rotation[0][0] = 0.0 changes a copy only; assign the whole rotation.
%naturalvar vallis::chem::geometry::RigidTransform::rotation;
%naturalvar vallis::chem::geometry::RigidTransform::translation;

// A PointSuperposition is a result, so Python gets it read-only.
%nodefaultctor vallis::chem::geometry::PointSuperposition;
%immutable vallis::chem::geometry::PointSuperposition::transform;
%immutable vallis::chem::geometry::PointSuperposition::rmsd;
%naturalvar vallis::chem::geometry::PointSuperposition::transform;

%pythonprepend vallis::chem::geometry::RigidTransform::Apply %{
    point = _point(point, "point")
%}

%fragment("VallisGeometryWeights", "header") %{
#include <vector>

// Fills weights from a list of real numbers. On failure returns false with
// ValueError set.
static bool vallis_as_weights(PyObject* object, std::vector<double>& weights) {
    const Py_ssize_t size = PyList_Check(object) ? PyList_Size(object) : -1;
    for (Py_ssize_t i = 0; i < size; ++i) {
        weights.push_back(PyFloat_AsDouble(PyList_GetItem(object, i)));
        if (PyErr_Occurred()) {
            break;
        }
    }
    if (size < 0 || PyErr_Occurred()) {
        PyErr_Clear();
        PyErr_SetString(PyExc_ValueError, "weights must be a sequence of numbers");
        return false;
    }
    return true;
}
%}

%typemap(in, fragment="VallisGeometryWeights") const std::vector<double>& weights
    (std::vector<double> items) {
    if (!vallis_as_weights($input, items)) {
        SWIG_fail;
    }
    $1 = &items;
}

// No overload needs this. Without it SWIG's own check registers std::vector<double>
// under its short name only, and when this extension is imported first, the
// DoubleVector of every other extension fails on element access.
%typemap(typecheck, precedence=SWIG_TYPECHECK_DOUBLE_ARRAY) const std::vector<double>& weights {
    $1 = PyList_Check($input) ? 1 : 0;
}

// SWIG cannot write the C++ default of the weights in Python, so a function
// below gives the wrapper its signature.
%rename(_superpose_points) vallis::chem::geometry::superpose_points;
%feature("compactdefaultargs") vallis::chem::geometry::superpose_points;

%include "vallis/chem/geometry/superpose.h"

// Named for this one function; an interface that %imports this one keeps its own.
%clear const std::vector<double>& weights;

%pythoncode %{
def superpose_points(reference, mobile, weights=None):
    """Return the rigid motion that brings mobile closest to reference (Kabsch).

    It minimizes the weighted sum of the squared distances between each
    reference point and its moved partner in ``mobile``, and never reflects. One
    point, two points and points on a line are superposed too; the rotation they
    leave free is the same for the same input, but arbitrary, and can change with
    the last digits of the input.

    :param reference: A sequence of 3-sequences or an ``(n, 3)`` array.
    :param mobile: As many points, in the same order.
    :param weights: One number for each pair of points, of which only the ratios
        count; ``None`` or an empty sequence for all 1.
    :returns: A :class:`PointSuperposition`.
    :raises ValueError: If there are no points, the lists differ in length, a
        coordinate or a weight is not a finite number, a weight is negative, all
        weights are 0, or the coordinates are too large to compute with.
    """
    return _superpose_points(
        _point_list(reference, "reference"),
        _point_list(mobile, "mobile"),
        [] if weights is None else _number_list(weights, "weights"),
    )
%}

// ============================================================================
// Solvent-accessible areas
// ============================================================================
%fragment("VallisGeometrySpheres", "header", fragment="VallisGeometryPoints") %{
#include "vallis/chem/geometry/sasa.h"

#include <vector>

// Fills spheres from a list of (center, radius, code) tuples, where code is a
// string of one ASCII character. On failure returns false with ValueError set.
static bool vallis_as_spheres(PyObject* object,
                              std::vector<vallis::chem::geometry::SasaSphere>& spheres) {
    const Py_ssize_t size = PyList_Check(object) ? PyList_Size(object) : -1;
    if (size < 0) {
        PyErr_SetString(PyExc_ValueError, "spheres must be a list");
        return false;
    }
    spheres.resize(static_cast<std::size_t>(size));
    for (Py_ssize_t i = 0; i < size; ++i) {
        vallis::chem::geometry::SasaSphere& sphere = spheres[static_cast<std::size_t>(i)];
        PyObject* center = nullptr;
        PyObject* radius = nullptr;
        int code = 0;
        if (!PyArg_ParseTuple(PyList_GetItem(object, i), "OOC", &center, &radius, &code)) {
            PyErr_Clear();
            PyErr_SetString(PyExc_ValueError, "a sphere must be a center, a radius and a code");
            return false;
        }
        if (!vallis_as_point(center, sphere.center)) {
            PyErr_Clear();
            PyErr_SetString(PyExc_ValueError, "centers must hold three numbers each");
            return false;
        }
        sphere.radius = PyFloat_AsDouble(radius);
        if (PyErr_Occurred()) {
            PyErr_Clear();
            PyErr_SetString(PyExc_ValueError, "radii must be a sequence of numbers");
            return false;
        }
        sphere.alternate_location = static_cast<char>(code);
    }
    return true;
}
%}

%typemap(in, fragment="VallisGeometrySpheres")
    const std::vector<vallis::chem::geometry::SasaSphere>& spheres
    (std::vector<vallis::chem::geometry::SasaSphere> items) {
    if (!vallis_as_spheres($input, items)) {
        SWIG_fail;
    }
    $1 = &items;
}

%typemap(in) const std::vector<std::size_t>& targets (std::vector<std::size_t> items) {
    const Py_ssize_t size = PyList_Check($input) ? PyList_Size($input) : -1;
    for (Py_ssize_t i = 0; i < size; ++i) {
        items.push_back(PyLong_AsSize_t(PyList_GetItem($input, i)));
        if (PyErr_Occurred()) {
            break;
        }
    }
    if (size < 0 || PyErr_Occurred()) {
        PyErr_Clear();
        SWIG_exception_fail(SWIG_ValueError, "targets must be a sequence of indices");
    }
    $1 = &items;
}

// No overload needs these; they keep SWIG's own checks from registering the
// vector types, as for the weights above.
%typemap(typecheck, precedence=SWIG_TYPECHECK_DOUBLE_ARRAY)
    const std::vector<vallis::chem::geometry::SasaSphere>& spheres,
    const std::vector<std::size_t>& targets {
    $1 = PyList_Check($input) ? 1 : 0;
}

%typemap(out) std::vector<double> solvent_accessible_areas {
    const std::vector<double>& areas = $1;
    $result = PyList_New(static_cast<Py_ssize_t>(areas.size()));
    if ($result == nullptr) {
        SWIG_fail;
    }
    for (std::size_t i = 0; i < areas.size(); ++i) {
        PyObject* area = PyFloat_FromDouble(areas[i]);
        if (area == nullptr) {
            Py_DECREF($result);
            SWIG_fail;
        }
        PyList_SetItem($result, static_cast<Py_ssize_t>(i), area);
    }
}

// Python passes centers, radii and codes instead of spheres, through the
// function below.
%ignore vallis::chem::geometry::SasaSphere;
%ignore vallis::chem::geometry::SASA_POINT_COUNT;
%rename(_solvent_accessible_areas) vallis::chem::geometry::solvent_accessible_areas;
%feature("compactdefaultargs") vallis::chem::geometry::solvent_accessible_areas;

%include "vallis/chem/geometry/sasa.h"

// Named for this one function; an interface that %imports this one keeps its own.
%clear const std::vector<std::size_t>& targets;
%clear std::vector<double> solvent_accessible_areas;

%pythoncode %{
def _whole_numbers(values, ndim, message):
    import numpy

    try:
        array = numpy.asarray(values)
    except (TypeError, ValueError) as error:
        raise ValueError(message) from error
    if array.ndim != ndim:
        raise ValueError(message)
    # An empty list has no integer type. Kinds i and u leave out bool, so a mask
    # is not read as the indices 0 and 1.
    if array.size and (array.dtype.kind not in "iu" or (array < 0).any()):
        raise ValueError(message)
    return array.tolist()


def _code_list(codes):
    message = "alternate_locations must be a sequence of single ASCII characters or empty strings"
    try:
        codes = list(codes)
    except TypeError as error:
        raise ValueError(message) from error
    if not all(isinstance(code, str) and len(code) <= 1 and code.isascii() for code in codes):
        raise ValueError(message)
    return [code or " " for code in codes]


def solvent_accessible_areas(
    centers,
    radii,
    probe_radius=1.4,
    alternate_locations=None,
    targets=None,
    point_count=960,
):
    """Return the solvent-accessible areas of spheres (Shrake-Rupley).

    The probe radius is added to every radius. Each sphere measured carries
    ``point_count`` points spread evenly over it, and its area is the share of
    them that no other sphere covers. Areas are in square angstroms for lengths
    in angstroms.

    Two spheres with different alternate location codes never cover each other,
    and one without a code takes part with every code. A sphere without a code
    is measured once with each code of the spheres that overlap it, and gets
    the largest of these areas.

    A sphere whose center or radius is not finite covers nothing, and its area
    is NaN.

    :param centers: A sequence of 3-sequences or an ``(n, 3)`` array.
    :param radii: One radius for each center, without the probe.
    :param probe_radius: The radius of the solvent, 0 or more.
    :param alternate_locations: One character for each center, a space or an
        empty string for none; ``None`` when no sphere has a code.
    :param targets: The indices of the spheres to measure; ``None`` for all. All
        spheres cover others, measured or not.
    :param point_count: The number of points on each sphere, at least 1.
    :returns: A float64 array with one area for each target, in their order.
    :raises ValueError: If the centers are not an ``(n, 3)`` array of numbers,
        the radii or codes differ from them in number, a code is longer than one
        character or not ASCII, a target is not the index of a sphere, there are
        no points or more than 1,000,000, the probe radius is negative or not
        finite, or a radius is negative or too large to compute with.
    """
    import numpy

    centers = _point_list(centers, "centers")
    radii = _number_list(radii, "radii")
    if len(radii) != len(centers):
        raise ValueError("radii must hold one number for each center")
    if alternate_locations is None:
        codes = [" "] * len(centers)
    else:
        codes = _code_list(alternate_locations)
    if len(codes) != len(centers):
        raise ValueError("alternate_locations must hold one code for each center")
    if targets is None:
        targets = range(len(centers))
    areas = _solvent_accessible_areas(
        list(zip(centers, radii, codes)),
        _whole_numbers(targets, 1, "targets must be a sequence of indices, none negative"),
        _number(probe_radius, "probe_radius"),
        _whole_numbers(point_count, 0, "point_count must be a whole number, at least 1"),
    )
    return numpy.array(areas, dtype=numpy.float64)
%}
