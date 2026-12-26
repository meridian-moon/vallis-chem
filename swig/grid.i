// swig/grid.i
// SWIG interface file for the vallis.chem.grid Python bindings
%module(package="vallis.chem") _grid

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper.
%{
#include "vallis/chem/grid.h"
#include <oechem.h>
#include <oegrid.h>

#include <string>
#include <vector>

/* Python exception objects, created on the first %init. Module-level statics:
   the interpreter owns the references for the life of the process.

   Sharing one set of classes across every interpreter makes this module unsafe
   under subinterpreters. That is a known, deliberate constraint, and these
   statics are only one reason for it -- the library also links OpenEye, which
   is not subinterpreter-safe either. */
static PyObject* g_grid_base_error = NULL;
static PyObject* g_grid_error = NULL;
static PyObject* g_cell_error = NULL;
static PyObject* g_symop_error = NULL;

/* Create one exception class, or reuse the cached one, then bind it on the
   module being executed. Returns 0 on success, or -1 with a Python error
   already set.

   The NULL check is load-bearing rather than defensive. SWIG emits %init into
   a Py_mod_exec slot and gives the generated PyModuleDef an m_size of 0, so
   the slot can run more than once per process -- dropping the grid keys from
   sys.modules and importing again is enough. Minting a fresh class on the
   second run would leave every earlier importer holding a superseded object,
   and the class %exception raises would no longer be the one their `except`
   clause names. Reusing the cached object is what keeps those identical, and
   what keeps the three subclasses sharing one Error base.

   PyModule_AddObjectRef does not steal, so the module takes its own reference
   and the static keeps the one PyErr_NewException returned -- %exception
   dereferences that static long after %init has returned. */
static int vallis_grid_add_exception(PyObject* module, const char* qualified_name,
                                     const char* attribute_name, PyObject* base,
                                     PyObject** slot) {
    if (*slot == NULL) {
        /* The static keeps this reference for the life of the process; it is
           never released, because %exception dereferences it from arbitrary
           wrapper functions with no teardown hook to coordinate with. */
        *slot = PyErr_NewException(qualified_name, base, NULL);
        if (*slot == NULL) {
            return -1;
        }
    }
    return PyModule_AddObjectRef(module, attribute_name, *slot) < 0 ? -1 : 0;
}
%}

%init %{
    /* SWIG emits this block into SWIG_mod_exec, a Py_mod_exec slot returning
       int -- 0 for success, -1 for failure. Returning NULL here would be 0,
       i.e. a successful import with NULL exception statics. */
    if (vallis_grid_add_exception(m, "vallis.chem.grid.Error", "Error", NULL,
                                  &g_grid_base_error) < 0) {
        return -1;
    }
    if (vallis_grid_add_exception(m, "vallis.chem.grid.GridError", "GridError",
                                  g_grid_base_error, &g_grid_error) < 0) {
        return -1;
    }
    if (vallis_grid_add_exception(m, "vallis.chem.grid.CellError", "CellError",
                                  g_grid_base_error, &g_cell_error) < 0) {
        return -1;
    }
    if (vallis_grid_add_exception(m, "vallis.chem.grid.SymOpError", "SymOpError",
                                  g_grid_base_error, &g_symop_error) < 0) {
        return -1;
    }
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ============================================================================
// Include STL typemaps
// ============================================================================
// SWIG_NO_EXPORT_ITERATOR_METHODS drops the begin/end/rbegin/rend, iterator
// insert/erase and __iter__ wrappers of every container in the module, the
// std::array wrappers (Double3Array, Double9Array) included; it cannot be scoped
// to one template. Each holds a C++ iterator into the container, which a later
// append, resize or erase invalidates. Python then iterates through
// __getitem__, which bounds-checks every step and returns elements by value.
// It must precede the first container include.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "std_vector.i"
%include "std_array.i"
%include "stdint.i"
%include "exception.i"

// ============================================================================
// Exception handling
// ============================================================================
// The three grid exceptions become the module's own classes, created in
// %init above; every other C++ exception becomes RuntimeError.
%exception {
    try {
        $action
    } catch (const vallis::chem::grid::GridError& e) {
        PyErr_SetString(g_grid_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::grid::CellError& e) {
        PyErr_SetString(g_cell_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::grid::SymOpError& e) {
        PyErr_SetString(g_symop_error, e.what());
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

%pythoncode %{
# The exception classes are created in the extension module's init function.
# SWIG's proxy module does not mirror arbitrary extension attributes, so alias
# them here; vallis/chem/grid/__init__.py re-exports from this module.
Error = _grid_ext.Error
GridError = _grid_ext.GridError
CellError = _grid_ext.CellError
SymOpError = _grid_ext.SymOpError
%}

// ============================================================================
// Version macros
// ============================================================================
// grid shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Python naming
// ============================================================================
// Methods are snake_case in Python; classes keep their C++ names.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// ============================================================================
// Unwrapped API
// ============================================================================
// The Python surface is maptitude 0.6.5's: these are the C++ kernels and
// write-verification helpers its Python module never exposed.
// Raw-buffer kernels and their helpers; the OESkewGrid overloads cover them.
%ignore vallis::chem::grid::CellPeriods;
%ignore vallis::chem::grid::grid_node_origin;
%ignore vallis::chem::grid::grid_fractional_index;
%ignore vallis::chem::grid::interpolate_density_at;
%ignore vallis::chem::grid::interpolate_density_periodic_at;
%ignore vallis::chem::grid::require_commensurate_cell;
%ignore vallis::chem::grid::grid_to_vector;
%ignore vallis::chem::grid::vector_to_grid;
%ignore vallis::chem::grid::validate_cell;
// write_map's verification internals.
%ignore vallis::chem::grid::MAP_VERIFY_TOL;
%ignore vallis::chem::grid::compare_written_map;
%ignore vallis::chem::grid::MAP_PLACEMENT_SLACK;
%ignore vallis::chem::grid::compare_placement_records;
// read_map's result goes back to Python as a (grid, symops) tuple; see the
// out typemap below.
%ignore vallis::chem::grid::MapFile;
%ignore vallis::chem::grid::MapFile::operator=;

// ============================================================================
// Scoped-enum arguments
// ============================================================================
// SWIG's default scoped-enum conversion accepts any integer and casts it, so an
// out-of-range op reached the C++ switch and fell through to an all-zero grid
// with no error. These narrow the boundary to the declared enumerators.
%typemap(in) vallis::chem::grid::MapOp {
    if (PyBool_Check($input) || !PyLong_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError,
                            "op must be one of vallis.chem.grid.MapOp.ADD, "
                            ".SUBTRACT, .MIN or .MAX");
    }
    const long op_value = PyLong_AsLong($input);
    if (op_value == -1 && PyErr_Occurred()) SWIG_fail;
    if (op_value < 0 || op_value > 3) {
        PyErr_Format(PyExc_ValueError,
                     "MapOp value %ld is out of range; expected 0-3 "
                     "(ADD, SUBTRACT, MIN, MAX)", op_value);
        SWIG_fail;
    }
    $1 = static_cast<vallis::chem::grid::MapOp>(op_value);
}

%typemap(in) vallis::chem::grid::OriginSource {
    if (PyBool_Check($input) || !PyLong_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError,
                            "tiebreak must be vallis.chem.grid.OriginSource."
                            "ORIGIN_RECORD or .NXSTART");
    }
    const long source_value = PyLong_AsLong($input);
    if (source_value == -1 && PyErr_Occurred()) SWIG_fail;
    if (source_value < 0 || source_value > 1) {
        PyErr_Format(PyExc_ValueError,
                     "OriginSource value %ld is out of range; expected 0-1 "
                     "(ORIGIN_RECORD, NXSTART)", source_value);
        SWIG_fail;
    }
    $1 = static_cast<vallis::chem::grid::OriginSource>(source_value);
}

// read_map's defaulted tiebreak would otherwise make SWIG emit an overload pair,
// and the overload dispatcher rejects a bad tiebreak with its generic "Wrong
// number or type of arguments" TypeError before the typemap above can give the
// TypeError or ValueError it documents. One wrapper keeps the typemap in charge.
%feature("compactdefaultargs") vallis::chem::grid::read_map;

// ============================================================================
// read_map's result
// ============================================================================
%feature("novaluewrapper") vallis::chem::grid::MapFile;

%typemap(out, fragment="_vallis_wrap_as_oe_skew_grid") vallis::chem::grid::MapFile {
    /* $1.grid is a unique_ptr; release it into the helper, which takes
       ownership and deletes the C++ grid after copy-assigning it into a
       Python-owned OESkewGrid. */
    PyObject* grid_obj = _vallis_wrap_as_oe_skew_grid($1.grid.release());
    if (!grid_obj) SWIG_fail;
    PyObject* symops_obj = PyUnicode_FromStringAndSize(
        $1.symops.data(), (Py_ssize_t)$1.symops.size());
    if (!symops_obj) {
        Py_DECREF(grid_obj);
        SWIG_fail;
    }
    $result = PyTuple_New(2);
    if (!$result) {
        Py_DECREF(grid_obj);
        Py_DECREF(symops_obj);
        SWIG_fail;
    }
    PyTuple_SET_ITEM($result, 0, grid_obj);
    PyTuple_SET_ITEM($result, 1, symops_obj);
}

// ============================================================================
// Wrapped API
// ============================================================================
// Declare the element type before the vector template, so the template
// exists when SymOp::ParseAll is wrapped.
namespace vallis::chem::grid {
struct SymOp;
}

// SymOpVector element access yields a const reference into the vector, which a
// later append can free. Return a copy; this must precede the %template line.
%typemap(out) const vallis::chem::grid::SymOp& {
    $result = SWIG_NewPointerObj(new vallis::chem::grid::SymOp(*$1),
                                 $descriptor(vallis::chem::grid::SymOp*), SWIG_POINTER_OWN);
}

%template(DoubleVector) std::vector<double>;
%template(UnsignedIntVector) std::vector<unsigned int>;
%template(SymOpVector) std::vector<vallis::chem::grid::SymOp>;
%template(Double3Array) std::array<double, 3>;
%template(Double9Array) std::array<double, 9>;

%include "vallis/chem/grid/unit_cell.h"
%include "vallis/chem/grid/symop.h"
%include "vallis/chem/grid/grid.h"
%include "vallis/chem/grid/grid_ops.h"
%include "vallis/chem/grid/map_io.h"

// ============================================================================
// Python extensions
// ============================================================================
%extend vallis::chem::grid::UnitCell {
%pythoncode %{
def __repr__(self):
    return self.to_string()
%}
}

%extend vallis::chem::grid::SymOp {
%pythoncode %{
def __repr__(self):
    return f"SymOp('{self.to_string()}')"

def __str__(self):
    return self.to_string()
%}
}
