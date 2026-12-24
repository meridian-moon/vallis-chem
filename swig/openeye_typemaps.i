// swig/openeye_typemaps.i
// Cross-runtime typemaps for OpenEye types, shared by every vallis SWIG module.
//
// %include this file once near the top of a module's interface file. The C
// helpers it defines are static, so each extension gets its own copy and no
// symbol is shared between extensions.

%{
#include <oechem.h>
#include <oegrid.h>
#include <oesystem.h>
%}

// ============================================================================
// Forward declarations for cross-module SWIG type resolution
// ============================================================================
// These enable typemaps for OpenEye types whose definitions live in the
// OpenEye SWIG runtime (v4). Only types you actually use in your wrapped API
// need full #include — forward declarations suffice for the typemaps.

namespace OEChem {
    class OEMolBase;
    class OEMCMolBase;
    class OEMol;
    class OEGraphMol;
    class OEAtomBase;
    class OEBondBase;
    class OEAtomBondSet;
    class OEConfBase;
    class OEMatchBase;
    class OEMolDatabase;
    class oemolistream;
    class oemolostream;
    class OEQMol;
    class OEResidue;
    class OEUniMolecularRxn;
}

namespace OEBio {
    class OEDesignUnit;
    class OEHierView;
    class OEHierResidue;
    class OEHierFragment;
    class OEHierChain;
    class OEInteractionHint;
    class OEInteractionHintContainer;
}

namespace OEDocking {
    class OEReceptor;
}

namespace OEPlatform {
    class oeifstream;
    class oeofstream;
    class oeisstream;
    class oeosstream;
}

namespace OESystem {
    class OEScalarGrid;
    class OESkewGrid;
    class OERecord;
    class OEMolRecord;
    template <class T> class OEUnaryPredicate;
}

// ============================================================================
// Cross-runtime SWIG compatibility layer
// ============================================================================
// OpenEye's Python bindings use SWIG runtime v4; our module uses v5.
// Since the runtimes are separate, SWIG_TypeQuery cannot access OpenEye types.
// We use Python isinstance for type safety and directly extract the void*
// pointer from the SwigPyObject struct layout (stable across SWIG versions).
//
// This approach enables passing OpenEye objects between Python and C++ without
// serialization. The macros below generate the boilerplate for each type.

%{
// Minimal SwigPyObject layout compatible across SWIG runtime versions.
// The actual struct may have more fields, but ptr is always first after
// PyObject_HEAD.
struct _SwigPyObjectCompat {
    PyObject_HEAD
    void *ptr;
};

/// True when obj is a SWIG pointer object whose memory can be read through
/// _SwigPyObjectCompat. Our own runtime's type is compared by identity. OpenEye
/// creates one heap type per extension module and the stable ABI hides tp_name,
/// so its types can only be recognised by shape: named "SwigPyObject", not
/// garbage-collected, large enough, and derived directly from object. Every
/// class a Python class statement or type() creates has Py_TPFLAGS_HAVE_GC, so
/// Python code cannot forge such a type; the __base__ condition also refuses a
/// Python subclass of a real SWIG pointer type. Any lookup failure rejects.
static bool _vallis_is_swig_pointer(PyObject* obj) {
    PyTypeObject* type = Py_TYPE(obj);
    if (type == SwigPyObject_Type()) {
        return true;
    }
    if (PyType_GetFlags(type) & Py_TPFLAGS_HAVE_GC) {
        return false;
    }

    PyObject* name = PyObject_GetAttrString((PyObject*)type, "__name__");
    if (!name) {
        PyErr_Clear();
        return false;
    }
    bool named_swig = PyUnicode_Check(name) &&
                      PyUnicode_CompareWithASCIIString(name, "SwigPyObject") == 0;
    Py_DECREF(name);
    if (!named_swig) {
        return false;
    }

    PyObject* basicsize = PyObject_GetAttrString((PyObject*)type, "__basicsize__");
    if (!basicsize) {
        PyErr_Clear();
        return false;
    }
    Py_ssize_t size = PyLong_Check(basicsize) ? PyLong_AsSsize_t(basicsize) : -1;
    Py_DECREF(basicsize);
    if (size == -1 && PyErr_Occurred()) {
        PyErr_Clear();
    }
    if (size < (Py_ssize_t)sizeof(_SwigPyObjectCompat)) {
        return false;
    }

    PyObject* base = PyObject_GetAttrString((PyObject*)type, "__base__");
    if (!base) {
        PyErr_Clear();
        return false;
    }
    bool base_is_object = base == (PyObject*)&PyBaseObject_Type;
    Py_DECREF(base);
    return base_is_object;
}

/// Read the C++ pointer out of an OpenEye proxy's 'this'. Returns NULL with no
/// Python error when there is no 'this', and NULL with a TypeError set when
/// 'this' is not a SWIG pointer object, which a caller-overridden 'this' can
/// be; casting such an object to the SWIG layout would crash the interpreter.
static void* _vallis_extract_swig_ptr(PyObject* obj) {
    PyObject* thisAttr = PyObject_GetAttrString(obj, "this");
    if (!thisAttr) {
        PyErr_Clear();
        return NULL;
    }
    if (!_vallis_is_swig_pointer(thisAttr)) {
        Py_DECREF(thisAttr);
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not a SWIG pointer");
        return NULL;
    }
    void* ptr = ((_SwigPyObjectCompat*)thisAttr)->ptr;
    Py_DECREF(thisAttr);
    return ptr;
}

// ---- Type checker generator macro ----
// Generates a cached isinstance checker for an OpenEye Python type.
// TAG:    identifier suffix (e.g., oemolbase)
// MODULE: Python module string (e.g., "openeye.oechem")
// CLASS:  Python class name string (e.g., "OEMolBase")
#define DEFINE_OE_TYPE_CHECKER(TAG, MODULE, CLASS) \
    static PyObject* _vallis_oe_##TAG##_type = NULL; \
    static bool _vallis_is_##TAG(PyObject* obj) { \
        if (!_vallis_oe_##TAG##_type) { \
            PyObject* mod = PyImport_ImportModule(MODULE); \
            if (mod) { \
                _vallis_oe_##TAG##_type = PyObject_GetAttrString(mod, CLASS); \
                Py_DECREF(mod); \
            } \
            if (!_vallis_oe_##TAG##_type) return false; \
        } \
        return PyObject_IsInstance(obj, _vallis_oe_##TAG##_type) == 1; \
    }

// ---- Molecule types (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolbase,    "openeye.oechem", "OEMolBase")
DEFINE_OE_TYPE_CHECKER(oemcmolbase,  "openeye.oechem", "OEMCMolBase")
DEFINE_OE_TYPE_CHECKER(oemol,        "openeye.oechem", "OEMol")
DEFINE_OE_TYPE_CHECKER(oegraphmol,   "openeye.oechem", "OEGraphMol")
DEFINE_OE_TYPE_CHECKER(oeqmol,       "openeye.oechem", "OEQMol")

// ---- Atom / bond / conformer / residue (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeatombase,   "openeye.oechem", "OEAtomBase")
DEFINE_OE_TYPE_CHECKER(oebondbase,   "openeye.oechem", "OEBondBase")
DEFINE_OE_TYPE_CHECKER(oeconfbase,   "openeye.oechem", "OEConfBase")
DEFINE_OE_TYPE_CHECKER(oeresidue,    "openeye.oechem", "OEResidue")
DEFINE_OE_TYPE_CHECKER(oematchbase,  "openeye.oechem", "OEMatchBase")

// ---- Molecule I/O (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolistream, "openeye.oechem", "oemolistream")
DEFINE_OE_TYPE_CHECKER(oemolostream, "openeye.oechem", "oemolostream")
DEFINE_OE_TYPE_CHECKER(oemoldatabase,"openeye.oechem", "OEMolDatabase")

// ---- Reactions (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeunimolecularrxn, "openeye.oechem", "OEUniMolecularRxn")

// ---- Platform streams (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeifstream,   "openeye.oechem", "oeifstream")
DEFINE_OE_TYPE_CHECKER(oeofstream,   "openeye.oechem", "oeofstream")
DEFINE_OE_TYPE_CHECKER(oeisstream,   "openeye.oechem", "oeisstream")
DEFINE_OE_TYPE_CHECKER(oeosstream,   "openeye.oechem", "oeosstream")

// ---- Records (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oerecord,     "openeye.oechem", "OERecord")
DEFINE_OE_TYPE_CHECKER(oemolrecord,  "openeye.oechem", "OEMolRecord")

// ---- Bio / hierarchy (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oedesignunit, "openeye.oechem", "OEDesignUnit")
DEFINE_OE_TYPE_CHECKER(oehierview,   "openeye.oechem", "OEHierView")
DEFINE_OE_TYPE_CHECKER(oehierresidue,"openeye.oechem", "OEHierResidue")
DEFINE_OE_TYPE_CHECKER(oehierfragment,"openeye.oechem","OEHierFragment")
DEFINE_OE_TYPE_CHECKER(oehierchain,  "openeye.oechem", "OEHierChain")
DEFINE_OE_TYPE_CHECKER(oeinteractionhint,          "openeye.oechem", "OEInteractionHint")
DEFINE_OE_TYPE_CHECKER(oeinteractionhintcontainer, "openeye.oechem", "OEInteractionHintContainer")

// ---- Predicates (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeunaryatompred, "openeye.oechem", "OEUnaryAtomPred")

// ---- Grid (openeye.oegrid) ----
DEFINE_OE_TYPE_CHECKER(oescalargrid, "openeye.oegrid", "OEScalarGrid")
DEFINE_OE_TYPE_CHECKER(oeskewgrid, "openeye.oegrid", "OESkewGrid")

// ---- Docking (openeye.oedocking) ----
DEFINE_OE_TYPE_CHECKER(oereceptor,   "openeye.oedocking", "OEReceptor")

#undef DEFINE_OE_TYPE_CHECKER

// ---- OEScalarGrid return-type helper (zero-copy pointer swap) ----
// OpenEye's SWIG mangled name for OEScalarGrid*. If a future OpenEye release
// renames it, every grid read raises "is not an OEScalarGrid" and the grid
// tests in tests/python/io/test_handoff.py fail.
static const char* const _VALLIS_OE_SCALAR_GRID_SWIG_NAME = "_p_OESystem__OEScalarGrid";

static PyObject* _vallis_wrap_as_oe_grid(OESystem::OEScalarGrid* grid) {
    if (!grid) {
        Py_RETURN_NONE;
    }
    PyObject* oegrid_mod = PyImport_ImportModule("openeye.oegrid");
    if (!oegrid_mod) {
        delete grid;
        return NULL;
    }
    PyObject* grid_cls = PyObject_GetAttrString(oegrid_mod, "OEScalarGrid");
    Py_DECREF(oegrid_mod);
    if (!grid_cls) {
        delete grid;
        return NULL;
    }
    PyObject* oe_grid = PyObject_CallNoArgs(grid_cls);
    Py_DECREF(grid_cls);
    if (!oe_grid) {
        delete grid;
        return NULL;
    }
    // Until the swap below, grid is ours and oe_grid is a separate new object,
    // so every failure releases both. The class is looked up on each call and
    // can be replaced, so 'this' gets the same check as _vallis_extract_swig_ptr
    // before the cast. The AttributeError from a missing 'this' stays set:
    // returning NULL without an error surfaces as SystemError.
    PyObject* thisAttr = PyObject_GetAttrString(oe_grid, "this");
    if (!thisAttr) {
        Py_DECREF(oe_grid);
        delete grid;
        return NULL;
    }
    if (!_vallis_is_swig_pointer(thisAttr)) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not a SWIG pointer");
        return NULL;
    }
    // Another real OpenEye class passes the check above, so the SWIG type
    // record decides whether ptr is an OEScalarGrid. Every SWIG runtime puts
    // ty right after ptr, and name is the first field of swig_type_info.
    const swig_type_info* this_type = ((SwigPyObject*)thisAttr)->ty;
    if (!this_type || !this_type->name ||
        strcmp(this_type->name, _VALLIS_OE_SCALAR_GRID_SWIG_NAME) != 0) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not an OEScalarGrid");
        return NULL;
    }
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    delete reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
    swig_this->ptr = grid;
    Py_DECREF(thisAttr);
    return oe_grid;
}

// ---- OEAtomBondSet return-type helper (zero-copy pointer swap) ----
// OpenEye's SWIG mangled name for OEAtomBondSet*. If a future OpenEye release
// renames it, every atom-bond-set return raises "is not an OEAtomBondSet" and
// the atom-bond-set tests in tests/python/select/test_bindings.py fail.
static const char* const _VALLIS_OE_ATOM_BOND_SET_SWIG_NAME = "_p_OEChem__OEAtomBondSet";

static PyObject* _vallis_wrap_as_oe_atombondset(OEChem::OEAtomBondSet* abset) {
    if (!abset) {
        Py_RETURN_NONE;
    }
    PyObject* oechem_mod = PyImport_ImportModule("openeye.oechem");
    if (!oechem_mod) {
        delete abset;
        return NULL;
    }
    PyObject* abset_cls = PyObject_GetAttrString(oechem_mod, "OEAtomBondSet");
    Py_DECREF(oechem_mod);
    if (!abset_cls) {
        delete abset;
        return NULL;
    }
    PyObject* oe_abset = PyObject_CallNoArgs(abset_cls);
    Py_DECREF(abset_cls);
    if (!oe_abset) {
        delete abset;
        return NULL;
    }
    // The checks and the swap follow _vallis_wrap_as_oe_grid; see the
    // comments there.
    PyObject* thisAttr = PyObject_GetAttrString(oe_abset, "this");
    if (!thisAttr) {
        Py_DECREF(oe_abset);
        delete abset;
        return NULL;
    }
    if (!_vallis_is_swig_pointer(thisAttr)) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_abset);
        delete abset;
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not a SWIG pointer");
        return NULL;
    }
    const swig_type_info* this_type = ((SwigPyObject*)thisAttr)->ty;
    if (!this_type || !this_type->name ||
        strcmp(this_type->name, _VALLIS_OE_ATOM_BOND_SET_SWIG_NAME) != 0) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_abset);
        delete abset;
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not an OEAtomBondSet");
        return NULL;
    }
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    delete reinterpret_cast<OEChem::OEAtomBondSet*>(swig_this->ptr);
    swig_this->ptr = abset;
    Py_DECREF(thisAttr);
    return oe_abset;
}
%}

// ---- OESkewGrid return-type helper (copy-assign into a Python object) ----
// A fragment, emitted only into extensions that return an OESkewGrid*: it
// validates the copy with vallis::chem::grid, which the other extensions do
// not need.
%fragment("_vallis_wrap_as_oe_skew_grid", "header") %{
#include "vallis/chem/grid/error.h"
#include "vallis/chem/grid/grid.h"

#include <cstdio>
#include <new>
#include <string>

// OpenEye's SWIG mangled name for OESkewGrid*; see
// _VALLIS_OE_SCALAR_GRID_SWIG_NAME. A rename makes every grid return raise
// "is not an OESkewGrid" and fails tests/python/grid/test_grid_wrapper.py.
static const char* const _VALLIS_OE_SKEW_GRID_SWIG_NAME = "_p_OESystem__OESkewGrid";

/* Raise vallis.chem.grid's CellError or GridError. The classes are looked up
   on the grid extension at failure time rather than held in statics here,
   because this helper is also compiled into extensions that do not create
   them (vallis-bio's density); the lookup returns the classes the grid
   extension cached, so the class raised is the one callers catch. */
static void _vallis_set_grid_copy_error(bool cell_failure, const char* message) {
    PyObject* error_class = NULL;
    PyObject* grid_ext = PyImport_ImportModule("vallis.chem._grid_ext");
    if (grid_ext) {
        error_class = PyObject_GetAttrString(grid_ext, cell_failure ? "CellError" : "GridError");
        Py_DECREF(grid_ext);
    }
    if (!error_class) {
        PyErr_Clear();
        PyErr_SetString(PyExc_RuntimeError, message);
        return;
    }
    PyErr_SetString(error_class, message);
    Py_DECREF(error_class);
}

static PyObject* _vallis_wrap_as_oe_skew_grid(OESystem::OESkewGrid* grid) {
    if (!grid) {
        Py_RETURN_NONE;
    }
    PyObject* oegrid_mod = PyImport_ImportModule("openeye.oegrid");
    if (!oegrid_mod) {
        delete grid;
        return NULL;
    }
    PyObject* grid_cls = PyObject_GetAttrString(oegrid_mod, "OESkewGrid");
    Py_DECREF(oegrid_mod);
    if (!grid_cls) {
        delete grid;
        return NULL;
    }
    PyObject* oe_grid = PyObject_CallNoArgs(grid_cls);
    Py_DECREF(grid_cls);
    if (!oe_grid) {
        delete grid;
        return NULL;
    }
    // The class is looked up on each call and can be replaced, so 'this' gets
    // the same SWIG pointer and type-name checks as in _vallis_wrap_as_oe_grid
    // before its pointer is used. They cannot catch a correct-typed object
    // whose 'this' was reassigned to another OESkewGrid.
    PyObject* thisAttr = PyObject_GetAttrString(oe_grid, "this");
    if (!thisAttr) {
        Py_DECREF(oe_grid);
        delete grid;
        return NULL;
    }
    if (!_vallis_is_swig_pointer(thisAttr)) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not a SWIG pointer");
        return NULL;
    }
    const swig_type_info* this_type = ((SwigPyObject*)thisAttr)->ty;
    if (!this_type || !this_type->name ||
        strcmp(this_type->name, _VALLIS_OE_SKEW_GRID_SWIG_NAME) != 0) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not an OESkewGrid");
        return NULL;
    }
    OESystem::OESkewGrid* dest =
        reinterpret_cast<OESystem::OESkewGrid*>(((_SwigPyObjectCompat*)thisAttr)->ptr);
    if (dest == NULL) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError, "failed to access the wrapped OESkewGrid");
        return NULL;
    }

    /* Copy the value into the Python-side grid rather than swapping pointers.
       The grid under `thisAttr` was allocated inside OpenEye's shared library;
       deleting it here would run this module's operator delete on another
       runtime's allocation, and pointing it at our grid would then have
       OpenEye's destructor free our memory. Each allocation is released by the
       allocator that made it.

       Assignment, not an element loop: `oe_grid` is default-constructed above,
       so it starts 1x1x1; an element loop would copy exactly one value.
       operator= resizes the destination and copies dimensions, the unit cell,
       the space group, midpoints, title and data together.

       The out typemap is emitted outside SWIG's generated try/catch, so an
       exception here would reach CPython unhandled and abort the interpreter.
       operator= can throw std::bad_alloc during reallocation. */
    try {
        *dest = *grid;
    } catch (const std::bad_alloc&) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        return PyErr_NoMemory();
    } catch (const std::exception& e) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError, e.what());
        return NULL;
    } catch (...) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError, "unknown C++ exception while copying the grid");
        return NULL;
    }

    /* Validate the copy. operator= routes through OpenEye's geometry
       setters, which reject values they cannot represent by returning false
       rather than throwing, and operator= ignores that return. The destination
       then silently keeps its default 1x1x1 geometry.

       same_grid_geometry cannot answer "different" for that 1x1x1 destination
       -- it throws GridError, because a one-node axis has no derivable node
       interval. So the comparison runs under a catch: on the failure this
       block exists to detect, the throw is the detection, and any other
       exception it raises is equally a reason not to hand the grid back. */
    bool copy_ok = false;
    bool cell_failure = false;
    std::string detail;
    try {
        copy_ok = vallis::chem::grid::same_grid_geometry(*dest, *grid) &&
                  dest->HasUnitCell() == grid->HasUnitCell() &&
                  dest->HasSpaceGroup() == grid->HasSpaceGroup() &&
                  dest->GetSize() == grid->GetSize();
        if (copy_ok && dest->HasSpaceGroup()) {
            copy_ok = dest->GetSpaceGroup() == grid->GetSpaceGroup();
        }
    } catch (const vallis::chem::grid::CellError& e) {
        /* The source grid's own sampling is unrepresentable -- read_map can be
           handed such a file. Nothing about the copy failed, so this is
           reported as the CellError the grid module documents for
           non-axis-aligned sampling rather than as a copy failure. */
        copy_ok = false;
        cell_failure = true;
        detail = e.what();
    } catch (const std::exception& e) {
        copy_ok = false;
        detail = e.what();
    } catch (...) {
        copy_ok = false;
        detail = "unknown C++ exception";
    }
    if (!copy_ok) {
        /* This runs after the %exception-protected call has returned, so the
           class is chosen here or the failure escapes as a bare RuntimeError
           that `except vallis.chem.grid.Error` cannot catch. */
        char errmsg[512];
        if (cell_failure) {
            /* The dimensions match on this path -- reporting them would point
               at a copy that did not fail. */
            std::snprintf(errmsg, sizeof(errmsg), "%s", detail.c_str());
        } else {
            std::snprintf(errmsg, sizeof(errmsg),
                          "Grid geometry copy failed: source is %ux%ux%u size=%u, "
                          "destination is %ux%ux%u size=%u%s%s",
                          grid->GetXDim(), grid->GetYDim(), grid->GetZDim(), grid->GetSize(),
                          dest->GetXDim(), dest->GetYDim(), dest->GetZDim(), dest->GetSize(),
                          detail.empty() ? "" : "; ", detail.c_str());
        }
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        _vallis_set_grid_copy_error(cell_failure, errmsg);
        return NULL;
    }

    /* We own `grid`; the Python object owns `dest` and always has. */
    delete grid;
    Py_DECREF(thisAttr);
    return oe_grid;
}
%}

// ============================================================================
// Typemap generator macros
// ============================================================================

// Generate const-ref and non-const-ref typemaps for a cross-runtime OpenEye type.
// CPP_TYPE: fully qualified C++ type (e.g., OEChem::OEMolBase)
// CHECKER:  isinstance checker function name
// ERR_MSG:  error message on type mismatch
%define OE_CROSS_RUNTIME_REF_TYPEMAPS(CPP_TYPE, CHECKER, ERR_MSG)

%typemap(in) const CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (CHECKER($input)) {
            argp = _vallis_extract_swig_ptr($input);
            if (argp) res = SWIG_OK;
            else if (PyErr_Occurred()) SWIG_fail;
        }
    }
    if (!SWIG_IsOK(res)) {
        SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
    }
    if (!argp) {
        SWIG_exception_fail(SWIG_NullReferenceError, "Null reference.");
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}

%typemap(typecheck, precedence=10) const CPP_TYPE& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
}

%typemap(in) CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (CHECKER($input)) {
            argp = _vallis_extract_swig_ptr($input);
            if (argp) res = SWIG_OK;
            else if (PyErr_Occurred()) SWIG_fail;
        }
    }
    if (!SWIG_IsOK(res)) {
        SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
    }
    if (!argp) {
        SWIG_exception_fail(SWIG_NullReferenceError, "Null reference.");
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}

%typemap(typecheck, precedence=10) CPP_TYPE& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
}

%enddef

// Generate nullable-pointer typemaps (accepts None) for a cross-runtime type.
%define OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(CPP_TYPE, CHECKER, ERR_MSG)

%typemap(in) const CPP_TYPE* (void *argp = 0, int res = 0) {
    if ($input == Py_None) {
        $1 = NULL;
    } else {
        res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
        if (!SWIG_IsOK(res)) {
            if (CHECKER($input)) {
                argp = _vallis_extract_swig_ptr($input);
                if (argp) res = SWIG_OK;
                else if (PyErr_Occurred()) SWIG_fail;
            }
        }
        if (!SWIG_IsOK(res)) {
            SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
        }
        $1 = reinterpret_cast< $1_ltype >(argp);
    }
}

%typemap(typecheck, precedence=10) const CPP_TYPE* {
    if ($input == Py_None) {
        $1 = 1;
    } else {
        void *vptr = 0;
        int res = SWIG_ConvertPtr($input, &vptr, $descriptor, 0);
        $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
    }
}

%enddef

// ============================================================================
// Typemap declarations for all OpenEye types
// ============================================================================
// Each type gets const-ref and non-const-ref typemaps. Types that commonly
// appear as optional parameters also get nullable-pointer typemaps.
// These are inert until a wrapped function signature uses the type.

// ---- Molecule hierarchy (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolBase,    _vallis_is_oemolbase,    "Expected OEMolBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMCMolBase,  _vallis_is_oemcmolbase,  "Expected OEMCMolBase-derived object (OEMCMolBase or OEMol).")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMol,        _vallis_is_oemol,        "Expected OEMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEGraphMol,   _vallis_is_oegraphmol,   "Expected OEGraphMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEQMol,       _vallis_is_oeqmol,       "Expected OEQMol object.")

// ---- Atom / bond / conformer / residue / match (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEAtomBase,   _vallis_is_oeatombase,   "Expected OEAtomBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEBondBase,   _vallis_is_oebondbase,   "Expected OEBondBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEConfBase,   _vallis_is_oeconfbase,   "Expected OEConfBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEResidue,    _vallis_is_oeresidue,    "Expected OEResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMatchBase,  _vallis_is_oematchbase,  "Expected OEMatchBase-derived object.")

// ---- Molecule I/O (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolistream,  _vallis_is_oemolistream, "Expected oemolistream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolostream,  _vallis_is_oemolostream, "Expected oemolostream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolDatabase, _vallis_is_oemoldatabase,"Expected OEMolDatabase object.")

// ---- Reactions (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEUniMolecularRxn, _vallis_is_oeunimolecularrxn, "Expected OEUniMolecularRxn object.")

// ---- Platform streams (OEPlatform) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeifstream, _vallis_is_oeifstream, "Expected oeifstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeofstream, _vallis_is_oeofstream, "Expected oeofstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeisstream, _vallis_is_oeisstream, "Expected oeisstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeosstream, _vallis_is_oeosstream, "Expected oeosstream object.")

// ---- Records (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OERecord,    _vallis_is_oerecord,    "Expected OERecord object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEMolRecord, _vallis_is_oemolrecord, "Expected OEMolRecord object.")

// ---- Bio / hierarchy (OEBio) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEDesignUnit,   _vallis_is_oedesignunit, "Expected OEDesignUnit object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierView,     _vallis_is_oehierview,   "Expected OEHierView object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierResidue,  _vallis_is_oehierresidue,"Expected OEHierResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierFragment,  _vallis_is_oehierfragment,"Expected OEHierFragment object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierChain,    _vallis_is_oehierchain,  "Expected OEHierChain object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHint,          _vallis_is_oeinteractionhint,          "Expected OEInteractionHint object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHintContainer, _vallis_is_oeinteractionhintcontainer, "Expected OEInteractionHintContainer object.")

// ---- Grid (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEScalarGrid, _vallis_is_oescalargrid, "Expected OEScalarGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEScalarGrid, _vallis_is_oescalargrid, "Expected OEScalarGrid or None.")

// OEScalarGrid return-type typemap (wraps C++ grid as native openeye.oegrid object)
%typemap(out) OESystem::OEScalarGrid* {
    $result = _vallis_wrap_as_oe_grid($1);
    if (!$result) SWIG_fail;
}

// OEAtomBondSet return-type typemap (wraps a heap C++ set as a native
// openeye.oechem object, which takes ownership of it)
%typemap(out) OEChem::OEAtomBondSet* {
    $result = _vallis_wrap_as_oe_atombondset($1);
    if (!$result) SWIG_fail;
}

OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OESkewGrid, _vallis_is_oeskewgrid, "Expected OESkewGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OESkewGrid, _vallis_is_oeskewgrid, "Expected OESkewGrid or None.")

// OESkewGrid return-type typemap (copies a heap C++ grid into a native
// openeye.oegrid object and deletes the C++ grid)
%typemap(out, fragment="_vallis_wrap_as_oe_skew_grid") OESystem::OESkewGrid* {
    $result = _vallis_wrap_as_oe_skew_grid($1);
    if (!$result) SWIG_fail;
}

// ---- Predicates (OESystem) ----
// An optional atom mask, such as the mask parameter of vallis-bio's density
// scores.
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEUnaryPredicate<OEChem::OEAtomBase>, _vallis_is_oeunaryatompred, "Expected OEUnaryAtomPred or None for mask parameter.")
// A required atom predicate, such as the component predicates of io's
// MaestroDesignUnitReader.
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEUnaryPredicate<OEChem::OEAtomBase>, _vallis_is_oeunaryatompred, "Expected OEUnaryAtomPred object.")

// ---- Docking (OEDocking) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEDocking::OEReceptor, _vallis_is_oereceptor, "Expected OEReceptor object.")
