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
    class OERecord;
    class OEMolRecord;
}

// ============================================================================
// Cross-runtime SWIG compatibility layer
// ============================================================================
// OpenEye's Python bindings use SWIG runtime v4; our module uses v5.
// Since the runtimes are separate, SWIG_TypeQuery cannot access OpenEye types.
// An OpenEye object is accepted only when it is an instance of the expected
// Python class and the SWIG type record of its 'this' names a class in that
// type's allowlist. Python class metadata cannot decide this on its own: the
// module attribute can be rebound and __module__ and __name__ are assignable.
// Only then is the void* read directly from the SwigPyObject struct, whose
// leading fields are the same in both runtimes.
//
// This approach enables passing OpenEye objects between Python and C++ without
// serialization. The macros below generate the boilerplate for each type.

%{
// The leading fields of SwigPyObject. SWIG 4.5.1's runtime declares
// {PyObject_HEAD; void *ptr; swig_type_info *ty; int own; PyObject *next; ...},
// and OpenEye's v4 runtime has the same prefix (its type's __basicsize__ is 48:
// the head, ptr, ty, own and next). Only these fields are read or written.
struct _SwigTypeInfoCompat {
    const char *name;  // mangled type name, the first field of swig_type_info
};

struct _SwigPyObjectCompat {
    PyObject_HEAD
    void *ptr;
    const _SwigTypeInfoCompat *ty;
    int own;
};

/// True when obj is a SWIG pointer object whose memory can be read through
/// _SwigPyObjectCompat. Our own runtime's type is compared by identity. OpenEye
/// creates one heap type per extension module and the stable ABI hides tp_name,
/// so its types can only be recognised by shape: named "SwigPyObject", not
/// garbage-collected, large enough to hold ptr, ty and own, and derived directly
/// from object. Every class a Python class statement or type() creates has
/// Py_TPFLAGS_HAVE_GC, so Python code cannot forge such a type; the __base__
/// condition also refuses a Python subclass of a real SWIG pointer type. Any
/// lookup failure rejects.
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

/// Check an OpenEye proxy's 'this' before its pointer is used. 'this' must be a
/// SWIG pointer object, which a caller-overridden 'this' need not be (casting
/// such an object to the SWIG layout would crash the interpreter), and its SWIG
/// type must be one of swig_names, a NULL-terminated list of mangled names (a
/// real OpenEye object of another class passes every Python-level check once a
/// module attribute is rebound). With require_own, 'this' must also own its C++
/// object: a shared or disowned instance belongs to someone else, so it must
/// not be deleted or replaced. Sets a TypeError naming class_name and returns
/// false when any check fails.
static bool _vallis_check_swig_this(PyObject* thisAttr, const char* const* swig_names,
                                    const char* class_name, bool require_own) {
    if (!_vallis_is_swig_pointer(thisAttr)) {
        PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not a SWIG pointer");
        return false;
    }
    const _SwigPyObjectCompat* swig_this = (const _SwigPyObjectCompat*)thisAttr;
    const char* type_name = swig_this->ty ? swig_this->ty->name : NULL;
    bool listed = false;
    for (const char* const* name = swig_names; type_name && *name; ++name) {
        if (strcmp(type_name, *name) == 0) {
            listed = true;
            break;
        }
    }
    if (!listed) {
        PyErr_Format(PyExc_TypeError, "OpenEye object's 'this' is not an %s (SWIG type %s)",
                     class_name, type_name ? type_name : "unknown");
        return false;
    }
    if (require_own && !swig_this->own) {
        PyErr_Format(PyExc_TypeError,
                     "OpenEye %s does not have ownership of its C++ object (a shared or "
                     "disowned instance), so it cannot be replaced",
                     class_name);
        return false;
    }
    return true;
}

/// Read the C++ pointer out of an OpenEye proxy's 'this'. Returns NULL with no
/// Python error when there is no 'this', and NULL with a TypeError set when
/// _vallis_check_swig_this refuses 'this' for swig_names.
static void* _vallis_extract_swig_ptr(PyObject* obj, const char* const* swig_names,
                                      const char* class_name) {
    PyObject* thisAttr = PyObject_GetAttrString(obj, "this");
    if (!thisAttr) {
        PyErr_Clear();
        return NULL;
    }
    void* ptr = _vallis_check_swig_this(thisAttr, swig_names, class_name, false)
                    ? ((_SwigPyObjectCompat*)thisAttr)->ptr
                    : NULL;
    Py_DECREF(thisAttr);
    return ptr;
}

// ---- Type checker generator macro ----
// Generates a cached isinstance checker for an OpenEye Python type, and an
// extractor that reads the object's pointer after checking its SWIG type.
// TAG:    identifier suffix (e.g., oemolbase); defines _vallis_is_<TAG> and
//         _vallis_extract_<TAG>
// MODULE: Python module string (e.g., "openeye.oechem")
// CLASS:  Python class name string (e.g., "OEMolBase")
// ...:    the allowlist, the SWIG mangled names whose pointers are accepted
//
// Each allowlist is the named class and every OpenEye proxy class derived from
// it, in all of OpenEye's Python modules, as SWIG mangles their C++ names (the
// "Proxy of C++ <name> class." docstrings in openeye/<module>.py, OpenEye
// Toolkits 2026.1). The proxies of OEGraphMol, OEMol and OEQMol wrap
// OEGraphMolWrapper, OEMolWrapper and OEQMolWrapper, so those are the names
// their objects carry. A legitimate class missing from an allowlist raises
// "is not an <CLASS> (SWIG type <name>)", which a failing test shows; it never
// reaches the pointer cast. A class the module lacks matches nothing.
//
// The macro stays defined so that an including module can add a checker for a
// type only it needs (fingerprint.i adds OEFingerPrint).
#define DEFINE_OE_TYPE_CHECKER(TAG, MODULE, CLASS, ...) \
    static const char* const _vallis_oe_##TAG##_swig_names[] = {__VA_ARGS__, NULL}; \
    static PyObject* _vallis_oe_##TAG##_type = NULL; \
    static bool _vallis_is_##TAG(PyObject* obj) { \
        if (!_vallis_oe_##TAG##_type) { \
            PyObject* mod = PyImport_ImportModule(MODULE); \
            if (mod) { \
                _vallis_oe_##TAG##_type = PyObject_GetAttrString(mod, CLASS); \
                Py_DECREF(mod); \
            } \
            if (!_vallis_oe_##TAG##_type) { \
                PyErr_Clear(); \
                return false; \
            } \
        } \
        return PyObject_IsInstance(obj, _vallis_oe_##TAG##_type) == 1; \
    } \
    static void* _vallis_extract_##TAG(PyObject* obj) { \
        return _vallis_extract_swig_ptr(obj, _vallis_oe_##TAG##_swig_names, CLASS); \
    }

// ---- Molecule types (openeye.oechem) ----
// OEConfBase and OEQMolBase derive from OEMolBase.
DEFINE_OE_TYPE_CHECKER(oemolbase,    "openeye.oechem", "OEMolBase",
                       "_p_OEChem__OEMolBase", "_p_OEChem__OEMCMolBase",
                       "_p_OEChem__OEQMolBase", "_p_OEChem__OEConfBase",
                       "_p_OEGraphMolWrapper", "_p_OEMolWrapper", "_p_OEQMolWrapper")
DEFINE_OE_TYPE_CHECKER(oemcmolbase,  "openeye.oechem", "OEMCMolBase",
                       "_p_OEChem__OEMCMolBase", "_p_OEMolWrapper")
DEFINE_OE_TYPE_CHECKER(oemol,        "openeye.oechem", "OEMol",       "_p_OEMolWrapper")
DEFINE_OE_TYPE_CHECKER(oegraphmol,   "openeye.oechem", "OEGraphMol",  "_p_OEGraphMolWrapper")
DEFINE_OE_TYPE_CHECKER(oeqmol,       "openeye.oechem", "OEQMol",      "_p_OEQMolWrapper")

// ---- Atom / bond / conformer / residue (openeye.oechem) ----
// OEAlignmentResult (openeye.oedepict) derives from OEMatchBase.
DEFINE_OE_TYPE_CHECKER(oeatombase,   "openeye.oechem", "OEAtomBase",
                       "_p_OEChem__OEAtomBase", "_p_OEChem__OEQAtomBase")
DEFINE_OE_TYPE_CHECKER(oebondbase,   "openeye.oechem", "OEBondBase",
                       "_p_OEChem__OEBondBase", "_p_OEChem__OEQBondBase")
DEFINE_OE_TYPE_CHECKER(oeconfbase,   "openeye.oechem", "OEConfBase",  "_p_OEChem__OEConfBase")
DEFINE_OE_TYPE_CHECKER(oeresidue,    "openeye.oechem", "OEResidue",   "_p_OEChem__OEResidue")
DEFINE_OE_TYPE_CHECKER(oematchbase,  "openeye.oechem", "OEMatchBase",
                       "_p_OEChem__OEMatchBase", "_p_OEChem__OEMatch",
                       "_p_OEDepict__OEAlignmentResult")

// ---- Molecule I/O (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolistream, "openeye.oechem", "oemolistream", "_p_OEChem__oemolistream")
DEFINE_OE_TYPE_CHECKER(oemolostream, "openeye.oechem", "oemolostream", "_p_OEChem__oemolostream")
DEFINE_OE_TYPE_CHECKER(oemoldatabase,"openeye.oechem", "OEMolDatabase","_p_OEChem__OEMolDatabase")

// ---- Reactions (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeunimolecularrxn, "openeye.oechem", "OEUniMolecularRxn",
                       "_p_OEChem__OEUniMolecularRxn")

// ---- Platform streams (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeifstream,   "openeye.oechem", "oeifstream", "_p_OEPlatform__oeifstream")
DEFINE_OE_TYPE_CHECKER(oeofstream,   "openeye.oechem", "oeofstream",
                       "_p_OEPlatform__oeofstream", "_p_OEPlatform__oeiofstream")
DEFINE_OE_TYPE_CHECKER(oeisstream,   "openeye.oechem", "oeisstream", "_p_OEPlatform__oeisstream")
DEFINE_OE_TYPE_CHECKER(oeosstream,   "openeye.oechem", "oeosstream", "_p_OEPlatform__oeosstream")

// ---- Records (openeye.oechem) ----
// OpenEye wraps these from the OEDataFlow namespace.
DEFINE_OE_TYPE_CHECKER(oerecord,     "openeye.oechem", "OERecord",
                       "_p_OEDataFlow__OERecord", "_p_OEDataFlow__OEMolRecord")
DEFINE_OE_TYPE_CHECKER(oemolrecord,  "openeye.oechem", "OEMolRecord", "_p_OEDataFlow__OEMolRecord")

// ---- Bio / hierarchy (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oedesignunit, "openeye.oechem", "OEDesignUnit", "_p_OEBio__OEDesignUnit")
DEFINE_OE_TYPE_CHECKER(oehierview,   "openeye.oechem", "OEHierView",   "_p_OEBio__OEHierView")
DEFINE_OE_TYPE_CHECKER(oehierresidue,"openeye.oechem", "OEHierResidue","_p_OEBio__OEHierResidue")
DEFINE_OE_TYPE_CHECKER(oehierfragment,"openeye.oechem","OEHierFragment","_p_OEBio__OEHierFragment")
DEFINE_OE_TYPE_CHECKER(oehierchain,  "openeye.oechem", "OEHierChain",  "_p_OEBio__OEHierChain")
DEFINE_OE_TYPE_CHECKER(oeinteractionhint,          "openeye.oechem", "OEInteractionHint",
                       "_p_OEBio__OEInteractionHint")
DEFINE_OE_TYPE_CHECKER(oeinteractionhintcontainer, "openeye.oechem", "OEInteractionHintContainer",
                       "_p_OEBio__OEInteractionHintContainer")

// ---- Grid (openeye.oegrid) ----
DEFINE_OE_TYPE_CHECKER(oescalargrid, "openeye.oegrid", "OEScalarGrid", "_p_OESystem__OEScalarGrid")

// ---- Docking (openeye.oedocking) ----
// OpenEye Toolkits 2026.1 has no OEReceptor class, so this checker never
// matches; the name is SWIG's mangling of the C++ type the typemap names.
DEFINE_OE_TYPE_CHECKER(oereceptor,   "openeye.oedocking", "OEReceptor", "_p_OEDocking__OEReceptor")

// ---- OEScalarGrid return-type helper (zero-copy pointer swap) ----
// The swap deletes the old pointer as an OEScalarGrid, so only that exact SWIG
// type is accepted, not a derived class. If a future OpenEye release renames
// it, every grid read raises "is not an OEScalarGrid" and the grid tests in
// tests/python/io/test_handoff.py fail.
static const char* const _VALLIS_OE_SCALAR_GRID_SWIG_NAMES[] = {"_p_OESystem__OEScalarGrid", NULL};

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
    // can be replaced, by another class or by a factory that returns a shared
    // instance, so 'this' must pass _vallis_check_swig_this, ownership included,
    // before anything is deleted or replaced. The AttributeError from a missing
    // 'this' stays set: returning NULL without an error surfaces as SystemError.
    PyObject* thisAttr = PyObject_GetAttrString(oe_grid, "this");
    if (!thisAttr) {
        Py_DECREF(oe_grid);
        delete grid;
        return NULL;
    }
    if (!_vallis_check_swig_this(thisAttr, _VALLIS_OE_SCALAR_GRID_SWIG_NAMES, "OEScalarGrid", true)) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        return NULL;
    }
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    delete reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
    swig_this->ptr = grid;
    Py_DECREF(thisAttr);
    return oe_grid;
}

// ---- OEAtomBondSet return-type helper (zero-copy pointer swap) ----
// Exact, as for the grid: the swap deletes the old pointer as an
// OEAtomBondSet. If a future OpenEye release renames it, every atom-bond-set
// return raises "is not an OEAtomBondSet" and the atom-bond-set tests in
// tests/python/select/test_bindings.py fail.
static const char* const _VALLIS_OE_ATOM_BOND_SET_SWIG_NAMES[] = {"_p_OEChem__OEAtomBondSet", NULL};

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
    if (!_vallis_check_swig_this(thisAttr, _VALLIS_OE_ATOM_BOND_SET_SWIG_NAMES, "OEAtomBondSet",
                                 true)) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_abset);
        delete abset;
        return NULL;
    }
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    delete reinterpret_cast<OEChem::OEAtomBondSet*>(swig_this->ptr);
    swig_this->ptr = abset;
    Py_DECREF(thisAttr);
    return oe_abset;
}
%}

// ============================================================================
// Typemap generator macros
// ============================================================================

// Generate const-ref and non-const-ref typemaps for a cross-runtime OpenEye type.
// CPP_TYPE: fully qualified C++ type (e.g., OEChem::OEMolBase)
// TAG:      the DEFINE_OE_TYPE_CHECKER tag whose isinstance checker and extractor
//           the typemaps call (e.g., oemolbase)
// ERR_MSG:  error message on type mismatch
%define OE_CROSS_RUNTIME_REF_TYPEMAPS(CPP_TYPE, TAG, ERR_MSG)

%typemap(in) const CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (_vallis_is_##TAG($input)) {
            argp = _vallis_extract_##TAG($input);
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
    $1 = SWIG_IsOK(res) ? 1 : _vallis_is_##TAG($input) ? 1 : 0;
}

%typemap(in) CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (_vallis_is_##TAG($input)) {
            argp = _vallis_extract_##TAG($input);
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
    $1 = SWIG_IsOK(res) ? 1 : _vallis_is_##TAG($input) ? 1 : 0;
}

%enddef

// Generate nullable-pointer typemaps (accepts None) for a cross-runtime type.
%define OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(CPP_TYPE, TAG, ERR_MSG)

%typemap(in) const CPP_TYPE* (void *argp = 0, int res = 0) {
    if ($input == Py_None) {
        $1 = NULL;
    } else {
        res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
        if (!SWIG_IsOK(res)) {
            if (_vallis_is_##TAG($input)) {
                argp = _vallis_extract_##TAG($input);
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
        $1 = SWIG_IsOK(res) ? 1 : _vallis_is_##TAG($input) ? 1 : 0;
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
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolBase,    oemolbase,    "Expected OEMolBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMCMolBase,  oemcmolbase,  "Expected OEMCMolBase-derived object (OEMCMolBase or OEMol).")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMol,        oemol,        "Expected OEMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEGraphMol,   oegraphmol,   "Expected OEGraphMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEQMol,       oeqmol,       "Expected OEQMol object.")

// ---- Atom / bond / conformer / residue / match (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEAtomBase,   oeatombase,   "Expected OEAtomBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEBondBase,   oebondbase,   "Expected OEBondBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEConfBase,   oeconfbase,   "Expected OEConfBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEResidue,    oeresidue,    "Expected OEResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMatchBase,  oematchbase,  "Expected OEMatchBase-derived object.")

// ---- Molecule I/O (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolistream,  oemolistream, "Expected oemolistream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolostream,  oemolostream, "Expected oemolostream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolDatabase, oemoldatabase,"Expected OEMolDatabase object.")

// ---- Reactions (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEUniMolecularRxn, oeunimolecularrxn, "Expected OEUniMolecularRxn object.")

// ---- Platform streams (OEPlatform) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeifstream, oeifstream, "Expected oeifstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeofstream, oeofstream, "Expected oeofstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeisstream, oeisstream, "Expected oeisstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeosstream, oeosstream, "Expected oeosstream object.")

// ---- Records (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OERecord,    oerecord,    "Expected OERecord object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEMolRecord, oemolrecord, "Expected OEMolRecord object.")

// ---- Bio / hierarchy (OEBio) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEDesignUnit,   oedesignunit, "Expected OEDesignUnit object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierView,     oehierview,   "Expected OEHierView object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierResidue,  oehierresidue,"Expected OEHierResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierFragment,  oehierfragment,"Expected OEHierFragment object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierChain,    oehierchain,  "Expected OEHierChain object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHint,          oeinteractionhint,          "Expected OEInteractionHint object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHintContainer, oeinteractionhintcontainer, "Expected OEInteractionHintContainer object.")

// ---- Grid (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEScalarGrid, oescalargrid, "Expected OEScalarGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEScalarGrid, oescalargrid, "Expected OEScalarGrid or None.")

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

// ---- Docking (OEDocking) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEDocking::OEReceptor, oereceptor, "Expected OEReceptor object.")
