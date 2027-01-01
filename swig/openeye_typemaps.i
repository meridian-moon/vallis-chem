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

// ---- Predicates (openeye.oechem) ----
// OEAndAtom, OEOrAtom, OENotAtom, PyAtomPredicate and Python subclasses are directors, whose
// objects carry the base class's name.
DEFINE_OE_TYPE_CHECKER(oeunaryatompred, "openeye.oechem", "OEUnaryAtomPred",
                       "_p_OESystem__OEUnaryPredicateT_OEChem__OEAtomBase_t",
                       "_p_OEBio__OEAtomMatchResidue", "_p_OEBio__OEHasAlternateLocation",
                       "_p_OEBio__OEHasPDBAtomIndex", "_p_OEBio__OEHasSecondaryStructure",
                       "_p_OEBio__OEIsAlphaCarbon", "_p_OEBio__OEIsBackboneAtom",
                       "_p_OEBio__OEIsCTerminalAtom", "_p_OEBio__OEIsHetAtom",
                       "_p_OEBio__OEIsNTerminalAtom", "_p_OEBio__OEIsNucleicAcidBase",
                       "_p_OEBio__OEIsNucleicAcidPhosphate", "_p_OEBio__OEIsNucleicAcidSugar",
                       "_p_OEBio__OEIsStandardAminoAcid", "_p_OEBio__OEIsStandardNucleicAcid",
                       "_p_OEBio__OEIsWater", "_p_OEChem__OEAtomIsInAgent",
                       "_p_OEChem__OEAtomIsInChain", "_p_OEChem__OEAtomIsInProduct",
                       "_p_OEChem__OEAtomIsInReactant", "_p_OEChem__OEAtomIsInResidue",
                       "_p_OEChem__OEAtomIsInRing", "_p_OEChem__OEHasAlphaBetaUnsat",
                       "_p_OEChem__OEHasAnisou", "_p_OEChem__OEHasAtomName",
                       "_p_OEChem__OEHasAtomStereoSpecified", "_p_OEChem__OEHasAtomicNum",
                       "_p_OEChem__OEHasChainID", "_p_OEChem__OEHasFormalCharge",
                       "_p_OEChem__OEHasFragmentNumber", "_p_OEChem__OEHasHvyDegree",
                       "_p_OEChem__OEHasIdxT_OEChem__OEAtomBase_t", "_p_OEChem__OEHasMapIdx",
                       "_p_OEChem__OEHasResidueNumber",
                       "_p_OEChem__OEIdxSelectedT_OEChem__OEAtomBase_t",
                       "_p_OEChem__OEIsAromaticAtom", "_p_OEChem__OEIsAtomHybridization",
                       "_p_OEChem__OEIsBridgeHead", "_p_OEChem__OEIsCAlpha",
                       "_p_OEChem__OEIsCarbon", "_p_OEChem__OEIsChiralAtom",
                       "_p_OEChem__OEIsHalide", "_p_OEChem__OEIsHalogen", "_p_OEChem__OEIsHeavy",
                       "_p_OEChem__OEIsHetero", "_p_OEChem__OEIsHydrogen",
                       "_p_OEChem__OEIsInvertibleNitrogen",
                       "_p_OEChem__OEIsMemberPtrT_OEChem__OEAtomBase_t", "_p_OEChem__OEIsMetal",
                       "_p_OEChem__OEIsNitrogen", "_p_OEChem__OEIsNonRingAtomDoubleBondedToRing",
                       "_p_OEChem__OEIsOxygen", "_p_OEChem__OEIsPhosphorus",
                       "_p_OEChem__OEIsPolar", "_p_OEChem__OEIsPolarHydrogen",
                       "_p_OEChem__OEIsRGroup", "_p_OEChem__OEIsSulfur",
                       "_p_OEChem__OEIsTermHeavyAtom", "_p_OEChem__OEIsValidAtomValence",
                       "_p_OEChem__OEIsValidMDLAtomValence",
                       "_p_OEChem__OEMatchFuncT_OEChem__OEAtomBase_t", "_p_OEChem__OENthAtom",
                       "_p_OEChem__OEPartPredTT_OEChem__OEAtomBase_t",
                       "_p_OEProton__HasAdjTypeAtNeutralpH", "_p_OEProton__HaspKaRange",
                       "_p_OEShape__OEIsColorAtomPred", "_p_OESpruce__OEIsModeledAtom",
                       "_p_OESystem__OEIsFalseT_OEChem__OEAtomBase_t",
                       "_p_OESystem__OEIsTrueT_OEChem__OEAtomBase_t",
                       "_p_OESystem__OEUnaryFalseT_OEChem__OEAtomBase_t",
                       "_p_OESystem__OEUnaryTrueT_OEChem__OEAtomBase_t")

// ---- Grid (openeye.oegrid) ----
DEFINE_OE_TYPE_CHECKER(oescalargrid, "openeye.oegrid", "OEScalarGrid", "_p_OESystem__OEScalarGrid")
DEFINE_OE_TYPE_CHECKER(oeskewgrid, "openeye.oegrid", "OESkewGrid", "_p_OESystem__OESkewGrid")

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
// _VALLIS_OE_SCALAR_GRID_SWIG_NAMES. A rename makes every grid return raise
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

OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OESkewGrid, oeskewgrid, "Expected OESkewGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OESkewGrid, oeskewgrid, "Expected OESkewGrid or None.")

// OESkewGrid return-type typemap (copies a heap C++ grid into a native
// openeye.oegrid object and deletes the C++ grid)
%typemap(out, fragment="_vallis_wrap_as_oe_skew_grid") OESystem::OESkewGrid* {
    $result = _vallis_wrap_as_oe_skew_grid($1);
    if (!$result) SWIG_fail;
}

// ---- Predicates (OESystem) ----
// An optional atom mask, such as the mask parameter of vallis-bio's density
// scores.
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEUnaryPredicate<OEChem::OEAtomBase>, oeunaryatompred, "Expected OEUnaryAtomPred or None for mask parameter.")
// A required atom predicate, such as the component predicates of io's
// MaestroDesignUnitReader.
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEUnaryPredicate<OEChem::OEAtomBase>, oeunaryatompred, "Expected OEUnaryAtomPred object.")

// ---- Docking (OEDocking) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEDocking::OEReceptor, oereceptor, "Expected OEReceptor object.")

// ============================================================================
// Molecule lists
// ============================================================================
// A vector of OEMolBase pointers borrows the Python-owned molecules for the
// call; a vector of shared_ptr<OEMol> copies each one, because the C++ side
// does not own the Python objects. Each conversion takes a Python list, reads
// it through a tuple copy (an item's checks can run Python code that resizes
// the list), and holds that tuple until the wrapper's freearg, so for the whole
// call emptying the caller's list cannot free a molecule. A wrapper that
// releases the GIL lets another thread do exactly that mid-call. Nothing here
// protects a pointer kept after the call returns.
//
// An item is accepted only when it is an instance of the expected OpenEye class
// and the SWIG type of its 'this' is in that class's allowlist (see
// _vallis_check_swig_this). The 'this' each pointer was read from is held as
// long as the pointer is used: a 'this' produced anew on each read owns its C++
// object, and nothing but that reference keeps the object alive.
//
// The typechecks test list-ness only. A wrapped constructor with a defaulted
// options argument has a dispatcher in front of its two forms, and a typecheck
// that refused a bad element there would replace the conversion's positional
// message with the dispatcher's generic one.

%{
#include <exception>
#include <memory>
#include <new>
#include <stdexcept>
#include <vector>

/// Releases a reference when it goes out of scope, which a typemap's jump to
/// fail: does too. Holds the GIL's precondition of the code around it.
struct _VallisHeldRef {
    PyObject* ref;
    explicit _VallisHeldRef(PyObject* held) : ref(held) {}
    ~_VallisHeldRef() { Py_XDECREF(ref); }
    _VallisHeldRef(const _VallisHeldRef&) = delete;
    _VallisHeldRef& operator=(const _VallisHeldRef&) = delete;
};

/// The name of an item's type for an error message, as a new reference, or
/// NULL with the error set when reading it raised something other than an
/// Exception (a KeyboardInterrupt, say), which must propagate.
inline PyObject* _vallis_item_type_name(PyObject* item) {
    PyObject* name = PyObject_GetAttrString((PyObject*)Py_TYPE(item), "__name__");
    if (!name && !PyErr_ExceptionMatches(PyExc_Exception)) {
        return NULL;
    }
    if (!name || !PyUnicode_Check(name)) {
        PyErr_Clear();
        Py_XDECREF(name);
        name = PyUnicode_FromString("<unnamed type>");
    }
    return name;
}

/// Raise TypeError("<noun> list item <index> is a <type><tail>"), marked with
/// the attribute _vallis_item_index, so that a caller that concatenated two
/// lists can name the item's position in the list it came from.
inline void _vallis_list_item_error(const char* noun, Py_ssize_t index, PyObject* item,
                                    const char* tail) {
    PyObject* name = _vallis_item_type_name(item);
    if (!name) {
        return;
    }
    PyObject* message = PyUnicode_FromFormat("%s list item %zd is a %U%s", noun, index, name,
                                             tail);
    Py_DECREF(name);
    if (!message) {
        return;
    }
    PyObject* error = PyObject_CallFunctionObjArgs(PyExc_TypeError, message, NULL);
    Py_DECREF(message);
    if (!error) {
        return;
    }
    PyObject* mark = PyLong_FromSsize_t(index);
    if (!mark || PyObject_SetAttrString(error, "_vallis_item_index", mark) < 0) {
        // The failure to mark is what surfaces, not an unmarked TypeError, which
        // a caller would read as an index into the wrong list.
        Py_XDECREF(mark);
        Py_DECREF(error);
        return;
    }
    Py_DECREF(mark);
    PyErr_SetObject(PyExc_TypeError, error);
    Py_DECREF(error);
}

/// Read the C++ pointer of one molecule list item. Returns the pointer with a
/// new reference to the 'this' it came from in *this_ref; or NULL with a Python
/// error set, which names the item when it is the item that is refused.
inline void* _vallis_molecule_item(PyObject* item, Py_ssize_t index, bool (*is_instance)(PyObject*),
                                   const char* const* swig_names, const char* class_name,
                                   PyObject** this_ref) {
    *this_ref = NULL;
    const bool instance = is_instance(item);
    // A check that raised has not answered, so its exception is the report.
    if (PyErr_Occurred()) {
        return NULL;
    }
    PyObject* tail = PyUnicode_FromFormat(", not an %s", class_name);
    if (!tail) {
        return NULL;
    }
    const char* tail_text = PyUnicode_AsUTF8AndSize(tail, NULL);
    if (!instance) {
        if (tail_text) {
            _vallis_list_item_error("molecule", index, item, tail_text);
        }
        Py_DECREF(tail);
        return NULL;
    }
    PyObject* this_attr = PyObject_GetAttrString(item, "this");
    if (!this_attr) {
        // An instance made by __new__ without __init__ has no 'this'. Anything
        // but an AttributeError raised while reading it propagates.
        if (PyErr_ExceptionMatches(PyExc_AttributeError)) {
            PyErr_Clear();
            _vallis_list_item_error("molecule", index, item, " that wraps no molecule");
        }
        Py_DECREF(tail);
        return NULL;
    }
    if (!_vallis_check_swig_this(this_attr, swig_names, class_name, false)) {
        PyErr_Clear();
        if (tail_text) {
            _vallis_list_item_error("molecule", index, item, tail_text);
        }
        Py_DECREF(tail);
        Py_DECREF(this_attr);
        return NULL;
    }
    Py_DECREF(tail);
    void* ptr = ((_SwigPyObjectCompat*)this_attr)->ptr;
    if (!ptr) {
        _vallis_list_item_error("molecule", index, item, " that wraps no molecule");
        Py_DECREF(this_attr);
        return NULL;
    }
    *this_ref = this_attr;
    return ptr;
}
%}

// The catch clauses for an allocation inside a typemap body. A typemap runs
// outside every %exception handler, which wraps only $action, so a
// std::bad_alloc escaping one would leave the wrapper as a C++ exception and
// terminate the interpreter. Follow a ``try`` with this. SWIG_exception_fail
// reaches ``fail:``, so the wrapper's freearg typemaps still run. WHAT
// completes "out of memory ...".
%define VALLIS_TYPEMAP_ALLOCATION_CATCH(WHAT)
catch (const std::bad_alloc&) {
    SWIG_exception_fail(SWIG_MemoryError, "out of memory " WHAT);
} catch (const std::length_error& e) {
    SWIG_exception_fail(SWIG_MemoryError, e.what());
} catch (const std::exception& e) {
    SWIG_exception_fail(SWIG_RuntimeError, e.what());
} catch (...) {
    SWIG_exception_fail(SWIG_RuntimeError, "Unknown C++ exception " WHAT);
}
%enddef

// ---- const std::vector<OEChem::OEMolBase*>& ----
// Every item borrowed, as an OEMolBase of whatever kind.
%typemap(in) const std::vector<OEChem::OEMolBase*>&
        (std::vector<OEChem::OEMolBase*> temp, PyObject* held = 0, PyObject* this_refs = 0) {
    if (!PyList_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError, "Expected a list of OEMolBase objects");
    }
    held = PyList_AsTuple($input);
    if (!held) {
        SWIG_fail;
    }
    {
        const Py_ssize_t size = PyTuple_Size(held);
        this_refs = PyTuple_New(size);
        if (!this_refs) {
            SWIG_fail;
        }
        try {
            temp.reserve(static_cast<std::size_t>(size));
        } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a molecule list")
        for (Py_ssize_t i = 0; i < size; ++i) {
            PyObject* this_ref = NULL;
            void* ptr = _vallis_molecule_item(PyTuple_GetItem(held, i), i, _vallis_is_oemolbase,
                                              _vallis_oe_oemolbase_swig_names, "OEMolBase",
                                              &this_ref);
            if (!ptr) {
                SWIG_fail;
            }
            // PyTuple_SetItem steals the reference, even when it fails.
            if (PyTuple_SetItem(this_refs, i, this_ref) < 0) {
                SWIG_fail;
            }
            try {
                temp.push_back(static_cast<OEChem::OEMolBase*>(ptr));
            } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a molecule list")
        }
    }
    $1 = &temp;
}

// Py_XDECREF needs the GIL: every %exception handler takes it back before the
// wrapper reaches freearg, on the fail: path as well as on success.
%typemap(freearg) const std::vector<OEChem::OEMolBase*>& {
    Py_XDECREF(held$argnum);
    Py_XDECREF(this_refs$argnum);
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) const std::vector<OEChem::OEMolBase*>& {
    $1 = PyList_Check($input) ? 1 : 0;
}

// ---- const std::vector<std::shared_ptr<OEChem::OEMol>>& ----
// Strict: every item must be an OEMol, copied through
// OEMol(const OEMCMolBase&), which keeps every conformer. The cast target is
// OEMCMolBase, not OEMol: OpenEye's proxies hold an OEMolWrapper*, which
// derives from OEMCMolBase but is not an OEChem::OEMol.
%typemap(in) const std::vector<std::shared_ptr<OEChem::OEMol>>&
        (std::vector<std::shared_ptr<OEChem::OEMol>> temp, PyObject* held = 0) {
    if (!PyList_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError, "Expected a list of OEMol objects");
    }
    held = PyList_AsTuple($input);
    if (!held) {
        SWIG_fail;
    }
    {
        const Py_ssize_t size = PyTuple_Size(held);
        try {
            temp.reserve(static_cast<std::size_t>(size));
        } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a molecule list")
        for (Py_ssize_t i = 0; i < size; ++i) {
            PyObject* this_ref = NULL;
            void* ptr = _vallis_molecule_item(PyTuple_GetItem(held, i), i, _vallis_is_oemol,
                                              _vallis_oe_oemcmolbase_swig_names, "OEMol",
                                              &this_ref);
            if (!ptr) {
                SWIG_fail;
            }
            // The 'this' is held until the copy is made.
            const _VallisHeldRef verified{this_ref};
            try {
                temp.push_back(
                    std::make_shared<OEChem::OEMol>(*static_cast<OEChem::OEMCMolBase*>(ptr)));
            } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a molecule list")
        }
    }
    $1 = &temp;
}

%typemap(freearg) const std::vector<std::shared_ptr<OEChem::OEMol>>& {
    Py_XDECREF(held$argnum);
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) const std::vector<std::shared_ptr<OEChem::OEMol>>& {
    $1 = PyList_Check($input) ? 1 : 0;
}

// ---- const std::vector<std::shared_ptr<OEChem::OEMol>>& ANY_MOLECULE_LIST ----
// Any OEMolBase, each copied by its own type: an OEMCMolBase (an OEMol)
// through OEMol(const OEMCMolBase&), keeping every conformer, anything else
// through OEMol(const OEMolBase&), as the one conformer it has. No item's type
// decides how another is read. %apply it to a parameter to use it.
%typemap(in) const std::vector<std::shared_ptr<OEChem::OEMol>>& ANY_MOLECULE_LIST
        (std::vector<std::shared_ptr<OEChem::OEMol>> temp, PyObject* held = 0) {
    if (!PyList_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError, "Expected a list of OEMolBase objects");
    }
    held = PyList_AsTuple($input);
    if (!held) {
        SWIG_fail;
    }
    {
        const Py_ssize_t size = PyTuple_Size(held);
        try {
            temp.reserve(static_cast<std::size_t>(size));
        } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a molecule list")
        for (Py_ssize_t i = 0; i < size; ++i) {
            PyObject* item = PyTuple_GetItem(held, i);
            PyObject* this_ref = NULL;
            void* ptr = _vallis_molecule_item(item, i, _vallis_is_oemolbase,
                                              _vallis_oe_oemolbase_swig_names, "OEMolBase",
                                              &this_ref);
            if (!ptr) {
                SWIG_fail;
            }
            // The SWIG type of the verified 'this', not an isinstance check that
            // an overridden __class__ can answer, chooses the copy.
            const _SwigPyObjectCompat* swig_this = (const _SwigPyObjectCompat*)this_ref;
            bool multi = false;
            for (const char* const* name = _vallis_oe_oemcmolbase_swig_names;
                 swig_this->ty && *name; ++name) {
                if (strcmp(swig_this->ty->name, *name) == 0) {
                    multi = true;
                    break;
                }
            }
            const _VallisHeldRef verified{this_ref};
            try {
                if (multi) {
                    temp.push_back(std::make_shared<OEChem::OEMol>(
                        *static_cast<OEChem::OEMCMolBase*>(ptr)));
                } else {
                    temp.push_back(
                        std::make_shared<OEChem::OEMol>(*static_cast<OEChem::OEMolBase*>(ptr)));
                }
            } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a molecule list")
        }
    }
    $1 = &temp;
}

%typemap(freearg) const std::vector<std::shared_ptr<OEChem::OEMol>>& ANY_MOLECULE_LIST {
    Py_XDECREF(held$argnum);
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) const std::vector<std::shared_ptr<OEChem::OEMol>>& ANY_MOLECULE_LIST {
    $1 = PyList_Check($input) ? 1 : 0;
}
