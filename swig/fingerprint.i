// swig/fingerprint.i
// SWIG interface file for the vallis.chem.fingerprint Python bindings
%module(package="vallis.chem") _fingerprint

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/fingerprint.h"
#include <oechem.h>
#include <oegraphsim.h>

#include <stdexcept>

using namespace vallis::chem::fingerprint;
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// openeye_typemaps.i covers the molecule, I/O and grid types; from_openeye
// also takes an OEGraphSim::OEFingerPrint, which only this module needs.
namespace OEGraphSim {
    class OEFingerPrint;
}

%{
static PyObject* _vallis_oe_oefingerprint_type = NULL;

static bool _vallis_is_oefingerprint(PyObject* obj) {
    if (!_vallis_oe_oefingerprint_type) {
        PyObject* mod = PyImport_ImportModule("openeye.oegraphsim");
        if (mod) {
            _vallis_oe_oefingerprint_type = PyObject_GetAttrString(mod, "OEFingerPrint");
            Py_DECREF(mod);
        }
        if (!_vallis_oe_oefingerprint_type) {
            PyErr_Clear();
            return false;
        }
    }
    return PyObject_IsInstance(obj, _vallis_oe_oefingerprint_type) == 1;
}
%}

OE_CROSS_RUNTIME_REF_TYPEMAPS(OEGraphSim::OEFingerPrint, _vallis_is_oefingerprint, "Expected OEFingerPrint object.")

// ============================================================================
// Include STL typemaps
// ============================================================================
// These come before %import "io.i": SWIG reads each library file once, and a
// file first read under %import contributes its typemaps but not the support
// code this module's wrappers need.
//
// SWIG_NO_EXPORT_ITERATOR_METHODS drops the begin/end/rbegin/rend, iterator
// insert/erase and __iter__ wrappers of the numeric vectors. Each holds a C++
// iterator into the vector's buffer, which a later append or resize frees.
// Python then iterates through __getitem__, which bounds-checks every step
// and returns elements by value. It must precede the first container include.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_vector.i"

// SWIG's python/std_common.i registers numeric value traits only for the
// fundamental spellings (long long, unsigned long long, unsigned int, ...).
// A std::vector over the typedef spellings std::int64_t / std::uint64_t
// otherwise falls back to pointer traits, so its elements reach Python as
// leaking SwigPyObject proxies instead of ints. Registering value traits for
// the exact typedef spellings first wins, because fragment names are unique.
// The conversions go through the fundamental helpers with a lossless cast, so
// they hold whether the typedef is long or long long on a platform.
%fragment(SWIG_Traits_frag(std::int64_t), "header",
          fragment=SWIG_From_frag(long long),
          fragment=SWIG_AsVal_frag(long long),
          fragment="StdTraits") {
namespace swig {
  template <> struct traits< std::int64_t > {
    typedef value_category category;
    static const char* type_name() { return "std::int64_t"; }
  };
  template <> struct traits_asval< std::int64_t > {
    typedef std::int64_t value_type;
    static int asval(PyObject *obj, value_type *val) {
      long long v = 0;
      int res = SWIG_AsVal(long long)(obj, &v);
      if (SWIG_IsOK(res) && val) *val = static_cast< value_type >(v);
      return res;
    }
  };
  template <> struct traits_from< std::int64_t > {
    typedef std::int64_t value_type;
    static PyObject *from(const value_type& val) {
      return SWIG_From(long long)(static_cast< long long >(val));
    }
  };
}
}

%fragment(SWIG_Traits_frag(std::uint64_t), "header",
          fragment=SWIG_From_frag(unsigned long long),
          fragment=SWIG_AsVal_frag(unsigned long long),
          fragment="StdTraits") {
namespace swig {
  template <> struct traits< std::uint64_t > {
    typedef value_category category;
    static const char* type_name() { return "std::uint64_t"; }
  };
  template <> struct traits_asval< std::uint64_t > {
    typedef std::uint64_t value_type;
    static int asval(PyObject *obj, value_type *val) {
      unsigned long long v = 0;
      int res = SWIG_AsVal(unsigned long long)(obj, &v);
      if (SWIG_IsOK(res) && val) *val = static_cast< value_type >(v);
      return res;
    }
  };
  template <> struct traits_from< std::uint64_t > {
    typedef std::uint64_t value_type;
    static PyObject *from(const value_type& val) {
      return SWIG_From(unsigned long long)(static_cast< unsigned long long >(val));
    }
  };
}
}

// The numeric vectors live here, the first module of the three, so the
// descriptor and similarity interfaces reuse them through %import instead of
// wrapping the same std::vector types again.
namespace std {
%template(UInt32Vector) vector< unsigned int >;
%template(Int64Vector) vector< std::int64_t >;
%template(UInt64Vector) vector< std::uint64_t >;
%template(DoubleVector) vector< double >;
// std::uint8_t is unsigned char on every platform, which already has value
// traits.
%template(UInt8Vector) vector< unsigned char >;
}

// ============================================================================
// io types (Reader, and later ArrowStream) for the batch builders
// ============================================================================
%import "io.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::invalid_argument (bad options, mismatched specs) becomes ValueError;
// every other C++ exception becomes RuntimeError. Defined after %import "io.i"
// so this module does not pick up io's exception classes.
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

// Fingerprint generation reads only the C++ molecule, so it runs without the
// GIL and other Python threads can generate at the same time.
%define VALLIS_FINGERPRINT_RELEASE_GIL(FUNC)
%exception FUNC {
    PyThreadState* _vallis_thread_state = PyEval_SaveThread();
    try {
        $action
        PyEval_RestoreThread(_vallis_thread_state);
    } catch (const std::invalid_argument& e) {
        PyEval_RestoreThread(_vallis_thread_state);
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        PyEval_RestoreThread(_vallis_thread_state);
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        PyEval_RestoreThread(_vallis_thread_state);
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef

VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::MorganGenerator::Fingerprint)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::AtomPairGenerator::Fingerprint)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::TopologicalTorsionGenerator::Fingerprint)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_with_mapping)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_count)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_count_with_mapping)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse_with_mapping)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse_count)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse_count_with_mapping)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::profile_morgan)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::atom_pair)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::atom_pair_count)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::atom_pair_sparse)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::atom_pair_sparse_count)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::profile_atom_pair)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion_count)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion_sparse)
VALLIS_FINGERPRINT_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion_sparse_count)

// ============================================================================
// Live numpy views
// ============================================================================
// The package's numpy views read fingerprint and batch storage in place (see
// vallis/chem/fingerprint/_views.py). Like bytearray, which cannot resize while
// a buffer export exists, the wrappers that reallocate or free that storage
// refuse while a view is alive. The check lives here rather than in Python
// because the proxy methods and the flat _fingerprint_ext functions both run
// through these wrappers, and it runs while the wrapper holds the GIL, so no
// view can appear between the check and the call. Counts are keyed by the C++
// object's address, because the flat functions accept either the proxy or its
// SwigPyObject. Task 23's shared copy-on-write storage replaces this mechanism.
%{
#include <unordered_map>

namespace {

constexpr const char* EXPORT_TOKEN_NAME = "vallis.chem._fingerprint.export_token";

std::unordered_map<const void*, std::size_t>& export_counts() {
    // Deliberately never destroyed, so a token released during interpreter
    // finalization never meets an already destroyed table.
    static auto* const counts = new std::unordered_map<const void*, std::size_t>();
    return *counts;
}

std::size_t export_count(const void* storage_owner) {
    const auto& counts = export_counts();
    const auto found = counts.find(storage_owner);
    return found == counts.end() ? 0 : found->second;
}

void release_export_token(PyObject* token) {
    const void* storage_owner = PyCapsule_GetPointer(token, EXPORT_TOKEN_NAME);
    auto& counts = export_counts();
    const auto found = counts.find(storage_owner);
    // Erasing at zero keeps a later object at a recycled address from
    // inheriting a count; the destructor guards below make sure an address is
    // never freed while its count is above zero.
    if (found != counts.end() && --found->second == 0) {
        counts.erase(found);
    }
    // The owner goes last: dropping it may destroy the object, and the
    // destructor guard must already see this export released.
    Py_XDECREF(static_cast<PyObject*>(PyCapsule_GetContext(token)));
}

}  // namespace
%}

// Resolves the wrapped fingerprint or batch whose storage a view reads, and
// keeps the Python object as well, which the token holds alive.
%typemap(in, numinputs=1) (PyObject* owner, const void* storage_owner) {
    $1 = $input;
    $2 = nullptr;
    swig_type_info* const storage_types[] = {
        $descriptor(vallis::chem::fingerprint::Fingerprint*),
        $descriptor(vallis::chem::fingerprint::CountFingerprint*),
        $descriptor(vallis::chem::fingerprint::CountFingerprint64*),
        $descriptor(vallis::chem::fingerprint::SparseFingerprint*),
        $descriptor(vallis::chem::fingerprint::Batch*),
        $descriptor(vallis::chem::fingerprint::CountBatch*),
        $descriptor(vallis::chem::fingerprint::SparseBatch*),
    };
    for (swig_type_info* storage_type : storage_types) {
        void* pointer = nullptr;
        // None converts to a null pointer, which owns no storage.
        if (SWIG_IsOK(SWIG_ConvertPtr($input, &pointer, storage_type, 0)) && pointer) {
            $2 = pointer;
            break;
        }
    }
    if (!$2) {
        PyErr_Format(PyExc_TypeError,
                     "$symname expects a fingerprint or batch object, not %R",
                     reinterpret_cast<PyObject*>(Py_TYPE($input)));
        SWIG_fail;
    }
}

// _export_token returns an opaque token that counts as one live view until it
// is released; the package's views hold one each. A token can only release
// its own count, so no Python call can drop a count that a view still needs.
%rename(_export_token) vallis_fingerprint_export_token;
%rename(_export_count) vallis_fingerprint_export_count;
%inline %{
PyObject* vallis_fingerprint_export_token(PyObject* owner, const void* storage_owner) {
    PyObject* token = PyCapsule_New(const_cast<void*>(storage_owner), EXPORT_TOKEN_NAME, nullptr);
    if (!token) {
        return nullptr;
    }
    try {
        ++export_counts()[storage_owner];
    } catch (...) {
        Py_DECREF(token);
        throw;
    }
    Py_INCREF(owner);
    PyCapsule_SetContext(token, owner);
    // Installed last, so a capsule that failed half way never releases a
    // count it did not take.
    PyCapsule_SetDestructor(token, release_export_token);
    return token;
}

std::size_t vallis_fingerprint_export_count(PyObject* owner, const void* storage_owner) {
    (void)owner;
    return export_count(storage_owner);
}
%}

// Append is the only wrapped method that reallocates storage: the reserve
// helpers are private C++, and the fingerprint setters write in place into
// fixed-size storage, which a live view keeps reading correctly.
%define VALLIS_FINGERPRINT_REFUSE_WHILE_EXPORTED(METHOD, NAME)
%exception METHOD {
    if (export_count(arg1) > 0) {
        PyErr_SetString(PyExc_BufferError,
                        NAME "() cannot resize storage while numpy views of it are alive; "
                        "copy the views you need and release them first.");
        SWIG_fail;
    }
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
%enddef
VALLIS_FINGERPRINT_REFUSE_WHILE_EXPORTED(vallis::chem::fingerprint::Batch::Append, "Batch.append")
VALLIS_FINGERPRINT_REFUSE_WHILE_EXPORTED(vallis::chem::fingerprint::CountBatch::Append, "CountBatch.append")
VALLIS_FINGERPRINT_REFUSE_WHILE_EXPORTED(vallis::chem::fingerprint::SparseBatch::Append, "SparseBatch.append")

// A view holds its owner alive, so ordinary collection never destroys an
// object with live views. An explicit delete_* call or a replaced proxy.this
// would, and the views would then read freed memory; refusing leaves the
// object alive instead. The argument conversion has already disowned the
// object by then, so ownership is restored on the proxy or SwigPyObject the
// wrapper received (swig_obj[0]) and the refused call does not leak it.
%define VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(CLASS, NAME)
%exception vallis::chem::fingerprint::CLASS::~CLASS {
    if (export_count(arg1) > 0) {
        SwigPyObject* swig_this = SWIG_Python_GetSwigThis(swig_obj[0]);
        if (swig_this) {
            swig_this->own = SWIG_POINTER_OWN;
        }
        PyErr_SetString(PyExc_BufferError,
                        NAME " cannot be destroyed while numpy views of it are alive; "
                        "release the views first.");
        SWIG_fail;
    }
    try {
        $action
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(Fingerprint, "Fingerprint")
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(CountFingerprint, "CountFingerprint")
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(CountFingerprint64, "CountFingerprint64")
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(SparseFingerprint, "SparseFingerprint")
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(Batch, "Batch")
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(CountBatch, "CountBatch")
VALLIS_FINGERPRINT_KEEP_WHILE_EXPORTED(SparseBatch, "SparseBatch")

// ============================================================================
// Ownership
// ============================================================================
// Member variables are read by value, so a field such as options.count_bounds
// stays valid after the struct it came from is collected.
%feature("naturalvar", "1");

// Spec() and Options() return references into their owner; Python gets copies,
// because a view would dangle once Python collects the owner.
%define VALLIS_FINGERPRINT_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
VALLIS_FINGERPRINT_RETURN_COPY(vallis::chem::fingerprint::Spec)
VALLIS_FINGERPRINT_RETURN_COPY(vallis::chem::fingerprint::MorganOptions)
VALLIS_FINGERPRINT_RETURN_COPY(vallis::chem::fingerprint::AtomPairOptions)
VALLIS_FINGERPRINT_RETURN_COPY(vallis::chem::fingerprint::TopologicalTorsionOptions)

// ============================================================================
// Python presentation
// ============================================================================
// Python reaches the storage through read-only numpy views over the
// *DataAddress methods (see vallis/chem/fingerprint/_views.py), so the
// vector copies and raw pointers are not wrapped.
%ignore vallis::chem::fingerprint::Fingerprint::Words;
%ignore vallis::chem::fingerprint::Fingerprint::WordData;
%ignore vallis::chem::fingerprint::CountFingerprint::Indices;
%ignore vallis::chem::fingerprint::CountFingerprint::Counts;
%ignore vallis::chem::fingerprint::CountFingerprint::IndexData;
%ignore vallis::chem::fingerprint::CountFingerprint::CountData;
%ignore vallis::chem::fingerprint::CountFingerprint64::Indices;
%ignore vallis::chem::fingerprint::CountFingerprint64::Counts;
%ignore vallis::chem::fingerprint::CountFingerprint64::IndexData;
%ignore vallis::chem::fingerprint::CountFingerprint64::CountData;
%ignore vallis::chem::fingerprint::SparseFingerprint::Indices;
%ignore vallis::chem::fingerprint::SparseFingerprint::IndexData;
%ignore vallis::chem::fingerprint::Batch::RowWords;
%ignore vallis::chem::fingerprint::Batch::Words;
%ignore vallis::chem::fingerprint::Batch::PopCounts;
%ignore vallis::chem::fingerprint::Batch::WordData;
%ignore vallis::chem::fingerprint::Batch::PopCountData;
%ignore vallis::chem::fingerprint::CountBatch::RowIndices;
%ignore vallis::chem::fingerprint::CountBatch::RowCounts;
%ignore vallis::chem::fingerprint::CountBatch::Indices;
%ignore vallis::chem::fingerprint::CountBatch::Counts;
%ignore vallis::chem::fingerprint::CountBatch::RowOffsets;
%ignore vallis::chem::fingerprint::CountBatch::IndexData;
%ignore vallis::chem::fingerprint::CountBatch::CountData;
%ignore vallis::chem::fingerprint::CountBatch::RowOffsetData;
%ignore vallis::chem::fingerprint::SparseBatch::RowIndices;
%ignore vallis::chem::fingerprint::SparseBatch::Indices;
%ignore vallis::chem::fingerprint::SparseBatch::RowOffsets;
%ignore vallis::chem::fingerprint::SparseBatch::IndexData;
%ignore vallis::chem::fingerprint::SparseBatch::RowOffsetData;

// oefp's Python API presented these accessors as attributes (fp.spec,
// batch.size, result.fingerprint), so the methods are wrapped under private
// names and the %extend blocks below add the properties.
%rename(_spec) vallis::chem::fingerprint::Fingerprint::Spec;
%rename(_spec) vallis::chem::fingerprint::CountFingerprint::Spec;
%rename(_spec) vallis::chem::fingerprint::CountFingerprint64::Spec;
%rename(_spec) vallis::chem::fingerprint::SparseFingerprint::Spec;
%rename(_spec) vallis::chem::fingerprint::Batch::Spec;
%rename(_spec) vallis::chem::fingerprint::CountBatch::Spec;
%rename(_spec) vallis::chem::fingerprint::SparseBatch::Spec;
%rename(_nonzero_count) vallis::chem::fingerprint::CountFingerprint::NonzeroCount;
%rename(_total_count) vallis::chem::fingerprint::CountFingerprint::TotalCount;
%rename(_nonzero_count) vallis::chem::fingerprint::CountFingerprint64::NonzeroCount;
%rename(_total_count) vallis::chem::fingerprint::CountFingerprint64::TotalCount;
%rename(_size) vallis::chem::fingerprint::Batch::Size;
%rename(_size) vallis::chem::fingerprint::CountBatch::Size;
%rename(_size) vallis::chem::fingerprint::SparseBatch::Size;
%rename(_entry_count) vallis::chem::fingerprint::CountBatch::EntryCount;
%rename(_entry_count) vallis::chem::fingerprint::SparseBatch::EntryCount;
%rename(_fingerprint) vallis::chem::fingerprint::MappedFingerprint::Fingerprint;
%rename(_mapping) vallis::chem::fingerprint::MappedFingerprint::Mapping;
%rename(_fingerprint) vallis::chem::fingerprint::MappedSparseFingerprint::Fingerprint;
%rename(_mapping) vallis::chem::fingerprint::MappedSparseFingerprint::Mapping;
%rename(_fingerprint) vallis::chem::fingerprint::MappedCountFingerprint::Fingerprint;
%rename(_mapping) vallis::chem::fingerprint::MappedCountFingerprint::Mapping;
%rename(_fingerprint) vallis::chem::fingerprint::MappedSparseCountFingerprint::Fingerprint;
%rename(_mapping) vallis::chem::fingerprint::MappedSparseCountFingerprint::Mapping;

// BitMapping's C++ lookups take (row, bit_id); oefp's Python methods take
// (bit_id, row=0) and return tuples, so the C++ forms are private and the
// %extend block below keeps oefp's signatures. EnvironmentsForBit would need a
// BitEnvironment vector; the atom-id and radius lookups carry the same data.
%rename(_atoms_for_bit) vallis::chem::fingerprint::BitMapping::AtomsForBit;
%rename(_environment_atom_ids_for_bit) vallis::chem::fingerprint::BitMapping::EnvironmentAtomIdsForBit;
%rename(_environment_radii_for_bit) vallis::chem::fingerprint::BitMapping::EnvironmentRadiiForBit;
%rename(_bit_ids) vallis::chem::fingerprint::BitMapping::BitIds;
%rename(_bit_ids32) vallis::chem::fingerprint::BitMapping::BitIds32;
%ignore vallis::chem::fingerprint::BitMapping::EnvironmentsForBit;

// Python compares specs through Spec.__eq__ below; the other comparison
// operators are free functions that Python cannot call by name.
%ignore vallis::chem::fingerprint::operator==;
%ignore vallis::chem::fingerprint::operator!=;

// The Python package exports an OEFingerPrint itself, through the
// openeye.oegraphsim module Python already loaded, so OEIsSameFPType sees the
// same fingerprint type identity as fingerprints Python created.
%ignore vallis::chem::fingerprint::to_openeye;

// ============================================================================
// Wrapped API
// ============================================================================
%include "vallis/chem/fingerprint/fingerprint.h"
%include "vallis/chem/fingerprint/count.h"
%include "vallis/chem/fingerprint/sparse.h"
%include "vallis/chem/fingerprint/bit_mapping.h"

// The batch builders take std::vectors of fingerprints. A %template would wrap
// std::vector itself, and its __getitem__, front, back and iterators hand
// Python pointers into the vector's buffer that the next append or resize
// frees. Python passes any iterable of fingerprints instead; it is copied into
// a vector that lives only for the call, so no Python object refers into it.
%define VALLIS_FINGERPRINT_SEQUENCE_IN(TYPE, NAME)
%typemap(in) const std::vector< TYPE >& (std::vector< TYPE > items) {
    // The extension uses the stable ABI, which has no PySequence_Fast macros,
    // so the elements are read through the iterator protocol.
    PyObject* iterator = PyObject_GetIter($input);
    if (!iterator) {
        SWIG_fail;
    }
    Py_ssize_t index = 0;
    PyObject* item = nullptr;
    try {
        while ((item = PyIter_Next(iterator)) != nullptr) {
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element, $descriptor(TYPE*), 0)) || !element) {
                PyErr_Format(PyExc_TypeError,
                             "argument $argnum of $symname must be an iterable of " NAME
                             "; item %zd is %R",
                             index, reinterpret_cast<PyObject*>(Py_TYPE(item)));
                break;
            }
            items.push_back(*static_cast<TYPE*>(element));
            Py_DECREF(item);
            item = nullptr;
            ++index;
        }
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
    }
    Py_XDECREF(item);
    Py_DECREF(iterator);
    if (PyErr_Occurred()) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) const std::vector< TYPE >& {
    $1 = (PySequence_Check($input) || PyIter_Check($input)) && !PyUnicode_Check($input) &&
         !PyBytes_Check($input);
}
%enddef
VALLIS_FINGERPRINT_SEQUENCE_IN(vallis::chem::fingerprint::Fingerprint, "Fingerprint")
VALLIS_FINGERPRINT_SEQUENCE_IN(vallis::chem::fingerprint::CountFingerprint, "CountFingerprint")
VALLIS_FINGERPRINT_SEQUENCE_IN(vallis::chem::fingerprint::SparseFingerprint, "SparseFingerprint")

%include "vallis/chem/fingerprint/batch.h"
%include "vallis/chem/fingerprint/count_batch.h"
%include "vallis/chem/fingerprint/sparse_batch.h"
%include "vallis/chem/fingerprint/morgan.h"
%include "vallis/chem/fingerprint/atom_pair.h"
%include "vallis/chem/fingerprint/topological_torsion.h"
%include "vallis/chem/fingerprint/openeye.h"

%extend vallis::chem::fingerprint::Spec {
    bool _equals(const vallis::chem::fingerprint::Spec& other) const {
        return *$self == other;
    }
%pythoncode %{
    def __eq__(self, other):
        if not isinstance(other, Spec):
            return NotImplemented
        return self._equals(other)

    def __ne__(self, other):
        result = self.__eq__(other)
        return result if result is NotImplemented else not result

    # A spec is mutable, so it must not be hashed by value.
    __hash__ = None

    def __repr__(self):
        return (
            f"Spec(size_bits={self.size_bits}, source_name={self.source_name!r}, "
            f"source_type={self.source_type!r})"
        )
%}
}

%extend vallis::chem::fingerprint::Fingerprint {
%pythoncode %{
    @property
    def spec(self):
        """Copy of the fingerprint metadata."""
        return self._spec()

    @property
    def num_bits(self):
        """Fixed fingerprint size in bits."""
        return self.size_bits()

    @property
    def popcount(self):
        """Number of on bits."""
        return self.count_on_bits()

    def __repr__(self):
        return (
            f"Fingerprint(num_bits={self.num_bits}, popcount={self.popcount}, "
            f"source_type={self.spec.source_type!r})"
        )
%}
}

// The count and sparse reprs leave out num_bits: it may be an unfolded
// identifier domain rather than a fold size, so the occupancy counts are the
// informative per-molecule data. (No Python comments inside these macros: the
// SWIG preprocessor reads # in a %define body as an operator.)
%define VALLIS_FINGERPRINT_COUNT_PRESENTATION(CLASS)
%extend vallis::chem::fingerprint::CLASS {
%pythoncode %{
    @property
    def spec(self):
        """Copy of the fingerprint metadata."""
        return self._spec()

    @property
    def num_bits(self):
        """Identifier domain size: the fold size, or the raw domain when unfolded."""
        return self.size_bits()

    @property
    def nonzero_count(self):
        """Number of nonzero count entries."""
        return self._nonzero_count()

    @property
    def total_count(self):
        """Sum of all counts."""
        return self._total_count()

    def __repr__(self):
        return (
            f"{type(self).__name__}(nonzero_count={self.nonzero_count}, "
            f"total_count={self.total_count}, source_type={self.spec.source_type!r})"
        )
%}
}
%enddef
VALLIS_FINGERPRINT_COUNT_PRESENTATION(CountFingerprint)
VALLIS_FINGERPRINT_COUNT_PRESENTATION(CountFingerprint64)

%extend vallis::chem::fingerprint::SparseFingerprint {
%pythoncode %{
    @property
    def spec(self):
        """Copy of the fingerprint metadata."""
        return self._spec()

    @property
    def num_bits(self):
        """Identifier domain size, often the full unfolded identifier space."""
        return self.size_bits()

    @property
    def popcount(self):
        """Number of on-bit entries."""
        return self.count_on_bits()

    def __repr__(self):
        # num_bits is the unfolded identifier domain, not a fold size.
        return f"SparseFingerprint(popcount={self.popcount}, source_type={self.spec.source_type!r})"
%}
}

%extend vallis::chem::fingerprint::Batch {
%pythoncode %{
    @property
    def spec(self):
        """Copy of the metadata shared by every row."""
        return self._spec()

    @property
    def size(self):
        """Number of fingerprint rows."""
        return self._size()

    @property
    def num_bits(self):
        """Fixed fingerprint size in bits."""
        return self.size_bits()

    def __len__(self):
        return self._size()

    def __repr__(self):
        return (
            f"Batch(size={self.size}, num_bits={self.num_bits}, "
            f"source_type={self.spec.source_type!r})"
        )
%}
}

%define VALLIS_FINGERPRINT_SPARSE_BATCH_PRESENTATION(CLASS)
%extend vallis::chem::fingerprint::CLASS {
%pythoncode %{
    @property
    def spec(self):
        """Copy of the metadata shared by every row."""
        return self._spec()

    @property
    def size(self):
        """Number of fingerprint rows."""
        return self._size()

    @property
    def entry_count(self):
        """Number of flattened sparse entries over all rows."""
        return self._entry_count()

    @property
    def num_bits(self):
        """Identifier domain size: the fold size, or the raw domain when unfolded."""
        return self.size_bits()

    def __len__(self):
        return self._size()

    def __repr__(self):
        return (
            f"{type(self).__name__}(size={self.size}, entry_count={self.entry_count}, "
            f"source_type={self.spec.source_type!r})"
        )
%}
}
%enddef
VALLIS_FINGERPRINT_SPARSE_BATCH_PRESENTATION(CountBatch)
VALLIS_FINGERPRINT_SPARSE_BATCH_PRESENTATION(SparseBatch)

%extend vallis::chem::fingerprint::BitMapping {
%pythoncode %{
    def bit_ids(self, row=0):
        """Return the mapped bit ids of one fingerprint row."""
        return tuple(self._bit_ids(row))

    def atoms_for_bit(self, bit_id, row=0):
        """Return the center atom ids recorded for one bit."""
        return tuple(self._atoms_for_bit(row, bit_id))

    def environments_for_bit(self, bit_id, row=0):
        """Return the ``(atom_id, radius)`` environments recorded for one bit."""
        atom_ids = self._environment_atom_ids_for_bit(row, bit_id)
        radii = self._environment_radii_for_bit(row, bit_id)
        return tuple(zip(atom_ids, radii, strict=True))

    def bit_info(self, row=0):
        """Return RDKit-style bit info, ``{bit_id: ((atom_id, radius), ...)}``, for one row."""
        return {bit_id: self.environments_for_bit(bit_id, row) for bit_id in self.bit_ids(row)}
%}
}

%define VALLIS_FINGERPRINT_MAPPED_PRESENTATION(CLASS)
%extend vallis::chem::fingerprint::CLASS {
%pythoncode %{
    @property
    def fingerprint(self):
        """The generated fingerprint."""
        return self._fingerprint()

    @property
    def mapping(self):
        """The bit-to-environment mapping recorded while generating it."""
        return self._mapping()
%}
}
%enddef
VALLIS_FINGERPRINT_MAPPED_PRESENTATION(MappedFingerprint)
VALLIS_FINGERPRINT_MAPPED_PRESENTATION(MappedSparseFingerprint)
VALLIS_FINGERPRINT_MAPPED_PRESENTATION(MappedCountFingerprint)
VALLIS_FINGERPRINT_MAPPED_PRESENTATION(MappedSparseCountFingerprint)

%extend vallis::chem::fingerprint::MorganGenerator {
%pythoncode %{
    def __repr__(self):
        options = self.options()
        return f"{type(self).__name__}(radius={options.radius}, num_bits={options.num_bits})"
%}
}

%extend vallis::chem::fingerprint::AtomPairGenerator {
%pythoncode %{
    def __repr__(self):
        options = self.options()
        return (
            f"{type(self).__name__}(min_distance={options.min_distance}, "
            f"max_distance={options.max_distance}, num_bits={options.num_bits})"
        )
%}
}

%extend vallis::chem::fingerprint::TopologicalTorsionGenerator {
%pythoncode %{
    def __repr__(self):
        options = self.options()
        return (
            f"{type(self).__name__}(torsion_atom_count={options.torsion_atom_count}, "
            f"num_bits={options.num_bits})"
        )
%}
}
