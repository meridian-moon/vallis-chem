// swig/fingerprint.i
// SWIG interface file for the vallis.chem.fingerprint Python bindings
%module(package="vallis.chem") _fingerprint

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// The numpy views' StorageBuffer (below) implements the buffer protocol, which
// joined the stable ABI in Python 3.11. cmake-openeye defines Py_LIMITED_API
// as 3.10 for every module; the wheel is cp311-abi3 (pyproject.toml), so this
// module may use the 3.11 limited API. %begin code precedes Python.h.
%begin %{
#undef Py_LIMITED_API
#define Py_LIMITED_API 0x030B0000
%}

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
%include "std_string_view.i"

// The iterable-in and list-out conversions shared with the descriptor and
// similarity interfaces; their support code must be emitted here too.
%include "sequence_in.i"

// The batch builds from readers and iterables, shared with the descriptor
// interface.
%include "build_in.i"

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
// numpy views
// ============================================================================
// The package's numpy views (Batch.words, SparseBatch.indices, Fingerprint.words
// and the rest) sit on a StorageBuffer: a read-only buffer object that holds,
// through a std::shared_ptr, the storage it exposes. A batch's view holds a copy
// of the batch, which shares the batch's copy-on-write storage, so the view reads
// that storage in place and a later append copies it rather than write under the
// view: the view is a snapshot. A single fingerprint is small and mutable in
// place (set_bit), so its view holds a snapshot copy of the fingerprint.
//
// Nothing here hands Python a raw address: the buffer is the only way to the
// memory, and it lives as long as some numpy array built on it does.
%{
#include <memory>

namespace {

struct VallisStorageBuffer {
    PyObject_HEAD
    // Owns the snapshot and points at the first element (an aliasing pointer).
    std::shared_ptr<const void>* data;
    Py_ssize_t length;
    // Bookkeeping only: nothing checks it, because the snapshot is immutable and
    // every Py_buffer keeps this object, and so the snapshot, alive.
    Py_ssize_t exports;
};

int vallis_storage_buffer_get(PyObject* self, Py_buffer* view, int flags) {
    auto* buffer = reinterpret_cast<VallisStorageBuffer*>(self);
    // An empty vector may have no storage at all; any valid address does for an
    // empty buffer.
    static char empty = 0;
    void* data = buffer->length == 0 ? &empty : const_cast<void*>(buffer->data->get());
    // Read-only: PyBuffer_FillInfo raises BufferError for a writable request.
    if (PyBuffer_FillInfo(view, self, data, buffer->length, 1, flags) != 0) {
        return -1;
    }
    ++buffer->exports;
    return 0;
}

void vallis_storage_buffer_release(PyObject* self, Py_buffer* /*view*/) {
    --reinterpret_cast<VallisStorageBuffer*>(self)->exports;
}

void vallis_storage_buffer_dealloc(PyObject* self) {
    auto* buffer = reinterpret_cast<VallisStorageBuffer*>(self);
    // Every Py_buffer holds a reference to its exporter, so none is left here.
    delete buffer->data;
    PyTypeObject* type = Py_TYPE(self);
    auto* free_object = reinterpret_cast<freefunc>(PyType_GetSlot(type, Py_tp_free));
    free_object(self);
    Py_DECREF(type);
}

PyTypeObject* vallis_storage_buffer_type() {
    static PyTypeObject* type = nullptr;
    if (type == nullptr) {
        static PyType_Slot slots[] = {
            {Py_tp_dealloc, reinterpret_cast<void*>(&vallis_storage_buffer_dealloc)},
            {Py_bf_getbuffer, reinterpret_cast<void*>(&vallis_storage_buffer_get)},
            {Py_bf_releasebuffer, reinterpret_cast<void*>(&vallis_storage_buffer_release)},
            {Py_tp_doc, const_cast<char*>("Read-only memory of a fingerprint or batch "
                                          "snapshot, behind the package's numpy views.")},
            {0, nullptr},
        };
        static PyType_Spec spec = {
            "vallis.chem._fingerprint.StorageBuffer",
            sizeof(VallisStorageBuffer),
            0,
            // Only this module makes them: a buffer made from Python would hold no
            // storage.
            Py_TPFLAGS_DEFAULT | Py_TPFLAGS_DISALLOW_INSTANTIATION,
            slots,
        };
        type = reinterpret_cast<PyTypeObject*>(PyType_FromSpec(&spec));
    }
    return type;
}

// Returns (buffer, shape): a StorageBuffer over the elements of `data`, which
// `owner` keeps alive, and the shape numpy gives the view.
template <typename Owner, typename T>
PyObject* vallis_storage_view(std::shared_ptr<const Owner> owner, const T* data,
                              std::size_t count, std::initializer_list<std::size_t> shape) {
    PyTypeObject* type = vallis_storage_buffer_type();
    if (type == nullptr) {
        return nullptr;
    }
    auto* buffer = PyObject_New(VallisStorageBuffer, type);
    if (buffer == nullptr) {
        return nullptr;
    }
    buffer->data = nullptr;
    buffer->length = static_cast<Py_ssize_t>(count * sizeof(T));
    buffer->exports = 0;
    try {
        buffer->data = new std::shared_ptr<const void>(std::move(owner), data);
    } catch (...) {
        Py_DECREF(reinterpret_cast<PyObject*>(buffer));
        PyErr_NoMemory();
        return nullptr;
    }
    PyObject* dims = PyTuple_New(static_cast<Py_ssize_t>(shape.size()));
    if (dims == nullptr) {
        Py_DECREF(reinterpret_cast<PyObject*>(buffer));
        return nullptr;
    }
    Py_ssize_t index = 0;
    for (const std::size_t extent : shape) {
        PyObject* item = PyLong_FromSize_t(extent);
        // PyTuple_SetItem steals item, even when it fails.
        if (item == nullptr || PyTuple_SetItem(dims, index++, item) != 0) {
            Py_DECREF(dims);
            Py_DECREF(reinterpret_cast<PyObject*>(buffer));
            return nullptr;
        }
    }
    return Py_BuildValue("(NN)", reinterpret_cast<PyObject*>(buffer), dims);
}

}  // namespace
%}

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
// Python reaches the storage only through the read-only numpy views above, so
// the vector copies, the raw pointers and the integer addresses are not wrapped:
// an address would let Python build a view that holds nothing.
%ignore vallis::chem::fingerprint::Fingerprint::WordDataAddress;
%ignore vallis::chem::fingerprint::CountFingerprint::IndexDataAddress;
%ignore vallis::chem::fingerprint::CountFingerprint::CountDataAddress;
%ignore vallis::chem::fingerprint::CountFingerprint64::IndexDataAddress;
%ignore vallis::chem::fingerprint::CountFingerprint64::CountDataAddress;
%ignore vallis::chem::fingerprint::SparseFingerprint::IndexDataAddress;
%ignore vallis::chem::fingerprint::Batch::WordDataAddress;
%ignore vallis::chem::fingerprint::Batch::PopCountDataAddress;
%ignore vallis::chem::fingerprint::CountBatch::IndexDataAddress;
%ignore vallis::chem::fingerprint::CountBatch::CountDataAddress;
%ignore vallis::chem::fingerprint::CountBatch::RowOffsetDataAddress;
%ignore vallis::chem::fingerprint::SparseBatch::IndexDataAddress;
%ignore vallis::chem::fingerprint::SparseBatch::RowOffsetDataAddress;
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

// Python exports a batch through __arrow_c_stream__ and builds one through
// from_arrow (see the Arrow section below), so the C++ forms are private or
// replaced: FromArrow takes an rvalue ArrowStream, which Python cannot pass.
%rename(_to_arrow) vallis::chem::fingerprint::Batch::ToArrow;
%rename(_to_arrow) vallis::chem::fingerprint::CountBatch::ToArrow;
%rename(_to_arrow) vallis::chem::fingerprint::SparseBatch::ToArrow;
%ignore vallis::chem::fingerprint::Batch::FromArrow;
%ignore vallis::chem::fingerprint::CountBatch::FromArrow;
%ignore vallis::chem::fingerprint::SparseBatch::FromArrow;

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

// The batch builders take std::vectors of fingerprints, copied in from any
// iterable (see sequence_in.i) rather than wrapped as a class.
VALLIS_OBJECT_VECTOR_IN(vallis::chem::fingerprint::Fingerprint, "Fingerprint")
VALLIS_OBJECT_VECTOR_IN(vallis::chem::fingerprint::CountFingerprint, "CountFingerprint")
VALLIS_OBJECT_VECTOR_IN(vallis::chem::fingerprint::SparseFingerprint, "SparseFingerprint")

// Python reads a batch's row identity through titles() and record_indices(),
// which return lists. Identity() would hand out a reference into the batch.
VALLIS_IDENTITY_OUT
%ignore vallis::chem::fingerprint::Batch::Identity;
%ignore vallis::chem::fingerprint::CountBatch::Identity;
%ignore vallis::chem::fingerprint::SparseBatch::Identity;

// Python builds batches from readers through from_reader (see the build
// functions below), so the C++ FromReader methods, the Generator base and the
// sparse and count forms it adds to the generators are not wrapped.
%ignore vallis::chem::fingerprint::Batch::FromReader;
%ignore vallis::chem::fingerprint::CountBatch::FromReader;
%ignore vallis::chem::fingerprint::SparseBatch::FromReader;
%ignore vallis::chem::fingerprint::Generator;
%ignore vallis::chem::fingerprint::Generator::operator=;
%ignore vallis::chem::fingerprint::MorganGenerator::Sparse;
%ignore vallis::chem::fingerprint::MorganGenerator::Count;
%ignore vallis::chem::fingerprint::MorganGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::MorganGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::MorganGenerator::CountSpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::Sparse;
%ignore vallis::chem::fingerprint::AtomPairGenerator::Count;
%ignore vallis::chem::fingerprint::AtomPairGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::CountSpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::Sparse;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::Count;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::CountSpec;
%include "vallis/chem/fingerprint/generator.h"

%include "vallis/chem/fingerprint/batch.h"
%include "vallis/chem/fingerprint/count_batch.h"
%include "vallis/chem/fingerprint/sparse_batch.h"
%include "vallis/chem/fingerprint/morgan.h"
%include "vallis/chem/fingerprint/atom_pair.h"
%include "vallis/chem/fingerprint/topological_torsion.h"
%include "vallis/chem/fingerprint/openeye.h"

// ============================================================================
// Batch builds from readers and iterables
// ============================================================================
// The package's from_reader methods call these with the source vallis/chem/_build.py
// prepares: a producer capsule for an io Reader, or the iterable itself. The C++
// Generator base is not wrapped, so the generator converts from any of the three
// wrapped generator classes.
%{
#include "vallis/chem/fingerprint/detail/build.h"
%}

%typemap(in) const vallis::chem::fingerprint::Generator& generator {
    void* generator_ptr = nullptr;
    if (SWIG_IsOK(SWIG_ConvertPtr($input, &generator_ptr,
                                  $descriptor(vallis::chem::fingerprint::MorganGenerator*), 0)) &&
        generator_ptr) {
        $1 = static_cast<vallis::chem::fingerprint::MorganGenerator*>(generator_ptr);
    } else if (SWIG_IsOK(SWIG_ConvertPtr($input, &generator_ptr,
                                         $descriptor(vallis::chem::fingerprint::AtomPairGenerator*),
                                         0)) &&
               generator_ptr) {
        $1 = static_cast<vallis::chem::fingerprint::AtomPairGenerator*>(generator_ptr);
    } else if (SWIG_IsOK(SWIG_ConvertPtr(
                   $input, &generator_ptr,
                   $descriptor(vallis::chem::fingerprint::TopologicalTorsionGenerator*), 0)) &&
               generator_ptr) {
        $1 = static_cast<vallis::chem::fingerprint::TopologicalTorsionGenerator*>(generator_ptr);
    } else {
        PyErr_Format(PyExc_TypeError,
                     "generator must be a MorganGenerator, AtomPairGenerator or "
                     "TopologicalTorsionGenerator, not %R",
                     reinterpret_cast<PyObject*>(Py_TYPE($input)));
        SWIG_fail;
    }
}

VALLIS_BUILD_EXCEPTION(_dense_batch_from_source)
VALLIS_BUILD_EXCEPTION(_sparse_batch_from_source)
VALLIS_BUILD_EXCEPTION(_count_batch_from_source)

%inline %{
vallis::chem::fingerprint::Batch
_dense_batch_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                         std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::dense_batch_from_producer(
                producer, generator, options, checkpoint);
        });
}

vallis::chem::fingerprint::SparseBatch
_sparse_batch_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                          std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::sparse_batch_from_producer(
                producer, generator, options, checkpoint);
        });
}

vallis::chem::fingerprint::CountBatch
_count_batch_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                         std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::count_batch_from_producer(
                producer, generator, options, checkpoint);
        });
}
%}

// ============================================================================
// numpy view sources, snapshots and equality
// ============================================================================
// Each _*_view method returns (StorageBuffer, shape) for the package's numpy
// views (see the numpy views section above). A batch's buffer holds a copy of
// the batch, which shares its storage; a fingerprint's holds a copy of the
// fingerprint.
%define VALLIS_FINGERPRINT_VIEW(METHOD, CLASS, ACCESSOR, ...)
    PyObject* METHOD() const {
        auto snapshot = std::make_shared<const vallis::chem::fingerprint::CLASS>(*$self);
        const auto& values = snapshot->ACCESSOR();
        return vallis_storage_view(snapshot, values.data(), values.size(), {__VA_ARGS__});
    }
%enddef

%extend vallis::chem::fingerprint::Fingerprint {
    VALLIS_FINGERPRINT_VIEW(_words_view, Fingerprint, Words, snapshot->WordCount())
}
%extend vallis::chem::fingerprint::CountFingerprint {
    VALLIS_FINGERPRINT_VIEW(_indices_view, CountFingerprint, Indices, snapshot->Indices().size())
    VALLIS_FINGERPRINT_VIEW(_counts_view, CountFingerprint, Counts, snapshot->Counts().size())
}
%extend vallis::chem::fingerprint::CountFingerprint64 {
    VALLIS_FINGERPRINT_VIEW(_indices_view, CountFingerprint64, Indices, snapshot->Indices().size())
    VALLIS_FINGERPRINT_VIEW(_counts_view, CountFingerprint64, Counts, snapshot->Counts().size())
}
%extend vallis::chem::fingerprint::SparseFingerprint {
    VALLIS_FINGERPRINT_VIEW(_indices_view, SparseFingerprint, Indices, snapshot->Indices().size())
}

// _snapshot returns a copy that shares the batch's storage, for the similarity
// package's kernels to read (see vallis/chem/similarity/__init__.py).
%define VALLIS_FINGERPRINT_BATCH_SHARED(CLASS)
    vallis::chem::fingerprint::CLASS _snapshot() const { return *$self; }
    bool _equals(const vallis::chem::fingerprint::CLASS& other) const { return *$self == other; }
%enddef

%extend vallis::chem::fingerprint::Batch {
    VALLIS_FINGERPRINT_VIEW(_words_view, Batch, Words, snapshot->Size(),
                            snapshot->WordsPerFingerprint())
    VALLIS_FINGERPRINT_VIEW(_popcounts_view, Batch, PopCounts, snapshot->Size())
    VALLIS_FINGERPRINT_BATCH_SHARED(Batch)
}
%extend vallis::chem::fingerprint::SparseBatch {
    VALLIS_FINGERPRINT_VIEW(_indices_view, SparseBatch, Indices, snapshot->EntryCount())
    VALLIS_FINGERPRINT_VIEW(_row_offsets_view, SparseBatch, RowOffsets,
                            snapshot->RowOffsets().size())
    VALLIS_FINGERPRINT_BATCH_SHARED(SparseBatch)
}
%extend vallis::chem::fingerprint::CountBatch {
    VALLIS_FINGERPRINT_VIEW(_indices_view, CountBatch, Indices, snapshot->EntryCount())
    VALLIS_FINGERPRINT_VIEW(_counts_view, CountBatch, Counts, snapshot->EntryCount())
    VALLIS_FINGERPRINT_VIEW(_row_offsets_view, CountBatch, RowOffsets,
                            snapshot->RowOffsets().size())
    VALLIS_FINGERPRINT_BATCH_SHARED(CountBatch)
}

// ============================================================================
// Arrow
// ============================================================================
// A batch exports through _to_arrow, whose io.ArrowStream the package hands
// over as __arrow_c_stream__. from_arrow passes the "arrow_array_stream"
// capsule of any Arrow producer to these functions, which move the stream out
// of it (a consumer leaves the capsule's struct released) and build the batch
// with the GIL released: FromArrow touches no Python object, and a producer that
// needs Python (a pyarrow reader over a Python iterator, say) takes the GIL in
// its own callbacks.
%{
#include <exception>
#include <optional>

namespace {

const char* const VALLIS_FINGERPRINT_ARROW_STREAM_CAPSULE = "arrow_array_stream";

template <typename BatchType>
BatchType vallis_batch_from_arrow_capsule(PyObject* capsule) {
    if (!PyCapsule_IsValid(capsule, VALLIS_FINGERPRINT_ARROW_STREAM_CAPSULE)) {
        throw std::invalid_argument(
            "__arrow_c_stream__ did not return an 'arrow_array_stream' PyCapsule");
    }
    auto* raw = static_cast<ArrowArrayStream*>(
        PyCapsule_GetPointer(capsule, VALLIS_FINGERPRINT_ARROW_STREAM_CAPSULE));
    if (raw->release == nullptr) {
        throw std::invalid_argument("The Arrow stream was already consumed.");
    }
    vallis::chem::io::ArrowStream stream(std::move(*raw));

    std::optional<BatchType> batch;
    std::exception_ptr failure;
    PyThreadState* thread_state = PyEval_SaveThread();
    try {
        batch.emplace(BatchType::FromArrow(std::move(stream)));
    } catch (...) {
        failure = std::current_exception();
    }
    PyEval_RestoreThread(thread_state);
    if (failure) {
        std::rethrow_exception(failure);
    }
    return std::move(*batch);
}

}  // namespace
%}

%inline %{
vallis::chem::fingerprint::Batch _dense_batch_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::fingerprint::Batch>(capsule);
}

vallis::chem::fingerprint::SparseBatch _sparse_batch_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::fingerprint::SparseBatch>(capsule);
}

vallis::chem::fingerprint::CountBatch _count_batch_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::fingerprint::CountBatch>(capsule);
}
%}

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
