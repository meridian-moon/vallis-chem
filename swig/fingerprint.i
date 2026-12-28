// swig/fingerprint.i
// SWIG interface file for the vallis.chem.fingerprint Python bindings
%module(package="vallis.chem") _fingerprint

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// The numpy views' StorageBuffer, whose %begin block must precede Python.h.
%include "storage_buffer.i"

// The batch builds from Arrow capsules.
%include "arrow_in.i"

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
DEFINE_OE_TYPE_CHECKER(oefingerprint, "openeye.oegraphsim", "OEFingerPrint",
                       "_p_OEGraphSim__OEFingerPrint")
%}

OE_CROSS_RUNTIME_REF_TYPEMAPS(OEGraphSim::OEFingerPrint, oefingerprint, "Expected OEFingerPrint object.")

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
%include "common_in.i"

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
// Applied after %import "io.i" so this module does not pick up io's exception
// classes.
VALLIS_DEFAULT_EXCEPTION

// Fingerprint generation reads only the C++ molecule, so it runs without the
// GIL and other Python threads can generate at the same time.
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::MorganGenerator::Fingerprint)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::AtomPairGenerator::Fingerprint)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::TopologicalTorsionGenerator::Fingerprint)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_with_mapping)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_count)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_count_with_mapping)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse_with_mapping)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse_count)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::morgan_sparse_count_with_mapping)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::profile_morgan)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::atom_pair)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::atom_pair_count)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::atom_pair_sparse)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::atom_pair_sparse_count)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::profile_atom_pair)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion_count)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion_sparse)
VALLIS_RELEASE_GIL(vallis::chem::fingerprint::topological_torsion_sparse_count)

// OEGraphSim makes these, so they also need a thread-safe memory pool.
VALLIS_RELEASE_GIL_FOR_OPENEYE(vallis::chem::fingerprint::OpenEyeGenerator::Fingerprint)

// ============================================================================
// numpy views
// ============================================================================
// The package's numpy views (Batch.words, SparseBatch.indices, Fingerprint.words
// and the rest) sit on a StorageBuffer (see storage_buffer.i). A single
// fingerprint is small and mutable in place (set_bit), so its view holds a
// snapshot copy of the fingerprint.

// ============================================================================
// Ownership
// ============================================================================
// Member variables are read by value, so a field such as options.count_bounds
// stays valid after the struct it came from is collected.
%feature("naturalvar", "1");

// Spec() and Options() return references into their owner; Python gets copies,
// because a view would dangle once Python collects the owner.
VALLIS_RETURN_COPY(
    vallis::chem::fingerprint::Spec,
    vallis::chem::fingerprint::MorganOptions,
    vallis::chem::fingerprint::AtomPairOptions,
    vallis::chem::fingerprint::TopologicalTorsionOptions,
    vallis::chem::fingerprint::OpenEyeOptions)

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
%ignore vallis::chem::fingerprint::CountBatch64::IndexDataAddress;
%ignore vallis::chem::fingerprint::CountBatch64::CountDataAddress;
%ignore vallis::chem::fingerprint::CountBatch64::RowOffsetDataAddress;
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
%ignore vallis::chem::fingerprint::CountBatch64::RowIndices;
%ignore vallis::chem::fingerprint::CountBatch64::RowCounts;
%ignore vallis::chem::fingerprint::CountBatch64::Indices;
%ignore vallis::chem::fingerprint::CountBatch64::Counts;
%ignore vallis::chem::fingerprint::CountBatch64::RowOffsets;
%ignore vallis::chem::fingerprint::CountBatch64::IndexData;
%ignore vallis::chem::fingerprint::CountBatch64::CountData;
%ignore vallis::chem::fingerprint::CountBatch64::RowOffsetData;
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
%rename(_spec) vallis::chem::fingerprint::CountBatch64::Spec;
%rename(_spec) vallis::chem::fingerprint::SparseBatch::Spec;
%rename(_nonzero_count) vallis::chem::fingerprint::CountFingerprint::NonzeroCount;
%rename(_total_count) vallis::chem::fingerprint::CountFingerprint::TotalCount;
%rename(_nonzero_count) vallis::chem::fingerprint::CountFingerprint64::NonzeroCount;
%rename(_total_count) vallis::chem::fingerprint::CountFingerprint64::TotalCount;
%rename(_size) vallis::chem::fingerprint::Batch::Size;
%rename(_size) vallis::chem::fingerprint::CountBatch::Size;
%rename(_size) vallis::chem::fingerprint::CountBatch64::Size;
%rename(_size) vallis::chem::fingerprint::SparseBatch::Size;
%rename(_entry_count) vallis::chem::fingerprint::CountBatch::EntryCount;
%rename(_entry_count) vallis::chem::fingerprint::CountBatch64::EntryCount;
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
%rename(_to_arrow) vallis::chem::fingerprint::CountBatch64::ToArrow;
%rename(_to_arrow) vallis::chem::fingerprint::SparseBatch::ToArrow;
%ignore vallis::chem::fingerprint::Batch::FromArrow;
%ignore vallis::chem::fingerprint::CountBatch::FromArrow;
%ignore vallis::chem::fingerprint::CountBatch64::FromArrow;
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
VALLIS_OBJECT_VECTOR_IN(vallis::chem::fingerprint::CountFingerprint64, "CountFingerprint64")
VALLIS_OBJECT_VECTOR_IN(vallis::chem::fingerprint::SparseFingerprint, "SparseFingerprint")

// Python reads a batch's row identity through titles() and record_indices(),
// which return lists. Identity() would hand out a reference into the batch.
VALLIS_IDENTITY_OUT
%ignore vallis::chem::fingerprint::Batch::Identity;
%ignore vallis::chem::fingerprint::CountBatch::Identity;
%ignore vallis::chem::fingerprint::CountBatch64::Identity;
%ignore vallis::chem::fingerprint::SparseBatch::Identity;

// Python builds batches from readers through from_reader (see the build
// functions below), so the C++ FromReader methods, CountBatch's CountForm, the
// Generator base and what it adds to the generators for those builds (the sparse and
// count forms, and RunsOpenEyeCode) are not wrapped.
%ignore vallis::chem::fingerprint::Batch::FromReader;
%ignore vallis::chem::fingerprint::CountBatch::FromReader;
%ignore vallis::chem::fingerprint::CountBatch64::FromReader;
%ignore vallis::chem::fingerprint::SparseBatch::FromReader;
%ignore vallis::chem::fingerprint::CountForm;
%ignore vallis::chem::fingerprint::Generator;
%ignore vallis::chem::fingerprint::Generator::operator=;
%ignore vallis::chem::fingerprint::MorganGenerator::Sparse;
%ignore vallis::chem::fingerprint::MorganGenerator::Count;
%ignore vallis::chem::fingerprint::MorganGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::MorganGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::MorganGenerator::CountSpec;
%ignore vallis::chem::fingerprint::MorganGenerator::SparseCount;
%ignore vallis::chem::fingerprint::MorganGenerator::SparseCountSpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::Sparse;
%ignore vallis::chem::fingerprint::AtomPairGenerator::Count;
%ignore vallis::chem::fingerprint::AtomPairGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::CountSpec;
%ignore vallis::chem::fingerprint::AtomPairGenerator::SparseCount;
%ignore vallis::chem::fingerprint::AtomPairGenerator::SparseCountSpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::Sparse;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::Count;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::CountSpec;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::SparseCount64;
%ignore vallis::chem::fingerprint::TopologicalTorsionGenerator::SparseCount64Spec;
%ignore vallis::chem::fingerprint::OpenEyeGenerator::Sparse;
%ignore vallis::chem::fingerprint::OpenEyeGenerator::Count;
%ignore vallis::chem::fingerprint::OpenEyeGenerator::BinarySpec;
%ignore vallis::chem::fingerprint::OpenEyeGenerator::SparseSpec;
%ignore vallis::chem::fingerprint::OpenEyeGenerator::CountSpec;
%ignore vallis::chem::fingerprint::OpenEyeGenerator::RunsOpenEyeCode;

// Batch.take copies its indices in from any iterable of integers, anything with
// __index__. One that no std::size_t holds, a negative one included, is out of range for
// every batch, so it is the same IndexError as one past the last row.
%typemap(in) const std::vector< std::size_t >& indices (std::vector< std::size_t > items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, "int", [&](PyObject* item) {
            PyObject* integer = PyNumber_Index(item);
            if (!integer) {
                if (PyErr_ExceptionMatches(PyExc_TypeError)) {
                    PyErr_Clear();
                }
                return false;
            }
            const std::size_t index = PyLong_AsSize_t(integer);
            if (index == static_cast<std::size_t>(-1) && PyErr_Occurred()) {
                if (PyErr_ExceptionMatches(PyExc_OverflowError)) {
                    PyErr_Clear();
                    PyErr_Format(PyExc_IndexError, "Batch index %S is out of range.", integer);
                    // Python refuses to print an integer of thousands of digits.
                    if (!PyErr_ExceptionMatches(PyExc_IndexError)) {
                        PyErr_SetString(PyExc_IndexError, "Batch index is out of range.");
                    }
                }
                Py_DECREF(integer);
                return false;
            }
            Py_DECREF(integer);
            items.push_back(index);
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(freearg) const std::vector< std::size_t >& indices ""

// Python calls the extension below, which copies the rows without the GIL.
%ignore vallis::chem::fingerprint::Batch::Take;
%exception vallis::chem::fingerprint::Batch::take {
    try {
        $action
    } catch (const std::out_of_range& e) {
        SWIG_exception(SWIG_IndexError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    }
}

%feature("docstring") vallis::chem::fingerprint::Batch::take "
Return a batch of the chosen rows, with their titles and record indices.

The rows come in the order of ``indices``, which may repeat one or be empty.
The new batch has this batch's spec.

:param indices: Row positions: any iterable of integers, such as a numpy
    array. A negative index does not count from the end.
:returns: A new :class:`Batch`.
:raises IndexError: When an index is negative or not smaller than ``size``.
:raises TypeError: When ``indices`` is not an iterable of integers.
"
// The headers describe C++ copies of a batch, which share storage and then
// change separately. copy.copy() in Python makes a second proxy of one batch.
%feature("docstring") vallis::chem::fingerprint::Batch "
Contiguous row-major storage for dense binary fingerprints.

A numpy view or an Arrow export keeps the rows it was made from when the
batch grows.
"
%feature("docstring") vallis::chem::fingerprint::SparseBatch "
Contiguous sparse binary fingerprint batch.

Rows are stored in CSR-like form. ``row_offsets[row]`` and
``row_offsets[row + 1]`` bound each row in the flattened index array.

A numpy view or an Arrow export keeps the rows it was made from when the
batch grows.
"
%feature("docstring") vallis::chem::fingerprint::CountBatch "
Contiguous sparse counted fingerprint batch.

Rows are stored in CSR-like form. ``row_offsets[row]`` and
``row_offsets[row + 1]`` bound each row in the flattened index and count
arrays.

A numpy view or an Arrow export keeps the rows it was made from when the
batch grows.
"
%feature("docstring") vallis::chem::fingerprint::CountBatch64 "
Contiguous sparse counted fingerprint batch with 64-bit indices.

Holds ``CountFingerprint64`` rows: the unfolded counts of a method whose own
feature identifiers exceed 32 bits, as topological torsions' do. ``CountBatch``
holds folded counts and the unfolded counts of the methods with 32-bit
identifiers.

Rows are stored in CSR-like form. ``row_offsets[row]`` and
``row_offsets[row + 1]`` bound each row in the flattened index and count
arrays.

A numpy view or an Arrow export keeps the rows it was made from when the
batch grows.
"
// SWIG would put the \endcond before this class into its docstring.
%feature("docstring") vallis::chem::fingerprint::MappedFingerprint "
Dense binary Morgan fingerprint plus separate environment mappings.
"

%include "vallis/chem/fingerprint/generator.h"

%include "vallis/chem/fingerprint/batch.h"
%extend vallis::chem::fingerprint::Batch {
    vallis::chem::fingerprint::Batch take(const std::vector< std::size_t >& indices) const {
        // Another Python thread may append to this batch meanwhile; its copy keeps the
        // rows of now.
        const vallis::chem::fingerprint::Batch snapshot(*$self);
        const VallisGilRelease released;
        return snapshot.Take(indices);
    }
}
%include "vallis/chem/fingerprint/count_batch.h"
%include "vallis/chem/fingerprint/count_batch64.h"
%include "vallis/chem/fingerprint/sparse_batch.h"
%include "vallis/chem/fingerprint/morgan.h"
%include "vallis/chem/fingerprint/atom_pair.h"
%include "vallis/chem/fingerprint/topological_torsion.h"
%include "vallis/chem/fingerprint/openeye.h"
%include "vallis/chem/fingerprint/openeye_generator.h"

// ============================================================================
// Batch builds from readers and iterables
// ============================================================================
// The package's from_reader methods call these with the source vallis/chem/_build.py
// prepares: a producer capsule for an io Reader, or the iterable itself. The C++
// Generator base is not wrapped, so the generator converts from any of the four
// wrapped generator classes.
%{
#include "vallis/chem/fingerprint/detail/build.h"

namespace {

// Raises TypeError when GENERATOR lacks the count form SPEC_OF describes: it is
// the wrong type of argument. Asking for the spec before the build, rather than catching
// std::logic_error from it, keeps any other logic error a RuntimeError, and leaves the
// source untouched. Options that rule the form out are a std::invalid_argument, which
// stays a ValueError.
void vallis_require_count_form(
    const vallis::chem::fingerprint::Generator& generator,
    vallis::chem::fingerprint::Spec (vallis::chem::fingerprint::Generator::*spec_of)() const) {
    try {
        (void)(generator.*spec_of)();
    } catch (const std::invalid_argument&) {
        throw;
    } catch (const std::logic_error& e) {
        PyErr_SetString(PyExc_TypeError, e.what());
        throw VallisPythonErrorSet{};
    }
}

}  // namespace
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
    } else if (SWIG_IsOK(SWIG_ConvertPtr($input, &generator_ptr,
                                         $descriptor(vallis::chem::fingerprint::OpenEyeGenerator*),
                                         0)) &&
               generator_ptr) {
        $1 = static_cast<vallis::chem::fingerprint::OpenEyeGenerator*>(generator_ptr);
    } else {
        PyErr_Format(PyExc_TypeError,
                     "generator must be a MorganGenerator, AtomPairGenerator, "
                     "TopologicalTorsionGenerator or OpenEyeGenerator, not %R",
                     reinterpret_cast<PyObject*>(Py_TYPE($input)));
        SWIG_fail;
    }
}

VALLIS_BUILD_EXCEPTION(_dense_batch_from_source)
VALLIS_BUILD_EXCEPTION(_sparse_batch_from_source)
VALLIS_BUILD_EXCEPTION(_count_batch_from_source)
VALLIS_BUILD_EXCEPTION(_count_batch64_from_source)

%inline %{
vallis::chem::fingerprint::Batch
_dense_batch_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                         std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::dense_batch_from_producer(
                producer, generator, options, checkpoint);
        },
        vallis::chem::fingerprint::detail::build_stays_on_calling_thread(generator));
}

vallis::chem::fingerprint::SparseBatch
_sparse_batch_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                          std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::sparse_batch_from_producer(
                producer, generator, options, checkpoint);
        },
        vallis::chem::fingerprint::detail::build_stays_on_calling_thread(generator));
}

vallis::chem::fingerprint::CountBatch
_count_batch_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                         std::size_t threads, std::size_t chunk_size, bool raise_errors,
                         bool unfolded) {
    vallis_require_count_form(generator,
                              unfolded ? &vallis::chem::fingerprint::Generator::SparseCountSpec
                                       : &vallis::chem::fingerprint::Generator::CountSpec);
    const auto form = unfolded ? vallis::chem::fingerprint::CountForm::UNFOLDED
                               : vallis::chem::fingerprint::CountForm::FOLDED;
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator, form](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::count_batch_from_producer(
                producer, generator, options, checkpoint, form);
        },
        vallis::chem::fingerprint::detail::build_stays_on_calling_thread(generator));
}

vallis::chem::fingerprint::CountBatch64
_count_batch64_from_source(PyObject* source, const vallis::chem::fingerprint::Generator& generator,
                           std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    vallis_require_count_form(generator, &vallis::chem::fingerprint::Generator::SparseCount64Spec);
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&generator](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::fingerprint::detail::count_batch64_from_producer(
                producer, generator, options, checkpoint);
        },
        vallis::chem::fingerprint::detail::build_stays_on_calling_thread(generator));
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
%extend vallis::chem::fingerprint::CountBatch64 {
    VALLIS_FINGERPRINT_VIEW(_indices_view, CountBatch64, Indices, snapshot->EntryCount())
    VALLIS_FINGERPRINT_VIEW(_counts_view, CountBatch64, Counts, snapshot->EntryCount())
    VALLIS_FINGERPRINT_VIEW(_row_offsets_view, CountBatch64, RowOffsets,
                            snapshot->RowOffsets().size())
    VALLIS_FINGERPRINT_BATCH_SHARED(CountBatch64)
}

// ============================================================================
// Arrow
// ============================================================================
// A batch exports through _to_arrow, whose io.ArrowStream the package hands
// over as __arrow_c_stream__. from_arrow passes the "arrow_array_stream"
// capsule of any Arrow producer to these functions (see arrow_in.i).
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

vallis::chem::fingerprint::CountBatch64 _count_batch64_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::fingerprint::CountBatch64>(capsule);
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
VALLIS_FINGERPRINT_SPARSE_BATCH_PRESENTATION(CountBatch64)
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

%extend vallis::chem::fingerprint::OpenEyeGenerator {
%pythoncode %{
    def __repr__(self):
        options = self.options()
        name = type(self).__name__
        if options.type == OpenEyeType_MACCS:
            return f"{name}(type='maccs')"
        type_name = {
            OpenEyeType_CIRCULAR: "circular",
            OpenEyeType_TREE: "tree",
            OpenEyeType_PATH: "path",
        }[options.type]
        return (
            f"{name}(type={type_name!r}, num_bits={options.num_bits}, "
            f"min_distance={options.min_distance}, max_distance={options.max_distance})"
        )
%}
}
