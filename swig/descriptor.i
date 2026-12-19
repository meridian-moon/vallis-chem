// swig/descriptor.i
// SWIG interface file for the vallis.chem.descriptor Python bindings
%module(package="vallis.chem") _descriptor

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/descriptor.h"
#include "vallis/chem/descriptor/detail/batch_addresses.h"
#include "vallis/chem/fingerprint.h"
#include <oechem.h>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ============================================================================
// Library typemaps
// ============================================================================
// These come before the view bookkeeping and the %import lines so their
// support code is emitted into this module. No std::vector is wrapped as a
// class: the typemaps below copy Python iterables in and return Python lists,
// so no Python object ever refers into a C++ vector's buffer.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_shared_ptr.i"

// ============================================================================
// Live numpy views
// ============================================================================
// The package's numpy views read row and batch storage in place (legacy
// counts and offsets, kallisto batch columns); the shared bookkeeping in
// view_exports.i makes the wrappers that reallocate or free that storage
// refuse while a view is alive. It is included before %import "fingerprint.i",
// which includes it too: SWIG reads each file once, and a file first read
// under %import would contribute no wrappers here.

// Resolves the wrapped row or batch whose storage a view reads, and keeps the
// Python object as well, which the token holds alive.
%typemap(in, numinputs=1) (PyObject* owner, const void* storage_owner) {
    swig_type_info* const storage_types[] = {
        $descriptor(vallis::chem::descriptor::Row*),
        $descriptor(vallis::chem::descriptor::Batch*),
        $descriptor(vallis::chem::descriptor::AtomBatch*),
        $descriptor(vallis::chem::descriptor::BondBatch*),
    };
    $1 = $input;
    // SWIG declares the argument without its const, so the cast matches
    // whichever spelling the wrapper uses.
    $2 = ($2_ltype)vallis_view_storage_owner($input, storage_types,
                                             sizeof(storage_types) / sizeof(storage_types[0]));
    if (!$2) {
        PyErr_Format(PyExc_TypeError,
                     "$symname expects a descriptor row or batch object, not %R",
                     reinterpret_cast<PyObject*>(Py_TYPE($input)));
        SWIG_fail;
    }
}

%include "view_exports.i"

// Schemas are shared between rows, batches and calculators, and the sources
// are polymorphic, so Python holds both through shared pointers.
%shared_ptr(vallis::chem::descriptor::Schema)
%shared_ptr(vallis::chem::descriptor::Source)
%shared_ptr(vallis::chem::descriptor::MordredSource)
%shared_ptr(vallis::chem::descriptor::PropertySource)
%shared_ptr(vallis::chem::descriptor::RDKitSource)

// ============================================================================
// io and fingerprint types
// ============================================================================
// fingerprint.i provides the Morgan, Atom Pair and Topological Torsion option
// structs that the counted-key functions take.
%import "io.i"
%import "fingerprint.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::invalid_argument (bad values, mismatched schemas) becomes ValueError;
// every other C++ exception becomes RuntimeError. Defined after the imports so
// this module does not pick up their exception handlers.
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

// Descriptor computation reads only C++ data (the molecule, or buffers the
// caller pins), so it runs without the GIL and other Python threads can
// compute at the same time.
%define VALLIS_DESCRIPTOR_RELEASE_GIL(FUNC)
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

VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::mordred)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::rdkit)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis_descriptor_morgan)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis_descriptor_atom_pair)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis_descriptor_topological_torsion)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::kallisto_atoms)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::kallisto_bonds)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::kallisto_bond_batch)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis_descriptor_kallisto_atom_batch)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis_descriptor_kallisto_sterimol)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::Source::Compute)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::MordredSource::Compute)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::PropertySource::Compute)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::RDKitSource::Compute)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::Calculator::Compute)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::Calculator::CalculateBatch)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::column_statistics)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::covariance_matrix)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::inverse_covariance_matrix)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::detail::column_statistics_address)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::detail::covariance_matrix_address)
VALLIS_DESCRIPTOR_RELEASE_GIL(vallis::chem::descriptor::detail::inverse_covariance_matrix_address)

// Append reallocates a batch's storage, and destroying a row or batch frees
// it, so both refuse while a numpy view of that object is alive.
VALLIS_REFUSE_WHILE_EXPORTED(vallis::chem::descriptor::Batch::Append, "Batch.append")
VALLIS_REFUSE_WHILE_EXPORTED(vallis::chem::descriptor::AtomBatch::Append, "AtomBatch.append")
VALLIS_REFUSE_WHILE_EXPORTED(vallis::chem::descriptor::BondBatch::Append, "BondBatch.append")
VALLIS_KEEP_WHILE_EXPORTED(vallis::chem::descriptor::Row::~Row, "Row")
VALLIS_KEEP_WHILE_EXPORTED(vallis::chem::descriptor::Batch::~Batch, "Batch")
VALLIS_KEEP_WHILE_EXPORTED(vallis::chem::descriptor::AtomBatch::~AtomBatch, "AtomBatch")
VALLIS_KEEP_WHILE_EXPORTED(vallis::chem::descriptor::BondBatch::~BondBatch, "BondBatch")

// ============================================================================
// Sequence conversion
// ============================================================================
%{
namespace {

// Copies the items of any Python iterable into a C++ vector through APPEND,
// which converts one item and returns false when it cannot. The extension uses
// the stable ABI, which has no PySequence_Fast macros, so the items are read
// through the iterator protocol. A str or bytes is refused rather than read
// as a sequence of characters.
template <typename Append>
bool vallis_sequence_in(PyObject* input, const char* symname, int argnum,
                        const char* element_name, Append append) {
    if (PyUnicode_Check(input) || PyBytes_Check(input)) {
        PyErr_Format(PyExc_TypeError, "argument %d of %s must be an iterable of %s, not %R",
                     argnum, symname, element_name, reinterpret_cast<PyObject*>(Py_TYPE(input)));
        return false;
    }
    PyObject* iterator = PyObject_GetIter(input);
    if (!iterator) {
        return false;
    }
    Py_ssize_t index = 0;
    PyObject* item = nullptr;
    try {
        while ((item = PyIter_Next(iterator)) != nullptr) {
            if (!append(item)) {
                if (!PyErr_Occurred()) {
                    PyErr_Format(PyExc_TypeError,
                                 "argument %d of %s must be an iterable of %s; item %zd is %R",
                                 argnum, symname, element_name, index,
                                 reinterpret_cast<PyObject*>(Py_TYPE(item)));
                }
                break;
            }
            Py_DECREF(item);
            item = nullptr;
            ++index;
        }
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
    }
    Py_XDECREF(item);
    Py_DECREF(iterator);
    return !PyErr_Occurred();
}

bool vallis_is_sequence_argument(PyObject* input) {
    return (PySequence_Check(input) || PyIter_Check(input)) && !PyUnicode_Check(input) &&
           !PyBytes_Check(input);
}

bool vallis_string_from(PyObject* item, std::string& out) {
    if (!PyUnicode_Check(item)) {
        return false;
    }
    Py_ssize_t size = 0;
    const char* data = PyUnicode_AsUTF8AndSize(item, &size);
    if (!data) {
        return false;
    }
    out.assign(data, static_cast<std::size_t>(size));
    return true;
}

// Integers go through __index__, so numpy integers convert like Python ints;
// a float is refused rather than truncated.
bool vallis_int64_from(PyObject* item, std::int64_t& out) {
    PyObject* index = PyNumber_Index(item);
    if (!index) {
        PyErr_Clear();
        return false;
    }
    const long long value = PyLong_AsLongLong(index);
    Py_DECREF(index);
    if (value == -1 && PyErr_Occurred()) {
        return false;
    }
    out = static_cast<std::int64_t>(value);
    return true;
}

bool vallis_uint64_from(PyObject* item, unsigned long long maximum, unsigned long long& out) {
    PyObject* index = PyNumber_Index(item);
    if (!index) {
        PyErr_Clear();
        return false;
    }
    const unsigned long long value = PyLong_AsUnsignedLongLong(index);
    Py_DECREF(index);
    if (PyErr_Occurred()) {
        return false;
    }
    if (value > maximum) {
        PyErr_Format(PyExc_OverflowError, "%llu is larger than %llu", value, maximum);
        return false;
    }
    out = value;
    return true;
}

bool vallis_double_from(PyObject* item, double& out) {
    const double value = PyFloat_AsDouble(item);
    if (value == -1.0 && PyErr_Occurred()) {
        PyErr_Clear();
        return false;
    }
    out = value;
    return true;
}

template <typename T, typename Convert>
PyObject* vallis_list_from(const std::vector<T>& values, Convert convert) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(values.size()));
    if (!list) {
        return nullptr;
    }
    for (std::size_t index = 0; index < values.size(); ++index) {
        PyObject* item = convert(values[index]);
        if (!item) {
            Py_DECREF(list);
            return nullptr;
        }
        PyList_SetItem(list, static_cast<Py_ssize_t>(index), item);
    }
    return list;
}

PyObject* vallis_str(const std::string& value) {
    return PyUnicode_FromStringAndSize(value.data(), static_cast<Py_ssize_t>(value.size()));
}

}  // namespace
%}

// A numeric or string vector: copied in from any iterable, returned as a list.
// The by-value and const-reference forms share one conversion.
%define VALLIS_DESCRIPTOR_VALUE_VECTOR(TYPE, NAME, IN_CONVERT, OUT_CONVERT)
%typemap(in) const std::vector< TYPE >& (std::vector< TYPE > items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            TYPE value{};
            if (!IN_CONVERT) {
                return false;
            }
            items.push_back(std::move(value));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(in) std::vector< TYPE > {
    std::vector< TYPE > items;
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            TYPE value{};
            if (!IN_CONVERT) {
                return false;
            }
            items.push_back(std::move(value));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) const std::vector< TYPE >&, std::vector< TYPE > {
    $1 = vallis_is_sequence_argument($input);
}
// The imported std_vector.i typemaps free a converted copy; these copies live
// in the typemap's own locals.
%typemap(freearg) const std::vector< TYPE >&, std::vector< TYPE > ""
%typemap(out) std::vector< TYPE > {
    $result = vallis_list_from(static_cast< const std::vector< TYPE >& >($1), [](const TYPE& value) {
        return OUT_CONVERT;
    });
    if (!$result) {
        SWIG_fail;
    }
}
%typemap(out) const std::vector< TYPE >& {
    $result = vallis_list_from(*$1, [](const TYPE& value) { return OUT_CONVERT; });
    if (!$result) {
        SWIG_fail;
    }
}
%enddef

VALLIS_DESCRIPTOR_VALUE_VECTOR(std::string, "str", vallis_string_from(item, value),
                               vallis_str(value))
VALLIS_DESCRIPTOR_VALUE_VECTOR(std::int64_t, "int", vallis_int64_from(item, value),
                               PyLong_FromLongLong(static_cast<long long>(value)))
VALLIS_DESCRIPTOR_VALUE_VECTOR(double, "float", vallis_double_from(item, value),
                               PyFloat_FromDouble(value))

// The unsigned vectors only travel C++ to Python apart from the counts and
// column indices, whose conversion checks the range.
%{
namespace {
bool vallis_uint32_from(PyObject* item, std::uint32_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::uint32_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::uint32_t>(value);
    return true;
}

bool vallis_size_from(PyObject* item, std::size_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::size_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::size_t>(value);
    return true;
}

bool vallis_uint8_from(PyObject* item, std::uint8_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::uint8_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::uint8_t>(value);
    return true;
}

bool vallis_uint64_value_from(PyObject* item, std::uint64_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::uint64_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::uint64_t>(value);
    return true;
}
}  // namespace
%}

VALLIS_DESCRIPTOR_VALUE_VECTOR(std::uint32_t, "int", vallis_uint32_from(item, value),
                               PyLong_FromUnsignedLongLong(value))
VALLIS_DESCRIPTOR_VALUE_VECTOR(std::size_t, "int", vallis_size_from(item, value),
                               PyLong_FromSize_t(value))
VALLIS_DESCRIPTOR_VALUE_VECTOR(std::uint8_t, "int", vallis_uint8_from(item, value),
                               PyLong_FromUnsignedLong(value))
VALLIS_DESCRIPTOR_VALUE_VECTOR(std::uint64_t, "int", vallis_uint64_value_from(item, value),
                               PyLong_FromUnsignedLongLong(value))

// A vector of wrapped objects is copied in item by item. Python gets copies
// back, never pointers into the vector.
%define VALLIS_DESCRIPTOR_OBJECT_VECTOR_IN(TYPE, NAME)
%typemap(in) const std::vector< TYPE >& (std::vector< TYPE > items) {
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element, $descriptor(TYPE*), 0)) || !element) {
                return false;
            }
            items.push_back(*static_cast<TYPE*>(element));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = &items;
}
%typemap(in) std::vector< TYPE > {
    std::vector< TYPE > items;
    if (!vallis_sequence_in($input, "$symname", $argnum, NAME, [&](PyObject* item) {
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element, $descriptor(TYPE*), 0)) || !element) {
                return false;
            }
            items.push_back(*static_cast<TYPE*>(element));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) const std::vector< TYPE >&, std::vector< TYPE > {
    $1 = vallis_is_sequence_argument($input);
}
%typemap(freearg) const std::vector< TYPE >&, std::vector< TYPE > ""
%enddef

VALLIS_DESCRIPTOR_OBJECT_VECTOR_IN(vallis::chem::descriptor::Definition, "Definition")
VALLIS_DESCRIPTOR_OBJECT_VECTOR_IN(vallis::chem::descriptor::Row, "Row")
VALLIS_DESCRIPTOR_OBJECT_VECTOR_IN(vallis::chem::descriptor::SourceEntry, "SourceEntry")

%typemap(out) const std::vector< vallis::chem::descriptor::Definition >& {
    $result = vallis_list_from(*$1, [](const vallis::chem::descriptor::Definition& value) {
        return SWIG_NewPointerObj(new vallis::chem::descriptor::Definition(value),
                                  $descriptor(vallis::chem::descriptor::Definition*),
                                  SWIG_POINTER_OWN);
    });
    if (!$result) {
        SWIG_fail;
    }
}

// A schema-backed row's values: a Value or None per column, in schema order.
%typemap(in) std::vector< std::optional< vallis::chem::descriptor::Value > > {
    std::vector< std::optional< vallis::chem::descriptor::Value > > items;
    if (!vallis_sequence_in($input, "$symname", $argnum, "Value or None", [&](PyObject* item) {
            if (item == Py_None) {
                items.emplace_back(std::nullopt);
                return true;
            }
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element,
                                           $descriptor(vallis::chem::descriptor::Value*), 0)) ||
                !element) {
                return false;
            }
            items.emplace_back(*static_cast<vallis::chem::descriptor::Value*>(element));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR)
    std::vector< std::optional< vallis::chem::descriptor::Value > > {
    $1 = vallis_is_sequence_argument($input);
}

// The molecule vector of Calculator::CalculateBatch and the kallisto batch
// functions. These release the GIL and dereference the borrowed molecule
// pointers from worker threads, so every molecule must stay alive until the
// call returns. A list or tuple holds its own references, but a lazy sequence
// whose __getitem__ mints a fresh molecule proxy per call keeps none, so the
// only strong reference is the one PySequence_GetItem returns. mols_keepalive
// holds it for every converted element, and the freearg typemap releases them
// after the call. Any other iterable is first copied into a list, which the
// keepalive also holds.
%typemap(in) const std::vector< const OEChem::OEMolBase* >&
        (std::vector< const OEChem::OEMolBase* > mols_tmp, std::vector< PyObject* > mols_keepalive) {
    PyObject* sequence = nullptr;
    if (PySequence_Check($input)) {
        Py_INCREF($input);
        sequence = $input;
    } else {
        sequence = PySequence_List($input);
        if (!sequence) {
            PyErr_Clear();
            SWIG_exception_fail(SWIG_TypeError, "Expected a sequence of OEMolBase-derived objects.");
        }
    }
    const Py_ssize_t seq_len = PySequence_Size(sequence);
    if (seq_len < 0) {
        Py_DECREF(sequence);
        SWIG_fail;
    }
    // A malformed sequence can report a length far larger than any allocation
    // could satisfy (a __len__ returning sys.maxsize). Checking max_size() and
    // guarding the reservations turns that into a Python exception rather than
    // an uncaught C++ exception that aborts the interpreter. Both vectors are
    // still empty here, so the fail label's freearg has nothing to release.
    if (static_cast<std::size_t>(seq_len) >= mols_tmp.max_size() ||
        static_cast<std::size_t>(seq_len) >= mols_keepalive.max_size()) {
        Py_DECREF(sequence);
        SWIG_exception_fail(SWIG_ValueError, "Molecule sequence is too large.");
    }
    try {
        mols_tmp.reserve(static_cast<std::size_t>(seq_len));
        mols_keepalive.reserve(static_cast<std::size_t>(seq_len) + 1);
    } catch (const std::exception& e) {
        Py_DECREF(sequence);
        SWIG_exception_fail(SWIG_MemoryError, e.what());
    }
    // The sequence itself is released with the items, after the call.
    mols_keepalive.push_back(sequence);
    for (Py_ssize_t idx = 0; idx < seq_len; ++idx) {
        PyObject* item = PySequence_GetItem(sequence, idx);
        if (!item) {
            for (PyObject* kept : mols_keepalive) Py_DECREF(kept);
            mols_keepalive.clear();
            SWIG_fail;
        }
        void* argp = 0;
        int res = SWIG_ConvertPtr(item, &argp, $descriptor(OEChem::OEMolBase *), 0);
        if (!SWIG_IsOK(res)) {
            if (_vallis_is_oemolbase(item)) {
                argp = _vallis_extract_swig_ptr(item);
                if (argp) res = SWIG_OK;
            }
        }
        if (!SWIG_IsOK(res) || !argp) {
            Py_DECREF(item);
            for (PyObject* kept : mols_keepalive) Py_DECREF(kept);
            mols_keepalive.clear();
            PyErr_Clear();
            SWIG_exception_fail(SWIG_TypeError, "Expected a sequence of OEMolBase-derived objects.");
        }
        mols_tmp.push_back(reinterpret_cast< const OEChem::OEMolBase* >(argp));
        // The reference PySequence_GetItem returned moves into mols_keepalive;
        // the freearg typemap releases it after the C++ call. The reservation
        // above makes this push_back non-throwing.
        mols_keepalive.push_back(item);
    }
    $1 = &mols_tmp;
}

// SWIG emits freearg after $action on success and again at the fail label;
// the error branches above clear mols_keepalive before failing, so a fail-path
// freearg iterates an empty vector and cannot release a reference twice.
%typemap(freearg) const std::vector< const OEChem::OEMolBase* >& {
    for (PyObject* kept : mols_keepalive$argnum) Py_DECREF(kept);
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) const std::vector< const OEChem::OEMolBase* >& {
    $1 = vallis_is_sequence_argument($input);
}

// The kallisto atom functions take an optional total charge: None or an int.
%typemap(in, fragment=SWIG_AsVal_frag(long)) std::optional<int> {
    if ($input == Py_None) {
        $1 = std::nullopt;
    } else {
        long value = 0;
        const int res = SWIG_AsVal_long($input, &value);
        if (!SWIG_IsOK(res) || value < std::numeric_limits<int>::min() ||
            value > std::numeric_limits<int>::max()) {
            SWIG_exception_fail(SWIG_TypeError, "charge must be None or an int.");
        }
        $1 = static_cast<int>(value);
    }
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_INTEGER) std::optional<int> {
    $1 = ($input == Py_None || PyLong_Check($input)) ? 1 : 0;
}

// A kallisto value: a float, or None when missing.
%typemap(out) std::optional<double> {
    if ($1.has_value()) {
        $result = PyFloat_FromDouble(*$1);
    } else {
        $result = SWIG_Py_Void();
    }
}

// ============================================================================
// Ownership
// ============================================================================
// Member variables are read by value, so a field read from a definition or a
// spec stays valid after the struct it came from is collected.
%feature("naturalvar", "1");

// These accessors return references into their owner; Python gets copies,
// because a view would dangle once Python collects the owner.
%define VALLIS_DESCRIPTOR_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
VALLIS_DESCRIPTOR_RETURN_COPY(vallis::chem::descriptor::Definition)
VALLIS_DESCRIPTOR_RETURN_COPY(vallis::chem::descriptor::Spec)
VALLIS_DESCRIPTOR_RETURN_COPY(vallis::chem::descriptor::Value)

// Value, Selection and the kallisto results are built only by their factories
// and functions. They have no default constructor, so the wrappers hold
// returned values through SwigValueWrapper.
%feature("valuewrapper") vallis::chem::descriptor::Value;
%feature("valuewrapper") vallis::chem::descriptor::Selection;
%feature("valuewrapper") vallis::chem::descriptor::AtomRow;
%feature("valuewrapper") vallis::chem::descriptor::BondRow;
%feature("valuewrapper") vallis::chem::descriptor::SourceEntry;
%nodefaultctor vallis::chem::descriptor::Value;
%nodefaultctor vallis::chem::descriptor::Selection;
%nodefaultctor vallis::chem::descriptor::AtomRow;
%nodefaultctor vallis::chem::descriptor::BondRow;
%nodefaultctor vallis::chem::descriptor::AtomBatch;
%nodefaultctor vallis::chem::descriptor::BondBatch;
%nodefaultctor vallis::chem::descriptor::Source;

// ============================================================================
// Python presentation
// ============================================================================
// oefp's Python API presented these accessors as attributes (row.schema,
// batch.size, spec.value_type), so the methods are wrapped under private
// names and the package (vallis/chem/descriptor/__init__.py) adds the
// properties, with oefp's errors for the wrong row or batch mode.
%rename(_schema_id) vallis::chem::descriptor::Schema::SchemaId;
%rename(_definitions) vallis::chem::descriptor::Schema::Definitions;
%rename(_spec) vallis::chem::descriptor::Row::Spec;
%rename(_value_type) vallis::chem::descriptor::Row::ValueType;
%rename(_size) vallis::chem::descriptor::Row::Size;
%rename(_total_count) vallis::chem::descriptor::Row::TotalCount;
%rename(_string_keys) vallis::chem::descriptor::Row::StringKeys;
%rename(_integer_keys) vallis::chem::descriptor::Row::IntegerKeys;
%rename(_float_keys) vallis::chem::descriptor::Row::FloatKeys;
%rename(_schema_ptr) vallis::chem::descriptor::Row::SchemaPtr;
%rename(_row_id) vallis::chem::descriptor::Row::RowId;
%rename(_subset) vallis::chem::descriptor::Row::Subset;
// The package's from_strings, from_integers and from_floats take oefp's
// keyword arguments and pick the counted form when counts are given.
%rename(_from_strings) vallis::chem::descriptor::Row::FromStrings;
%rename(_from_integers) vallis::chem::descriptor::Row::FromIntegers;
%rename(_from_floats) vallis::chem::descriptor::Row::FromFloats;
%rename(_from_string_counts) vallis::chem::descriptor::Row::FromStringCounts;
%rename(_from_integer_counts) vallis::chem::descriptor::Row::FromIntegerCounts;
%rename(_from_float_counts) vallis::chem::descriptor::Row::FromFloatCounts;
%rename(_spec) vallis::chem::descriptor::Batch::Spec;
%rename(_value_type) vallis::chem::descriptor::Batch::ValueType;
%rename(_size) vallis::chem::descriptor::Batch::Size;
%rename(_row_ids) vallis::chem::descriptor::Batch::RowIds;
%rename(_entry_count) vallis::chem::descriptor::Batch::EntryCount;
%rename(_string_keys) vallis::chem::descriptor::Batch::StringKeys;
%rename(_subset) vallis::chem::descriptor::Batch::Subset;
%rename(_to_numeric_matrix) vallis::chem::descriptor::Batch::ToNumericMatrix;
// The typed column copies store a placeholder for a missing value; the
// package's float_column, int_column and the rest return oefp's NaN and None.
%rename(_float_column) vallis::chem::descriptor::Batch::FloatColumn;
%rename(_int_column) vallis::chem::descriptor::Batch::IntColumn;
%rename(_bool_column) vallis::chem::descriptor::Batch::BoolColumn;
%rename(_string_column) vallis::chem::descriptor::Batch::StringColumn;
%rename(_column_validity) vallis::chem::descriptor::Batch::ColumnValidity;
%rename(_schema_ptr) vallis::chem::descriptor::Calculator::SchemaPtr;
%rename(_schema) vallis::chem::descriptor::Source::Schema;
%rename(_schema) vallis::chem::descriptor::MordredSource::Schema;
%rename(_schema) vallis::chem::descriptor::PropertySource::Schema;
%rename(_schema) vallis::chem::descriptor::RDKitSource::Schema;
%rename(_atom_count) vallis::chem::descriptor::AtomRow::AtomCount;
%rename(_atom_indices) vallis::chem::descriptor::AtomRow::AtomIndices;
%rename(_bond_count) vallis::chem::descriptor::BondRow::BondCount;
%rename(_size) vallis::chem::descriptor::AtomBatch::Size;
%rename(_atom_count) vallis::chem::descriptor::AtomBatch::AtomCount;
%rename(_size) vallis::chem::descriptor::BondBatch::Size;
%rename(_bond_count) vallis::chem::descriptor::BondBatch::BondCount;
// The statistics come back as numpy arrays and a square matrix.
%rename(_names) vallis::chem::descriptor::ColumnStatistics::names;
%rename(_mean) vallis::chem::descriptor::ColumnStatistics::mean;
%rename(_variance) vallis::chem::descriptor::ColumnStatistics::variance;
%rename(_minimum) vallis::chem::descriptor::ColumnStatistics::minimum;
%rename(_maximum) vallis::chem::descriptor::ColumnStatistics::maximum;
%rename(_present_count) vallis::chem::descriptor::ColumnStatistics::present_count;
%rename(_matrix) vallis::chem::descriptor::Covariance::matrix;
%rename(_matrix) vallis::chem::descriptor::InverseCovariance::matrix;
%rename(_values) vallis::chem::descriptor::NumericMatrix::values;
%rename(_validity) vallis::chem::descriptor::NumericMatrix::validity;
// A raw address has no export token, so a caller could build a writable or
// longer-lived buffer from it that the Append and destructor guards cannot
// see. The package pairs each address with a token in its read-only views
// (counts, offsets, keys, kallisto segments); oefp's Python API kept these
// on its private native objects too.
%rename(_count_data_address) vallis::chem::descriptor::Row::CountDataAddress;
%rename(_count_data_address) vallis::chem::descriptor::Batch::CountDataAddress;
%rename(_row_offset_data_address) vallis::chem::descriptor::Batch::RowOffsetDataAddress;
%rename(_integer_key_data_address) vallis::chem::descriptor::Batch::IntegerKeyDataAddress;
%rename(_float_key_data_address) vallis::chem::descriptor::Batch::FloatKeyDataAddress;
%rename(_row_offset_data_address) vallis::chem::descriptor::AtomBatch::RowOffsetDataAddress;
%rename(_atom_index_data_address) vallis::chem::descriptor::AtomBatch::AtomIndexDataAddress;
%rename(_column_data_address) vallis::chem::descriptor::AtomBatch::ColumnDataAddress;
%rename(_column_validity_address) vallis::chem::descriptor::AtomBatch::ColumnValidityAddress;
%rename(_row_offset_data_address) vallis::chem::descriptor::BondBatch::RowOffsetDataAddress;
%rename(_bond_begin_data_address) vallis::chem::descriptor::BondBatch::BondBeginDataAddress;
%rename(_bond_end_data_address) vallis::chem::descriptor::BondBatch::BondEndDataAddress;
%rename(_column_data_address) vallis::chem::descriptor::BondBatch::ColumnDataAddress;
%rename(_column_validity_address) vallis::chem::descriptor::BondBatch::ColumnValidityAddress;

// The kallisto batch and Sterimol helpers below replace the C++ forms for
// Python: kallisto_atom_batch takes several molecules, as oefp's did, and the
// Sterimol result arrives as a list the package turns into a NamedTuple.
%rename(_kallisto_atom_batch) vallis_descriptor_kallisto_atom_batch;
%rename(_morgan) vallis_descriptor_morgan;
%rename(_atom_pair) vallis_descriptor_atom_pair;
%rename(_topological_torsion) vallis_descriptor_topological_torsion;
%rename(_kallisto_sterimol) vallis_descriptor_kallisto_sterimol;

// ============================================================================
// Python helpers
// ============================================================================
// The %extend methods below are emitted where their class is declared, so
// the helpers they call come first.
%{
namespace {

PyObject* vallis_value_object(const vallis::chem::descriptor::Value& value) {
    using vallis::chem::descriptor::ValueKind;
    switch (value.Kind()) {
    case ValueKind::BOOL:
        return PyBool_FromLong(value.AsBool() ? 1 : 0);
    case ValueKind::INT:
        return PyLong_FromLongLong(static_cast<long long>(value.AsInt()));
    case ValueKind::FLOAT:
        return PyFloat_FromDouble(value.AsFloat());
    case ValueKind::STRING:
        return vallis_str(value.AsString());
    default:
        PyErr_SetString(PyExc_TypeError, "Descriptor value is not a bool, int, float or string.");
        return nullptr;
    }
}

std::size_t vallis_kallisto_count(const vallis::chem::descriptor::AtomRow& row) {
    return row.AtomCount();
}

std::size_t vallis_kallisto_count(const vallis::chem::descriptor::BondRow& row) {
    return row.BondCount();
}

}  // namespace
%}

// ============================================================================
// Wrapped API
// ============================================================================
// The declarations below are the Python surface, written out rather than
// %include-d from the headers. The headers also declare what Python must not
// reach (raw pointer accessors, ComputeContext and ColumnRequest overloads,
// vector and matrix values, the kallisto source classes and detail kernels,
// the Arrow entry points), and listing the wrapped members is shorter than
// ignoring the rest. The generated wrappers call the real declarations, so a
// signature that drifts from its header fails to compile.
namespace vallis {
namespace chem {
namespace descriptor {

typedef std::uint32_t Prerequisites;

enum class ValueKind {
    BOOL,
    INT,
    FLOAT,
    STRING,
    FLOAT_VECTOR,
    INT_VECTOR,
    FLOAT_MATRIX,
    INT_MATRIX,
    COUNTED_STRING_KEYS,
    COUNTED_INTEGER_KEYS,
    COUNTED_FLOAT_KEYS,
    DENSE_BINARY_FINGERPRINT,
    SPARSE_BINARY_FINGERPRINT,
    DENSE_COUNT_FINGERPRINT,
    SPARSE_COUNT_FINGERPRINT,
};

enum class ValueType {
    INTEGER,
    FLOAT,
    STRING,
};

enum class ComparisonMode {
    COUNT_OVERLAP,
    EXACT_COUNT,
    PRESENCE,
};

Prerequisites missing_prerequisites(Prerequisites required, Prerequisites available);
bool prerequisites_satisfied(Prerequisites required, Prerequisites available);

struct Definition {
    std::string name;
    vallis::chem::descriptor::ValueKind value_kind;
    std::string group;
    std::string source_name;
    std::string source_type;
    std::string source_version;
    std::string parameters;
    std::string units;
    std::string description;
    vallis::chem::descriptor::Prerequisites prerequisites;
    std::string canonical_id;
};

class Schema {
public:
    explicit Schema(std::vector<vallis::chem::descriptor::Definition> definitions);
    std::size_t Size() const;
    const std::string& SchemaId() const;
    const vallis::chem::descriptor::Definition& Definition(std::size_t index) const;
    std::size_t IndexOf(const std::string& name) const;
    bool Contains(const std::string& name) const;
    std::vector<std::size_t> IndicesForGroup(const std::string& group) const;
    std::shared_ptr<const vallis::chem::descriptor::Schema>
    Project(const std::vector<std::string>& names) const;
    const std::vector<vallis::chem::descriptor::Definition>& Definitions() const;
};

class SchemaBuilder {
public:
    void Add(vallis::chem::descriptor::Definition definition);
    std::shared_ptr<const vallis::chem::descriptor::Schema> Build() const;
};

class Value {
public:
    static vallis::chem::descriptor::Value Bool(bool value);
    static vallis::chem::descriptor::Value Int(std::int64_t value);
    static vallis::chem::descriptor::Value Float(double value);
    static vallis::chem::descriptor::Value String(std::string value);
    vallis::chem::descriptor::ValueKind Kind() const;
    bool AsBool() const;
    std::int64_t AsInt() const;
    double AsFloat() const;
    const std::string& AsString() const;
};

class Selection {
public:
    static vallis::chem::descriptor::Selection Names(std::vector<std::string> names);
    static vallis::chem::descriptor::Selection Group(std::string group);
    static vallis::chem::descriptor::Selection Indices(std::vector<std::size_t> indices);
    std::vector<std::size_t> Resolve(const vallis::chem::descriptor::Schema& schema) const;
};

struct Spec {
    vallis::chem::descriptor::ValueType value_type;
    std::string source_name;
    std::string source_type;
    std::string source_version;
    std::string parameters;
};

class Row {
public:
    Row(std::shared_ptr<const vallis::chem::descriptor::Schema> schema,
        std::vector<std::optional<vallis::chem::descriptor::Value>> values,
        std::string row_id = "");

    static vallis::chem::descriptor::Row FromStrings(vallis::chem::descriptor::Spec spec,
                                                     const std::vector<std::string>& keys);
    static vallis::chem::descriptor::Row FromIntegers(vallis::chem::descriptor::Spec spec,
                                                      const std::vector<std::int64_t>& keys);
    static vallis::chem::descriptor::Row FromFloats(vallis::chem::descriptor::Spec spec,
                                                    const std::vector<double>& keys);
    static vallis::chem::descriptor::Row
    FromStringCounts(vallis::chem::descriptor::Spec spec, const std::vector<std::string>& keys,
                     const std::vector<std::uint32_t>& counts);
    static vallis::chem::descriptor::Row
    FromIntegerCounts(vallis::chem::descriptor::Spec spec, const std::vector<std::int64_t>& keys,
                      const std::vector<std::uint32_t>& counts);
    static vallis::chem::descriptor::Row
    FromFloatCounts(vallis::chem::descriptor::Spec spec, const std::vector<double>& keys,
                    const std::vector<std::uint32_t>& counts);

    const vallis::chem::descriptor::Spec& Spec() const;
    vallis::chem::descriptor::ValueType ValueType() const;
    std::size_t Size() const;
    std::uint64_t TotalCount() const;
    const std::vector<std::string>& StringKeys() const;
    const std::vector<std::int64_t>& IntegerKeys() const;
    const std::vector<double>& FloatKeys() const;
    std::uint64_t CountDataAddress() const;

    std::shared_ptr<const vallis::chem::descriptor::Schema> SchemaPtr() const;
    const std::string& RowId() const;
    bool Has(const std::string& name) const;
    bool Has(std::size_t index) const;
    const vallis::chem::descriptor::Value& Value(const std::string& name) const;
    const vallis::chem::descriptor::Value& Value(std::size_t index) const;
    bool Bool(const std::string& name) const;
    std::int64_t Int(const std::string& name) const;
    double Float(const std::string& name) const;
    const std::string& String(const std::string& name) const;
    vallis::chem::descriptor::Row Subset(const std::vector<std::string>& names) const;
    vallis::chem::descriptor::Row Subset(const vallis::chem::descriptor::Selection& selection) const;
};

class RowBuilder {
public:
    explicit RowBuilder(std::shared_ptr<const vallis::chem::descriptor::Schema> schema,
                        vallis::chem::descriptor::Prerequisites available_prerequisites =
                            vallis::chem::descriptor::PREREQUISITE_ALL);
    void Set(const std::string& name, vallis::chem::descriptor::Value value);
    void Set(std::size_t index, vallis::chem::descriptor::Value value);
    vallis::chem::descriptor::Prerequisites AvailablePrerequisites() const;
    vallis::chem::descriptor::Row Build(std::string row_id = "") const;
};

struct NumericMatrix {
    std::vector<double> values;
    std::vector<std::uint8_t> validity;
    std::vector<std::string> names;
    std::size_t rows;
    std::size_t columns;
};

class Batch {
public:
    static vallis::chem::descriptor::Batch
    FromDescriptorSets(const std::vector<vallis::chem::descriptor::Row>& descriptors);
    static vallis::chem::descriptor::Batch
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    void Append(const vallis::chem::descriptor::Row& descriptors);
    const vallis::chem::descriptor::Spec& Spec() const;
    vallis::chem::descriptor::ValueType ValueType() const;
    std::size_t Size() const;
    const std::vector<std::string>& RowIds() const;
    std::vector<double> FloatColumn(const std::string& name) const;
    std::vector<std::int64_t> IntColumn(const std::string& name) const;
    std::vector<std::uint8_t> BoolColumn(const std::string& name) const;
    std::vector<std::string> StringColumn(const std::string& name) const;
    std::vector<std::uint8_t> ColumnValidity(const std::string& name) const;
    vallis::chem::descriptor::Batch Subset(const vallis::chem::descriptor::Selection& selection) const;
    vallis::chem::descriptor::NumericMatrix
    ToNumericMatrix(const vallis::chem::descriptor::Selection& selection) const;
    std::size_t EntryCount() const;
    std::uint64_t RowOffset(std::size_t row) const;
    std::size_t RowEntryCount(std::size_t row) const;
    const std::vector<std::string>& StringKeys() const;
    std::uint64_t CountDataAddress() const;
    std::uint64_t RowOffsetDataAddress() const;
    std::uint64_t IntegerKeyDataAddress() const;
    std::uint64_t FloatKeyDataAddress() const;
};

class Source {
public:
    virtual ~Source();
    virtual std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const = 0;
    virtual vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const = 0;
};

class MordredSource : public vallis::chem::descriptor::Source {
public:
    MordredSource();
    std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const;
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

class PropertySource : public vallis::chem::descriptor::Source {
public:
    PropertySource();
    std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const;
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

class RDKitSource : public vallis::chem::descriptor::Source {
public:
    RDKitSource();
    std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const;
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

struct SourceEntry {
    SourceEntry(std::shared_ptr<const vallis::chem::descriptor::Source> source);
    SourceEntry(std::shared_ptr<const vallis::chem::descriptor::Source> source,
                vallis::chem::descriptor::Selection selection);
};

class Calculator {
public:
    explicit Calculator(const std::vector<vallis::chem::descriptor::SourceEntry>& entries);
    std::shared_ptr<const vallis::chem::descriptor::Schema> SchemaPtr() const;
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
    vallis::chem::descriptor::Batch
    CalculateBatch(const std::vector<const OEChem::OEMolBase*>& mols) const;
};

std::shared_ptr<const vallis::chem::descriptor::Schema> mordred_schema();
vallis::chem::descriptor::Row mordred(const OEChem::OEMolBase& mol);
std::shared_ptr<const vallis::chem::descriptor::Schema> rdkit_schema();
vallis::chem::descriptor::Row rdkit(const OEChem::OEMolBase& mol);

class AtomRow {
public:
    static vallis::chem::descriptor::AtomRow
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    std::size_t AtomCount() const;
    const std::vector<std::uint32_t>& AtomIndices() const;
    std::optional<double> Value(std::size_t atom, const std::string& name) const;
    std::optional<double> Value(std::size_t atom, std::size_t column) const;
};

class BondRow {
public:
    static vallis::chem::descriptor::BondRow
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    std::size_t BondCount() const;
    std::optional<double> Value(std::size_t bond, const std::string& name) const;
    std::optional<double> Value(std::size_t bond, std::size_t column) const;
};

class AtomBatch {
public:
    static vallis::chem::descriptor::AtomBatch
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    void Append(const vallis::chem::descriptor::AtomRow& set);
    std::size_t Size() const;
    std::size_t AtomCount() const;
    std::size_t SegmentAtomCount(std::size_t molecule) const;
    std::uint64_t RowOffsetDataAddress() const;
    std::uint64_t AtomIndexDataAddress() const;
    std::uint64_t ColumnDataAddress(std::size_t column) const;
    std::uint64_t ColumnValidityAddress(std::size_t column) const;
};

class BondBatch {
public:
    static vallis::chem::descriptor::BondBatch
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    void Append(const vallis::chem::descriptor::BondRow& set);
    std::size_t Size() const;
    std::size_t BondCount() const;
    std::size_t SegmentBondCount(std::size_t molecule) const;
    std::uint64_t RowOffsetDataAddress() const;
    std::uint64_t BondBeginDataAddress() const;
    std::uint64_t BondEndDataAddress() const;
    std::uint64_t ColumnDataAddress(std::size_t column) const;
    std::uint64_t ColumnValidityAddress(std::size_t column) const;
};

std::shared_ptr<const vallis::chem::descriptor::Schema> kallisto_atom_schema();
std::shared_ptr<const vallis::chem::descriptor::Schema> kallisto_bond_schema();
vallis::chem::descriptor::AtomRow kallisto_atoms(const OEChem::OEMolBase& mol,
                                                 std::optional<int> charge);
vallis::chem::descriptor::BondRow kallisto_bonds(const OEChem::OEMolBase& mol);
vallis::chem::descriptor::BondBatch
kallisto_bond_batch(const std::vector<const OEChem::OEMolBase*>& mols);

struct ColumnStatistics {
    std::vector<std::string> names;
    std::vector<double> mean;
    std::vector<double> variance;
    std::vector<double> minimum;
    std::vector<double> maximum;
    std::vector<std::uint64_t> present_count;
};

struct Covariance {
    std::vector<double> matrix;
    std::uint64_t row_count;
};

struct InverseCovariance {
    std::vector<double> matrix;
    std::uint64_t row_count;
    std::size_t rank;
};

vallis::chem::descriptor::ColumnStatistics
column_statistics(const vallis::chem::descriptor::Batch& batch,
                  const vallis::chem::descriptor::Selection& columns);
vallis::chem::descriptor::Covariance
covariance_matrix(const vallis::chem::descriptor::Batch& batch,
                  const vallis::chem::descriptor::Selection& columns);
vallis::chem::descriptor::InverseCovariance
inverse_covariance_matrix(const vallis::chem::descriptor::Batch& batch,
                          const vallis::chem::descriptor::Selection& columns,
                          double rcond = 0.0);

// The address forms take caller-pinned NumPy buffers (see statistics.h for
// the contract); the package passes them the arrays of to_numeric_matrix.
namespace detail {
vallis::chem::descriptor::ColumnStatistics
column_statistics_address(std::uint64_t values_address, std::uint64_t validity_address,
                          std::size_t rows, std::size_t columns);
vallis::chem::descriptor::Covariance
covariance_matrix_address(std::uint64_t values_address, std::uint64_t validity_address,
                          std::size_t rows, std::size_t columns);
vallis::chem::descriptor::InverseCovariance
inverse_covariance_matrix_address(std::uint64_t values_address, std::uint64_t validity_address,
                                  std::size_t rows, std::size_t columns, double rcond = 0.0);
}  // namespace detail

}  // namespace descriptor
}  // namespace chem
}  // namespace vallis

%constant unsigned int PREREQUISITE_NONE = vallis::chem::descriptor::PREREQUISITE_NONE;
%constant unsigned int PREREQUISITE_GRAPH = vallis::chem::descriptor::PREREQUISITE_GRAPH;
%constant unsigned int PREREQUISITE_COORDINATES_2D = vallis::chem::descriptor::PREREQUISITE_COORDINATES_2D;
%constant unsigned int PREREQUISITE_COORDINATES_3D = vallis::chem::descriptor::PREREQUISITE_COORDINATES_3D;
%constant unsigned int PREREQUISITE_ALL = vallis::chem::descriptor::PREREQUISITE_ALL;
%constant unsigned int ATOM_PAIR_PREREQUISITES = vallis::chem::descriptor::ATOM_PAIR_PREREQUISITES;
%constant unsigned int TOPOLOGICAL_TORSION_PREREQUISITES = vallis::chem::descriptor::TOPOLOGICAL_TORSION_PREREQUISITES;

%{
namespace {

// The C++ counted-key functions return a schema-backed row with one counted
// column, which the Row accessors also read as counted keys. oefp's Python
// functions returned the legacy form, which Batch.from_descriptors and the
// similarity functions take, so Python gets that form.
vallis::chem::descriptor::Row vallis_legacy_counted_row(const vallis::chem::descriptor::Row& row) {
    using vallis::chem::descriptor::Row;
    switch (row.ValueType()) {
    case vallis::chem::descriptor::ValueType::STRING:
        return Row::FromStringCounts(row.Spec(), row.StringKeys(), row.Counts());
    case vallis::chem::descriptor::ValueType::INTEGER:
        return Row::FromIntegerCounts(row.Spec(), row.IntegerKeys(), row.Counts());
    case vallis::chem::descriptor::ValueType::FLOAT:
        break;
    }
    throw std::invalid_argument("Counted descriptor row does not hold string or integer keys.");
}

}  // namespace
%}

%inline %{
vallis::chem::descriptor::Row
vallis_descriptor_morgan(const OEChem::OEMolBase& mol,
                         const vallis::chem::fingerprint::MorganOptions& options) {
    return vallis_legacy_counted_row(vallis::chem::descriptor::morgan(mol, options));
}

vallis::chem::descriptor::Row
vallis_descriptor_atom_pair(const OEChem::OEMolBase& mol,
                            const vallis::chem::fingerprint::AtomPairOptions& options) {
    return vallis_legacy_counted_row(vallis::chem::descriptor::atom_pair(mol, options));
}

vallis::chem::descriptor::Row vallis_descriptor_topological_torsion(
    const OEChem::OEMolBase& mol,
    const vallis::chem::fingerprint::TopologicalTorsionOptions& options) {
    return vallis_legacy_counted_row(vallis::chem::descriptor::topological_torsion(mol, options));
}

// oefp's kallisto_atom_descriptors_batch took several molecules; the C++
// kallisto_atom_batch takes one, so Python reaches the source's batch path.
vallis::chem::descriptor::AtomBatch
vallis_descriptor_kallisto_atom_batch(const std::vector<const OEChem::OEMolBase*>& mols,
                                      std::optional<int> charge) {
    return vallis::chem::descriptor::KallistoAtomSource(charge).CalculateBatch(mols);
}

// Returns [L, B1, B5] for positional atom indices, or an empty list when the
// C++ returns no result.
std::vector<double> vallis_descriptor_kallisto_sterimol(const OEChem::OEMolBase& mol,
                                                        std::size_t origin, std::size_t partner) {
    const auto result = vallis::chem::descriptor::kallisto_sterimol(mol, origin, partner);
    if (!result) {
        return {};
    }
    return {result->l, result->b1, result->b5};
}
%}

%extend vallis::chem::descriptor::Definition {
    bool _equals(const vallis::chem::descriptor::Definition& other) const {
        return $self->name == other.name && $self->value_kind == other.value_kind &&
               $self->group == other.group && $self->source_name == other.source_name &&
               $self->source_type == other.source_type &&
               $self->source_version == other.source_version &&
               $self->parameters == other.parameters && $self->units == other.units &&
               $self->description == other.description &&
               $self->prerequisites == other.prerequisites &&
               $self->canonical_id == other.canonical_id;
    }
}

%extend vallis::chem::descriptor::Spec {
    bool _equals(const vallis::chem::descriptor::Spec& other) const {
        return *$self == other;
    }
}

%extend vallis::chem::descriptor::Value {
    bool _equals(const vallis::chem::descriptor::Value& other) const {
        return *$self == other;
    }
}

%extend vallis::chem::descriptor::Row {
    // One schema-backed value as a Python object: None when missing, else a
    // bool, int, float or str. An unknown name raises KeyError, as oefp did.
    PyObject* _value_object(const std::string& name) const {
        const auto schema = $self->SchemaPtr();
        if (!schema) {
            PyErr_SetString(PyExc_TypeError,
                            "Legacy descriptor sets do not support named value access.");
            return nullptr;
        }
        if (!schema->Contains(name)) {
            PyObject* key = vallis_str(name);
            if (key) {
                PyErr_SetObject(PyExc_KeyError, key);
                Py_DECREF(key);
            }
            return nullptr;
        }
        const std::size_t index = schema->IndexOf(name);
        if (!$self->Has(index)) {
            return SWIG_Py_Void();
        }
        return vallis_value_object($self->Value(index));
    }

    bool _equals(const vallis::chem::descriptor::Row& other) const {
        return *$self == other;
    }
}

%extend vallis::chem::descriptor::Batch {
    // Builds a schema-backed batch from rows of that schema.
    Batch(std::shared_ptr<const vallis::chem::descriptor::Schema> schema,
          const std::vector<vallis::chem::descriptor::Row>& rows) {
        auto batch = vallis::chem::descriptor::Batch::Empty(std::move(schema));
        for (const auto& row : rows) {
            batch.Append(row);
        }
        return new vallis::chem::descriptor::Batch(std::move(batch));
    }

    bool _is_schema_backed() const {
        try {
            (void)$self->Schema();
            return true;
        } catch (const std::invalid_argument&) {
            return false;
        }
    }

    // Column storage addresses for the package's token-backed views
    // (Batch.column, Batch.validity); C++ keeps them in descriptor::detail.
    std::uint64_t _float_column_data_address(const std::string& name) const {
        return vallis::chem::descriptor::detail::float_column_data_address(*$self, name);
    }

    std::uint64_t _column_validity_address(const std::string& name) const {
        return vallis::chem::descriptor::detail::column_validity_address(*$self, name);
    }

    // A copy of the batch's schema; the batch keeps no shared pointer Python
    // could share.
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }

    // One schema-backed column as Python objects, with None for missing
    // values: the typed copies store a placeholder there.
    PyObject* _column_values(const std::string& name) const {
        using vallis::chem::descriptor::ValueKind;
        const auto& schema = $self->Schema();
        const auto kind = schema.Definition(schema.IndexOf(name)).value_kind;
        const auto validity = $self->ColumnValidity(name);
        auto present = [&](std::size_t row) { return validity[row] != 0; };
        PyObject* list = nullptr;
        switch (kind) {
        case ValueKind::BOOL: {
            const auto values = $self->BoolColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](std::uint8_t value) {
                return present(row++) ? PyBool_FromLong(value ? 1 : 0) : SWIG_Py_Void();
            });
            break;
        }
        case ValueKind::INT: {
            const auto values = $self->IntColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](std::int64_t value) {
                return present(row++) ? PyLong_FromLongLong(static_cast<long long>(value))
                                      : SWIG_Py_Void();
            });
            break;
        }
        case ValueKind::FLOAT: {
            const auto values = $self->FloatColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](double value) {
                return present(row++) ? PyFloat_FromDouble(value) : SWIG_Py_Void();
            });
            break;
        }
        case ValueKind::STRING: {
            const auto values = $self->StringColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](const std::string& value) {
                return present(row++) ? vallis_str(value) : SWIG_Py_Void();
            });
            break;
        }
        default:
            PyErr_SetString(PyExc_TypeError,
                            "Descriptor column is not a bool, int, float or string column.");
            break;
        }
        return list;
    }

    // One schema-backed row as Python objects in column order, with None for
    // missing values. Indexing a batch uses this rather than _column_values,
    // which would copy every column to read a single row.
    PyObject* _row_values(std::size_t row) const {
        return vallis_list_from($self->RowValues(row),
                                [](const std::optional<vallis::chem::descriptor::Value>& value) {
                                    return value ? vallis_value_object(*value) : SWIG_Py_Void();
                                });
    }

    bool _equals(const vallis::chem::descriptor::Batch& other) const {
        return *$self == other;
    }
}

%define VALLIS_DESCRIPTOR_KALLISTO_ROW(CLASS)
%extend vallis::chem::descriptor::CLASS {
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }

    std::vector<double> _column_values(std::size_t column) const {
        const std::size_t count = vallis_kallisto_count(*$self);
        std::vector<double> values(count, 0.0);
        for (std::size_t index = 0; index < count; ++index) {
            values[index] = $self->Value(index, column).value_or(0.0);
        }
        return values;
    }

    std::vector<std::uint8_t> _column_validity(std::size_t column) const {
        const std::size_t count = vallis_kallisto_count(*$self);
        std::vector<std::uint8_t> validity(count, 0u);
        for (std::size_t index = 0; index < count; ++index) {
            validity[index] = $self->Value(index, column).has_value() ? 1u : 0u;
        }
        return validity;
    }
}
%enddef


VALLIS_DESCRIPTOR_KALLISTO_ROW(AtomRow)
VALLIS_DESCRIPTOR_KALLISTO_ROW(BondRow)

%extend vallis::chem::descriptor::BondRow {
    std::vector<std::uint32_t> _bond_begin() const {
        std::vector<std::uint32_t> begin;
        begin.reserve($self->BondCount());
        for (const auto& endpoints : $self->BondEndpoints()) {
            begin.push_back(endpoints.first);
        }
        return begin;
    }

    std::vector<std::uint32_t> _bond_end() const {
        std::vector<std::uint32_t> end;
        end.reserve($self->BondCount());
        for (const auto& endpoints : $self->BondEndpoints()) {
            end.push_back(endpoints.second);
        }
        return end;
    }
}

%extend vallis::chem::descriptor::AtomBatch {
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }
}

%extend vallis::chem::descriptor::BondBatch {
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }
}
