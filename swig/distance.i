// swig/distance.i
// SWIG interface file for the vallis.chem.distance Python bindings
%module(package="vallis.chem") _distance

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// SWIG_ConvertPtr accepts None as a null pointer. The generated getters and
// methods then read through self unchecked, setters skip a null self silently
// and destructors delete it as a no-op. This check runs after the arguments
// convert and before the action, in every wrapper with a self, and refuses a
// null one, so all three behave alike. It matches by the parameter name self,
// so no wrapped C++ parameter or member may be named self.
%typemap(check, noblock=1) SWIGTYPE *self {
  if (!$1) {
    SWIG_exception_fail(SWIG_NullReferenceError, "in method '" "$symname" "', invalid null reference of type '" "$1_type" "'");
  }
}

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper.
%{
// The imported descriptor and fingerprint interfaces register their shared
// pointer casts in this module too, which name their types.
#include "vallis/chem/descriptor.h"
#include "vallis/chem/fingerprint.h"

#include "vallis/chem/distance/cdist.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/cross_matrix.h"
#include "vallis/chem/distance/descriptor_comparison.h"
#include "vallis/chem/distance/descriptor_statistics.h"
#include "vallis/chem/distance/error.h"
#include "vallis/chem/distance/facts.h"
#include "vallis/chem/distance/fingerprint_comparison.h"
#include "vallis/chem/distance/matrix.h"
#include "vallis/chem/distance/mcs_comparison.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/rmsd_comparison.h"
#include "vallis/chem/distance/rocs_comparison.h"
#include "vallis/chem/distance/storage.h"
#include "vallis/chem/distance/subset.h"
#include <oechem.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

/* Python exception objects, created on the first %init. Module-level statics:
   the interpreter owns the references for the life of the process.

   Sharing one set of classes across every interpreter makes this module unsafe
   under subinterpreters, as in grid.i and desalt.i. */
static PyObject* g_distance_error = NULL;
static PyObject* g_comparison_error = NULL;
static PyObject* g_storage_error = NULL;

/* Create one exception class, or reuse the cached one, then bind it on the
   module being executed. Returns 0 on success, or -1 with a Python error
   already set. Reusing the cached object across a second import keeps an
   `except` clause bound before it catching what is raised after it. */
static int vallis_distance_add_exception(PyObject* module, const char* qualified_name,
                                         const char* attribute_name, const char* doc,
                                         PyObject* base, PyObject** slot) {
    if (*slot == NULL) {
        *slot = PyErr_NewExceptionWithDoc(qualified_name, doc, base, NULL);
        if (*slot == NULL) {
            return -1;
        }
    }
    return PyModule_AddObjectRef(module, attribute_name, *slot) < 0 ? -1 : 0;
}
%}

%init %{
    /* SWIG emits this block into a Py_mod_exec slot returning 0 for success
       and -1 for failure. DistanceError derives from RuntimeError, which is
       what oecluster raised for these errors, so callers that catch that
       keep working. */
    if (vallis_distance_add_exception(m, "vallis.chem.distance.DistanceError", "DistanceError",
                                      "Base class of the distance and cluster errors.",
                                      PyExc_RuntimeError, &g_distance_error) < 0) {
        return -1;
    }
    if (vallis_distance_add_exception(m, "vallis.chem.distance.ComparisonError",
                                      "ComparisonError",
                                      "Raised when a comparison cannot be built or scored.",
                                      g_distance_error, &g_comparison_error) < 0) {
        return -1;
    }
    if (vallis_distance_add_exception(m, "vallis.chem.distance.StorageError", "StorageError",
                                      "Raised when a distance storage cannot be created or used.",
                                      g_distance_error, &g_storage_error) < 0) {
        return -1;
    }
%}

// ============================================================================
// Library typemaps
// ============================================================================
// These come before the %import lines so their support code is emitted into
// this module (SWIG reads each file once, and a file first read under %import
// contributes its typemaps but not its code). openeye_typemaps.i holds the
// molecule-list conversions and comes before distance_in.i, which uses its
// allocation catch ladder. No std::vector is wrapped as a class: sequence_in.i
// copies Python iterables in and returns Python lists.
%include "openeye_typemaps.i"
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_shared_ptr.i"
%include "sequence_in.i"
%include "common_in.i"
%include "distance_in.i"

// A matrix holds its storage through a shared pointer, so a numpy view over
// the storage keeps it alive after the matrix is gone, and Python holds the
// storages the same way.
%shared_ptr(vallis::chem::distance::StorageBackend)
%shared_ptr(vallis::chem::distance::DenseStorage)
%shared_ptr(vallis::chem::distance::MMapStorage)
%shared_ptr(vallis::chem::distance::SparseStorage)

// ============================================================================
// io, fingerprint and descriptor types
// ============================================================================
%import "io.i"
%import "fingerprint.i"
%import "descriptor.i"

// ============================================================================
// Exception handling
// ============================================================================
// Defined after the imports so this module does not pick up their handlers.
VALLIS_DISTANCE_EXCEPTION

// Every call that takes a molecule or runs a comparison goes through the
// memory-pool gate: it releases the GIL only under a thread-safe pool mode.
// Comparison::Compare is not among them: a comparison keeps per-object
// scoring state, so it runs under the GIL, which keeps two Python threads from
// scoring through one object at once. take_pairs runs no OpenEye code, but it
// shares the gate so every long call in this module answers to one rule.
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::pdist)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::detail::cdist_into_address)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::take_pairs)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::FingerprintComparison::FingerprintComparison)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::DescriptorComparison::DescriptorComparison)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::ROCSComparison::ROCSComparison)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::RMSDComparison::RMSDComparison)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::MCSComparison::MCSComparison)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::descriptor_statistics)
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::descriptor_excluded_indices)

// ============================================================================
// Conversions
// ============================================================================
// Redefined after the imports, whose typemaps for these vectors call helpers
// that only their own modules compile.
%{
namespace {
// Reads a Python int into a std::size_t, refusing a negative or oversized one.
bool vallis_distance_size_from(PyObject* item, std::size_t& out) {
    PyObject* integer = PyNumber_Index(item);
    if (!integer) {
        if (PyErr_ExceptionMatches(PyExc_TypeError)) {
            PyErr_Clear();
        }
        return false;
    }
    const std::size_t value = PyLong_AsSize_t(integer);
    Py_DECREF(integer);
    if (value == static_cast<std::size_t>(-1) && PyErr_Occurred()) {
        return false;
    }
    out = value;
    return true;
}
}  // namespace
%}

VALLIS_VALUE_VECTOR(std::string, "str", vallis_string_from(item, value), vallis_str(value))
VALLIS_VALUE_VECTOR(double, "float", vallis_double_from(item, value), PyFloat_FromDouble(value))
VALLIS_VALUE_VECTOR(std::size_t, "int", vallis_distance_size_from(item, value),
                    PyLong_FromSize_t(value))
// fingerprint.i words its `indices` conversion for Batch.take.
%clear const std::vector< std::size_t >& indices;

// Struct members of class type (strings, vectors, the progress callback) are
// read and written by value through the typemaps above.
%feature("naturalvar", "1");

// SWIG's stock typemap copies a returned value onto the heap after %exception
// has closed, so a bad_alloc there would escape into the interpreter and abort
// it. Moving instead of copying also avoids holding two copies of a large
// result at once. It must precede the first declaration below that returns a
// class by value.
%typemap(out, noblock=1) SWIGTYPE {
  try {
    $result = SWIG_NewPointerObj((new $1_ltype(SWIG_STD_MOVE($1))), $&descriptor,
                                 SWIG_POINTER_OWN | %newpointer_flags);
  } catch (const std::bad_alloc&) {
    SWIG_exception_fail(SWIG_MemoryError, "out of memory returning $1_basetype");
  } catch (const std::exception& e) {
    SWIG_exception_fail(SWIG_RuntimeError, e.what());
  } catch (...) {
    SWIG_exception_fail(SWIG_RuntimeError, "Unknown C++ exception returning $1_basetype");
  }
}

// ============================================================================
// Facts and comparisons
// ============================================================================
%include "vallis/chem/distance/facts.h"

// Clone hands back a unique_ptr and TryPDist/TryCDist a raw output buffer;
// they are C++ extension points, as RunsOpenEyeCode is the worker gate's.
%ignore vallis::chem::distance::Comparison::Clone;
%ignore vallis::chem::distance::Comparison::TryPDist;
%ignore vallis::chem::distance::Comparison::TryCDist;
%ignore RunsOpenEyeCode;
%ignore TryPDist;
%ignore TryCDist;
%ignore Clone;
%include "vallis/chem/distance/comparison.h"

// The comparisons are built through the keyword constructors below, which
// pass an options struct, and only from Python lists.
%ignore vallis::chem::distance::ROCSComparison::ROCSComparison(
    const std::vector<OEChem::OEMolBase*>&, const Options& = Options());
%ignore vallis::chem::distance::ROCSComparison::ROCSComparison(
    std::initializer_list<std::shared_ptr<OEChem::OEMol>>, const Options& = Options());
%ignore vallis::chem::distance::MCSComparison::MCSComparison(
    const std::vector<OEChem::OEMolBase*>&, const Options& = Options());
%ignore vallis::chem::distance::MCSComparison::MCSComparison(
    std::initializer_list<std::shared_ptr<OEChem::OEMol>>, const Options& = Options());

%include "vallis/chem/distance/fingerprint_comparison.h"
%include "vallis/chem/distance/descriptor_comparison.h"
%include "vallis/chem/distance/descriptor_statistics.h"

// ROCS and MCS read any OEMolBase, each by its own type; RMSD keeps the strict
// OEMol conversion, since its poses must carry their conformers.
%apply const std::vector<std::shared_ptr<OEChem::OEMol>>& ANY_MOLECULE_LIST {
    const std::vector<std::shared_ptr<OEChem::OEMol>>& mols
};
%include "vallis/chem/distance/rocs_comparison.h"
%clear const std::vector<std::shared_ptr<OEChem::OEMol>>& mols;
%include "vallis/chem/distance/rmsd_comparison.h"

// Python's bool is an int subclass, so SWIG's unsigned int conversion would
// read True as a match budget of 1, which silently changes scores. For a
// member setter SWIG looks the typemap up under the bare member name only, so
// it is keyed on that name and bracketed by %clear to keep it to this struct.
%typemap(in, fragment="SWIG_AsVal_unsigned_SS_int") unsigned int max_matches {
    if (PyBool_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError,
            "in method '$symname', argument $argnum of type '$type': "
            "max_matches must be an integer, not a bool; True would be read "
            "as a match budget of 1, which silently corrupts scores");
    }
    unsigned int val = 0;
    int ecode = SWIG_AsVal_unsigned_SS_int($input, &val);
    if (!SWIG_IsOK(ecode)) {
        SWIG_exception_fail(SWIG_ArgError(ecode),
            "in method '$symname', argument $argnum of type '$type'");
    }
    $1 = static_cast<unsigned int>(val);
}
%apply const std::vector<std::shared_ptr<OEChem::OEMol>>& ANY_MOLECULE_LIST {
    const std::vector<std::shared_ptr<OEChem::OEMol>>& mols
};
%include "vallis/chem/distance/mcs_comparison.h"
%clear const std::vector<std::shared_ptr<OEChem::OEMol>>& mols;
%clear unsigned int max_matches;

// ============================================================================
// Storages
// ============================================================================
// Redeclared rather than %include-d: the header's private members use
// <shared_mutex>, <thread> and <unordered_map>, and Data() and Entries() hand
// out raw buffers, which Python reaches through the %extend methods below.
namespace vallis {
namespace chem {
namespace distance {

class StorageBackend {
public:
    virtual ~StorageBackend();
    virtual void Set(std::size_t i, std::size_t j, double value) = 0;
    virtual double Get(std::size_t i, std::size_t j) const = 0;
    virtual std::size_t NumSamples() const = 0;
    virtual std::size_t NumPairs() const = 0;
    virtual void Finalize();
};

class DenseStorage : public StorageBackend {
public:
    explicit DenseStorage(std::size_t n);
    void Set(std::size_t i, std::size_t j, double value) override;
    double Get(std::size_t i, std::size_t j) const override;
    std::size_t NumSamples() const override;
    std::size_t NumPairs() const override;
};

enum class MMapOpenMode { CREATE_OR_OPEN, CREATE_EXCLUSIVE, EXISTING_ONLY };

class MMapStorage : public StorageBackend {
public:
    MMapStorage(const std::string& path, std::size_t n,
                MMapOpenMode mode = MMapOpenMode::CREATE_OR_OPEN);
    ~MMapStorage() override;
    void Set(std::size_t i, std::size_t j, double value) override;
    double Get(std::size_t i, std::size_t j) const override;
    std::size_t NumSamples() const override;
    std::size_t NumPairs() const override;
    bool Created() const;
};

class SparseStorage : public StorageBackend {
public:
    SparseStorage(std::size_t n, double cutoff);
    ~SparseStorage() override;
    void Set(std::size_t i, std::size_t j, double value) override;
    double Get(std::size_t i, std::size_t j) const override;
    std::size_t NumSamples() const override;
    std::size_t NumPairs() const override;
    double Cutoff() const;
    void Finalize() override;
};

}  // namespace distance
}  // namespace chem
}  // namespace vallis

// SWIG writes a constructor with a default argument as (*args); this one
// names the parameters, as oecluster's MMapStorage(path, n) did.
%extend vallis::chem::distance::MMapStorage {
%pythoncode %{
def __init__(self, path, n, mode=MMapOpenMode_CREATE_OR_OPEN):
    """Map a file of ``n * (n - 1) / 2`` doubles as the condensed distances.

    :param path: The file, created if missing unless ``mode`` says otherwise.
    :param n: Number of items.
    :param mode: ``MMapOpenMode_CREATE_OR_OPEN`` (open or create),
        ``MMapOpenMode_CREATE_EXCLUSIVE`` (refuse a file that exists) or
        ``MMapOpenMode_EXISTING_ONLY`` (refuse a missing file).
    :raises StorageError: If the file cannot be opened, created or mapped.
    """
    _distance_ext.MMapStorage_swiginit(self, _distance_ext.new_MMapStorage(path, n, mode))
%}
}

%extend vallis::chem::distance::StorageBackend {
    /** Return the address of the condensed buffer, for numpy views. */
    std::size_t _data_ptr() {
        return reinterpret_cast<std::size_t>($self->Data());
    }
}

%extend vallis::chem::distance::SparseStorage {
    /** Return the entries as a list of (i, j, value) tuples. */
    PyObject* _entries() const {
        const auto& entries = $self->Entries();
        PyObject* list = PyList_New(static_cast<Py_ssize_t>(entries.size()));
        if (list == nullptr) {
            return nullptr;
        }
        for (std::size_t k = 0; k < entries.size(); ++k) {
            const auto& [row, col, value] = entries[k];
            PyObject* item = Py_BuildValue("(nnd)", static_cast<Py_ssize_t>(row),
                                           static_cast<Py_ssize_t>(col), value);
            if (item == nullptr) {
                Py_DECREF(list);
                return nullptr;
            }
            PyList_SetItem(list, static_cast<Py_ssize_t>(k), item);
        }
        return list;
    }

    /** Return whether any entry _entries() would list holds a non-finite value. */
    bool _has_nonfinite() const {
        for (const auto& entry : $self->Entries()) {
            if (!std::isfinite(std::get<2>(entry))) {
                return true;
            }
        }
        return false;
    }

    /** Return the entries as int64 row, int64 column and float64 value bytearrays. */
    PyObject* _entry_columns() const {
        const auto& entries = $self->Entries();
        const std::size_t count = entries.size();
        // Checked without forming the product, which could overflow.
        if (count > static_cast<std::size_t>(PY_SSIZE_T_MAX) / sizeof(std::int64_t)) {
            return PyErr_NoMemory();
        }
        const auto bytes = static_cast<Py_ssize_t>(count * sizeof(std::int64_t));
        PyObject* rows = PyByteArray_FromStringAndSize(nullptr, bytes);
        PyObject* cols = rows ? PyByteArray_FromStringAndSize(nullptr, bytes) : nullptr;
        PyObject* values = cols ? PyByteArray_FromStringAndSize(nullptr, bytes) : nullptr;
        PyObject* columns = values ? PyTuple_New(3) : nullptr;
        if (columns == nullptr) {
            Py_XDECREF(rows);
            Py_XDECREF(cols);
            Py_XDECREF(values);
            return nullptr;
        }
        char* row_data = PyByteArray_AsString(rows);
        char* col_data = PyByteArray_AsString(cols);
        char* value_data = PyByteArray_AsString(values);
        for (std::size_t k = 0; k < count; ++k) {
            const auto& [row, col, value] = entries[k];
            const auto row64 = static_cast<std::int64_t>(row);
            const auto col64 = static_cast<std::int64_t>(col);
            std::memcpy(row_data + k * sizeof(std::int64_t), &row64, sizeof(std::int64_t));
            std::memcpy(col_data + k * sizeof(std::int64_t), &col64, sizeof(std::int64_t));
            std::memcpy(value_data + k * sizeof(double), &value, sizeof(double));
        }
        PyTuple_SetItem(columns, 0, rows);
        PyTuple_SetItem(columns, 1, cols);
        PyTuple_SetItem(columns, 2, values);
        return columns;
    }
}

// ============================================================================
// pdist, cdist and take_pairs
// ============================================================================
// Redeclared so the progress member is declared with the parse-only
// std::function from distance_in.i, which its %naturalvar and typemaps need.
%naturalvar vallis::chem::distance::PDistOptions::progress;
%naturalvar vallis::chem::distance::CDistOptions::progress;

// The package's pdist and cdist call these; cdist writes into a numpy array
// the package allocates, through its address.
%rename(_pdist) vallis::chem::distance::pdist;
%rename(_cdist_into_address) vallis::chem::distance::detail::cdist_into_address;

namespace vallis {
namespace chem {
namespace distance {

class Comparison;
class StorageBackend;

struct PDistOptions {
    std::size_t num_threads;
    std::size_t chunk_size;
    double cutoff;
    std::function<void(std::size_t, std::size_t)> progress;

    PDistOptions();
};

void pdist(Comparison& comparison, StorageBackend& storage,
           const PDistOptions& options = PDistOptions());

struct CDistOptions {
    std::size_t num_threads;
    std::size_t chunk_size;
    double cutoff;
    std::function<void(std::size_t, std::size_t)> progress;

    CDistOptions();
};

}  // namespace distance
}  // namespace chem
}  // namespace vallis

%inline %{
namespace vallis {
namespace chem {
namespace distance {
namespace detail {
// Forwards a preallocated numpy array's data address, passed as an integer,
// to cdist. The Python caller owns the dtype, shape and lifetime checks; a
// null address is refused here, because cdist writes through it unchecked.
void cdist_into_address(Comparison& comparison, std::size_t n_a, std::size_t address,
                        const CDistOptions& options) {
    if (address == 0) {
        throw std::invalid_argument("cdist output address is null");
    }
    cdist(comparison, n_a, reinterpret_cast<double*>(address), options);
}
}  // namespace detail
}  // namespace distance
}  // namespace chem
}  // namespace vallis
%}

// The defaults are compacted into one wrapper, so the conversions' own
// messages reach the caller instead of an overload dispatcher's.
%feature("compactdefaultargs") vallis::chem::distance::take_pairs;
%include "vallis/chem/distance/subset.h"

// For tests only: the memory-pool mode the gate reads.
%rename(_caller_pool_mode) vallis_distance_caller_pool_mode;
%feature("docstring") vallis_distance_caller_pool_mode
"For tests only. Returns the memory-pool mode read from
openeye.oechem.OEGetMemPoolMode(), 0 when that read fails or gives anything but
a plain int (not a bool or other int subclass) within unsigned int's range, or
None when openeye.oechem was never imported.";
%inline %{
PyObject* vallis_distance_caller_pool_mode() {
    const std::optional<unsigned int> mode = vallis_caller_pool_mode();
    if (!mode) {
        Py_RETURN_NONE;
    }
    return PyLong_FromUnsignedLong(*mode);
}
%}

// For the RMSD conformer expansion, which reads each item before the strict
// OEMol list conversion of the comparison's constructor runs.
%rename(_check_oemol_items) vallis_distance_check_oemol_items;
%feature("docstring") vallis_distance_check_oemol_items
"Refuse, as the strict OEMol list conversion would, the first item of a list
that is not an OEMol, whose 'this' is not an OEMol's, or that wraps no
molecule, without copying any molecule.";
%inline %{
PyObject* vallis_distance_check_oemol_items(PyObject* items) {
    if (!PyList_Check(items)) {
        PyErr_SetString(PyExc_TypeError, "Expected a list of OEMol objects");
        return NULL;
    }
    // A tuple copy, as in the conversion: an item's checks can run Python
    // code that resizes the list.
    PyObject* held = PyList_AsTuple(items);
    if (!held) {
        return NULL;
    }
    const Py_ssize_t size = PyTuple_Size(held);
    for (Py_ssize_t i = 0; i < size; ++i) {
        PyObject* this_ref = NULL;
        void* ptr = _vallis_molecule_item(PyTuple_GetItem(held, i), i, _vallis_is_oemol,
                                          _vallis_oe_oemcmolbase_swig_names, "OEMol", &this_ref);
        Py_XDECREF(this_ref);
        if (!ptr) {
            Py_DECREF(held);
            return NULL;
        }
    }
    Py_DECREF(held);
    Py_RETURN_NONE;
}
%}

// ============================================================================
// Matrices
// ============================================================================
// The Python members are properties built on these private accessors, in the
// %pythoncode below.
%rename(_comparison_name) vallis::chem::distance::Matrix::ComparisonName;
%rename(_labels) vallis::chem::distance::Matrix::Labels;
%rename(_params_json) vallis::chem::distance::Matrix::ParamsJson;
%rename(_facts) vallis::chem::distance::Matrix::Facts;
%rename(_set_facts) vallis::chem::distance::Matrix::SetFacts;
%rename(_num_samples) vallis::chem::distance::Matrix::NumSamples;
%rename(_num_pairs) vallis::chem::distance::Matrix::NumPairs;
%ignore vallis::chem::distance::Matrix::Storage;
%ignore vallis::chem::distance::Matrix::SharedStorage;

%rename(_comparison_name) vallis::chem::distance::CrossMatrix::ComparisonName;
%rename(_labels_a) vallis::chem::distance::CrossMatrix::LabelsA;
%rename(_labels_b) vallis::chem::distance::CrossMatrix::LabelsB;
%rename(_params_json) vallis::chem::distance::CrossMatrix::ParamsJson;
%rename(_facts) vallis::chem::distance::CrossMatrix::Facts;
%rename(_set_facts) vallis::chem::distance::CrossMatrix::SetFacts;
%rename(_num_rows) vallis::chem::distance::CrossMatrix::NumRows;
%rename(_num_columns) vallis::chem::distance::CrossMatrix::NumColumns;
%rename(_get) vallis::chem::distance::CrossMatrix::Get;

%include "vallis/chem/distance/matrix.h"

// Redeclared without the C++ constructor, which adopts a shared vector; Python
// builds one through the %extend constructor below, which copies a numpy
// buffer, and reads the values through a view.
%nodefaultctor vallis::chem::distance::CrossMatrix;
namespace vallis {
namespace chem {
namespace distance {

class CrossMatrix {
public:
    std::size_t NumRows() const;
    std::size_t NumColumns() const;
    double Get(std::size_t row, std::size_t column) const;
    const std::string& ComparisonName() const;
    const std::vector<std::string>& LabelsA() const;
    const std::vector<std::string>& LabelsB() const;
    const std::string& ParamsJson() const;
    const MatrixFacts& Facts() const;
    void SetFacts(const MatrixFacts& facts);
};

}  // namespace distance
}  // namespace chem
}  // namespace vallis

%extend vallis::chem::distance::Matrix {
    /** Return "dense", "mmap", "sparse" or "base", by the storage's dynamic type. */
    std::string _storage_kind() const {
        const auto& storage = $self->SharedStorage();
        if (std::dynamic_pointer_cast<vallis::chem::distance::DenseStorage>(storage)) {
            return "dense";
        }
        if (std::dynamic_pointer_cast<vallis::chem::distance::MMapStorage>(storage)) {
            return "mmap";
        }
        if (std::dynamic_pointer_cast<vallis::chem::distance::SparseStorage>(storage)) {
            return "sparse";
        }
        return "base";
    }
    std::shared_ptr<vallis::chem::distance::DenseStorage> _dense_storage() const {
        return std::dynamic_pointer_cast<vallis::chem::distance::DenseStorage>(
            $self->SharedStorage());
    }
    std::shared_ptr<vallis::chem::distance::MMapStorage> _mmap_storage() const {
        return std::dynamic_pointer_cast<vallis::chem::distance::MMapStorage>(
            $self->SharedStorage());
    }
    std::shared_ptr<vallis::chem::distance::SparseStorage> _sparse_storage() const {
        return std::dynamic_pointer_cast<vallis::chem::distance::SparseStorage>(
            $self->SharedStorage());
    }
    std::shared_ptr<vallis::chem::distance::StorageBackend> _base_storage() const {
        return $self->SharedStorage();
    }
}

%extend vallis::chem::distance::CrossMatrix {
    /** Copy rows * columns doubles from a C-contiguous buffer at address. */
    CrossMatrix(std::size_t address, std::size_t rows, std::size_t columns,
                const std::string& comparison_name, const std::vector<std::string>& labels_a,
                const std::vector<std::string>& labels_b, const std::string& params_json,
                const vallis::chem::distance::MatrixFacts& facts) {
        if (columns != 0 && rows > std::numeric_limits<std::size_t>::max() / columns) {
            throw std::length_error("CrossMatrix shape overflows the element count");
        }
        const std::size_t count = rows * columns;
        const double* source = reinterpret_cast<const double*>(address);
        auto values = count == 0 ? std::make_shared<std::vector<double>>()
                                 : std::make_shared<std::vector<double>>(source, source + count);
        return new vallis::chem::distance::CrossMatrix(std::move(values), rows, columns,
                                                       comparison_name, labels_a, labels_b,
                                                       params_json, facts);
    }

    /** Return the address of the row-major values, for numpy views. */
    std::size_t _data_ptr() {
        return reinterpret_cast<std::size_t>($self->Data());
    }
}

// ============================================================================
// Python presentation
// ============================================================================
%pythoncode %{
import json as _json

# The exception classes are created in the extension module's init function.
# SWIG's proxy module does not mirror arbitrary extension attributes, so alias
# them here; vallis/chem/distance/__init__.py re-exports from this module.
DistanceError = _distance_ext.DistanceError
ComparisonError = _distance_ext.ComparisonError
StorageError = _distance_ext.StorageError

# The selector strings the keyword constructors take, by enum value.
_ROCS_SCORE_TYPES = {
    "combo_norm": ROCSScoreType_COMBO_NORM,
    "combo": ROCSScoreType_COMBO,
    "shape": ROCSScoreType_SHAPE,
    "color": ROCSScoreType_COLOR,
}


def _options_or_keywords(name, options, keywords, build):
    """Return the options struct a comparison constructor was given or builds.

    :param name: The comparison class name, for the error message.
    :param options: The positional options struct, or None.
    :param keywords: The keyword options, None meaning "not given".
    :param build: Callable building the struct from ``keywords``, called only
        when ``options`` is None.
    :returns: The options struct.
    :raises TypeError: If both an options struct and keyword options are given.
    """
    if options is None:
        return build(keywords)
    given = sorted(key for key, value in keywords.items() if value is not None)
    if given:
        raise TypeError(f"{name} takes an options object or keyword options, not both: {given}")
    return options


def _set_given(options, keywords):
    """Assign every keyword whose value is not None to the field of its name."""
    for key, value in keywords.items():
        if value is not None:
            setattr(options, key, value)


def _selector(value, table, name):
    """Return the enum value a selector string names.

    :raises TypeError: If ``value`` is not a string.
    :raises ValueError: If ``value`` names no entry of ``table``.
    """
    if not isinstance(value, str):
        raise TypeError(f"{name} must be a string or None, not {type(value).__name__} ({value!r})")
    try:
        return table[value.lower()]
    except KeyError:
        raise ValueError(f"Unknown {name}: {value}") from None


def _rocs_options(keywords):
    options = ROCSOptions()
    score_type = keywords.pop("score_type", None)
    _set_given(options, keywords)
    if score_type is not None:
        options.score_type = _selector(score_type, _ROCS_SCORE_TYPES, "ROCS score type")
    return options
%}

%extend vallis::chem::distance::FingerprintComparison {
%pythoncode %{
def __init__(self, mols, options=None, *, fp_type=None, storage=None, metric=None,
             num_bits=None, radius=None, min_distance=None, max_distance=None,
             torsion_atom_count=None, use_chirality=None, atom_type=None, bond_type=None,
             p=None, tversky_alpha=None, tversky_beta=None, similarity=None):
    """Build a fingerprint comparison over a list of molecules.

    :param mols: List of OEMolBase molecules.
    :param options: A FingerprintOptions, instead of the keyword options.
    :param fp_type: Fingerprint family: "morgan" (the default), "atom_pair",
        "topological_torsion", "circular", "tree", "path" or "maccs".
    :param storage: "binary" (the default), "count", "sparse" or "sparse_count".
    :param metric: Scalar metric name. Defaults to "tanimoto".
    :param num_bits: Fingerprint size in bits. Defaults to 2048, and to
        OpenEye's default for "circular", "tree" and "path".
    :param radius: Morgan radius. Defaults to 2.
    :param min_distance: Minimum graph distance (atom pairs, or the OpenEye
        circular radius and tree and path bond count).
    :param max_distance: Maximum graph distance, read as ``min_distance``.
    :param torsion_atom_count: Torsion path length. Defaults to 4.
    :param use_chirality: Distinguish stereocentres. Defaults to False.
    :param atom_type: OpenEye atom type expression for "circular", "tree", "path".
    :param bond_type: OpenEye bond type expression for "circular", "tree", "path".
    :param p: Minkowski order. Defaults to 2.0.
    :param tversky_alpha: Tversky reference weight. Defaults to 0.5.
    :param tversky_beta: Tversky fit weight. Defaults to 0.5.
    :param similarity: Return similarity instead of distance.
    :raises TypeError: If both ``options`` and keyword options are given, or
        a named option does not apply to the selected family, storage or
        metric. That check runs after the C++ constructor has accepted the
        options, so its refusals come first.
    """
    keywords = {
        "fp_type": fp_type, "storage": storage, "metric": metric, "num_bits": num_bits,
        "radius": radius, "min_distance": min_distance, "max_distance": max_distance,
        "torsion_atom_count": torsion_atom_count, "use_chirality": use_chirality,
        "atom_type": atom_type, "bond_type": bond_type, "p": p,
        "tversky_alpha": tversky_alpha, "tversky_beta": tversky_beta,
    }
    if options is not None:
        _options_or_keywords("FingerprintComparison", options,
                             dict(keywords, similarity=similarity), None)
        _distance_ext.FingerprintComparison_swiginit(
            self, _distance_ext.new_FingerprintComparison(mols, options))
        return
    from vallis.chem.distance import _comparisons

    # Built as pdist builds it, so this path cannot become the way around the
    # rules for options the configuration ignores. symmetric=False: an
    # asymmetric Tversky is a valid comparison, refused only by pdist.
    options, named = _comparisons.fingerprint_options(
        False if similarity is None else similarity, keywords)
    _distance_ext.FingerprintComparison_swiginit(
        self, _distance_ext.new_FingerprintComparison(mols, options))
    _comparisons.check_fingerprint_options(named, options, symmetric=False)
%}
}

%extend vallis::chem::distance::DescriptorComparison {
%pythoncode %{
def __init__(self, mols, options=None, *, sources=None, columns=None, groups=None,
             metric=None, variances=None, inverse_covariance=None, missing=None, p=None):
    """Build a comparison in molecular-descriptor space.

    :param mols: List of OEMolBase molecules, taken as given.
    :param options: A DescriptorOptions, instead of the keyword options.
    :param sources: Descriptor source names; defaults to ["openeye"].
    :param columns: Explicit column names.
    :param groups: Descriptor group names.
    :param metric: Metric name; defaults to "standardized_euclidean".
    :param variances: Per-column variances, bypassing the pooled fit.
    :param inverse_covariance: Inverse covariance for "mahalanobis", as a
        k x k matrix or its row-major flattening.
    :param missing: "complete_case" (default), "propagate" or "ignore".
    :param p: Minkowski order, accepted only with metric="minkowski".
    :raises TypeError: If both ``options`` and keyword options are given, or
        ``p`` is given with a metric that does not take it.
    :raises ValueError: If a sequence option is given as an empty sequence,
        which C++ cannot tell apart from an omitted option.
    :warns UserWarning: If ``inverse_covariance`` is asymmetric beyond
        round-off; the metric scores ``(A + A.T) / 2``, which is used instead.
    """
    keywords = {
        "sources": sources, "columns": columns, "groups": groups, "metric": metric,
        "variances": variances, "inverse_covariance": inverse_covariance,
        "missing": missing, "p": p,
    }
    asymmetry = False
    if options is not None:
        _options_or_keywords("DescriptorComparison", options, keywords, None)
    else:
        from vallis.chem.distance import _comparisons

        options, asymmetry = _comparisons.descriptor_constructor_options(keywords)
    _distance_ext.DescriptorComparison_swiginit(
        self, _distance_ext.new_DescriptorComparison(mols, options))
    if asymmetry:
        import warnings

        warnings.warn(asymmetry, UserWarning, stacklevel=2)
%}
}

%extend vallis::chem::distance::ROCSComparison {
%pythoncode %{
def __init__(self, mols, options=None, *, score_type=None, color_ff_type=None,
             similarity=None):
    """Build a ROCS shape and colour overlay comparison.

    :param mols: List of OEMolBase molecules with 3D coordinates, each read by
        its own type: an OEMol with every conformer, anything else as one.
    :param options: A ROCSOptions, instead of the keyword options.
    :param score_type: "combo_norm" (default), "combo", "shape" or "color".
    :param color_ff_type: OEColorFFType value. Defaults to ImplicitMillsDean.
    :param similarity: Return similarity instead of distance.
    :raises TypeError: If both ``options`` and keyword options are given.
    """
    options = _options_or_keywords("ROCSComparison", options, {
        "score_type": score_type, "color_ff_type": color_ff_type, "similarity": similarity,
    }, _rocs_options)
    _distance_ext.ROCSComparison_swiginit(self, _distance_ext.new_ROCSComparison(mols, options))
%}
}

%extend vallis::chem::distance::RMSDComparison {
%pythoncode %{
def __init__(self, mols, options=None, *, overlay=None, automorph=None, heavy_only=None):
    """Build a coordinate RMSD comparison between poses of one molecule.

    :param mols: List of OEMol molecules with coordinates, taken as given.
    :param options: An RMSDOptions, instead of the keyword options.
    :param overlay: Superpose before measuring. Defaults to False.
    :param automorph: Minimise over graph automorphisms. Defaults to True.
    :param heavy_only: Ignore hydrogens. Defaults to True.
    :raises TypeError: If both ``options`` and keyword options are given.
    """
    from vallis.chem.distance import _comparisons

    options = _options_or_keywords("RMSDComparison", options, {
        "overlay": overlay, "automorph": automorph, "heavy_only": heavy_only,
    }, _comparisons.rmsd_options)
    _distance_ext.RMSDComparison_swiginit(self, _distance_ext.new_RMSDComparison(mols, options))
%}
}

%extend vallis::chem::distance::MCSComparison {
%pythoncode %{
def __init__(self, mols, options=None, *, search_mode=None, match_level=None,
             max_matches=None, similarity=None):
    """Build a maximum common substructure comparison.

    :param mols: List of OEMolBase molecules, in any mix of types and order.
    :param options: An MCSOptions, instead of the keyword options.
    :param search_mode: "approximate" (default) or "exhaustive".
    :param match_level: "default", "exact" or "loose".
    :param max_matches: Matches one directed search may enumerate. Defaults
        to 1024. A bool is refused, because True would be read as 1.
    :param similarity: Return the bond Tanimoto rather than one minus it.
    :raises TypeError: If both ``options`` and keyword options are given.
    """
    from vallis.chem.distance import _comparisons

    def build(keywords):
        built = _comparisons.mcs_options(keywords)
        # mcs_options leaves similarity to its caller. Assigned raw, so the
        # bool typemap refuses a string the caller meant as false.
        if keywords["similarity"] is not None:
            built.similarity = keywords["similarity"]
        return built

    options = _options_or_keywords("MCSComparison", options, {
        "search_mode": search_mode, "match_level": match_level,
        "max_matches": max_matches, "similarity": similarity,
    }, build)
    _distance_ext.MCSComparison_swiginit(self, _distance_ext.new_MCSComparison(mols, options))
%}
}

%extend vallis::chem::distance::Matrix {
%pythoncode %{
def __init__(self, storage, comparison_name, labels=None, params=None, facts=None):
    """Build a symmetric distance matrix over a storage.

    :param storage: A DenseStorage, MMapStorage or SparseStorage, which the
        matrix shares.
    :param comparison_name: Name of the comparison that produced the values.
    :param labels: Item labels, as strings.
    :param params: Comparison parameters. Tuples and arrays become lists and
        numpy scalars Python ones, as JSON stores them. JSON has no NaN or
        infinity, so neither is accepted; only a matrix loaded with
        :meth:`from_file` keeps one its file holds.
    :param facts: Capability facts; anything omitted stays "unknown".
    :raises TypeError: If a params value cannot be written as JSON, naming
        its key: a type JSON has no form for, a NaN or infinity, a list or
        dict that holds itself, or a key that is not a string.
    """
    from vallis.chem.distance import _facts, _matrix

    _distance_ext.Matrix_swiginit(self, _distance_ext.new_Matrix(
        storage, comparison_name, [] if labels is None else list(labels),
        _matrix.params_json(params), _facts.facts_to_native(facts)))

@property
def storage(self):
    """The storage, as its own class."""
    try:
        return self.__dict__["_storage_object"]
    except KeyError:
        pass
    storage = getattr(self, f"_{self._storage_kind()}_storage")()
    self.__dict__["_storage_object"] = storage
    return storage

@property
def comparison_name(self):
    """Name of the comparison that produced the values."""
    return self._comparison_name()

@property
def labels(self):
    """Item labels; the same list on each read.

    A change made to the list in place is what :meth:`to_file` writes, and
    :meth:`take` reads, but the C++ matrix keeps the labels it was built with.
    """
    try:
        return self.__dict__["_labels_list"]
    except KeyError:
        pass
    labels = self._labels()
    self.__dict__["_labels_list"] = labels
    return labels

@property
def params(self):
    """Comparison parameters, read once from the stored JSON; the same dict on each read.

    A change made to the dict in place is what :meth:`to_file` writes, and
    :meth:`take` copies, but the C++ matrix keeps the JSON it was built with.
    """
    try:
        return self.__dict__["_params_dict"]
    except KeyError:
        pass
    params = _json.loads(self._params_json())
    self.__dict__["_params_dict"] = params
    return params

@property
def facts(self):
    """A copy of the capability facts, as a dict of seven keys."""
    from vallis.chem.distance import _facts

    return _facts.facts_from_native(self._facts())

@property
def is_distance(self):
    """Whether a larger entry means further apart: True, False or "unknown"."""
    return self.facts["is_distance"]

@property
def metric_capabilities(self):
    """The two metric axioms, ``zero_self`` and ``triangle``, as a dict."""
    facts = self.facts
    return {"zero_self": facts["zero_self"], "triangle": facts["triangle"]}

@property
def data_integrity(self):
    """"complete", "nan_present", "subset_scored" or "unknown"."""
    return self.facts["data_integrity"]

@property
def metric_probe(self):
    """"not_run", "no_violations_found" or "violations_found"."""
    return self.facts["metric_probe"]

@property
def probe_violations(self):
    """Distinct violating triples the probe found."""
    return self.facts["probe_violations"]

@property
def probe_sampled(self):
    """Distinct triples the probe tested."""
    return self.facts["probe_sampled"]

@property
def num_samples(self):
    """Number of items."""
    return self._num_samples()

@property
def num_pairs(self):
    """Number of pairwise distances."""
    return self._num_pairs()

@property
def shape(self):
    """Shape of the full matrix, (n, n)."""
    n = self._num_samples()
    return (n, n)

@property
def condensed(self):
    """The condensed distances as a numpy array.

    For dense and memory-mapped storage this is a read-write view whose base
    keeps the storage alive; for sparse storage it is a dense copy, made on
    the first read, with 0.0 for the pairs the storage omits.
    """
    try:
        return self.__dict__["_condensed_array"]
    except KeyError:
        pass
    from vallis.chem.distance import _matrix

    array = _matrix.condensed(self)
    self.__dict__["_condensed_array"] = array
    return array

@classmethod
def from_condensed(cls, values, *, labels=None, comparison_name="precomputed", params=None,
                   check=True, probe_triples=100000, seed=0):
    """Build a matrix from distances computed elsewhere.

    See :func:`vallis.chem.distance._matrix.from_condensed` for the checks.

    :param values: 1-D condensed array or 2-D square distance matrix.
    :param labels: Item labels; must match the item count.
    :param comparison_name: Name recorded on the matrix.
    :param params: Provenance recorded on the matrix, copied.
    :param check: When False, skip the value checks and the probe.
    :param probe_triples: Triples to sample for the triangle probe.
    :param seed: Seed for the probe sampler.
    :returns: A Matrix over a DenseStorage.
    """
    from vallis.chem.distance import _matrix

    return _matrix.from_condensed(cls, values, labels=labels, comparison_name=comparison_name,
                                  params=params, check=check, probe_triples=probe_triples,
                                  seed=seed)

@property
def sparse(self):
    """The distances as a SciPy COO matrix in square form.

    For sparse storage it holds every stored entry, stored 0.0 values and
    superseded duplicates of a pair included. For dense or memory-mapped
    storage it holds the upper-triangle pairs whose value is not 0.0. SciPy
    is imported on the first read.

    :raises ImportError: If SciPy is not installed.
    """
    from vallis.chem.distance import _matrix

    return _matrix.sparse(self)

def squareform(self):
    """Return the distances as a square array, with zeros on the diagonal.

    Needs no SciPy. A matrix of no items gives a 0 x 0 array.

    :returns: Float64 array of shape (n, n).
    """
    from vallis.chem.distance import _matrix

    return _matrix.squareform(self)

def take(self, indices, *, num_threads=0):
    """Return a matrix over the items at ``indices``, in that order.

    Dense and memory-mapped sources give a DenseStorage; a sparse source
    stays sparse with the same cutoff. The comparison name, params, sliced
    labels and facts are carried over, a NaN or infinity in params loaded from
    a file included. A permutation of every item keeps
    every fact; a proper subset of a dense or memory-mapped source re-runs
    the triangle probe when the source's had run, and a source stamped
    "nan_present" is measured again on the subset (a NaN-free subset of an
    ignore-scored descriptor matrix is "subset_scored", not "complete").

    :param indices: Integer positions, distinct and in range, in any order.
    :param num_threads: Worker threads for a dense or memory-mapped source
        (0 for the hardware concurrency); a sparse source is copied in one
        pass.
    :returns: A new Matrix.
    :raises TypeError: For a non-1-D or non-integer ``indices`` array, a
        non-integer ``num_threads``, or a value placed in :attr:`params` that
        JSON cannot hold, other than a NaN or infinity.
    :raises ValueError: For empty, out-of-range or repeated positions, or a
        negative ``num_threads``.
    """
    from vallis.chem.distance import _matrix

    return _matrix.take(self, indices, num_threads)

def to_file(self, path):
    """Save the matrix to a compressed .npz file in oecluster's layout.

    The labels and params written are :attr:`labels` and :attr:`params` as
    they are now. Sparse storage is written as its entry list. The archive is
    written to a temporary file beside ``path`` that then replaces it, so a
    failed or interrupted save leaves an existing file as it was. ``.npz`` is
    appended to a path without that suffix.

    :param path: Output file path.
    :raises TypeError: If a params value cannot be written as JSON, naming
        its key. That includes a NaN or infinity a file written by oecluster
        held, which :meth:`from_file` loads.
    :raises PermissionError: If the file exists and may not be written, as
        ``np.savez_compressed`` refuses it, though the directory would let
        the replace go through.
    :raises ValueError: If sparse storage holds an entry that could not be
        loaded back from the file.
    """
    from vallis.chem.distance import _files

    _files.matrix_to_file(self, path)

@classmethod
def from_file(cls, path):
    """Load a symmetric matrix from a .npz file, one written by oecluster included.

    A "complete" or "unknown" data_integrity stamp that the loaded values
    contradict (any NaN or infinity) reads back as "nan_present". Params that
    hold a NaN or infinity, which oecluster could write, load as read;
    :meth:`to_file` refuses to write them.

    :param path: Input file path.
    :returns: A Matrix over a DenseStorage or SparseStorage.
    :raises ValueError: If the file is a cross matrix or malformed.
    """
    from vallis.chem.distance import _files

    return _files.matrix_from_file(cls, path)

def __array__(self, dtype=None, copy=None):
    from vallis.chem.distance import _matrix

    return _matrix.as_array(self.condensed, dtype, copy)

def __len__(self):
    return self._num_pairs()

def __repr__(self):
    return (f"Matrix(comparison={self._comparison_name()!r}, "
            f"num_samples={self._num_samples()}, num_pairs={self._num_pairs()})")
%}
}

%extend vallis::chem::distance::CrossMatrix {
%pythoncode %{
def __init__(self, matrix, comparison_name, labels_a=None, labels_b=None, params=None,
             facts=None):
    """Build a rectangular cross-distance matrix, copying ``matrix``.

    :param matrix: 2-D array of shape (n_a, n_b).
    :param comparison_name: Name of the comparison that produced the values.
    :param labels_a: Labels of the rows (reference side), as strings.
    :param labels_b: Labels of the columns (fit side), as strings.
    :param params: Comparison parameters. Tuples and arrays become lists and
        numpy scalars Python ones, as JSON stores them. JSON has no NaN or
        infinity, so neither is accepted; only a matrix loaded with
        :meth:`from_file` keeps one its file holds.
    :param facts: Capability facts; anything omitted stays "unknown".
    :raises TypeError: If a params value cannot be written as JSON, naming
        its key: a type JSON has no form for, a NaN or infinity, a list or
        dict that holds itself, or a key that is not a string.
    :raises ValueError: If ``matrix`` is not two-dimensional, or a label list
        does not match its side.
    """
    import numpy as np

    from vallis.chem.distance import _facts, _matrix

    values = np.ascontiguousarray(matrix, dtype=np.float64)
    if values.ndim != 2:
        raise ValueError(f"expected a 2-D array, got {values.ndim} dimensions")
    rows, columns = values.shape
    _distance_ext.CrossMatrix_swiginit(self, _distance_ext.new_CrossMatrix(
        values.ctypes.data, rows, columns, comparison_name,
        [] if labels_a is None else list(labels_a), [] if labels_b is None else list(labels_b),
        _matrix.params_json(params), _facts.facts_to_native(facts)))

@property
def matrix(self):
    """The (n_a, n_b) distances, a read-write view that keeps the C++ matrix alive."""
    try:
        return self.__dict__["_matrix_array"]
    except KeyError:
        pass
    from vallis.chem.distance import _matrix

    # The view's owner is the SWIG pointer object, not this proxy: the view is
    # cached in this proxy's __dict__, and the cyclic collector does not track
    # numpy arrays, so a proxy owner would form a cycle that is never freed.
    array = _matrix.view(self.this, self._data_ptr(), (self._num_rows(), self._num_columns()))
    self.__dict__["_matrix_array"] = array
    return array

@property
def shape(self):
    """Shape of the matrix, (n_a, n_b)."""
    return (self._num_rows(), self._num_columns())

@property
def comparison_name(self):
    """Name of the comparison that produced the values."""
    return self._comparison_name()

@property
def labels_a(self):
    """Labels of the rows; the same list on each read."""
    try:
        return self.__dict__["_labels_a_list"]
    except KeyError:
        pass
    labels = self._labels_a()
    self.__dict__["_labels_a_list"] = labels
    return labels

@property
def labels_b(self):
    """Labels of the columns; the same list on each read."""
    try:
        return self.__dict__["_labels_b_list"]
    except KeyError:
        pass
    labels = self._labels_b()
    self.__dict__["_labels_b_list"] = labels
    return labels

@property
def params(self):
    """Comparison parameters, read once from the stored JSON."""
    try:
        return self.__dict__["_params_dict"]
    except KeyError:
        pass
    params = _json.loads(self._params_json())
    self.__dict__["_params_dict"] = params
    return params

@property
def facts(self):
    """A copy of the capability facts, as a dict of seven keys."""
    from vallis.chem.distance import _facts

    return _facts.facts_from_native(self._facts())

@property
def is_distance(self):
    """Whether a larger entry means further apart: True, False or "unknown"."""
    return self.facts["is_distance"]

@property
def metric_capabilities(self):
    """The two metric axioms, ``zero_self`` and ``triangle``, as a dict."""
    facts = self.facts
    return {"zero_self": facts["zero_self"], "triangle": facts["triangle"]}

@property
def data_integrity(self):
    """"complete", "nan_present", "subset_scored" or "unknown"."""
    return self.facts["data_integrity"]

@property
def metric_probe(self):
    """"not_run", "no_violations_found" or "violations_found"."""
    return self.facts["metric_probe"]

@property
def probe_violations(self):
    """Distinct violating triples the probe found."""
    return self.facts["probe_violations"]

@property
def probe_sampled(self):
    """Distinct triples the probe tested."""
    return self.facts["probe_sampled"]

def to_file(self, path):
    """Save the matrix to a compressed .npz file in oecluster's layout.

    The labels and params written are :attr:`labels_a`, :attr:`labels_b` and
    :attr:`params` as they are now. The archive is written to a temporary
    file beside ``path`` that then replaces it, so a failed or interrupted
    save leaves an existing file as it was. ``.npz`` is appended to a path
    without that suffix.

    :param path: Output file path.
    :raises TypeError: If a params value cannot be written as JSON, naming
        its key. That includes a NaN or infinity a file written by oecluster
        held, which :meth:`from_file` loads.
    :raises PermissionError: If the file exists and may not be written, as
        ``np.savez_compressed`` refuses it, though the directory would let
        the replace go through.
    """
    from vallis.chem.distance import _files

    _files.cross_to_file(self, path)

@classmethod
def from_file(cls, path):
    """Load a cross matrix from a .npz file, one written by oecluster included.

    A "complete" or "unknown" data_integrity stamp that the loaded values
    contradict (any NaN or infinity) reads back as "nan_present". Params that
    hold a NaN or infinity, which oecluster could write, load as read;
    :meth:`to_file` refuses to write them.

    :param path: Input file path.
    :returns: A CrossMatrix.
    :raises ValueError: If the file is not a cross matrix or is malformed.
    """
    from vallis.chem.distance import _files

    return _files.cross_from_file(cls, path)

def __array__(self, dtype=None, copy=None):
    from vallis.chem.distance import _matrix

    return _matrix.as_array(self.matrix, dtype, copy)

def __len__(self):
    return self._num_rows()

def __repr__(self):
    return (f"CrossMatrix(comparison={self._comparison_name()!r}, "
            f"shape=({self._num_rows()}, {self._num_columns()}))")
%}
}
