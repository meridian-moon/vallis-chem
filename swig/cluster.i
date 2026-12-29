// swig/cluster.i
// SWIG interface file for the vallis.chem.cluster Python bindings
%module(package="vallis.chem") _cluster

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// SWIG_ConvertPtr accepts None as a null pointer, which a wrapper with a self
// would then read through. Refused here as in distance.i, by the parameter
// name self, so no wrapped C++ parameter or member may be named self.
%typemap(check, noblock=1) SWIGTYPE *self {
  if (!$1) {
    SWIG_exception_fail(SWIG_NullReferenceError, "in method '" "$symname" "', invalid null reference of type '" "$1_type" "'");
  }
}

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper.
%{
// The imported interfaces register their casts in this module too, which name
// their types.
#include "vallis/chem/descriptor.h"
#include "vallis/chem/distance.h"
#include "vallis/chem/fingerprint.h"
#include "vallis/chem/io.h"

#include "vallis/chem/cluster/butina.h"
#include "vallis/chem/cluster/types.h"

#include <climits>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
%}

// ============================================================================
// Library typemaps
// ============================================================================
// Before the %import lines, so their support code is emitted into this module
// (SWIG reads each file once, and a file first read under %import contributes
// its macros and typemaps but not its code). openeye_typemaps.i comes before
// distance_in.i, which uses its allocation catch ladder. No std::vector is
// wrapped as a class: sequence_in.i copies Python iterables in and returns
// Python lists, so no container type is registered by two extensions.
%include "openeye_typemaps.i"
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_shared_ptr.i"
%include "sequence_in.i"
%include "common_in.i"
%include "distance_in.i"

// ============================================================================
// distance and fingerprint types
// ============================================================================
// The clustering functions take the comparisons and storages that the distance
// extension builds, and those of any other extension deriving from them, such
// as vallis-bio's. The extensions share one SWIG runtime, so each type is
// wrapped once and accepted here as it is. distance.i imports fingerprint.i
// already; it is named here too because bitbirch and isim take its batches.
%import "distance.i"
%import "fingerprint.i"

// ============================================================================
// Exception handling
// ============================================================================
// Defined after the imports so this module does not pick up their handlers.
VALLIS_DISTANCE_EXCEPTION

// Every function that runs a comparison goes through the memory-pool gate. The
// storage overload of butina runs no OpenEye code, but shares the gate so
// every long call in this module answers to one rule.
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::butina)

// ============================================================================
// Conversions
// ============================================================================
// Redefined after the imports, whose typemaps for these vectors call helpers
// that only their own modules compile.
%{
namespace {
// Reads a Python int into a label, refusing one outside int's range.
bool vallis_cluster_label_from(PyObject* item, int& out) {
    PyObject* integer = PyNumber_Index(item);
    if (!integer) {
        if (PyErr_ExceptionMatches(PyExc_TypeError)) {
            PyErr_Clear();
        }
        return false;
    }
    const long value = PyLong_AsLong(integer);
    Py_DECREF(integer);
    if (value == -1 && PyErr_Occurred()) {
        return false;
    }
    if (value < INT_MIN || value > INT_MAX) {
        PyErr_SetString(PyExc_OverflowError, "label does not fit a C int");
        return false;
    }
    out = static_cast<int>(value);
    return true;
}

// Reads a Python int into a member index, refusing a negative or oversized one.
bool vallis_cluster_index_from(PyObject* item, std::size_t& out) {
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

// Returns the clusters as a tuple of member-index tuples, a new reference, or
// null with a Python error set.
PyObject* vallis_cluster_members_out(const vallis::chem::cluster::Clusters& clusters) {
    PyObject* outer = PyTuple_New(static_cast<Py_ssize_t>(clusters.size()));
    if (!outer) {
        return nullptr;
    }
    for (std::size_t c = 0; c < clusters.size(); ++c) {
        const auto& members = clusters[c];
        PyObject* inner = PyTuple_New(static_cast<Py_ssize_t>(members.size()));
        if (!inner) {
            Py_DECREF(outer);
            return nullptr;
        }
        for (std::size_t m = 0; m < members.size(); ++m) {
            PyObject* index = PyLong_FromSize_t(members[m]);
            if (!index) {
                Py_DECREF(inner);
                Py_DECREF(outer);
                return nullptr;
            }
            PyTuple_SetItem(inner, static_cast<Py_ssize_t>(m), index);
        }
        PyTuple_SetItem(outer, static_cast<Py_ssize_t>(c), inner);
    }
    return outer;
}
}  // namespace
%}

VALLIS_VALUE_VECTOR(int, "int", vallis_cluster_label_from(item, value), PyLong_FromLong(value))
VALLIS_VALUE_VECTOR(std::size_t, "int", vallis_cluster_index_from(item, value), PyLong_FromSize_t(value))

// Clusters come in from any iterable of iterables of non-negative ints.
%typemap(in) std::vector< std::vector< std::size_t > > {
    std::vector< std::vector< std::size_t > > clusters;
    if (!vallis_sequence_in($input, "$symname", $argnum, "iterable of int", [&](PyObject* cluster) {
            if (!vallis_is_sequence_argument(cluster)) {
                return false;
            }
            std::vector< std::size_t > members;
            if (!vallis_sequence_in(cluster, "$symname", $argnum, "int", [&](PyObject* item) {
                    std::size_t value = 0;
                    if (!vallis_cluster_index_from(item, value)) {
                        return false;
                    }
                    members.push_back(value);
                    return true;
                })) {
                return false;
            }
            clusters.push_back(std::move(members));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(clusters);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR) std::vector< std::vector< std::size_t > > {
    $1 = vallis_is_sequence_argument($input);
}
%typemap(freearg) std::vector< std::vector< std::size_t > > ""
%typemap(out) const std::vector< std::vector< std::size_t > >& {
    $result = vallis_cluster_members_out(*$1);
    if (!$result) {
        SWIG_fail;
    }
}

// ============================================================================
// Results
// ============================================================================
// The accessors are wrapped under private names and presented as the
// properties of oecluster's result classes in the %pythoncode below.
%rename(_labels) vallis::chem::cluster::Result::Labels;
%rename(_members) vallis::chem::cluster::Result::Members;
%rename(_num_clusters) vallis::chem::cluster::Result::NumClusters;
%rename(_num_samples) vallis::chem::cluster::Result::NumSamples;
%rename(_method) vallis::chem::cluster::Result::Method;
%rename(_method) vallis::chem::cluster::ButinaResult::Method;
// Not a member of Result, and Python reads clusters from the result instead.
%ignore vallis::chem::cluster::labels_to_clusters;
%include "vallis/chem/cluster/types.h"

%extend vallis::chem::cluster::Result {
%pythoncode %{
labels = property(lambda self: self._labels(), doc="Per-item integer labels; -1 is noise.")
clusters = property(lambda self: self._members(),
                    doc="Tuple of clusters, each a tuple of member indices.")
method = property(lambda self: self._method(),
                  doc="Clustering method that produced this result; '' if unknown.")
num_clusters = property(lambda self: self._num_clusters(), doc="Number of clusters.")
num_samples = property(lambda self: self._num_samples(),
                       doc="Number of items (length of ``labels``).")
%}
}

// ============================================================================
// Butina
// ============================================================================
%include "vallis/chem/cluster/butina.h"
