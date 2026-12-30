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

#include "vallis/chem/cluster/agglomerative.h"
#include "vallis/chem/cluster/bitbirch.h"
#include "vallis/chem/cluster/butina.h"
#include "vallis/chem/cluster/consensus.h"
#include "vallis/chem/cluster/dbscan.h"
#include "vallis/chem/cluster/diversity_selection.h"
#include "vallis/chem/cluster/hdbscan.h"
#include "vallis/chem/cluster/isim_report.h"
#include "vallis/chem/cluster/jarvis_patrick.h"
#include "vallis/chem/cluster/k_medoids.h"
#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/leiden.h"
#include "vallis/chem/cluster/murcko_scaffold.h"
#include "vallis/chem/cluster/partition_agreement.h"
#include "vallis/chem/cluster/report.h"
#include "vallis/chem/cluster/representative.h"
#include "vallis/chem/cluster/sar_coherence.h"
#include "vallis/chem/cluster/set_diversity.h"
#include "vallis/chem/cluster/sphere_exclusion.h"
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
// storage and graph overloads run no OpenEye code, but share the gate so
// every long call in this module answers to one rule.
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::butina)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::dbscan)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::sphere_exclusion)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::knn_graph)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::jarvis_patrick)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::leiden)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::hdbscan)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::agglomerative)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::k_medoids)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::murcko)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::murcko_scaffolds)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::bitbirch)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::bitbirch_recluster)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::bitbirch_refine)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::report)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::isim)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::isim_report)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::partition_agreement)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::scaffold_agreement)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::representative)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::rank_representatives)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::select_representatives)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::sar_coherence)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::activity_landscape)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::modelability)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::maxmin_select)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::circles)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::vendi_score)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::logdet_diversity)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::coassociation_distances)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::consensus_components)
VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::consensus_strength)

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

// Reads any iterable of iterables of non-negative ints into clusters.
bool vallis_cluster_members_in(PyObject* input, const char* symname, int argnum,
                               vallis::chem::cluster::Clusters& out) {
    return vallis_sequence_in(input, symname, argnum, "iterable of int", [&](PyObject* cluster) {
        if (!vallis_is_sequence_argument(cluster)) {
            return false;
        }
        vallis::chem::cluster::Cluster members;
        if (!vallis_sequence_in(cluster, symname, argnum, "int", [&](PyObject* item) {
                std::size_t value = 0;
                if (!vallis_cluster_index_from(item, value)) {
                    return false;
                }
                members.push_back(value);
                return true;
            })) {
            return false;
        }
        out.push_back(std::move(members));
        return true;
    });
}

// Builds the native result a C++ function reads from a result proxy's Python
// labels and clusters, never from the C++ object behind the proxy: that object
// is empty for a result built by hand or unpickled, and does not follow an
// edit to `labels`. The proxy must be one of this module's result classes
// (DESCRIPTOR is Result's, which every derived proxy converts to). A label
// outside int and a negative member are OverflowError, as oecluster's
// IntVector and SizeTVector made them; whether the members agree with the
// labels and the samples is left to the consumers that read members, which
// name themselves in the refusal, as in oecluster.
bool vallis_cluster_result_in(PyObject* input, swig_type_info* descriptor, const char* symname,
                              int argnum, vallis::chem::cluster::Result& out) {
    void* pointer = nullptr;
    if (!SWIG_IsOK(SWIG_ConvertPtr(input, &pointer, descriptor, SWIG_POINTER_NO_NULL))) {
        PyErr_Format(PyExc_TypeError, "argument %d of %s must be a clustering result, not %R",
                     argnum, symname, reinterpret_cast<PyObject*>(Py_TYPE(input)));
        return false;
    }
    PyObject* labels = PyObject_GetAttrString(input, "labels");
    if (!labels) {
        return false;
    }
    std::vector<vallis::chem::cluster::Label> label_values;
    const bool labels_read = vallis_sequence_in(labels, symname, argnum, "int", [&](PyObject* item) {
        int value = 0;
        if (!vallis_cluster_label_from(item, value)) {
            return false;
        }
        label_values.push_back(value);
        return true;
    });
    Py_DECREF(labels);
    if (!labels_read) {
        return false;
    }
    PyObject* clusters = PyObject_GetAttrString(input, "clusters");
    if (!clusters) {
        return false;
    }
    vallis::chem::cluster::Clusters members;
    const bool clusters_read = vallis_cluster_members_in(clusters, symname, argnum, members);
    Py_DECREF(clusters);
    if (!clusters_read) {
        return false;
    }
    out = vallis::chem::cluster::Result(std::move(label_values), std::move(members));
    return true;
}

// Answers whether `input` is an instance of the Python class the fingerprint
// extension registered for `descriptor`: 1, 0, or -1 with the exception that
// the check raised pending, since a check that raised has not answered.
int vallis_cluster_is_batch(PyObject* input, swig_type_info* descriptor) {
    auto* data = static_cast<SwigPyClientData*>(descriptor->clientdata);
    if (!data || !data->klass) {
        PyErr_SetString(PyExc_RuntimeError,
                        "vallis.chem.fingerprint registered no Python class for Batch");
        return -1;
    }
    return PyObject_IsInstance(input, data->klass);
}

// Reads a fingerprint batch argument, refusing anything else with oecluster's
// message. The class check comes first, so an object whose check raises
// reports that exception. An overridden __class__ can pass it, so the cast is
// decided by the descriptor of the `this` the object carries, which is read
// once: an AttributeError means the object wraps nothing, and any other
// exception raised while reading it is reported as raised, not as a refusal.
// On success *held is a reference to that `this`, which the caller keeps for
// the call, since the call reads the batch through the pointer with the GIL
// released.
bool vallis_cluster_batch_in(PyObject* input, swig_type_info* descriptor, void** out,
                             PyObject** held) {
    *out = nullptr;
    *held = nullptr;
    const int is_batch = vallis_cluster_is_batch(input, descriptor);
    if (is_batch < 0) {
        return false;
    }
    if (!is_batch) {
        PyErr_SetString(PyExc_TypeError, "Expected a fingerprint.Batch.");
        return false;
    }
    PyObject* this_attr = PyObject_GetAttrString(input, "this");
    if (!this_attr) {
        if (PyErr_ExceptionMatches(PyExc_AttributeError)) {
            PyErr_Clear();
            PyErr_SetString(PyExc_TypeError, "Null Batch reference.");
        }
        return false;
    }
    void* pointer = nullptr;
    if (!SwigPyObject_Check(this_attr) ||
        !SWIG_IsOK(SWIG_ConvertPtr(this_attr, &pointer, descriptor, 0))) {
        Py_DECREF(this_attr);
        PyErr_SetString(PyExc_TypeError, "Expected a fingerprint.Batch.");
        return false;
    }
    if (!pointer) {
        Py_DECREF(this_attr);
        PyErr_SetString(PyExc_TypeError, "Null Batch reference.");
        return false;
    }
    *out = pointer;
    *held = this_attr;
    return true;
}
}  // namespace
%}

VALLIS_VALUE_VECTOR(int, "int", vallis_cluster_label_from(item, value), PyLong_FromLong(value))
VALLIS_VALUE_VECTOR(std::size_t, "int", vallis_cluster_index_from(item, value), PyLong_FromSize_t(value))
VALLIS_VALUE_VECTOR(double, "float", vallis_double_from(item, value), PyFloat_FromDouble(value))
VALLIS_VALUE_VECTOR(std::string, "str", vallis_string_from(item, value), vallis_str(value))

// bitbirch and its variants (and isim) take a fingerprint batch through
// vallis_cluster_batch_in rather than SWIG's own conversion, which clears any
// exception raised while it reads the object and reports a type error.
%typemap(in) const vallis::chem::fingerprint::Batch& (void* argp = 0, PyObject* held = 0) {
    if (!vallis_cluster_batch_in($input, $descriptor(vallis::chem::fingerprint::Batch*), &argp,
                                 &held)) {
        SWIG_fail;
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}
// Py_XDECREF needs the GIL, which every %exception handler takes back first.
%typemap(freearg) const vallis::chem::fingerprint::Batch& {
    Py_XDECREF(held$argnum);
}
// A typecheck cannot report an error, so a check that raises answers yes and
// leaves the conversion to repeat it and raise.
%typemap(typecheck, precedence=10) const vallis::chem::fingerprint::Batch& {
    const int is_batch = vallis_cluster_is_batch($input,
                                                 $descriptor(vallis::chem::fingerprint::Batch*));
    if (is_batch < 0) {
        PyErr_Clear();
    }
    $1 = is_batch != 0;
}

// Clusters come in from any iterable of iterables of non-negative ints.
%typemap(in) std::vector< std::vector< std::size_t > > {
    std::vector< std::vector< std::size_t > > clusters;
    if (!vallis_cluster_members_in($input, "$symname", $argnum, clusters)) {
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

// Every C++ function that takes a result (the reports, agreement and SAR
// scores) receives one built for the call from the proxy's Python labels and
// clusters, so an edited label counts and a hand-built or unpickled result is
// read as Python holds it. A typemap matches its type exactly: a parameter of
// a derived result type by const reference does not come through here, and
// only _at_positions below has one, which _algorithms calls on a result the
// algorithm has just returned.
%typemap(in) const vallis::chem::cluster::Result& (vallis::chem::cluster::Result temp) {
    if (!vallis_cluster_result_in($input, $descriptor(vallis::chem::cluster::Result*), "$symname",
                                  $argnum, temp)) {
        SWIG_fail;
    }
    $1 = &temp;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) const vallis::chem::cluster::Result& {
    void* pointer = nullptr;
    $1 = SWIG_IsOK(SWIG_ConvertPtr($input, &pointer, $descriptor(vallis::chem::cluster::Result*),
                                   SWIG_POINTER_NO_NULL));
}

// ============================================================================
// Results
// ============================================================================
// The Python members of a result are the values Python holds in the proxy's
// __dict__, read from the C++ accessors (wrapped under private names) on the
// first access and then kept, so `labels` is one writable numpy array that
// every reader sees, edits included. A result built by hand in Python keeps
// only its Python values and a default-constructed C++ object: oecluster
// accepted any int as a member (2**70 included), which no C++ field holds.
// So the C++ object behind a proxy is never input: the private accessors fill
// the cache of a result an algorithm has just returned, once, and a C++
// function that takes a result gets one built from the Python values (the
// `const Result&` typemap above). The counts are not wrapped, so nothing can
// read them off an object that may be stale.
%pythoncode %{
import numpy as _numpy


def _cached(owner, key, build):
    """Return ``owner.__dict__[key]``, storing ``build()`` there on the first read."""
    try:
        return owner.__dict__[key]
    except KeyError:
        pass
    value = build()
    owner.__dict__[key] = value
    return value


def _rebuilt(cls, args, keywords):
    """Call ``cls(*args, **keywords)``; the reconstructor of a pickled result."""
    return cls(*args, **keywords)
%}

%rename(_labels) vallis::chem::cluster::Result::Labels;
%rename(_members) vallis::chem::cluster::Result::Members;
%ignore vallis::chem::cluster::Result::NumClusters;
%ignore vallis::chem::cluster::Result::NumSamples;
%rename(_method) vallis::chem::cluster::Result::Method;
%rename(_method) vallis::chem::cluster::ButinaResult::Method;
%rename(_method) vallis::chem::cluster::DBSCANResult::Method;
%rename(_method) vallis::chem::cluster::SphereExclusionResult::Method;
%rename(_method) vallis::chem::cluster::JarvisPatrickResult::Method;
%rename(_method) vallis::chem::cluster::LeidenResult::Method;
%rename(_core_sample_indices) vallis::chem::cluster::DBSCANResult::CoreSampleIndices;
%rename(_centers) vallis::chem::cluster::SphereExclusionResult::Centers;
%rename(_k) vallis::chem::cluster::JarvisPatrickResult::K;
%rename(_kmin) vallis::chem::cluster::JarvisPatrickResult::KMin;
%rename(_quality) vallis::chem::cluster::LeidenResult::Quality;
%rename(_iterations) vallis::chem::cluster::LeidenResult::Iterations;
%rename(_objective) vallis::chem::cluster::LeidenResult::Objective;
%rename(_resolution) vallis::chem::cluster::LeidenResult::Resolution;
%rename(_k) vallis::chem::cluster::LeidenResult::K;
%rename(_num_items) vallis::chem::cluster::KNNGraph::NumItems;
%rename(_k) vallis::chem::cluster::KNNGraph::K;
%rename(_indices) vallis::chem::cluster::KNNGraph::Indices;
%rename(_distances) vallis::chem::cluster::KNNGraph::Distances;
// knn_graph() builds every graph Python sees; the %pythoncode constructor
// below refuses a direct call with oecluster's message.
%ignore vallis::chem::cluster::KNNGraph::KNNGraph;
// Not a member of Result, and Python reads clusters from the result instead.
%ignore vallis::chem::cluster::labels_to_clusters;
%rename(_method) vallis::chem::cluster::HDBSCANResult::Method;
%rename(_method) vallis::chem::cluster::AgglomerativeResult::Method;
%rename(_method) vallis::chem::cluster::KMedoidsResult::Method;
%rename(_method) vallis::chem::cluster::MurckoResult::Method;
%rename(_method) vallis::chem::cluster::BitBirchResult::Method;
%rename(_probabilities) vallis::chem::cluster::HDBSCANResult::Probabilities;
%rename(_children_left) vallis::chem::cluster::AgglomerativeResult::ChildrenLeft;
%rename(_children_right) vallis::chem::cluster::AgglomerativeResult::ChildrenRight;
%rename(_distances) vallis::chem::cluster::AgglomerativeResult::Distances;
%rename(_cluster_sizes) vallis::chem::cluster::AgglomerativeResult::ClusterSizes;
%rename(_medoids) vallis::chem::cluster::KMedoidsResult::Medoids;
%rename(_cost) vallis::chem::cluster::KMedoidsResult::Cost;
%rename(_num_iterations) vallis::chem::cluster::KMedoidsResult::NumIterations;
%rename(_converged) vallis::chem::cluster::KMedoidsResult::Converged;
%rename(_scaffolds) vallis::chem::cluster::MurckoResult::Scaffolds;
%rename(_cluster_scaffolds) vallis::chem::cluster::MurckoResult::ClusterScaffolds;
%rename(_cluster_sizes) vallis::chem::cluster::BitBirchResult::ClusterSizes;
// Centroids() returns a reference into the result, which a proxy would
// outlive; the %extend below returns the batch by value instead.
%ignore vallis::chem::cluster::BitBirchResult::Centroids;
// HDBSCAN's internal pass, which oecluster did not bind either.
%ignore vallis::chem::cluster::detail::compute_core_distances;
// One wrapper each, with no overload dispatcher in front of the molecule list
// or the batch: Python always passes the options.
%feature("compactdefaultargs") vallis::chem::cluster::murcko;
%feature("compactdefaultargs") vallis::chem::cluster::murcko_scaffolds;
%feature("compactdefaultargs") vallis::chem::cluster::bitbirch;
%feature("compactdefaultargs") vallis::chem::cluster::bitbirch_recluster;
%feature("compactdefaultargs") vallis::chem::cluster::bitbirch_refine;

%include "vallis/chem/cluster/types.h"
%include "vallis/chem/cluster/butina.h"
%include "vallis/chem/cluster/dbscan.h"
%include "vallis/chem/cluster/sphere_exclusion.h"
%include "vallis/chem/cluster/knn_graph.h"
%include "vallis/chem/cluster/jarvis_patrick.h"
%include "vallis/chem/cluster/leiden.h"
%include "vallis/chem/cluster/hdbscan.h"
%include "vallis/chem/cluster/agglomerative.h"
%include "vallis/chem/cluster/k_medoids.h"
%include "vallis/chem/cluster/murcko_scaffold.h"
%include "vallis/chem/cluster/bitbirch.h"

%extend vallis::chem::cluster::Result {
%pythoncode %{
def __init__(self, labels, clusters, *, native_owner=None):
    """Build a clustering result from labels and clusters.

    Every label and member goes through ``operator.index``, so Python ints,
    bools, numpy integers and objects with ``__index__`` are accepted and
    stored as integers.

    :param labels: Per-item integer labels. Noise is labeled -1.
    :param clusters: Iterable of cluster member iterables.
    :param native_owner: An object this result keeps alive, such as a native
        result that owns storage a member array borrows; oecluster's keyword.
    :raises TypeError: If a label or member is refused by ``operator.index``
        (a float, a str, None, a nested list or array, or on NumPy 2.3 and
        later a ``numpy.bool_``), or if ``labels``, ``clusters`` or one
        cluster is a mapping, a str, bytes or bytearray, or is not iterable.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    _cluster_ext.Result_swiginit(self, _cluster_ext.new_Result())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _native_owner=native_owner)

@property
def labels(self):
    """Per-item integer labels as a writable numpy ``intp`` array; -1 is noise.

    The same array on each read, so a label changed in place is what every
    reader of this result sees, pickling included.
    """
    return _cached(self, "_labels_array",
                   lambda: _numpy.array(self._labels(), dtype=_numpy.intp))

@property
def clusters(self):
    """Tuple of clusters, each a tuple of member indices."""
    return _cached(self, "_clusters_tuple", self._members)

@property
def method(self):
    """Clustering method that produced this result; '' if unknown."""
    return self._method()

@property
def num_clusters(self):
    """Number of clusters."""
    return len(self.clusters)

@property
def num_samples(self):
    """Number of items (length of ``labels``)."""
    return len(self.labels)

def __len__(self):
    """Number of clusters."""
    return self.num_clusters

def __iter__(self):
    """Iterate over clusters (each a tuple of member indices)."""
    return iter(self.clusters)

def __getitem__(self, index):
    """Return the cluster at ``index``."""
    return self.clusters[index]

def __repr__(self):
    return f"{type(self).__name__}(num_clusters={self.num_clusters}, num_samples={self.num_samples})"

def _keywords(self):
    """The constructor's keyword arguments that rebuild this result's own fields."""
    return {}

def __reduce__(self):
    """Rebuild from the constructor's arguments, with the labels as they are now."""
    keywords = self._keywords()
    # oecluster pickled the instance dict, so a native owner travelled with it.
    owner = self.__dict__.get("_native_owner")
    if owner is not None:
        keywords["native_owner"] = owner
    return (_rebuilt, (type(self), (self.labels, self.clusters), keywords))
%}
}

%extend vallis::chem::cluster::ButinaResult {
%pythoncode %{
def __init__(self, labels, clusters, *, native_owner=None):
    """Build a Butina result by hand; see :class:`Result` for the arguments."""
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    _cluster_ext.ButinaResult_swiginit(self, _cluster_ext.new_ButinaResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _native_owner=native_owner)

# SWIG gives every proxy class its own __repr__; this one is the base's.
__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::DBSCANResult {
%pythoncode %{
def __init__(self, labels, clusters, *, core_sample_indices=(), native_owner=None):
    """Build a DBSCAN result by hand.

    :raises TypeError: If ``core_sample_indices`` is not a sequence of
        integers, or ``labels`` or ``clusters`` is refused as
        :class:`Result` describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    core = tuple(_input.result_indices(core_sample_indices, "core_sample_indices"))
    _cluster_ext.DBSCANResult_swiginit(self, _cluster_ext.new_DBSCANResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _core_sample_indices_tuple=core, _native_owner=native_owner)

@property
def core_sample_indices(self):
    """Tuple of core sample indices (items with >= min_samples neighbors)."""
    return _cached(self, "_core_sample_indices_tuple",
                   lambda: tuple(self._core_sample_indices()))

def _keywords(self):
    return {"core_sample_indices": self.core_sample_indices}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::SphereExclusionResult {
%pythoncode %{
def __init__(self, labels, clusters, *, centers=(), excluded=(), native_owner=None):
    """Build a sphere-exclusion result by hand.

    :raises TypeError: If ``centers`` is not a sequence of integers, or
        ``labels`` or ``clusters`` is refused as :class:`Result` describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    centers = tuple(_input.result_indices(centers, "centers"))
    _cluster_ext.SphereExclusionResult_swiginit(
        self, _cluster_ext.new_SphereExclusionResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _centers_tuple=centers, _native_owner=native_owner)
    self._set_excluded(excluded)

@property
def centers(self):
    """Center position per cluster, in cluster order."""
    return _cached(self, "_centers_tuple", lambda: tuple(self._centers()))

@property
def excluded(self):
    """``[position, reason]`` for each item normalization dropped; a copy."""
    return [list(entry) for entry in self.__dict__.get("_excluded", ())]

def _set_excluded(self, excluded):
    self.__dict__["_excluded"] = [list(entry) for entry in excluded]

def _keywords(self):
    return {"centers": self.centers, "excluded": self.excluded}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::JarvisPatrickResult {
%pythoncode %{
def __init__(self, labels, clusters, *, k=0, kmin=0, excluded=(), native_owner=None):
    """Build a Jarvis-Patrick result by hand.

    :raises TypeError: If ``k`` or ``kmin`` is not an integer, or ``labels``
        or ``clusters`` is refused as :class:`Result` describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    k = _input.result_index(k, "k")
    kmin = _input.result_index(kmin, "kmin")
    _cluster_ext.JarvisPatrickResult_swiginit(
        self, _cluster_ext.new_JarvisPatrickResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _k_value=k, _kmin_value=kmin, _native_owner=native_owner)
    self._set_excluded(excluded)

@property
def k(self):
    """Neighbors per item in the graph."""
    return _cached(self, "_k_value", self._k)

@property
def kmin(self):
    """Shared neighbors required to link a mutual pair."""
    return _cached(self, "_kmin_value", self._kmin)

@property
def excluded(self):
    """``[position, reason]`` for each item normalization dropped; a copy."""
    return [list(entry) for entry in self.__dict__.get("_excluded", ())]

def _set_excluded(self, excluded):
    self.__dict__["_excluded"] = [list(entry) for entry in excluded]

def _keywords(self):
    return {"k": self.k, "kmin": self.kmin, "excluded": self.excluded}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::LeidenResult {
%pythoncode %{
def __init__(self, labels, clusters, *, quality=0.0, iterations=0, objective="modularity",
             resolution=0.0, k=0, excluded=(), native_owner=None):
    """Build a Leiden result by hand.

    :raises TypeError: If ``iterations`` or ``k`` is not an integer,
        ``objective`` is not a str, or ``labels`` or ``clusters`` is refused
        as :class:`Result` describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    fields = {
        "_quality_value": float(quality),
        "_iterations_value": _input.result_index(iterations, "iterations"),
        "_objective_name": _input.result_str(objective, "objective"),
        "_resolution_value": float(resolution),
        "_k_value": _input.result_index(k, "k"),
    }
    _cluster_ext.LeidenResult_swiginit(self, _cluster_ext.new_LeidenResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _native_owner=native_owner, **fields)
    self._set_excluded(excluded)

@property
def quality(self):
    """Objective value of the partition on the SNN graph."""
    return _cached(self, "_quality_value", self._quality)

@property
def iterations(self):
    """Full passes run, including a final pass that changed nothing."""
    return _cached(self, "_iterations_value", self._iterations)

@property
def objective(self):
    """``"modularity"`` or ``"cpm"``."""
    return _cached(self, "_objective_name",
                   lambda: "cpm" if self._objective() == LeidenObjective_CPM else "modularity")

@property
def resolution(self):
    """Resolution the objective used."""
    return _cached(self, "_resolution_value", self._resolution)

@property
def k(self):
    """Neighbors per item in the graph."""
    return _cached(self, "_k_value", self._k)

@property
def excluded(self):
    """``[position, reason]`` for each item normalization dropped; a copy."""
    return [list(entry) for entry in self.__dict__.get("_excluded", ())]

def _set_excluded(self, excluded):
    self.__dict__["_excluded"] = [list(entry) for entry in excluded]

def _keywords(self):
    return {"quality": self.quality, "iterations": self.iterations,
            "objective": self.objective, "resolution": self.resolution, "k": self.k,
            "excluded": self.excluded}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::HDBSCANResult {
%pythoncode %{
def __init__(self, labels, clusters, *, probabilities=None, native_owner=None):
    """Build an HDBSCAN result by hand; see :class:`Result` for the arguments.

    :param probabilities: Per-item membership probabilities, or None.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    probabilities = (None if probabilities is None
                     else _numpy.asarray(list(probabilities), dtype=_numpy.float64))
    _cluster_ext.HDBSCANResult_swiginit(self, _cluster_ext.new_HDBSCANResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _probabilities_array=probabilities, _native_owner=native_owner)

@property
def probabilities(self):
    """Per-item cluster membership probabilities (0=noise, 1=core)."""
    return _cached(self, "_probabilities_array",
                   lambda: _numpy.array(self._probabilities(), dtype=_numpy.float64))

def _keywords(self):
    return {"probabilities": self.probabilities}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::AgglomerativeResult {
%pythoncode %{
def __init__(self, labels, clusters, *, children=(), distances=None, cluster_sizes=(),
             native_owner=None):
    """Build an agglomerative result by hand.

    :raises TypeError: If ``children`` is not a sequence of integer pairs or
        ``cluster_sizes`` is not a sequence of integers, or ``labels`` or
        ``clusters`` is refused as :class:`Result` describes.
    :raises ValueError: If a ``children`` pair does not hold exactly two
        entries, or a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    children = _input.result_pairs(children, "children")
    distances = (None if distances is None
                 else _numpy.asarray(list(distances), dtype=_numpy.float64))
    cluster_sizes = tuple(_input.result_indices(cluster_sizes, "cluster_sizes"))
    _cluster_ext.AgglomerativeResult_swiginit(self, _cluster_ext.new_AgglomerativeResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _children_tuple=children, _distances_array=distances,
                         _cluster_sizes_tuple=cluster_sizes, _native_owner=native_owner)

@property
def children(self):
    """Merge tree: tuple of ``(left, right)`` child-node indices per merge."""
    return _cached(self, "_children_tuple",
                   lambda: tuple(zip(self._children_left(), self._children_right())))

@property
def distances(self):
    """Linkage distance per merge, as a NumPy ``float64`` array."""
    return _cached(self, "_distances_array",
                   lambda: _numpy.array(self._distances(), dtype=_numpy.float64))

@property
def cluster_sizes(self):
    """Cluster size after each merge, as a tuple of ints."""
    return _cached(self, "_cluster_sizes_tuple", lambda: tuple(self._cluster_sizes()))

def _keywords(self):
    return {"children": self.children, "distances": self.distances,
            "cluster_sizes": self.cluster_sizes}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::KMedoidsResult {
%pythoncode %{
def __init__(self, labels, clusters, *, medoids=(), cost=0.0, n_iterations=0, converged=False,
             native_owner=None):
    """Build a k-medoids result by hand.

    :raises TypeError: If ``medoids`` is not a sequence of integers,
        ``n_iterations`` is not an integer, ``converged`` is a str, or
        ``labels`` or ``clusters`` is refused as :class:`Result` describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    fields = {
        "_medoids_tuple": tuple(_input.result_indices(medoids, "medoids")),
        "_cost_value": float(cost),
        "_n_iterations_value": _input.result_index(n_iterations, "n_iterations"),
        "_converged_value": _input.flag(converged, "converged"),
    }
    _cluster_ext.KMedoidsResult_swiginit(self, _cluster_ext.new_KMedoidsResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _native_owner=native_owner, **fields)

@property
def medoids(self):
    """Medoid item index per cluster, ascending and aligned with labels."""
    return _cached(self, "_medoids_tuple", lambda: tuple(self._medoids()))

@property
def cost(self):
    """Sum of each item's distance to its assigned medoid."""
    return _cached(self, "_cost_value", self._cost)

@property
def n_iterations(self):
    """Swap iterations performed."""
    return _cached(self, "_n_iterations_value", self._num_iterations)

@property
def converged(self):
    """True when no single medoid swap lowers the reported cost.

    False means ``max_iterations`` was reached, or a comparison form spent
    its ``max_comparisons`` budget; the partition is valid but no
    local-optimality claim is made about it. A budget stop leaves
    ``n_iterations`` below ``max_iterations``, where the cap leaves the two
    equal.
    """
    return _cached(self, "_converged_value", lambda: bool(self._converged()))

def _keywords(self):
    return {"medoids": self.medoids, "cost": self.cost, "n_iterations": self.n_iterations,
            "converged": self.converged}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::MurckoResult {
%pythoncode %{
def __init__(self, labels, clusters, *, scaffolds=(), cluster_scaffolds=(), native_owner=None):
    """Build a Murcko result by hand.

    :raises TypeError: If ``scaffolds`` or ``cluster_scaffolds`` is not a
        sequence of str (a bare str is refused rather than read as its
        characters), or ``labels`` or ``clusters`` is refused as
        :class:`Result` describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    scaffolds = tuple(_input.result_strings(scaffolds, "scaffolds"))
    cluster_scaffolds = tuple(_input.result_strings(cluster_scaffolds, "cluster_scaffolds"))
    _cluster_ext.MurckoResult_swiginit(self, _cluster_ext.new_MurckoResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _scaffolds_tuple=scaffolds, _cluster_scaffolds_tuple=cluster_scaffolds,
                         _native_owner=native_owner)

@property
def scaffolds(self):
    """Per-item scaffold SMILES in input order; '' for an acyclic molecule."""
    return _cached(self, "_scaffolds_tuple", lambda: tuple(self._scaffolds()))

@property
def cluster_scaffolds(self):
    """Scaffold naming each cluster, ascending; entry i belongs to label i."""
    return _cached(self, "_cluster_scaffolds_tuple", lambda: tuple(self._cluster_scaffolds()))

def _keywords(self):
    return {"scaffolds": self.scaffolds, "cluster_scaffolds": self.cluster_scaffolds}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::BitBirchResult {
/** Return a copy of the centroid batch, which the Python object owns. */
vallis::chem::fingerprint::Batch _centroids() const { return $self->Centroids(); }

%pythoncode %{
def __init__(self, labels, clusters, *, centroids=None, cluster_sizes=(), native_owner=None):
    """Build a BitBirch result by hand.

    :param centroids: The centroid fingerprints, kept as given; a
        :class:`vallis.chem.fingerprint.Batch` from the algorithms.
    :raises TypeError: If ``cluster_sizes`` is not a sequence of integers,
        or ``labels`` or ``clusters`` is refused as :class:`Result`
        describes.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    from vallis.chem.cluster import _input

    labels, clusters = _input.result_labels_and_clusters(labels, clusters)
    cluster_sizes = tuple(_input.result_indices(cluster_sizes, "cluster_sizes"))
    _cluster_ext.BitBirchResult_swiginit(self, _cluster_ext.new_BitBirchResult())
    self.__dict__.update(_labels_array=labels, _clusters_tuple=clusters,
                         _centroids_batch=centroids, _cluster_sizes_tuple=cluster_sizes,
                         _native_owner=native_owner)

@property
def centroids(self):
    """Cluster centroid fingerprints as a :class:`vallis.chem.fingerprint.Batch`."""
    return _cached(self, "_centroids_batch", self._centroids)

@property
def cluster_sizes(self):
    """Tuple of cluster sizes (member counts), aligned with centroids."""
    return _cached(self, "_cluster_sizes_tuple", lambda: tuple(self._cluster_sizes()))

def _keywords(self):
    return {"centroids": self.centroids, "cluster_sizes": self.cluster_sizes}

__repr__ = Result.__repr__
%}
}

%extend vallis::chem::cluster::KNNGraph {
%pythoncode %{
def __init__(self):
    raise TypeError("KNNGraph is built by knn_graph()")

def _set_source(self, positions, num_positions, excluded):
    """Record which caller items the graph's rows are.

    :param positions: Caller position per row, or None when they coincide.
    :param num_positions: The caller's item count.
    :param excluded: ``[position, reason]`` for each item normalization dropped.
    """
    self.__dict__.update(_positions=None if positions is None else list(positions),
                         _num_positions=num_positions,
                         _excluded=[list(entry) for entry in excluded])

def _source(self):
    """Return ``(positions, num_positions, excluded)`` as :meth:`_set_source` recorded them."""
    state = self.__dict__
    return (state.get("_positions"), state.get("_num_positions", self._num_items()),
            [list(entry) for entry in state.get("_excluded", ())])

def _row_positions(self):
    def build():
        positions = self.__dict__.get("_positions")
        if positions is None:
            return _numpy.arange(self._num_items(), dtype=_numpy.int64)
        return _numpy.asarray(positions, dtype=_numpy.int64)
    return _cached(self, "_row_positions_array", build)

def _shaped(self, values, dtype):
    return _numpy.asarray(values, dtype=dtype).reshape(self._num_items(), self._k())

@property
def k(self):
    """Neighbors per row."""
    return self._k()

@property
def indices(self):
    """``(rows, k)`` ``int64`` array of neighbor caller positions; a copy."""
    native = _cached(self, "_indices_array",
                     lambda: self._row_positions()[self._shaped(self._indices(), _numpy.int64)])
    return native.copy()

@property
def distances(self):
    """``(rows, k)`` ``float64`` array of neighbor distances; a copy."""
    return _cached(self, "_distances_array",
                   lambda: self._shaped(self._distances(), _numpy.float64)).copy()

@property
def positions(self):
    """``(rows,)`` ``int64`` array: the caller position of each row; a copy."""
    return self._row_positions().copy()

@property
def excluded(self):
    """``[position, reason]`` for each item normalization dropped; a copy."""
    return [list(entry) for entry in self.__dict__.get("_excluded", ())]

def __len__(self):
    """Number of rows."""
    return self._num_items()

def __repr__(self):
    return f"KNNGraph(num_rows={len(self)}, k={self.k})"
%}
}

// ============================================================================
// Reports, agreement and representatives
// ============================================================================
// Report, ISimReport, PartitionAgreement, Representative and
// RepresentativeMetrics are the public classes, and follow the results' rule:
// what Python reads is held in Python. A Python function that gets one of
// them from C++ copies every C++ field into the proxy once (_adopt), and a
// report built by hand or unpickled copies the fields of the object it is
// given, so the C++ object behind a proxy is read at most once and never
// after that. Their C++ fields are wrapped under the field name with a
// leading underscore, for that one copy. Each struct's members are the
// public Python members, except that the vectors are tuples and the nested
// records and request flags are NamedTuples, as callers unpack them; their
// C++ structs are wrapped under private names.
%{
namespace {
// Returns a list holding an owned copy of each struct, a new reference, or
// null with a Python error set. Runs after the call's %exception has closed,
// so an allocation failure is reported here rather than escaping.
template <typename T>
PyObject* vallis_cluster_struct_list(const std::vector<T>& items, swig_type_info* descriptor) {
    return vallis_list_from(items, [descriptor](const T& item) -> PyObject* {
        T* copy = nullptr;
        try {
            copy = new T(item);
        } catch (const std::bad_alloc&) {
            return PyErr_NoMemory();
        }
        return SWIG_NewPointerObj(copy, descriptor, SWIG_POINTER_OWN);
    });
}
}  // namespace
%}

%define VALLIS_CLUSTER_STRUCT_LIST(TYPE)
%typemap(out) std::vector< TYPE > {
    $result = vallis_cluster_struct_list(static_cast< const std::vector< TYPE >& >($1),
                                         $descriptor(TYPE*));
    if (!$result) {
        SWIG_fail;
    }
}
%typemap(out) const std::vector< TYPE >& {
    $result = vallis_cluster_struct_list(*$1, $descriptor(TYPE*));
    if (!$result) {
        SWIG_fail;
    }
}
%enddef

VALLIS_CLUSTER_STRUCT_LIST(vallis::chem::cluster::Record)
VALLIS_CLUSTER_STRUCT_LIST(vallis::chem::cluster::ISimClusterRecord)
VALLIS_CLUSTER_STRUCT_LIST(vallis::chem::cluster::Representative)

// Struct members of class type (the vectors, the nested structs, the metric
// name) are read and written by value.
%feature("naturalvar", "1");

%rename("%(regex:/^vallis::chem::cluster::[A-Za-z]+::(.*)$/_\\1/)s", %$isvariable, %$ismember,
        regextarget=1, fullname=1)
    "^vallis::chem::cluster::(Report|ISimReport|PartitionAgreement|Representative|RepresentativeMetrics)::";
%rename(_Record) vallis::chem::cluster::Record;
%rename(_ReportRequested) vallis::chem::cluster::ReportRequested;
%rename(_ISimClusterRecord) vallis::chem::cluster::ISimClusterRecord;
%rename(_ISimReportRequested) vallis::chem::cluster::ISimReportRequested;
%rename(_PartitionAgreementRequested) vallis::chem::cluster::PartitionAgreementRequested;
// Python compares any number of reports, in ReportComparison; the C++ pair of
// two has no Python use.
%ignore vallis::chem::cluster::ReportComparison;
%ignore vallis::chem::cluster::compare_reports;

%include "vallis/chem/cluster/representative.h"
%include "vallis/chem/cluster/report.h"
%include "vallis/chem/cluster/isim_report.h"
%include "vallis/chem/cluster/partition_agreement.h"
%feature("naturalvar", "0");

%pythoncode %{
import types as _types
import typing as _typing


class _NativeFields:
    """Reads the C++ fields of a proxy, which this module wraps as ``_<name>``.

    Lets one capture routine read either a C++ object or any object with the
    public names: ``_NativeFields(proxy).x`` is ``proxy._x``.
    """

    __slots__ = ("_proxy",)

    def __init__(self, proxy):
        self._proxy = proxy

    def __getattr__(self, name):
        return getattr(self._proxy, "_" + name)


def _namespace(owner, names, **extra):
    """The named attributes of ``owner``, and ``extra``, in a picklable namespace."""
    return _types.SimpleNamespace(**{name: getattr(owner, name) for name in names}, **extra)


def _format_metric_table(rows, labels):
    """Render metric rows as the fixed-width table the scorecard reprs print.

    Shared by :class:`vallis.chem.cluster.ReportComparison` and
    :class:`PartitionAgreement`, which print the same table at different
    widths rather than being related types. A row is its metric name followed
    by one value per column, and None reads as "--" so a metric nobody asked
    for is distinguishable from one that came back undefined.

    :param rows: Sequence of ``(name, *values)``, one value per label.
    :param labels: Column headers, left to right.
    :returns: The rendered table as a single newline-joined str.
    """
    def _fmt(value):
        if value is None:
            return "--"
        if isinstance(value, float):
            return f"{value:.4g}"
        return str(value)

    metric_width = max([len("metric")] + [len(row[0]) for row in rows])
    col_width = max([12] + [len(label) for label in labels])
    header = f"{'metric':<{metric_width}}"
    for label in labels:
        header += f"  {label:>{col_width}}"
    lines = [header]
    for row in rows:
        line = f"{row[0]:<{metric_width}}"
        for value in row[1:]:
            line += f"  {_fmt(value):>{col_width}}"
        lines.append(line)
    return "\n".join(lines)


class Record(_typing.NamedTuple):
    """One row of a :class:`Report`'s per-cluster table.

    ``label`` and ``nearest_cluster`` are ordinals into the clustering's member
    lists, not values read out of its label vector. The two are the same integer
    under ``report``'s partition precondition; naming which one is
    authoritative removes the ambiguity rather than relying on the coincidence.

    A ``NamedTuple`` rather than a plain class so the table is immutable without
    a hand-written ``__setattr__`` and feeds ``pandas.DataFrame(report.records)``
    directly, which is what a per-cluster table is for. pandas is not a
    dependency.

    Every field defaults, mirroring the C++ struct value for value, so that a
    default-constructed record reads the same from either side. The four
    undefined-valued fields default to NaN rather than 0.0: a zero
    ``nearest_cluster_distance`` would say another cluster sits at zero
    distance, and 0.0 is the real singleton value only for ``radius`` and
    ``diameter``.
    """

    label: int = 0
    size: int = 0
    representative: int = 0
    mean_intra_distance: float = float("nan")
    median_intra_distance: float = float("nan")
    radius: float = 0.0
    diameter: float = 0.0
    mean_representative_distance: float = 0.0
    nearest_cluster: int = -1
    nearest_cluster_distance: float = float("nan")
    silhouette: float = float("nan")
    boundary_violations: int = 0


class ReportRequested(_typing.NamedTuple):
    """Which optional computations a :class:`Report`'s caller asked for.

    Records the request, not the outcome. A requested metric whose value is
    undefined still reports ``True`` here, so a NaN can be read unambiguously:
    ``False`` means nobody asked, ``True`` with NaN means asked and undefined.
    """

    pair_rank_indices: bool
    per_cluster_records: bool


class ISimClusterRecord(_typing.NamedTuple):
    """One row of an :class:`ISimReport`'s per-cluster table.

    ``label`` and ``nearest_cluster`` are ordinals into the clustering's member
    lists. Defaults mirror the C++ struct, so undefined values are NaN and an
    absent neighbour is ``-1``. ``nearest_cluster`` is the cluster with the
    highest iSIM cluster-to-cluster similarity, not ``report``'s
    single-linkage nearest.
    """

    label: int = 0
    size: int = 0
    medoid: int = 0
    isim_intra_distance: float = float("nan")
    isim_separation: float = float("nan")
    radius: float = float("nan")
    mean_medoid_distance: float = float("nan")
    isim_silhouette: float = float("nan")
    nearest_cluster: int = -1
    nearest_cluster_similarity: float = float("nan")


class ISimReportRequested(_typing.NamedTuple):
    """Which optional stages an :class:`ISimReport`'s caller asked for.

    ``False`` means nobody asked; ``True`` with NaN means asked and undefined.
    """

    centroid_indices: bool = False
    per_cluster_records: bool = False


class PartitionAgreementRequested(_typing.NamedTuple):
    """Which optional computations a :class:`PartitionAgreement`'s caller asked for.

    Records the request, not the outcome. A requested metric whose value is
    undefined still reports ``True`` here, so a NaN can be read unambiguously:
    ``False`` means nobody asked, ``True`` with NaN means asked and undefined.
    """

    adjusted_mutual_information: bool
%}

// Each of the five classes declares its default constructor in its %extend,
// ahead of its Python __init__: SWIG writes an implicit constructor's
// __init__ after the %extend's Python code, where it would replace that
// __init__.
%extend vallis::chem::cluster::Report {
Report() {
    return new vallis::chem::cluster::Report();
}
%pythoncode %{
_SCALAR_FIELDS = (
    "num_samples", "num_clusters", "num_noise", "num_singletons",
    "noise_fraction", "singleton_fraction", "largest_cluster_fraction",
    "cluster_size_median", "cluster_size_p90", "size_gini", "size_entropy",
    "mean_intra_distance", "median_intra_distance", "median_radius",
    "p95_diameter", "silhouette", "dunn_index", "boundary_violations",
    "median_medoid_member_distance", "representative_redundancy",
    "calinski_harabasz_medoid",
    "davies_bouldin_medoid",
    "dunn_mean_separation_mean_diameter",
    "dunn_medoid_separation_medoid_spread",
    "point_biserial",
    "c_index",
    "baker_hubert_gamma",
)

def __init__(self, native_report, method=""):
    """Capture every field of a report into Python values.

    Internal constructor; call :func:`vallis.chem.cluster.report` instead.
    Any object with a report's attribute names will do, which is how a report
    is unpickled. The C++ report behind this object is default-constructed and
    never read.

    :param native_report: A report, or an object with the same attributes.
    :param method: Clustering method name.
    """
    _cluster_ext.Report_swiginit(self, _cluster_ext.new_Report())
    self._capture(native_report, method)

def _capture(self, source, method):
    values = {name: getattr(source, name) for name in Report._SCALAR_FIELDS}
    values["coverage_thresholds"] = tuple(float(v) for v in source.coverage_thresholds)
    values["coverage_at"] = tuple(float(v) for v in source.coverage_at)
    values["noise_coverage_at"] = tuple(float(v) for v in source.noise_coverage_at)
    values["records"] = tuple(
        Record(
            label=record.label,
            size=record.size,
            representative=record.representative,
            mean_intra_distance=record.mean_intra_distance,
            median_intra_distance=record.median_intra_distance,
            radius=record.radius,
            diameter=record.diameter,
            mean_representative_distance=record.mean_representative_distance,
            nearest_cluster=record.nearest_cluster,
            nearest_cluster_distance=record.nearest_cluster_distance,
            silhouette=record.silhouette,
            boundary_violations=record.boundary_violations,
        )
        for record in source.records)
    values["requested"] = ReportRequested(
        pair_rank_indices=bool(source.requested.pair_rank_indices),
        per_cluster_records=bool(source.requested.per_cluster_records))
    values["method"] = str(method)
    self.__dict__["_values"] = values

def _adopt(self, method):
    """Copy this report's C++ fields into Python, once; returns ``self``."""
    self._capture(_NativeFields(self), method)
    return self

def __setattr__(self, name, value):
    """Report is read-only; reject external attribute assignment."""
    # SWIG sets its own two through here.
    if name in ("this", "thisown"):
        object.__setattr__(self, name, value)
        return
    raise AttributeError(f"Report is read-only; cannot set {name!r}")

def __getattr__(self, name):
    values = self.__dict__.get("_values")
    if values is not None and name in Report._SCALAR_FIELDS:
        return values[name]
    raise AttributeError(name)

@property
def method(self):
    """Clustering method that produced the result this report describes."""
    return self.__dict__["_values"]["method"]

@property
def coverage_thresholds(self):
    """Distance thresholds for coverage (tuple of floats)."""
    return self.__dict__["_values"]["coverage_thresholds"]

@property
def coverage_at(self):
    """Coverage fraction at each threshold (tuple, aligned with coverage_thresholds)."""
    return self.__dict__["_values"]["coverage_at"]

@property
def noise_coverage_at(self):
    """Coverage over noise points only, parallel to ``coverage_thresholds``.

    Same length as :attr:`coverage_at`: the threshold count when the
    clustering has at least one cluster, and empty when it has none. Every
    entry is NaN when the clustering has no noise -- not 0.0, which would
    read as "no noise point is covered".

    :returns: One fraction per coverage threshold.
    """
    return self.__dict__["_values"]["noise_coverage_at"]

@property
def records(self):
    """The per-cluster table, in member-list order.

    Empty unless ``compute_per_cluster_records`` was set. Read
    :attr:`requested` to tell "nobody asked" apart from "no clusters".

    :returns: One :class:`Record` per cluster.
    """
    return self.__dict__["_values"]["records"]

@property
def requested(self):
    """What the caller asked for, independent of what was computable.

    :returns: The two opt-in flags as passed, a :class:`ReportRequested`.
    """
    return self.__dict__["_values"]["requested"]

def __repr__(self):
    return (f"Report(method={self.method!r}, "
            f"num_clusters={self.num_clusters}, "
            f"num_samples={self.num_samples}, "
            f"silhouette={self.silhouette:.4f})")

def __reduce__(self):
    """Rebuild from the captured values, through the constructor."""
    values = dict(self.__dict__["_values"])
    method = values.pop("method")
    return (_rebuilt, (type(self), (_types.SimpleNamespace(**values), method), {}))
%}
}

%extend vallis::chem::cluster::ISimReport {
ISimReport() {
    return new vallis::chem::cluster::ISimReport();
}
%pythoncode %{
_SCALAR_FIELDS = (
    "num_samples", "num_clusters", "num_noise", "num_singletons",
    "noise_fraction", "singleton_fraction", "largest_cluster_fraction",
    "cluster_size_median", "cluster_size_p90", "size_gini", "size_entropy",
    "isim_intra_distance", "isim_inter_distance",
    "median_radius", "median_medoid_member_distance",
    "calinski_harabasz_medoid",
    "isim_silhouette", "davies_bouldin_medoid",
    "dunn_medoid_separation_medoid_spread",
)

def __init__(self, native_report, method=""):
    """Capture every field of an iSIM report into Python values.

    Internal constructor; call :func:`vallis.chem.cluster.isim_report`
    instead. Any object with the report's attribute names will do, which is
    how a report is unpickled. The C++ report behind this object is
    default-constructed and never read.

    :param native_report: An iSIM report, or an object with the same attributes.
    :param method: Clustering method name.
    """
    _cluster_ext.ISimReport_swiginit(self, _cluster_ext.new_ISimReport())
    self._capture(native_report, method)

def _capture(self, source, method):
    values = {name: getattr(source, name) for name in ISimReport._SCALAR_FIELDS}
    values["coverage_thresholds"] = tuple(float(v) for v in source.coverage_thresholds)
    values["coverage_at"] = tuple(float(v) for v in source.coverage_at)
    values["noise_coverage_at"] = tuple(float(v) for v in source.noise_coverage_at)
    values["records"] = tuple(
        ISimClusterRecord(
            label=record.label,
            size=record.size,
            medoid=record.medoid,
            isim_intra_distance=record.isim_intra_distance,
            isim_separation=record.isim_separation,
            radius=record.radius,
            mean_medoid_distance=record.mean_medoid_distance,
            isim_silhouette=record.isim_silhouette,
            nearest_cluster=record.nearest_cluster,
            nearest_cluster_similarity=record.nearest_cluster_similarity,
        )
        for record in source.records)
    values["requested"] = ISimReportRequested(
        centroid_indices=bool(source.requested.centroid_indices),
        per_cluster_records=bool(source.requested.per_cluster_records))
    values["method"] = str(method)
    self.__dict__["_values"] = values

def _adopt(self, method):
    """Copy this report's C++ fields into Python, once; returns ``self``."""
    self._capture(_NativeFields(self), method)
    return self

def __setattr__(self, name, value):
    """ISimReport is read-only; reject external attribute assignment."""
    # SWIG sets its own two through here.
    if name in ("this", "thisown"):
        object.__setattr__(self, name, value)
        return
    raise AttributeError(f"ISimReport is read-only; cannot set {name!r}")

def __getattr__(self, name):
    values = self.__dict__.get("_values")
    if values is not None and name in ISimReport._SCALAR_FIELDS:
        return values[name]
    raise AttributeError(name)

@property
def method(self):
    """Clustering method that produced the result this report describes."""
    return self.__dict__["_values"]["method"]

@property
def coverage_thresholds(self):
    """Coverage thresholds, echoed whether or not the centroid stage ran."""
    return self.__dict__["_values"]["coverage_thresholds"]

@property
def coverage_at(self):
    """Fraction of all samples within each threshold of their nearest medoid.

    Empty unless ``compute_centroid_indices`` was set and there is at least
    one cluster.
    """
    return self.__dict__["_values"]["coverage_at"]

@property
def noise_coverage_at(self):
    """The same over noise samples; NaN entries when there is no noise."""
    return self.__dict__["_values"]["noise_coverage_at"]

@property
def records(self):
    """The per-cluster table in member-list order; empty unless requested."""
    return self.__dict__["_values"]["records"]

@property
def requested(self):
    """What the caller asked for, independent of what was computable."""
    return self.__dict__["_values"]["requested"]

def __repr__(self):
    return (f"ISimReport(method={self.method!r}, "
            f"num_clusters={self.num_clusters}, "
            f"num_samples={self.num_samples}, "
            f"isim_intra_distance={self.isim_intra_distance:.4f})")

def __reduce__(self):
    """Rebuild from the captured values, through the constructor."""
    values = dict(self.__dict__["_values"])
    method = values.pop("method")
    return (_rebuilt, (type(self), (_types.SimpleNamespace(**values), method), {}))
%}
}

%extend vallis::chem::cluster::PartitionAgreement {
PartitionAgreement() {
    return new vallis::chem::cluster::PartitionAgreement();
}
%pythoncode %{
# The rows to_table() emits, in the C++ struct's order. Excludes `requested`,
# which gates the rows rather than being one.
_TABLE_FIELDS = (
    "num_samples",
    "num_clusters_a",
    "num_clusters_b",
    "adjusted_rand_index",
    "fowlkes_mallows",
    "normalized_mutual_information",
    "homogeneity",
    "completeness",
    "v_measure",
    "adjusted_mutual_information",
)

# Scalar metric -> the PartitionAgreementRequested flag that gates it. A
# metric named here reads as None when its flag is False, which is what keeps
# "nobody asked" apart from the NaN of "asked and undefined".
_OPT_IN_SCALARS = {
    "adjusted_mutual_information": "adjusted_mutual_information",
}

def __init__(self, native_agreement):
    """Construct an agreement scorecard from an agreement.

    Internal constructor; call :func:`vallis.chem.cluster.partition_agreement`
    or :func:`vallis.chem.cluster.scaffold_agreement` instead. Any object with
    the agreement's attribute names will do, which is how one is unpickled.
    The C++ agreement behind this object is default-constructed and never
    read.

    :param native_agreement: An agreement, or an object with the same
        attributes.
    """
    _cluster_ext.PartitionAgreement_swiginit(self, _cluster_ext.new_PartitionAgreement())
    self._capture(native_agreement)

def _capture(self, source):
    self.__dict__.update(
        num_samples=int(source.num_samples),
        num_clusters_a=int(source.num_clusters_a),
        num_clusters_b=int(source.num_clusters_b),
        adjusted_rand_index=float(source.adjusted_rand_index),
        fowlkes_mallows=float(source.fowlkes_mallows),
        normalized_mutual_information=float(source.normalized_mutual_information),
        homogeneity=float(source.homogeneity),
        completeness=float(source.completeness),
        v_measure=float(source.v_measure),
        adjusted_mutual_information=float(source.adjusted_mutual_information),
        requested=PartitionAgreementRequested(
            adjusted_mutual_information=bool(source.requested.adjusted_mutual_information)),
    )

def _adopt(self):
    """Copy this agreement's C++ fields into Python, once; returns ``self``."""
    self._capture(_NativeFields(self))
    return self

def to_table(self):
    """Return ``(metric_name, value)`` rows, one per reported quantity.

    A value is ``None`` when nobody asked the question -- an opt-in metric
    whose :attr:`requested` flag is ``False`` -- so ``nan`` keeps its single
    meaning of asked-and-undefined.

    :returns: A list of ``(str, value)`` pairs.
    """
    rows = []
    for name in self._TABLE_FIELDS:
        flag = self._OPT_IN_SCALARS.get(name)
        if flag is not None and not getattr(self.requested, flag):
            rows.append((name, None))
        else:
            rows.append((name, getattr(self, name)))
    return rows

def __repr__(self):
    return _format_metric_table(self.to_table(), ("value",))

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    state = _namespace(self, self._TABLE_FIELDS, requested=self.requested)
    return (_rebuilt, (type(self), (state,), {}))
%}
}

%extend vallis::chem::cluster::RepresentativeMetrics {
RepresentativeMetrics() {
    return new vallis::chem::cluster::RepresentativeMetrics();
}
%pythoncode %{
# The C++ struct's field order, which the attributes keep.
_FIELDS = (
    "mean_distance_to_cluster",
    "max_distance_to_cluster",
    "median_distance_to_cluster",
    "neighbor_fraction_at_threshold",
    "nearest_external_distance",
    "cluster_radius",
    "cluster_diameter",
    "silhouette_like_score",
    "scaffold_purity",
    "representative_rank",
)

def __init__(self, native_metrics):
    """Construct metrics from a representative's metrics.

    Any object with the metrics' attribute names will do, which is how they
    are unpickled. The C++ metrics behind this object are default-constructed
    and never read.

    :param native_metrics: Metrics, or an object with the same attributes.
    """
    _cluster_ext.RepresentativeMetrics_swiginit(self, _cluster_ext.new_RepresentativeMetrics())
    self.__dict__.update(
        {name: float(getattr(native_metrics, name)) for name in self._FIELDS[:-1]},
        representative_rank=int(native_metrics.representative_rank))

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), (_namespace(self, self._FIELDS),), {}))
%}
}

%extend vallis::chem::cluster::Representative {
Representative() {
    return new vallis::chem::cluster::Representative();
}
%pythoncode %{
def __init__(self, native_representative):
    """Construct a representative from another.

    Any object with ``member``, ``score`` and ``metrics`` will do, which is
    how one is unpickled. The C++ representative behind this object is
    default-constructed and never read.

    :param native_representative: A representative, or an object with the
        same attributes.
    """
    _cluster_ext.Representative_swiginit(self, _cluster_ext.new_Representative())
    self.__dict__.update(member=int(native_representative.member),
                         score=float(native_representative.score),
                         metrics=RepresentativeMetrics(native_representative.metrics))

def _adopt(self):
    """Copy this representative's C++ fields into Python, once; returns ``self``."""
    self.__dict__.update(member=int(self._member), score=float(self._score),
                         metrics=RepresentativeMetrics(_NativeFields(self._metrics)))
    return self

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), (_namespace(self, ("member", "score", "metrics")),), {}))
%}
}

// ============================================================================
// SAR scores and diversity
// ============================================================================
// SARCoherence, ActivityLandscape and Modelability, and the results of
// maxmin_select, circles, vendi_score and logdet_diversity, follow the
// reports' rule: a Python function copies the C++ fields into Python values
// once, and an object built by hand or unpickled holds only what it was
// given, so the C++ object behind a proxy is never read after that copy.
// Their C++ fields are wrapped under the field name with a leading
// underscore, for that one copy. The per-row tables are tuples of the
// NamedTuples ClusterActivity and ClassConcordance, whose C++ structs are
// wrapped under private names. As oecluster's __slots__ classes did, each
// class lets a field be reassigned and refuses a new attribute.
VALLIS_CLUSTER_STRUCT_LIST(vallis::chem::cluster::ClusterActivity)
VALLIS_CLUSTER_STRUCT_LIST(vallis::chem::cluster::ClassConcordance)

// Struct members of class type (the vectors, the class strings) are read and
// written by value, as in the reports above.
%feature("naturalvar", "1");

%rename("%(regex:/^vallis::chem::cluster::[A-Za-z]+::(.*)$/_\\1/)s", %$isvariable, %$ismember,
        regextarget=1, fullname=1)
    "^vallis::chem::cluster::(SARCoherence|ActivityLandscape|Modelability|MaxMinSelection|CirclesResult|VendiResult|LogDetResult)::";
%rename(_ClusterActivity) vallis::chem::cluster::ClusterActivity;
%rename(_ClassConcordance) vallis::chem::cluster::ClassConcordance;

// The diversity results carry Python fields their C++ structs lack (the
// caller positions normalization dropped, and names for the enums), so their
// docstrings are oecluster's rather than the headers'.
%feature("docstring") vallis::chem::cluster::MaxMinSelection
"A farthest-first selection, returned by :func:`vallis.chem.cluster.maxmin_select`.

:ivar indices: Selected items in selection order, initial entries first, as
    positions in the caller's input.
:ivar pick_distances: Each pick's distance to the earlier selection when it
    was picked; NaN for the seed and for every initial entry. Never
    increases after them.
:ivar stop: Why the selection stopped: ``\"count\"``, ``\"threshold\"`` or
    ``\"exhausted\"``.
:ivar excluded: ``[original_index, reason]`` pairs for the items
    normalization dropped; empty outside the named-comparison path.";

%feature("docstring") vallis::chem::cluster::CirclesResult
"A #Circles packing, returned by :func:`vallis.chem.cluster.circles`.

:ivar count: Number of members; the #Circles value. A lower bound on the
    packing number under either method.
:ivar members: Members as positions in the caller's input, in pick order
    (``\"maxmin\"``) or input order (``\"sequential\"``). Pairwise strictly
    farther apart than the threshold.
:ivar threshold: The distance threshold the packing was built at.
:ivar method: ``\"maxmin\"`` or ``\"sequential\"``.
:ivar excluded: ``[original_index, reason]`` pairs for the items
    normalization dropped; empty outside the named-comparison path.";

%feature("docstring") vallis::chem::cluster::VendiResult
"A Vendi score, returned by :func:`vallis.chem.cluster.vendi_score`.

:ivar score: The Vendi score; between 1 and ``size`` for a PSD kernel.
:ivar order: 1 or 2.
:ivar size: Number of items scored, after normalization.
:ivar kernel: ``\"complement\"`` or ``\"laplacian\"``.
:ivar min_eigenvalue: The smallest kernel eigenvalue, on the scale of K;
    None for order 2.
:ivar negative_mass: Sum of ``|lambda| / size`` over the eigenvalues order 1
    dropped as negative; None for order 2.
:ivar excluded: ``[original_index, reason]`` pairs for the items
    normalization dropped; empty outside the named-comparison path.";

%feature("docstring") vallis::chem::cluster::LogDetResult
"A log-determinant diversity, returned by :func:`vallis.chem.cluster.logdet_diversity`.

:ivar score: ``log det(K + ridge I)``, or ``-inf`` when the ridged kernel
    is not numerically positive definite.
:ivar ridge: The ridge added to every eigenvalue.
:ivar size: Number of items scored, after normalization.
:ivar kernel: ``\"complement\"`` or ``\"laplacian\"``.
:ivar min_eigenvalue: The smallest kernel eigenvalue, before the ridge.
:ivar nonpositive_count: Number of ridged eigenvalues at or below the
    tolerance; nonzero exactly when ``score`` is ``-inf``.
:ivar excluded: ``[original_index, reason]`` pairs for the items
    normalization dropped; empty outside the named-comparison path.";

// Ahead of the headers: the classes they define read these names in their
// bodies, which run when the module is imported.
%pythoncode %{
def _scorecard_to_table(self):
    """Return ``(metric_name, value)`` rows, one per reported scalar.

    The per-row tables -- :attr:`SARCoherence.clusters` and
    :attr:`Modelability.classes` -- are not rows here. They are read as
    sequences; a table nested in a table cell does not render.

    :returns: A list of ``(str, value)`` pairs.
    """
    return [(name, getattr(self, name)) for name in self._TABLE_FIELDS]


def _scorecard_repr(self):
    return _format_metric_table(self.to_table(), ("value",))


def _set_field(self, name, value):
    """Reassign a field and refuse a new attribute, as a ``__slots__`` class does."""
    # SWIG sets its own two through here.
    if name in ("this", "thisown") or name in type(self)._FIELDS:
        object.__setattr__(self, name, value)
        return
    raise AttributeError(f"'{type(self).__name__}' object has no attribute '{name}'")


class ClusterActivity(_typing.NamedTuple):
    """One row of a :class:`SARCoherence`'s per-cluster table.

    A ``NamedTuple`` for the same reasons as :class:`Record`: immutable
    without a hand-written ``__setattr__``, and it feeds
    ``pandas.DataFrame(coherence.clusters)`` directly. pandas is not a
    dependency.

    Every field defaults, mirroring the C++ struct value for value. The two
    statistics default to NaN rather than 0.0, because a zero mean activity is
    a real measurement rather than the absence of one.

    :ivar label: The cluster's label. Under ``noise="grouped"`` the merged noise
        row reports -1; under ``noise="singletons"`` each noise sample keeps its
        own label, so several rows may share a label and are distinguished by
        position. Keying the table by label -- ``{row.label: row for row in
        coherence.clusters}`` -- silently discards all but the last of them.
    :ivar num_scored: Samples in this cluster with a finite activity.
    :ivar mean_activity: Their mean activity.
    :ivar stddev_activity: Their population standard deviation, NaN for every
        row whose num_scored is below 2, whatever kind of row it is: a spread
        over one sample is not defined. That covers the singleton noise rows
        and both routes an ordinary cluster takes there -- holding a single
        member, or having missing activity thin it down to one.
    """

    label: int = 0
    num_scored: int = 0
    mean_activity: float = float("nan")
    stddev_activity: float = float("nan")


class ClassConcordance(_typing.NamedTuple):
    """One row of a :class:`Modelability`'s per-class table.

    A ``NamedTuple`` on the same terms as :class:`ClusterActivity`.

    :ivar label: The class string, as it appears in the input.
    :ivar num_members: Scored samples carrying it -- those with a non-empty
        class string.
    :ivar fraction_same_class: The fraction of those whose nearest scored
        neighbour shares the class. NaN when this is the only scored class,
        where no molecule has a neighbour that could differ.
    """

    label: str = ""
    num_members: int = 0
    fraction_same_class: float = float("nan")
%}

%include "vallis/chem/cluster/sar_coherence.h"
%include "vallis/chem/cluster/diversity_selection.h"
%include "vallis/chem/cluster/set_diversity.h"
%feature("naturalvar", "0");

// Each class declares its default constructor in its %extend, ahead of its
// Python __init__, for the reason given above the reports' classes.
%extend vallis::chem::cluster::SARCoherence {
SARCoherence() {
    return new vallis::chem::cluster::SARCoherence();
}
%pythoncode %{
# Field order mirrors the C++ struct; to_table() emits all but the row table.
_FIELDS = ("num_samples", "num_scored", "num_clusters", "eta_squared", "omega_squared",
           "clusters")
_TABLE_FIELDS = _FIELDS[:-1]

def __init__(self, native_coherence):
    """Construct a coherence scorecard from a coherence result.

    Internal constructor; call :func:`vallis.chem.cluster.sar_coherence`
    instead. Any object with the scorecard's attribute names will do, which
    is how one is unpickled. The C++ result behind this object is
    default-constructed and never read.

    :param native_coherence: A coherence result, or an object with the same
        attributes.
    """
    _cluster_ext.SARCoherence_swiginit(self, _cluster_ext.new_SARCoherence())
    self._capture(native_coherence)

def _capture(self, source):
    self.__dict__.update(
        num_samples=int(source.num_samples),
        num_scored=int(source.num_scored),
        num_clusters=int(source.num_clusters),
        eta_squared=float(source.eta_squared),
        omega_squared=float(source.omega_squared),
        clusters=tuple(
            ClusterActivity(
                label=int(row.label),
                num_scored=int(row.num_scored),
                mean_activity=float(row.mean_activity),
                stddev_activity=float(row.stddev_activity),
            )
            for row in source.clusters),
    )

def _adopt(self):
    """Copy this result's C++ fields into Python, once; returns ``self``."""
    self._capture(_NativeFields(self))
    return self

to_table = _scorecard_to_table
__repr__ = _scorecard_repr
__setattr__ = _set_field

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), (_namespace(self, self._FIELDS),), {}))
%}
}

%extend vallis::chem::cluster::ActivityLandscape {
ActivityLandscape() {
    return new vallis::chem::cluster::ActivityLandscape();
}
%pythoncode %{
# Field order mirrors the C++ struct; every field is a scalar metric row.
_FIELDS = ("num_samples", "num_scored", "num_pairs_scored", "num_cliffs", "cliff_density",
           "num_zero_distance_pairs", "max_sali", "mean_sali", "rmodi", "activity_stddev")
_TABLE_FIELDS = _FIELDS
_COUNTS = ("num_samples", "num_scored", "num_pairs_scored", "num_cliffs",
           "num_zero_distance_pairs")

def __init__(self, native_landscape):
    """Construct a landscape scorecard from a landscape result.

    Internal constructor; call :func:`vallis.chem.cluster.activity_landscape`
    instead. Any object with the scorecard's attribute names will do, which
    is how one is unpickled. The C++ result behind this object is
    default-constructed and never read.

    :param native_landscape: A landscape result, or an object with the same
        attributes.
    """
    _cluster_ext.ActivityLandscape_swiginit(self, _cluster_ext.new_ActivityLandscape())
    self._capture(native_landscape)

def _capture(self, source):
    self.__dict__.update(
        {name: (int if name in ActivityLandscape._COUNTS else float)(getattr(source, name))
         for name in ActivityLandscape._FIELDS})

def _adopt(self):
    """Copy this result's C++ fields into Python, once; returns ``self``."""
    self._capture(_NativeFields(self))
    return self

to_table = _scorecard_to_table
__repr__ = _scorecard_repr
__setattr__ = _set_field

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), (_namespace(self, self._FIELDS),), {}))
%}
}

%extend vallis::chem::cluster::Modelability {
Modelability() {
    return new vallis::chem::cluster::Modelability();
}
%pythoncode %{
# Field order mirrors the C++ struct; to_table() emits all but the row table.
_FIELDS = ("num_samples", "num_scored", "num_classes", "modi", "classes")
_TABLE_FIELDS = _FIELDS[:-1]

def __init__(self, native_modelability):
    """Construct a modelability scorecard from a modelability result.

    Internal constructor; call :func:`vallis.chem.cluster.modelability`
    instead. Any object with the scorecard's attribute names will do, which
    is how one is unpickled. The C++ result behind this object is
    default-constructed and never read.

    :param native_modelability: A modelability result, or an object with the
        same attributes.
    """
    _cluster_ext.Modelability_swiginit(self, _cluster_ext.new_Modelability())
    self._capture(native_modelability)

def _capture(self, source):
    self.__dict__.update(
        num_samples=int(source.num_samples),
        num_scored=int(source.num_scored),
        num_classes=int(source.num_classes),
        modi=float(source.modi),
        classes=tuple(
            ClassConcordance(
                label=str(row.label),
                num_members=int(row.num_members),
                fraction_same_class=float(row.fraction_same_class),
            )
            for row in source.classes),
    )

def _adopt(self):
    """Copy this result's C++ fields into Python, once; returns ``self``."""
    self._capture(_NativeFields(self))
    return self

to_table = _scorecard_to_table
__repr__ = _scorecard_repr
__setattr__ = _set_field

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), (_namespace(self, self._FIELDS),), {}))
%}
}

%extend vallis::chem::cluster::MaxMinSelection {
MaxMinSelection() {
    return new vallis::chem::cluster::MaxMinSelection();
}
%pythoncode %{
# Field order mirrors the constructor's.
_FIELDS = ("indices", "pick_distances", "stop", "excluded")

def __init__(self, indices, pick_distances, stop, excluded):
    """Construct a selection from values already copied out of native memory.

    The C++ selection behind this object is default-constructed and never
    read.

    :param indices: Selected caller positions.
    :param pick_distances: One distance per index.
    :param stop: Stop reason name.
    :param excluded: ``[original_index, reason]`` pairs.
    """
    _cluster_ext.MaxMinSelection_swiginit(self, _cluster_ext.new_MaxMinSelection())
    self.__dict__.update(indices=indices, pick_distances=pick_distances, stop=stop,
                         excluded=excluded)

__setattr__ = _set_field

def __repr__(self):
    return (f"MaxMinSelection(indices={self.indices!r}, "
            f"stop={self.stop!r}, excluded={len(self.excluded)})")

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), tuple(getattr(self, name) for name in self._FIELDS), {}))
%}
}

%extend vallis::chem::cluster::CirclesResult {
CirclesResult() {
    return new vallis::chem::cluster::CirclesResult();
}
%pythoncode %{
# Field order mirrors the constructor's.
_FIELDS = ("count", "members", "threshold", "method", "excluded")

def __init__(self, count, members, threshold, method, excluded):
    """Construct a packing from values already copied out of native memory.

    The C++ packing behind this object is default-constructed and never read.

    :param count: Number of members.
    :param members: Member caller positions.
    :param threshold: The distance threshold.
    :param method: Method name.
    :param excluded: ``[original_index, reason]`` pairs.
    """
    _cluster_ext.CirclesResult_swiginit(self, _cluster_ext.new_CirclesResult())
    self.__dict__.update(count=count, members=members, threshold=threshold, method=method,
                         excluded=excluded)

__setattr__ = _set_field

def __repr__(self):
    return (f"CirclesResult(count={self.count}, "
            f"threshold={self.threshold!r}, method={self.method!r}, "
            f"excluded={len(self.excluded)})")

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), tuple(getattr(self, name) for name in self._FIELDS), {}))
%}
}

%extend vallis::chem::cluster::VendiResult {
VendiResult() {
    return new vallis::chem::cluster::VendiResult();
}
%pythoncode %{
# Field order mirrors the constructor's.
_FIELDS = ("score", "order", "size", "kernel", "min_eigenvalue", "negative_mass", "excluded")

def __init__(self, score, order, size, kernel, min_eigenvalue, negative_mass, excluded):
    """Construct a result from values already copied out of native memory.

    The C++ result behind this object is default-constructed and never read.

    :param score: The score.
    :param order: The order.
    :param size: Items scored.
    :param kernel: Kernel name.
    :param min_eigenvalue: Smallest eigenvalue, or None.
    :param negative_mass: Dropped negative mass, or None.
    :param excluded: ``[original_index, reason]`` pairs.
    """
    _cluster_ext.VendiResult_swiginit(self, _cluster_ext.new_VendiResult())
    self.__dict__.update(score=score, order=order, size=size, kernel=kernel,
                         min_eigenvalue=min_eigenvalue, negative_mass=negative_mass,
                         excluded=excluded)

__setattr__ = _set_field

def __repr__(self):
    return (f"VendiResult(score={self.score!r}, order={self.order}, "
            f"size={self.size}, kernel={self.kernel!r}, "
            f"excluded={len(self.excluded)})")

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), tuple(getattr(self, name) for name in self._FIELDS), {}))
%}
}

%extend vallis::chem::cluster::LogDetResult {
LogDetResult() {
    return new vallis::chem::cluster::LogDetResult();
}
%pythoncode %{
# Field order mirrors the constructor's.
_FIELDS = ("score", "ridge", "size", "kernel", "min_eigenvalue", "nonpositive_count",
           "excluded")

def __init__(self, score, ridge, size, kernel, min_eigenvalue, nonpositive_count, excluded):
    """Construct a result from values already copied out of native memory.

    The C++ result behind this object is default-constructed and never read.

    :param score: The score.
    :param ridge: The ridge.
    :param size: Items scored.
    :param kernel: Kernel name.
    :param min_eigenvalue: Smallest eigenvalue before the ridge.
    :param nonpositive_count: Ridged eigenvalues at or below tolerance.
    :param excluded: ``[original_index, reason]`` pairs.
    """
    _cluster_ext.LogDetResult_swiginit(self, _cluster_ext.new_LogDetResult())
    self.__dict__.update(score=score, ridge=ridge, size=size, kernel=kernel,
                         min_eigenvalue=min_eigenvalue, nonpositive_count=nonpositive_count,
                         excluded=excluded)

__setattr__ = _set_field

def __repr__(self):
    return (f"LogDetResult(score={self.score!r}, ridge={self.ridge!r}, "
            f"size={self.size}, "
            f"nonpositive_count={self.nonpositive_count}, "
            f"excluded={len(self.excluded)})")

def __reduce__(self):
    """Rebuild from the attributes as they are now, through the constructor."""
    return (_rebuilt, (type(self), tuple(getattr(self, name) for name in self._FIELDS), {}))
%}
}

// ============================================================================
// Consensus
// ============================================================================
// The co-association kernels behind consensus(), which reads their structs
// once and returns a ConsensusResult; so the structs are not exported from
// vallis.chem.cluster. Their vectors are copied out as lists. The members of
// ConsensusStrength are read-only: the struct is a kernel's return value, and
// writing into it would change nothing the kernel computed.
%feature("compactdefaultargs") vallis::chem::cluster::coassociation_distances;
%feature("compactdefaultargs") vallis::chem::cluster::consensus_components;
%feature("compactdefaultargs") vallis::chem::cluster::consensus_strength;
%immutable vallis::chem::cluster::ConsensusStrength::item_consensus;
%immutable vallis::chem::cluster::ConsensusStrength::cluster_consensus;
%feature("naturalvar", "1");
%include "vallis/chem/cluster/consensus.h"
%feature("naturalvar", "0");

// For tests only: what a C++ function that takes a result receives.
%rename(_native_partition) vallis_cluster_native_partition;
%feature("docstring") vallis_cluster_native_partition
"For tests only. Returns (labels, clusters), a list of ints and a tuple of
member tuples, as the C++ side reads a result passed to a function that takes
one.";
%inline %{
PyObject* vallis_cluster_native_partition(const vallis::chem::cluster::Result& result) {
    PyObject* labels =
        vallis_list_from(result.Labels(), [](const int label) { return PyLong_FromLong(label); });
    if (!labels) {
        return nullptr;
    }
    PyObject* members = vallis_cluster_members_out(result.Members());
    if (!members) {
        Py_DECREF(labels);
        return nullptr;
    }
    PyObject* partition = PyTuple_Pack(2, labels, members);
    Py_DECREF(labels);
    Py_DECREF(members);
    return partition;
}
%}

// ============================================================================
// Caller positions
// ============================================================================
// A comparison that drops items (descriptor rows with missing values)
// clusters only the items it kept; these give a result back at the caller's
// positions, through the one mapping in cluster::detail.
%{
namespace vallis::chem::cluster::detail {
// Declared here rather than included: the header is private to src/, and
// libvallis_chem exports the definition. A declaration that drifted from it
// would fail to link rather than misbehave.
void map_to_positions(std::vector<Label>& labels, Clusters& members,
                      const std::vector<std::size_t>& positions, std::size_t num_positions);
}  // namespace vallis::chem::cluster::detail
%}

%rename(_at_positions) vallis_cluster_at_positions;
%inline %{
/** Return a sphere-exclusion result with its labels, members and centers at the caller's positions. */
vallis::chem::cluster::SphereExclusionResult vallis_cluster_at_positions(
    const vallis::chem::cluster::SphereExclusionResult& result,
    const std::vector<std::size_t>& positions, std::size_t num_positions) {
    std::vector<vallis::chem::cluster::Label> labels = result.Labels();
    vallis::chem::cluster::Clusters members = result.Members();
    vallis::chem::cluster::detail::map_to_positions(labels, members, positions, num_positions);
    std::vector<std::size_t> centers;
    centers.reserve(result.Centers().size());
    for (const std::size_t center : result.Centers()) {
        centers.push_back(positions.at(center));
    }
    return vallis::chem::cluster::SphereExclusionResult(std::move(labels), std::move(members),
                                                        std::move(centers));
}

/** Return a Jarvis-Patrick result with its labels and members at the caller's positions. */
vallis::chem::cluster::JarvisPatrickResult vallis_cluster_at_positions(
    const vallis::chem::cluster::JarvisPatrickResult& result,
    const std::vector<std::size_t>& positions, std::size_t num_positions) {
    std::vector<vallis::chem::cluster::Label> labels = result.Labels();
    vallis::chem::cluster::Clusters members = result.Members();
    vallis::chem::cluster::detail::map_to_positions(labels, members, positions, num_positions);
    return vallis::chem::cluster::JarvisPatrickResult(std::move(labels), std::move(members),
                                                      result.K(), result.KMin());
}

/** Return a Leiden result with its labels and members at the caller's positions. */
vallis::chem::cluster::LeidenResult vallis_cluster_at_positions(
    const vallis::chem::cluster::LeidenResult& result,
    const std::vector<std::size_t>& positions, std::size_t num_positions) {
    std::vector<vallis::chem::cluster::Label> labels = result.Labels();
    vallis::chem::cluster::Clusters members = result.Members();
    vallis::chem::cluster::detail::map_to_positions(labels, members, positions, num_positions);
    return vallis::chem::cluster::LeidenResult(std::move(labels), std::move(members),
                                               result.Quality(), result.Iterations(),
                                               result.Objective(), result.Resolution(),
                                               result.K());
}
%}
