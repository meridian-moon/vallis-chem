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
#include "vallis/chem/cluster/dbscan.h"
#include "vallis/chem/cluster/jarvis_patrick.h"
#include "vallis/chem/cluster/knn_graph.h"
#include "vallis/chem/cluster/leiden.h"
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
}  // namespace
%}

VALLIS_VALUE_VECTOR(int, "int", vallis_cluster_label_from(item, value), PyLong_FromLong(value))
VALLIS_VALUE_VECTOR(std::size_t, "int", vallis_cluster_index_from(item, value), PyLong_FromSize_t(value))
VALLIS_VALUE_VECTOR(double, "float", vallis_double_from(item, value), PyFloat_FromDouble(value))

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

%include "vallis/chem/cluster/types.h"
%include "vallis/chem/cluster/butina.h"
%include "vallis/chem/cluster/dbscan.h"
%include "vallis/chem/cluster/sphere_exclusion.h"
%include "vallis/chem/cluster/knn_graph.h"
%include "vallis/chem/cluster/jarvis_patrick.h"
%include "vallis/chem/cluster/leiden.h"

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
