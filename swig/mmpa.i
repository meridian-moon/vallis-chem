// swig/mmpa.i
// SWIG interface file for the vallis.chem.mmpa Python bindings
//
// The docstring is the reading rule for everything -doxygen copies out of the
// headers: a :raises: line names the C++ type the header declares, and the
// Python exception of the same name is the class this module creates for it.
%module(package="vallis.chem", docstring="Low-level matched molecular pair bindings, generated from the C++ headers. The :raises: lines in these docstrings are copied from those headers and name C++ exception types, such as RingPerceptionError or InvalidQueryError; each reaches Python as the vallis.chem.mmpa exception class of the same name. std::invalid_argument reaches Python as ValueError, std::out_of_range as KeyError, and any other C++ exception as RuntimeError.", "threads"=1) _mmpa

// ============================================================================
// GIL release configuration (must precede every wrapper-generating directive)
// ============================================================================
// Release the GIL only around the long, Python-free C++ calls; keep the many
// tiny getters GIL-held. In SWIG 4.4 the executable feature is `nothreadallow`
// (%threadallow == %feature("nothreadallow","0")). This global default turns
// release off for every wrapper; the opt-ins are listed before the %includes.
%feature("nothreadallow", "1");

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper.
%{
#include "vallis/chem/mmpa.h"
#include "vallis/chem/mmpa/duckdb_store.h"
#include <oechem.h>

#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

/* Python exception objects, created on the first %init. Module-level statics:
   the interpreter owns the references for the life of the process.

   Sharing one set of classes across every interpreter makes this module unsafe
   under subinterpreters, as in grid.i and desalt.i. */
static PyObject* g_mmpa_error = NULL;
static PyObject* g_invalid_molecule_error = NULL;
static PyObject* g_duplicate_id_error = NULL;
static PyObject* g_missing_property_error = NULL;
static PyObject* g_fragmentation_error = NULL;
static PyObject* g_ring_perception_error = NULL;
static PyObject* g_environment_fingerprint_error = NULL;
static PyObject* g_invalid_query_error = NULL;
static PyObject* g_analysis_state_error = NULL;
static PyObject* g_storage_error = NULL;

/* Create one exception class, or reuse the cached one, then bind it on the
   module being executed. Returns 0 on success, or -1 with a Python error
   already set.

   SWIG emits %init into a Py_mod_exec slot that can run more than once per
   process: dropping the mmpa keys from sys.modules and importing again is
   enough. Reusing the cached object keeps an `except` clause bound before the
   second import catching what %exception raises after it.

   `bases` is a class or a tuple of classes, as PyErr_NewExceptionWithDoc
   accepts. PyModule_AddObjectRef does not steal, so the module takes its own
   reference and the static keeps the one PyErr_NewExceptionWithDoc returned. */
static int vallis_mmpa_add_exception(PyObject* module, const char* qualified_name,
                                     const char* attribute_name, const char* doc,
                                     PyObject* bases, PyObject** slot) {
    if (*slot == NULL) {
        *slot = PyErr_NewExceptionWithDoc(qualified_name, doc, bases, NULL);
        if (*slot == NULL) {
            return -1;
        }
    }
    return PyModule_AddObjectRef(module, attribute_name, *slot) < 0 ? -1 : 0;
}

/* ---------------------------------------------------------------------------
   Result rows as dicts, built in one crossing

   Reading a row field by field costs a Python-to-C++ crossing per getter, which
   dominates to_dicts() at scale (oemmpa measured about ten per pair), so the
   rows of a list are built here in one call. Each builder returns a new
   reference, or NULL with a Python error set and nothing leaked. */

/* Takes `value`, a new reference or NULL; the dict keeps its own reference. */
static int vallis_mmpa_dict_set(PyObject* dict, const char* key, PyObject* value) {
    if (value == NULL) {
        return -1;
    }
    const int status = PyDict_SetItemString(dict, key, value);
    Py_DECREF(value);
    return status;
}

static PyObject* vallis_mmpa_str(const std::string& value) {
    return PyUnicode_FromStringAndSize(value.data(), static_cast<Py_ssize_t>(value.size()));
}

static PyObject* vallis_mmpa_optional_float(const std::optional<double>& value) {
    return value ? PyFloat_FromDouble(*value) : SWIG_Py_Void();
}

static PyObject* vallis_mmpa_str_list(const std::vector<std::string>& values) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(values.size()));
    if (list == NULL) {
        return NULL;
    }
    for (std::size_t i = 0; i < values.size(); ++i) {
        PyObject* item = vallis_mmpa_str(values[i]);
        if (item == NULL) {
            Py_DECREF(list);
            return NULL;
        }
        PyList_SET_ITEM(list, static_cast<Py_ssize_t>(i), item);
    }
    return list;
}

/* oemmpa's PairResult fell back to the internal ID when a pair had no
   external ID, which only a pair built outside an Analyzer can lack. */
static PyObject* vallis_mmpa_pair_id(const std::string& external_id, unsigned int internal_id) {
    return external_id.empty() ? PyLong_FromUnsignedLong(internal_id)
                               : vallis_mmpa_str(external_id);
}

/* The keys and values of oemmpa's PairResult.to_dict(). */
static PyObject* vallis_mmpa_pair_dict(const vallis::chem::mmpa::MatchedPair& pair) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    const auto& environments = pair.GetEnvironmentSmirks();
    PyObject* smirks = PyList_New(static_cast<Py_ssize_t>(environments.size()));
    if (smirks == NULL) {
        Py_DECREF(row);
        return NULL;
    }
    for (std::size_t i = 0; i < environments.size(); ++i) {
        PyObject* entry = PyDict_New();
        if (entry == NULL ||
            vallis_mmpa_dict_set(entry, "radius", PyLong_FromUnsignedLong(environments[i].radius)) < 0 ||
            vallis_mmpa_dict_set(entry, "smirks", vallis_mmpa_str(environments[i].smirks)) < 0) {
            Py_XDECREF(entry);
            Py_DECREF(smirks);
            Py_DECREF(row);
            return NULL;
        }
        PyList_SET_ITEM(smirks, static_cast<Py_ssize_t>(i), entry);
    }
    if (vallis_mmpa_dict_set(row, "source_id",
                             vallis_mmpa_pair_id(pair.GetSourceExternalId(), pair.GetSourceMoleculeId())) < 0 ||
        vallis_mmpa_dict_set(row, "target_id",
                             vallis_mmpa_pair_id(pair.GetTargetExternalId(), pair.GetTargetMoleculeId())) < 0 ||
        vallis_mmpa_dict_set(row, "constant", vallis_mmpa_str(pair.GetConstantSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "source_variable", vallis_mmpa_str(pair.GetSourceVariableSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "target_variable", vallis_mmpa_str(pair.GetTargetVariableSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(pair.GetTransformSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "cut_count", PyLong_FromUnsignedLong(pair.GetCutCount())) < 0 ||
        vallis_mmpa_dict_set(row, "heavy_atom_delta", PyLong_FromLong(pair.GetHeavyAtomDelta())) < 0 ||
        vallis_mmpa_dict_set(row, "heavy_bond_delta", PyLong_FromLong(pair.GetHeavyBondDelta())) < 0) {
        Py_DECREF(smirks);
        Py_DECREF(row);
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "environment_smirks", smirks) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's TransformResult.to_dict(). */
static PyObject* vallis_mmpa_transform_dict(const vallis::chem::mmpa::Transform& transform) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(transform.GetTransformSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "evidence_count",
                             PyLong_FromUnsignedLong(transform.GetEvidenceCount())) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's GeneratedProductResult.to_dict(): the
   known-product keys only when a lookup was made, and the prediction keys only
   when statistics are attached. */
static PyObject* vallis_mmpa_product_dict(const vallis::chem::mmpa::GeneratedProduct& product) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "smiles", vallis_mmpa_str(product.GetSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(product.GetTransformSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "evidence_count",
                             PyLong_FromUnsignedLong(product.GetEvidenceCount())) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    const auto& known = product.GetKnownProductIds();
    if (known && (vallis_mmpa_dict_set(row, "is_known_product",
                                       PyBool_FromLong(product.IsKnownProduct() ? 1 : 0)) < 0 ||
                  vallis_mmpa_dict_set(row, "known_product_ids", vallis_mmpa_str_list(*known)) < 0)) {
        Py_DECREF(row);
        return NULL;
    }
    const auto& statistics = product.GetStatistics();
    if (statistics &&
        (vallis_mmpa_dict_set(row, "property", vallis_mmpa_str(statistics->property_name)) < 0 ||
         vallis_mmpa_dict_set(row, "predicted_delta",
                              vallis_mmpa_optional_float(product.PredictedDelta())) < 0 ||
         vallis_mmpa_dict_set(row, "count", PyLong_FromUnsignedLong(statistics->count)) < 0 ||
         vallis_mmpa_dict_set(row, "std", vallis_mmpa_optional_float(statistics->std)) < 0 ||
         vallis_mmpa_dict_set(row, "p_value", vallis_mmpa_optional_float(statistics->p_value)) < 0)) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* A list of one dict per element. Py_DECREF of a list whose tail slots are
   still NULL is safe, so a failure part way releases what was built. */
template <typename T>
static PyObject* vallis_mmpa_dict_list(const std::vector<T>& items, PyObject* (*row)(const T&)) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(items.size()));
    if (list == NULL) {
        return NULL;
    }
    for (std::size_t i = 0; i < items.size(); ++i) {
        PyObject* item = row(items[i]);
        if (item == NULL) {
            Py_DECREF(list);
            return NULL;
        }
        PyList_SET_ITEM(list, static_cast<Py_ssize_t>(i), item);
    }
    return list;
}

static PyObject* matched_pair_dicts(const std::vector<vallis::chem::mmpa::MatchedPair>& pairs) {
    return vallis_mmpa_dict_list(pairs, vallis_mmpa_pair_dict);
}

static PyObject* transform_dicts(const std::vector<vallis::chem::mmpa::Transform>& transforms) {
    return vallis_mmpa_dict_list(transforms, vallis_mmpa_transform_dict);
}

static PyObject* generated_product_dicts(
    const std::vector<vallis::chem::mmpa::GeneratedProduct>& products) {
    return vallis_mmpa_dict_list(products, vallis_mmpa_product_dict);
}
%}

%init %{
    /* SWIG emits this block into SWIG_mod_exec, a Py_mod_exec slot returning
       int -- 0 for success, -1 for failure. Returning NULL here would be 0,
       i.e. a successful import with NULL exception statics. */
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.MMPAError", "MMPAError",
                                  "Base class of all matched molecular pair errors.", NULL,
                                  &g_mmpa_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.InvalidMoleculeError",
                                  "InvalidMoleculeError",
                                  "Raised when a molecule cannot be parsed or is unusable.",
                                  g_mmpa_error, &g_invalid_molecule_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.DuplicateIdError", "DuplicateIdError",
                                  "Raised when a molecule ID is added twice.", g_mmpa_error,
                                  &g_duplicate_id_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.MissingPropertyError",
                                  "MissingPropertyError",
                                  "Raised when a molecule lacks a requested property.",
                                  g_mmpa_error, &g_missing_property_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.FragmentationError", "FragmentationError",
                                  "Raised when a molecule cannot be fragmented.", g_mmpa_error,
                                  &g_fragmentation_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.RingPerceptionError",
                                  "RingPerceptionError",
                                  "Raised when ring perception fails for a structure.",
                                  g_fragmentation_error, &g_ring_perception_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.EnvironmentFingerprintError",
                                  "EnvironmentFingerprintError",
                                  "Raised when an environment fingerprint cannot be computed.",
                                  g_mmpa_error, &g_environment_fingerprint_error) < 0) {
        return -1;
    }
    {
        /* A ValueError as well, because oemmpa raised ValueError for an invalid
           SMARTS or query, and code written for it catches that. */
        PyObject* bases = PyTuple_Pack(2, g_mmpa_error, PyExc_ValueError);
        if (bases == NULL) {
            return -1;
        }
        const int status = vallis_mmpa_add_exception(
            m, "vallis.chem.mmpa.InvalidQueryError", "InvalidQueryError",
            "Raised for an invalid query, SMARTS or option value.", bases,
            &g_invalid_query_error);
        Py_DECREF(bases);
        if (status < 0) {
            return -1;
        }
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.AnalysisStateError", "AnalysisStateError",
                                  "Raised when an operation needs an analysis that has not run.",
                                  g_mmpa_error, &g_analysis_state_error) < 0) {
        return -1;
    }
    if (vallis_mmpa_add_exception(m, "vallis.chem.mmpa.StorageError", "StorageError",
                                  "Raised when the DuckDB store cannot be read or written.",
                                  g_mmpa_error, &g_storage_error) < 0) {
        return -1;
    }
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ============================================================================
// Include STL typemaps
// ============================================================================
%include "std_string.i"
%include "std_vector.i"
%include "stdint.i"
%include "exception.i"

// ============================================================================
// Exception handling
// ============================================================================
// The mmpa exceptions become the module's own classes, created in %init above.
// Subclasses come before their bases, or the base would catch them.
%exception {
    try {
        $action
    } catch (const vallis::chem::mmpa::RingPerceptionError& e) {
        PyErr_SetString(g_ring_perception_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::FragmentationError& e) {
        PyErr_SetString(g_fragmentation_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::InvalidMoleculeError& e) {
        PyErr_SetString(g_invalid_molecule_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::DuplicateIdError& e) {
        PyErr_SetString(g_duplicate_id_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::MissingPropertyError& e) {
        PyErr_SetString(g_missing_property_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::EnvironmentFingerprintError& e) {
        PyErr_SetString(g_environment_fingerprint_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::InvalidQueryError& e) {
        PyErr_SetString(g_invalid_query_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::AnalysisStateError& e) {
        PyErr_SetString(g_analysis_state_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::StorageError& e) {
        PyErr_SetString(g_storage_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::mmpa::MMPAError& e) {
        PyErr_SetString(g_mmpa_error, e.what());
        SWIG_fail;
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::out_of_range& e) {
        /* Spec decision: a lookup that finds nothing raises KeyError, as in
           oemmpa; the C++ message is the key. */
        PyErr_SetString(PyExc_KeyError, e.what());
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

%pythoncode %{
# The exception classes are created in the extension module's init function.
# SWIG's proxy module does not mirror arbitrary extension attributes, so alias
# them here; vallis/chem/mmpa/__init__.py re-exports from this module.
MMPAError = _mmpa_ext.MMPAError
InvalidMoleculeError = _mmpa_ext.InvalidMoleculeError
DuplicateIdError = _mmpa_ext.DuplicateIdError
MissingPropertyError = _mmpa_ext.MissingPropertyError
FragmentationError = _mmpa_ext.FragmentationError
RingPerceptionError = _mmpa_ext.RingPerceptionError
EnvironmentFingerprintError = _mmpa_ext.EnvironmentFingerprintError
InvalidQueryError = _mmpa_ext.InvalidQueryError
AnalysisStateError = _mmpa_ext.AnalysisStateError
StorageError = _mmpa_ext.StorageError
%}

// ============================================================================
// Version macros
// ============================================================================
// mmpa shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Python naming and value semantics
// ============================================================================
// Methods are snake_case in Python; classes keep their C++ names, and free
// functions are already lower_snake_case in C++.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// Struct members are read and written by value
// (decisions/2026-11-18-python-reads-result-fields-and-options-by-value.md):
// a member read off a temporary result stays valid after Python collects it.
%feature("naturalvar", "1");

// The same reason for methods that return a const reference to a value type:
// SWIG would hand Python a view into an owner that Python may collect first.
%define VALLIS_MMPA_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::LoadReport)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::FragmentationSettings)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::ScoringOptions)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::MoleculeRecord)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::MatchedPair)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::Transform)
// Every element type of a vector %template below, so that __getitem__, front
// and back copy too: a view into a vector dangles once Python clears, refills
// or appends to it (tests/python/mmpa/test_mmpa_list_returns.py).
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::LoadError)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::AcceptedMolecule)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::CutBond)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::Fragmentation)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::EnvironmentFingerprint)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::QueryEnvironment)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::PairEnvironmentSmirks)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::RuleEnvironmentStatistics)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::TransformProduct)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::GeneratedProduct)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::TransformStatistics)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SeriesMember)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::Series)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SubstituentRanking)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SubstituentRankingEvidence)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SeriesSimilarity)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SeriesSimilarityEvidence)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SeriesNetworkNode)
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::SeriesNetworkEdge)

// ============================================================================
// Template instantiations for container types
// ============================================================================
// The *List names are the Python classes the API map names for oemmpa's
// collections; the other vectors keep oemmpa's binding names.
%template(StringVector) std::vector<std::string>;
%template(UnsignedIntVector) std::vector<unsigned int>;
%template(UnsignedIntVectorVector) std::vector<std::vector<unsigned int>>;
%template(DoubleVector) std::vector<double>;
%template(LoadErrorVector) std::vector<vallis::chem::mmpa::LoadError>;
%template(AcceptedMoleculeVector) std::vector<vallis::chem::mmpa::AcceptedMolecule>;
%template(CutBondVector) std::vector<vallis::chem::mmpa::CutBond>;
%template(FragmentationVector) std::vector<vallis::chem::mmpa::Fragmentation>;
%template(EnvironmentFingerprintVector) std::vector<vallis::chem::mmpa::EnvironmentFingerprint>;
%template(QueryEnvironmentList) std::vector<vallis::chem::mmpa::QueryEnvironment>;
%template(PairEnvironmentSmirksVector) std::vector<vallis::chem::mmpa::PairEnvironmentSmirks>;
%template(MatchedPairList) std::vector<vallis::chem::mmpa::MatchedPair>;
%template(RuleEnvironmentStatisticsList) std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>;
%template(TransformList) std::vector<vallis::chem::mmpa::Transform>;
%template(TransformProductVector) std::vector<vallis::chem::mmpa::TransformProduct>;
%template(GeneratedProductList) std::vector<vallis::chem::mmpa::GeneratedProduct>;
%template(TransformStatisticsList) std::vector<vallis::chem::mmpa::TransformStatistics>;
// A series and a member carry their contents from construction, so neither has a
// default constructor. This is the SWIG library's opt-out for such an element
// type: it drops the two vector members that would have to default-construct
// one, the sized constructor vector(size_type) and the one-argument
// resize(size_type). The two-argument resize(size_type, const value_type&) is
// unaffected and stays wrapped.
%std_nodefconst_type(vallis::chem::mmpa::SeriesMember);
%std_nodefconst_type(vallis::chem::mmpa::Series);
%template(SeriesMemberVector) std::vector<vallis::chem::mmpa::SeriesMember>;
%template(SeriesList) std::vector<vallis::chem::mmpa::Series>;
%template(SubstituentRankingVector) std::vector<vallis::chem::mmpa::SubstituentRanking>;
%template(SubstituentRankingEvidenceVector) std::vector<vallis::chem::mmpa::SubstituentRankingEvidence>;
%template(SeriesSimilarityVector) std::vector<vallis::chem::mmpa::SeriesSimilarity>;
%template(SeriesSimilarityEvidenceVector) std::vector<vallis::chem::mmpa::SeriesSimilarityEvidence>;
%template(SeriesNetworkNodeVector) std::vector<vallis::chem::mmpa::SeriesNetworkNode>;
%template(SeriesNetworkEdgeVector) std::vector<vallis::chem::mmpa::SeriesNetworkEdge>;

// to_dicts() builds every row in one call (matched_pair_dicts and its
// siblings above). These run with the GIL held: they create Python objects.
%extend std::vector<vallis::chem::mmpa::MatchedPair> {
    /// \brief One dict per pair, with the keys of MatchedPair.to_dict().
    PyObject* ToDicts() const { return matched_pair_dicts(*$self); }
}
%extend std::vector<vallis::chem::mmpa::Transform> {
    /// \brief One dict per transform, with the keys of Transform.to_dict().
    PyObject* ToDicts() const { return transform_dicts(*$self); }
}
%extend std::vector<vallis::chem::mmpa::GeneratedProduct> {
    /// \brief One dict per product, with the keys of GeneratedProduct.to_dict().
    PyObject* ToDicts() const { return generated_product_dicts(*$self); }
}

// A function returning one of the *List element types by value hands Python the
// *List proxy, owning the moved vector, instead of SWIG's default tuple: the API
// map names the *List class as the return type, later tasks give it to_dicts and
// the Arrow stream, and moving the vector is cheaper than converting each element.
// These follow the %template lines, whose own out typemap they replace.
%define VALLIS_MMPA_RETURN_LIST(TYPE)
%typemap(out) std::vector<TYPE> {
    $result = SWIG_NewPointerObj(new std::vector<TYPE>(std::move($1)), $&1_descriptor,
                                 SWIG_POINTER_OWN);
}
%enddef
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::MatchedPair)
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::Transform)
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::GeneratedProduct)
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::TransformStatistics)
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::RuleEnvironmentStatistics)
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::Series)
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::QueryEnvironment)

// ============================================================================
// Copy-in for the GIL-released wrappers
// ============================================================================
// A wrapper that releases the GIL must not read a Python-owned aggregate in
// place: another thread may set one of its string fields or append to it while
// the C++ call runs, which frees or moves the storage the call is reading. So
// every option struct or vector such a wrapper takes by const reference reaches
// the call as a copy taken while the GIL is still held, the rule oemmpa kept by
// taking those arguments by value. tests/python/mmpa/test_mmpa_gil_release.py
// checks the generated wrappers.
//
// Two Python-owned arguments are not copied. The Analyzer DuckDBStore::
// SaveAnalyzer reads is the subject of the call, as `self` is for the other
// wrappers (oemmpa's Analyzer::SaveTo had it as `self`); the Analyzer class
// comment states the threading contract that covers it. A Desalter has no
// Python mutator, so a concurrent read cannot see it change.
//
// The option structs are small, so their copy applies wherever they are passed.
%define VALLIS_MMPA_COPY_IN(TYPE)
%typemap(in) const TYPE& (void* argp = 0, int res = 0, TYPE copy) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor(TYPE*), 0);
    if (!SWIG_IsOK(res)) {
        %argument_fail(res, "$type", $symname, $argnum);
    }
    if (!argp) {
        %argument_nullref("$type", $symname, $argnum);
    }
    copy = *%reinterpret_cast(argp, TYPE*);
    $1 = &copy;
}
%enddef
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::SmilesFileOptions)
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::GenerateOptions)
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::OpportunityOptions)
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::ExperimentalUncertainty)
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::KramerConfig)

// A vector can be large, so it is copied only for the parameters of GIL-released
// wrappers: the typemap is named by parameter, applied just before the header
// that declares them and cleared after it (transform_application.h, which does
// not release the GIL, also has a `transforms` parameter). A Python list is
// already converted into a fresh vector the wrapper owns, so only a *List or
// *Vector proxy, which SWIG would otherwise pass in place, is copied.
%define VALLIS_MMPA_COPY_IN_VECTOR(TYPE, NAME)
%typemap(in) const std::vector<TYPE>& NAME (int res = SWIG_OLDOBJ, std::vector<TYPE> copy) {
    std::vector<TYPE>* ptr = 0;
    res = swig::asptr($input, &ptr);
    if (!SWIG_IsOK(res)) {
        %argument_fail(res, "$type", $symname, $argnum);
    }
    if (!ptr) {
        %argument_nullref("$type", $symname, $argnum);
    }
    if (SWIG_IsNewObj(res)) {
        $1 = ptr;
    } else {
        copy = *ptr;
        $1 = &copy;
    }
}
%typemap(freearg) const std::vector<TYPE>& NAME {
    if (SWIG_IsNewObj(res$argnum)) {
        delete $1;
    }
}
%enddef

// ============================================================================
// std::optional
// ============================================================================
// An empty optional is None. Input converts into a local the wrapper owns, so
// a GIL-released wrapper reads no Python-owned storage (the copy-in rule
// above) and a struct field set from Python holds its own value.
%define VALLIS_MMPA_OPTIONAL_VALUE(TYPE, VALTYPE)
%typemap(in, fragment=SWIG_AsVal_frag(VALTYPE)) std::optional<TYPE> (std::optional<TYPE> temp) {
    if ($input != Py_None) {
        VALTYPE value;
        const int res = SWIG_AsVal(VALTYPE)($input, &value);
        if (!SWIG_IsOK(res)) {
            %argument_fail(res, "$type", $symname, $argnum);
        }
        temp = static_cast<TYPE>(value);
    }
    $1 = temp;
}
%typemap(in, fragment=SWIG_AsVal_frag(VALTYPE)) const std::optional<TYPE>& (std::optional<TYPE> temp) {
    if ($input != Py_None) {
        VALTYPE value;
        const int res = SWIG_AsVal(VALTYPE)($input, &value);
        if (!SWIG_IsOK(res)) {
            %argument_fail(res, "$type", $symname, $argnum);
        }
        temp = static_cast<TYPE>(value);
    }
    $1 = &temp;
}
%typemap(out, fragment=SWIG_From_frag(VALTYPE)) std::optional<TYPE> {
    const std::optional<TYPE>& value = $1;
    $result = value ? SWIG_From(VALTYPE)(static_cast<VALTYPE>(*value)) : SWIG_Py_Void();
}
%typemap(out, fragment=SWIG_From_frag(VALTYPE)) const std::optional<TYPE>& {
    $result = *$1 ? SWIG_From(VALTYPE)(static_cast<VALTYPE>(**$1)) : SWIG_Py_Void();
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER, fragment=SWIG_AsVal_frag(VALTYPE))
    std::optional<TYPE>, const std::optional<TYPE>& {
    $1 = $input == Py_None || SWIG_IsOK(SWIG_AsVal(VALTYPE)($input, NULL));
}
%enddef

// The same for a type SWIG wraps as a class: the value is copied in and out.
%define VALLIS_MMPA_OPTIONAL_WRAPPED(TYPE)
%typemap(in) std::optional<TYPE> (void* argp = 0, int res = 0, std::optional<TYPE> temp) {
    // Always assigned: SWIG may hold the argument in a SwigValueWrapper, which
    // is empty until assigned.
    if ($input != Py_None) {
        res = SWIG_ConvertPtr($input, &argp, $descriptor(TYPE*), 0);
        if (!SWIG_IsOK(res)) {
            %argument_fail(res, "TYPE", $symname, $argnum);
        }
        if (!argp) {
            %argument_nullref("TYPE", $symname, $argnum);
        }
        temp = *%reinterpret_cast(argp, TYPE*);
    }
    $1 = temp;
}
%typemap(in) const std::optional<TYPE>& (void* argp = 0, int res = 0, std::optional<TYPE> temp) {
    if ($input != Py_None) {
        res = SWIG_ConvertPtr($input, &argp, $descriptor(TYPE*), 0);
        if (!SWIG_IsOK(res)) {
            %argument_fail(res, "TYPE", $symname, $argnum);
        }
        if (!argp) {
            %argument_nullref("TYPE", $symname, $argnum);
        }
        temp = *%reinterpret_cast(argp, TYPE*);
    }
    $1 = &temp;
}
%typemap(out) std::optional<TYPE> {
    // SWIG may hold the result in a SwigValueWrapper, which converts to a reference.
    const std::optional<TYPE>& value = $1;
    $result = value ? SWIG_NewPointerObj(new TYPE(*value), $descriptor(TYPE*), SWIG_POINTER_OWN)
                    : SWIG_Py_Void();
}
%typemap(out) const std::optional<TYPE>& {
    $result = *$1 ? SWIG_NewPointerObj(new TYPE(**$1), $descriptor(TYPE*), SWIG_POINTER_OWN)
                  : SWIG_Py_Void();
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) std::optional<TYPE>, const std::optional<TYPE>& {
    void* vptr = 0;
    $1 = $input == Py_None ||
         SWIG_IsOK(SWIG_ConvertPtr($input, &vptr, $descriptor(TYPE*), SWIG_POINTER_NO_NULL));
}
%enddef

VALLIS_MMPA_OPTIONAL_VALUE(std::string, std::string)
VALLIS_MMPA_OPTIONAL_VALUE(bool, bool)
VALLIS_MMPA_OPTIONAL_VALUE(int, int)
VALLIS_MMPA_OPTIONAL_VALUE(unsigned int, unsigned int)
VALLIS_MMPA_OPTIONAL_VALUE(double, double)
VALLIS_MMPA_OPTIONAL_VALUE(vallis::chem::mmpa::Aggregation, int)
VALLIS_MMPA_OPTIONAL_WRAPPED(vallis::chem::mmpa::Objective)
VALLIS_MMPA_OPTIONAL_WRAPPED(vallis::chem::mmpa::TransformQuery)
VALLIS_MMPA_OPTIONAL_WRAPPED(vallis::chem::mmpa::TransformStatistics)

// A list of strings: None or a tuple, as a returned std::vector<std::string> is.
%typemap(in) std::optional<std::vector<std::string>> (std::optional<std::vector<std::string>> temp) {
    if ($input != Py_None) {
        std::vector<std::string>* ptr = 0;
        const int res = swig::asptr($input, &ptr);
        if (!SWIG_IsOK(res) || !ptr) {
            %argument_fail(res, "$type", $symname, $argnum);
        }
        temp = *ptr;
        if (SWIG_IsNewObj(res)) {
            delete ptr;
        }
    }
    $1 = std::move(temp);
}
%typemap(in) const std::optional<std::vector<std::string>>& (std::optional<std::vector<std::string>> temp) {
    if ($input != Py_None) {
        std::vector<std::string>* ptr = 0;
        const int res = swig::asptr($input, &ptr);
        if (!SWIG_IsOK(res) || !ptr) {
            %argument_fail(res, "$type", $symname, $argnum);
        }
        temp = *ptr;
        if (SWIG_IsNewObj(res)) {
            delete ptr;
        }
    }
    $1 = &temp;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER)
    std::optional<std::vector<std::string>>, const std::optional<std::vector<std::string>>& {
    $1 = $input == Py_None ||
         SWIG_IsOK(swig::asptr($input, (std::vector<std::string>**)0));
}
%typemap(out) std::optional<std::vector<std::string>> {
    const std::optional<std::vector<std::string>>& value = $1;
    $result = value ? swig::from(*value) : SWIG_Py_Void();
}
%typemap(out) const std::optional<std::vector<std::string>>& {
    $result = *$1 ? swig::from(**$1) : SWIG_Py_Void();
}

// Analyzer::GetInputSmiles: a dict, as oemmpa's AnalysisResult.molecule_smiles was.
%typemap(out) const std::map<std::string, std::string>& {
    $result = PyDict_New();
    if ($result == NULL) {
        SWIG_fail;
    }
    for (const auto& [key, value] : *$1) {
        PyObject* item_key = vallis_mmpa_str(key);
        PyObject* item = item_key == NULL ? NULL : vallis_mmpa_str(value);
        const int status = item == NULL ? -1 : PyDict_SetItem($result, item_key, item);
        Py_XDECREF(item_key);
        Py_XDECREF(item);
        if (status < 0) {
            Py_DECREF($result);
            SWIG_fail;
        }
    }
}

// ============================================================================
// GIL release opt-ins (must precede the %include of each declaring header)
// ============================================================================
// These are the only wrappers that release the GIL: every method that analyzes,
// loads, saves, reads the store, queries or computes statistics over a
// collection. oemmpa's eleven come first, under their new names (Analyzer::SaveTo
// became DuckDBStore::SaveAnalyzer); tests/python/mmpa/test_gil_release.py
// checks the list.
%threadallow vallis::chem::mmpa::Analyzer::Analyze;
%threadallow vallis::chem::mmpa::Analyzer::GetPairs;
%threadallow vallis::chem::mmpa::Analyzer::GetSeries;
%threadallow vallis::chem::mmpa::Analyzer::GetTransforms;
%threadallow vallis::chem::mmpa::DuckDBStore::SaveAnalyzer;
%threadallow vallis::chem::mmpa::DuckDBStore::AddMoleculesFromSmilesFile;
%threadallow vallis::chem::mmpa::DuckDBStore::AddPropertiesFromCsvFile;
%threadallow vallis::chem::mmpa::DuckDBStore::GetSeries;
// All three take their request by value so the wrapper copies it before releasing
// the GIL.
%threadallow vallis::chem::mmpa::DuckDBStore::RankNextSubstituents;
%threadallow vallis::chem::mmpa::DuckDBStore::FindSimilarSeries;
%threadallow vallis::chem::mmpa::DuckDBStore::BuildSeriesNetwork;
// The C++ that replaced oemmpa's Python loops.
%threadallow vallis::chem::mmpa::Analyzer::AddMoleculesFromSmilesFile;
%threadallow vallis::chem::mmpa::Analyzer::AddPropertiesFromCsvFile;
%threadallow vallis::chem::mmpa::Analyzer::QueryPairs;
%threadallow vallis::chem::mmpa::Analyzer::QueryTransforms;
%threadallow vallis::chem::mmpa::Analyzer::Generate;
%threadallow vallis::chem::mmpa::Analyzer::FindOpportunities;
%threadallow vallis::chem::mmpa::compute_transform_statistics;
%threadallow vallis::chem::mmpa::annotate_kramer_statistics;
%threadallow vallis::chem::mmpa::PairQuery::WithDelta;
%threadallow vallis::chem::mmpa::PairQuery::Improves;
%threadallow vallis::chem::mmpa::PairQuery::Decreases;
%threadallow vallis::chem::mmpa::PairQuery::Unchanged;
%threadallow vallis::chem::mmpa::PairQuery::WhereConstantMatches;
%threadallow vallis::chem::mmpa::PairQuery::WhereFromMatches;
%threadallow vallis::chem::mmpa::PairQuery::WhereToMatches;
%threadallow vallis::chem::mmpa::PairQuery::WhereVariablesMatch;
%threadallow vallis::chem::mmpa::TransformQuery::WithStatistics;
%threadallow vallis::chem::mmpa::TransformQuery::Improves;
%threadallow vallis::chem::mmpa::TransformQuery::Decreases;
%threadallow vallis::chem::mmpa::TransformQuery::Unchanged;
%threadallow vallis::chem::mmpa::TransformQuery::Top;

// ============================================================================
// Unwrapped API (every %ignore must precede the %include it applies to)
// ============================================================================
// Implementation helpers: shipped in the SDK headers, never a Python name.
%rename("$ignore", regextarget=1, fullname=1) "^vallis::chem::mmpa::detail::";

// The exception classes are Python classes created in %init, so the C++
// classes of the same names are not wrapped: error.h is never %included.

// C++-only plumbing, as oemmpa's binding had it: unique_ptr clones, the
// fragmenter handle, an OEGraphMol reference that cannot cross into OpenEye's
// own SWIG runtime, and the rvalue overloads Python cannot tell apart from the
// copying ones.
%ignore vallis::chem::mmpa::FragmentationStrategy::Clone;
%ignore vallis::chem::mmpa::SmartsFragmentationStrategy::Clone;
%ignore vallis::chem::mmpa::BondIndexFragmentationStrategy::Clone;
%ignore vallis::chem::mmpa::MoleculeRecord::GetMol;
%ignore vallis::chem::mmpa::AnalysisMethod::GetFragmenter;
%ignore vallis::chem::mmpa::AnalysisMethod::SetFragmenter;
%ignore vallis::chem::mmpa::FragmentationMethod::GetFragmenter;
%ignore vallis::chem::mmpa::FragmentationMethod::SetFragmenter;
%ignore vallis::chem::mmpa::Transform::AddPair(MatchedPair &&);
%ignore vallis::chem::mmpa::Fragmenter::Fragmenter(Fragmenter &&);
// A member's enumeration labels are an enum class per compound with no vector
// wrapper, so the accessor would hand Python an opaque view into the member and
// the constructor would need one; Python is to read the store's spellings.
%ignore vallis::chem::mmpa::SeriesMember::GetEnumerationLabels;
%ignore vallis::chem::mmpa::SeriesMember::SeriesMember(std::string, unsigned int, std::vector<unsigned int>, std::vector<std::string>, std::vector<Fragmentation::EnumerationLabel>);

// Python reaches queries through Analyzer::QueryPairs and QueryTransforms; the
// constructors take a shared_ptr Python cannot build.
%ignore vallis::chem::mmpa::PairQuery::PairQuery;
%ignore vallis::chem::mmpa::TransformQuery::TransformQuery;

// Accessors that return a reference into their owner of a type with no Python
// conversion (std::map, std::set, a vector with no %template, the desalter
// pointer). SWIG would return an opaque view that dangles once Python collects
// the owner. The tasks that give each its Python shape lift the ignore.
//
// GetDesalter's pointer is freed by ClearDesalting and ConfigureDesalting, so
// Python reads a copy through the %extend CopyDesalter below instead.
%ignore vallis::chem::mmpa::Analyzer::GetDesalter;
%ignore vallis::chem::mmpa::Analyzer::GetMolecules;
%ignore vallis::chem::mmpa::Analyzer::GetExternalIds;
%ignore vallis::chem::mmpa::Analyzer::GetProperties;
%ignore vallis::chem::mmpa::TransformProduct::GetStatistics;
%ignore vallis::chem::mmpa::TransformQuery::GetStatistics;
%ignore vallis::chem::mmpa::TransformQuery::FindStatistics;
%ignore vallis::chem::mmpa::TransformQuery::GetPropertyName;
%ignore vallis::chem::mmpa::ExperimentalUncertainty::GetScale;
%ignore vallis::chem::mmpa::Fragmentation::GetVariableAttachmentLabels;

// A std::array of std::string_view; the Python tuple of the same name is
// defined by the package (map row KRAMER_FIELDS).
%ignore vallis::chem::mmpa::KRAMER_FIELDS;

// ============================================================================
// Public headers, in dependency order
// ============================================================================
%include "vallis/chem/mmpa/database_summary.h"
%include "vallis/chem/mmpa/delta_statistics.h"
%include "vallis/chem/mmpa/environment_fingerprint.h"
%include "vallis/chem/mmpa/query_environment.h"
%include "vallis/chem/mmpa/fragmentation.h"
%include "vallis/chem/mmpa/fragmentation_strategy.h"
%include "vallis/chem/mmpa/ring_perception.h"
%include "vallis/chem/mmpa/molecule_record.h"
%include "vallis/chem/mmpa/load_report.h"
%include "vallis/chem/mmpa/input_files.h"
%include "vallis/chem/mmpa/matched_pair.h"
%include "vallis/chem/mmpa/transform.h"
%include "vallis/chem/mmpa/query_options.h"
%include "vallis/chem/mmpa/uncertainty.h"
%include "vallis/chem/mmpa/kramer.h"
VALLIS_MMPA_COPY_IN_VECTOR(vallis::chem::mmpa::Transform, transforms)
%include "vallis/chem/mmpa/statistics.h"
%clear const std::vector<vallis::chem::mmpa::Transform>& transforms;
%include "vallis/chem/mmpa/objective.h"
%include "vallis/chem/mmpa/rule_environment_statistics.h"
%include "vallis/chem/mmpa/rule_selection.h"
%include "vallis/chem/mmpa/transform_application.h"
%include "vallis/chem/mmpa/pair_query.h"
%include "vallis/chem/mmpa/transform_query.h"
%include "vallis/chem/mmpa/fragment_smiles.h"
%include "vallis/chem/mmpa/fragmenter.h"
%include "vallis/chem/mmpa/fragmentation_settings.h"
%include "vallis/chem/mmpa/variable_fragment_metrics.h"
%include "vallis/chem/mmpa/series.h"
%include "vallis/chem/mmpa/series_query.h"
%include "vallis/chem/mmpa/series_network.h"
%include "vallis/chem/mmpa/memory_index.h"
%include "vallis/chem/mmpa/pair_scoring.h"
%include "vallis/chem/mmpa/analysis_method.h"
%include "vallis/chem/mmpa/fragmentation_method.h"
%include "vallis/chem/mmpa/dmcss_method.h"
%include "vallis/chem/mmpa/oe_med_chem_method.h"
%include "vallis/chem/mmpa/wize_pair_z_method.h"
// Opportunity holds a PairQuery and a TransformQuery, so it has no default
// constructor, but SWIG cannot see that through the implicit declaration: tell
// it, and have the wrapper hold a returned Opportunity without default-
// constructing one.
%nodefaultctor vallis::chem::mmpa::Opportunity;
%feature("valuewrapper") vallis::chem::mmpa::Opportunity;
%include "vallis/chem/mmpa/opportunity.h"
%include "vallis/chem/mmpa/analysis_summary.h"
VALLIS_MMPA_COPY_IN_VECTOR(std::string, properties)
VALLIS_MMPA_COPY_IN_VECTOR(std::string, property_columns)
%include "vallis/chem/mmpa/analyzer.h"
// VALLIS_MMPA_STORE_EXPORT expands to a GCC visibility attribute, which SWIG's
// parser rejects; to SWIG it is nothing. The compiler still sees the header's.
#define __attribute__(x)
%include "vallis/chem/mmpa/duckdb_store.h"
%clear const std::vector<std::string>& properties;
%clear const std::vector<std::string>& property_columns;

// ============================================================================
// Python additions to the result classes and the Analyzer
// ============================================================================
// What oemmpa's facade added in Python. C++ members build the dicts, so a row
// costs one crossing; the rest is %pythoncode over the wrapped C++ API.

%extend vallis::chem::mmpa::MatchedPair {
    /// \brief The target's property value minus the source's, as oemmpa's
    /// PairResult.property_delta() returned it.
    ///
    /// \param property_name Property to read.
    double PropertyDelta(const std::string& property_name) const {
        return $self->GetPropertyDelta(property_name);
    }

    /// \brief The pair as a dict with the keys of oemmpa's PairResult.to_dict().
    ///
    /// ``source_id`` and ``target_id`` are the external IDs, or the internal
    /// IDs for a pair built without them.
    PyObject* ToDict() const { return vallis_mmpa_pair_dict(*$self); }

%pythoncode %{
def apply_transform(self):
    """Apply this pair's observed transform to its source molecule.

    :returns: Deduplicated canonical product SMILES.
    :raises InvalidMoleculeError: If the source molecule cannot be read.
    :raises InvalidQueryError: If the transform is malformed or unsupported.
    :raises RingPerceptionError: If a variable fragment defeats ring perception.
    """
    return apply_pair_transform(self)
%}
}

%extend vallis::chem::mmpa::Transform {
    /// \brief The transform as a dict with the keys of oemmpa's
    /// TransformResult.to_dict(): ``transform`` and ``evidence_count``.
    PyObject* ToDict() const { return vallis_mmpa_transform_dict(*$self); }
}

%extend vallis::chem::mmpa::GeneratedProduct {
    /// \brief The product as a dict with the keys of oemmpa's
    /// GeneratedProductResult.to_dict().
    ///
    /// ``is_known_product`` and ``known_product_ids`` are present only when a
    /// known-product lookup was made, and ``property``, ``predicted_delta``,
    /// ``count``, ``std`` and ``p_value`` only when statistics are attached.
    PyObject* ToDict() const { return vallis_mmpa_product_dict(*$self); }

%pythoncode %{
def get_known_product_ids(self):
    """Analysed molecules whose SMILES is this product's.

    :returns: Their external IDs in the order they were added, or ``()`` when
        no known-product lookup was made; ``to_dict()`` tells the two apart.
    """
    ids = _mmpa_ext.GeneratedProduct_get_known_product_ids(self)
    return () if ids is None else ids

def predicted_delta(self, aggregation=None):
    """The property delta predicted by the attached statistics.

    :param aggregation: ``"avg"``, ``"mean"`` or ``"median"``, an
        ``Aggregation_*`` constant, or ``None`` for the product's own.
    :returns: The delta, or ``None`` without statistics.
    :raises ValueError: If ``aggregation`` is unsupported.
    """
    return _mmpa_ext.GeneratedProduct_predicted_delta(
        self, _enum_value("aggregation", aggregation))
%}
}

%rename(_copy_desalter) vallis::chem::mmpa::Analyzer::CopyDesalter;
%newobject vallis::chem::mmpa::Analyzer::CopyDesalter;
%extend vallis::chem::mmpa::Analyzer {
    /// \brief A copy of the desalter applied to molecules added from now on,
    /// or null when desalting is cleared.
    ///
    /// A copy, because ClearDesalting and ConfigureDesalting free the
    /// analyzer's own.
    vallis::chem::desalt::Desalter* CopyDesalter() const {
        const vallis::chem::desalt::Desalter* desalter = $self->GetDesalter();
        return desalter == nullptr ? nullptr : new vallis::chem::desalt::Desalter(*desalter);
    }

%pythoncode %{
# These replace generated methods of the same names, giving them oemmpa's
# keywords and return values.
def __init__(self, method="fragmentation", series=None):
    """Create an analyzer that desalts the molecules added to it.

    :param method: ``"fragmentation"``, ``"dmcss"``, ``"oemedchem"`` or
        ``"wizepairz"``.
    :param series: Whether the analysis enumerates matched molecular series;
        ``None`` keeps the method's default. See :meth:`set_series_enumeration`.
    :raises InvalidQueryError: If ``method`` is unsupported.
    """
    _mmpa_ext.Analyzer_swiginit(self, _mmpa_ext.new_Analyzer(str(method)))
    if series is not None:
        self.set_series_enumeration(series)

def add_molecule(self, molecule, id=None):
    """Add a molecule and return its external ID.

    :param molecule: SMILES string or OpenEye molecule.
    :param id: External ID, or ``None`` to generate ``molecule_<N>``.
    :returns: The given or generated external ID.
    :raises DuplicateIdError: If ``id`` is already in use.
    :raises InvalidMoleculeError: If the molecule cannot be read or desalting
        removes every component.
    """
    return _mmpa_ext.Analyzer_add_molecule(self, molecule, "" if id is None else str(id))

def add_molecules(self, molecules):
    """Add molecules from an iterable, recording each row that fails.

    :param molecules: Rows that are each a SMILES string, a ``(molecule, id)``
        tuple or a mapping with ``smiles`` and an optional ``id``.
    :returns: A :class:`LoadReport` of this call's rows; a failed row does not
        stop the rows after it.
    """
    report = LoadReport()
    for row_number, row in enumerate(molecules, start=1):
        try:
            molecule, molecule_id = _molecule_row(row)
            accepted_id = self.add_molecule(molecule, molecule_id)
        except Exception as exc:  # noqa: BLE001 - one bad row is recorded, never aborts the load
            report.record_rejected(row_number, str(exc))
        else:
            report.record_accepted(
                accepted_id, _mmpa_ext.Analyzer_get_stripped_names(self, accepted_id))
    return report

def add_molecules_from_smiles_file(self, path, *, delimiter="whitespace", has_header=False):
    """Add the molecules of a SMILES file, recording each row that fails.

    :param path: Plain text or ``.gz`` SMILES file.
    :param delimiter: ``"whitespace"``, ``"space"``, ``"tab"``, ``"comma"`` or
        ``"to-eol"``.
    :param has_header: Skip the first row.
    :returns: A :class:`LoadReport` of the file's rows.
    :raises ValueError: If ``delimiter`` is unsupported.
    :raises FileNotFoundError: If ``path`` does not exist.
    :raises StorageError: If the file cannot be read or decompressed.
    """
    options = SmilesFileOptions(delimiter=delimiter, has_header=bool(has_header))
    path = _os.fsdecode(path)
    # Checked here because the C++ reader raises StorageError for every
    # unreadable file, and oemmpa raised FileNotFoundError for a missing one.
    if not _os.path.exists(path):
        raise FileNotFoundError(_errno.ENOENT, _os.strerror(_errno.ENOENT), path)
    return _mmpa_ext.Analyzer_add_molecules_from_smiles_file(self, path, options)

def add_molecules_from_dataframe(self, frame, smiles_column, id_column=None,
                                 property_columns=None):
    """Add molecules and numeric properties from a dataframe-like object.

    :param frame: A mapping of columns, a pandas-like frame (``iterrows()``), a
        polars-like frame (``iter_rows()`` and ``columns``) or an iterable of
        mappings. Neither pandas nor polars is imported.
    :param smiles_column: Column of SMILES.
    :param id_column: Column of external IDs, or ``None`` to generate them.
    :param property_columns: Columns of numeric properties to add.
    :returns: A :class:`LoadReport` of the rows; a row whose molecule or
        properties fail is rejected whole.
    """
    from vallis.chem.mmpa._loading import load_dataframe_rows

    return load_dataframe_rows(self, frame, smiles_column, id_column, property_columns)

def configure_fragmentation(self, **kwargs):
    """Change some fragmentation settings, all or nothing.

    Keywords are the fields of :class:`FragmentationUpdate` (``min_cuts``,
    ``max_cuts``, ``max_cut_bonds``, ``max_up_enumerations``,
    ``max_heavy_atoms``, ``max_rotatable_bonds``, ``rotatable_smarts`` and
    ``cut_smarts``), plus ``cut_rgroups`` (R-group SMILES) or
    ``cut_rgroup_file`` (an mmpdb R-group file) in place of ``cut_smarts``. An
    omitted keyword leaves its setting as it is.

    :returns: ``self``.
    :raises TypeError: For an unknown keyword, or ``None`` for any keyword
        but ``max_heavy_atoms`` and ``max_rotatable_bonds``, where it clears
        the bound.
    :raises ValueError: If a count is not a non-negative integer, or more than
        one cut source is given.
    :raises FragmentationError: If the cut counts are zero or out of order.
    :raises InvalidQueryError: For an invalid SMARTS, or a method other than
        fragmentation without series enumeration.
    """
    update = {}
    for name, value in kwargs.items():
        if value is None:
            if name not in _CLEARABLE_FRAGMENTATION_BOUNDS:
                raise TypeError(
                    f"{name}=None is not accepted; None clears only "
                    "max_heavy_atoms and max_rotatable_bonds")
            value = -1
        elif name in _FRAGMENTATION_COUNT_LIMITS:
            value = _fragmentation_count(name, value)
        update[name] = value
    sources = [name for name in ("cut_smarts", "cut_rgroups", "cut_rgroup_file") if name in update]
    if len(sources) > 1:
        raise ValueError(
            "at most one cut strategy source may be supplied: "
            "cut_smarts, cut_rgroups, cut_rgroup_file")
    if sources and sources[0] != "cut_smarts":
        from vallis.chem.mmpa._rgroup import read_rgroup_file, rgroups_to_recursive_smarts

        rgroups = update.pop("cut_rgroups", None)
        if rgroups is None:
            rgroups = read_rgroup_file(update.pop("cut_rgroup_file"))
        update["cut_smarts"] = rgroups_to_recursive_smarts(rgroups)
    if update:
        _mmpa_ext.Analyzer_configure_fragmentation(self, FragmentationUpdate(**update))
    return self

def configure_wizepairz(self, *, identity_fraction=None, max_environment_radius=None):
    """Change the wizepairz method's settings.

    :param identity_fraction: MCS identity fraction a pair needs (default 0.90).
    :param max_environment_radius: Largest environment radius, 1 to 5 (default 4).
    :returns: ``self``.
    :raises InvalidQueryError: If the method is not wizepairz or a value is out
        of range.
    """
    if identity_fraction is not None:
        _mmpa_ext.Analyzer_set_wize_pair_zidentity_fraction(self, float(identity_fraction))
    if max_environment_radius is not None:
        _mmpa_ext.Analyzer_set_wize_pair_zmax_environment_radius(
            self, int(max_environment_radius))
    return self

def set_ring_perception_policy(self, policy):
    """Choose how molecules RDKit's ring perception would refuse are treated.

    :param policy: ``"consulted"`` (the default) or ``"strict"``, in any case,
        or a ``RingPerceptionPolicy_*`` constant.
    :returns: ``self``.
    :raises ValueError: If ``policy`` is neither.
    """
    if not isinstance(policy, str) and (
            not isinstance(policy, int) or isinstance(policy, bool)
            or policy not in _RING_PERCEPTION_NAMES):
        # A bool or float equal to a constant would reach the binding, which
        # raises TypeError rather than the ValueError promised here.
        raise ValueError(f"ring perception policy must be 'consulted' or 'strict', got {policy!r}")
    _mmpa_ext.Analyzer_set_ring_perception_policy(self, _enum_value("ring_perception", policy))
    return self

def get_ring_perception_policy(self):
    """The ring perception policy in force, ``"consulted"`` or ``"strict"``."""
    return _RING_PERCEPTION_NAMES[_mmpa_ext.Analyzer_get_ring_perception_policy(self)]

def configure_desalting(self, *, enabled=True, strip_solvents=False, salt_file=None,
                        solvent_file=None, aggressive=False):
    """Configure the salt and solvent removal applied to molecules added from now on.

    :param enabled: Desalt (the default); ``False`` takes no other argument.
    :param strip_solvents: Also strip solvents. With a ``salt_file`` this needs
        a ``solvent_file``.
    :param salt_file: Salt pattern file replacing the bundled salts.
    :param solvent_file: Solvent pattern file; needs ``salt_file``.
    :param aggressive: Desalt single-component molecules too.
    :returns: ``self``.
    :raises ValueError: For a combination of arguments that is refused, or a
        pattern file that cannot be read.
    """
    if not enabled:
        if strip_solvents or salt_file is not None or solvent_file is not None or aggressive:
            raise ValueError(
                "enabled=False cannot be combined with strip_solvents/"
                "salt_file/solvent_file/aggressive")
        _mmpa_ext.Analyzer_clear_desalting(self)
        return self
    if salt_file is None:
        if solvent_file is not None:
            raise ValueError(
                "solvent_file requires salt_file: the bundled salt patterns "
                "cannot be combined with a custom solvent file")
        _mmpa_ext.Analyzer_configure_desalting(self, bool(strip_solvents), bool(aggressive))
        return self
    if strip_solvents and solvent_file is None:
        raise ValueError(
            "strip_solvents with a custom salt_file requires solvent_file: "
            "the bundled solvent patterns are unavailable in file mode")
    solvent_path = "" if solvent_file is None else _os.fsdecode(solvent_file)
    try:
        _mmpa_ext.Analyzer_configure_desalting_from_files(
            self, _os.fsdecode(salt_file), solvent_path, bool(aggressive))
    except RuntimeError as exc:
        # The desalt library's pattern-file errors; oemmpa raised ValueError.
        raise ValueError(str(exc)) from exc
    return self

def get_desalter(self):
    """A copy of the desalter applied to molecules added from now on.

    :returns: A :class:`vallis.chem.desalt.Desalter` that stays valid whatever
        the analyzer does next, or ``None`` when desalting is off.
    """
    # Registers the Desalter class the copy is returned as.
    import vallis.chem.desalt  # noqa: F401

    return self._copy_desalter()

def get_stripped_names(self, external_id):
    """Names of the salt patterns that stripped a component from a molecule.

    :param external_id: The ID :meth:`add_molecule` returned.
    :returns: A list of pattern names, empty when nothing was stripped.
    :raises KeyError: If no molecule has the ID.
    """
    return list(_mmpa_ext.Analyzer_get_stripped_names(self, str(external_id)))

def set_series_enumeration(self, enabled):
    """Choose whether the analysis enumerates matched molecular series.

    :param enabled: ``True`` or ``False``; the fragmentation method refuses
        ``False``.
    :returns: ``self``.
    :raises ValueError: If ``enabled`` is not a bool.
    """
    if not isinstance(enabled, bool):
        raise ValueError("series enumeration must be True or False")  # noqa: TRY004 - oemmpa's contract
    _mmpa_ext.Analyzer_set_series_enumeration(self, enabled)
    return self

def analyze(self, threads=None):
    """Run the analysis and return this analyzer.

    :param threads: Worker count, or ``None`` to read
        ``VALLIS_MMPA_ANALYZE_THREADS`` (else one).
    :returns: ``self``.

    The analysis releases the GIL. It changes the analyzer, so it must not run
    while another thread calls this analyzer.
    """
    if threads is None:
        _mmpa_ext.Analyzer_analyze(self)
    else:
        _mmpa_ext.Analyzer_analyze(self, int(threads))
    return self
%}
}

%pythoncode %{
import errno as _errno
import os as _os

# ---------------------------------------------------------------------------
# oemmpa's strings for the C++ enumerators
# ---------------------------------------------------------------------------
# Field name to (normalization, spelling to enumerator, oemmpa's error).
_ENUM_SPELLINGS = {
    "direction": (
        lambda value: value.strip().lower(),
        {
            **dict.fromkeys(("increase", "higher", "maximize", "maximise", "max", "up"),
                            Direction_INCREASE),
            **dict.fromkeys(("decrease", "lower", "minimize", "minimise", "min", "down"),
                            Direction_DECREASE),
        },
        "unsupported objective direction: {value}",
    ),
    "aggregation": (
        str,
        {"avg": Aggregation_AVG, "mean": Aggregation_AVG, "median": Aggregation_MEDIAN},
        "unsupported aggregation: {value}",
    ),
    "score": (
        str.strip,
        {
            "largest-radius": RuleScore_LARGEST_RADIUS,
            "smallest-radius": RuleScore_SMALLEST_RADIUS,
            "largest-count": RuleScore_LARGEST_COUNT,
            "smallest-count": RuleScore_SMALLEST_COUNT,
            "-min-radius": RuleScore_SMALLEST_RADIUS,
        },
        "unsupported score: {value}",
    ),
    "rule_view": (
        str,
        {"mmpdb-compatible": RuleView_MMPDB_COMPATIBLE, "openeye-native": RuleView_OPENEYE_NATIVE},
        "unsupported rule_view: {value}",
    ),
    "alternative": (
        str,
        {
            "two-sided": KramerAlternative_TWO_SIDED,
            "greater": KramerAlternative_GREATER,
            "less": KramerAlternative_LESS,
        },
        "unsupported alternative: {value!r}",
    ),
    "delimiter": (
        str,
        {
            "whitespace": SmilesDelimiter_WHITESPACE,
            "space": SmilesDelimiter_SPACE,
            "tab": SmilesDelimiter_TAB,
            "comma": SmilesDelimiter_COMMA,
            "to-eol": SmilesDelimiter_TO_EOL,
        },
        "unsupported SMILES file delimiter: {value}",
    ),
    "ring_perception": (
        lambda value: value.strip().lower(),
        {"consulted": RingPerceptionPolicy_CONSULTED, "strict": RingPerceptionPolicy_VALIDATED},
        "ring perception policy must be 'consulted' or 'strict', got {value!r}",
    ),
}

_RING_PERCEPTION_NAMES = {
    RingPerceptionPolicy_CONSULTED: "consulted",
    RingPerceptionPolicy_VALIDATED: "strict",
}


def _enum_value(field, value):
    """Return the enumerator oemmpa's string ``value`` names for ``field``.

    :param field: Field or keyword name, such as ``"direction"``.
    :param value: A string, or anything else, which is returned unchanged.
    :returns: The enumerator, or ``value`` itself.
    :raises ValueError: If ``value`` is a string the field does not accept,
        with oemmpa's message.
    """
    spelling = _ENUM_SPELLINGS.get(field)
    if spelling is None or not isinstance(value, str):
        return value
    normalize, enumerators, message = spelling
    try:
        return enumerators[normalize(value)]
    except KeyError:
        raise ValueError(message.format(value=value)) from None


def _keyword_constructor(cls):
    """Give a wrapped struct oemmpa's keyword constructor.

    The constructor takes the fields positionally, in declaration order, or by
    keyword; converts oemmpa's strings for enumerator fields; and calls
    ``validate()`` when the struct has one. Shared by every option and result
    struct that replaces an oemmpa dataclass.

    :param cls: The SWIG proxy class.
    :returns: ``cls``, with ``__init__`` replaced.
    """
    name = cls.__name__
    new = getattr(_mmpa_ext, "new_" + name)
    swiginit = getattr(_mmpa_ext, name + "_swiginit")
    fields = tuple(
        key for key, value in vars(cls).items() if isinstance(value, property) and key != "thisown"
    )
    validate = getattr(cls, "validate", None)

    def __init__(self, *args, **kwargs):
        if len(args) > len(fields):
            raise TypeError(
                f"{name}() takes at most {len(fields)} positional arguments ({len(args)} given)")
        values = dict(zip(fields, args))
        for key, value in kwargs.items():
            if key not in fields:
                raise TypeError(f"{name}() got an unexpected keyword argument {key!r}")
            if key in values:
                raise TypeError(f"{name}() got multiple values for argument {key!r}")
            values[key] = value
        swiginit(self, new())
        for key, value in values.items():
            setattr(self, key, _enum_value(key, value))
        if validate is not None:
            validate(self)

    __init__.__doc__ = (
        f"Create a {name} from its fields, by position or keyword: "
        f"{', '.join(fields)}. Unset fields keep their defaults.\n\n"
        f":raises TypeError: For an unknown keyword.\n"
        f":raises ValueError: For a value the struct refuses."
    )
    cls.__init__ = __init__
    return cls


for _struct in (
    AnalysisSummary,
    FragmentationUpdate,
    GenerateOptions,
    Objective,
    OpportunityOptions,
    RuleSelection,
    SmilesFileOptions,
):
    _keyword_constructor(_struct)

# ---------------------------------------------------------------------------
# Analyzer helpers
# ---------------------------------------------------------------------------
_CLEARABLE_FRAGMENTATION_BOUNDS = frozenset(("max_heavy_atoms", "max_rotatable_bonds"))
# The largest value each count field holds: unsigned int, or int for the bounds.
_FRAGMENTATION_COUNT_LIMITS = {
    "min_cuts": 2**32 - 1,
    "max_cuts": 2**32 - 1,
    "max_cut_bonds": 2**32 - 1,
    "max_up_enumerations": 2**32 - 1,
    "max_heavy_atoms": 2**31 - 1,
    "max_rotatable_bonds": 2**31 - 1,
}


def _fragmentation_count(name, value):
    """Check a fragmentation count with oemmpa's messages.

    :raises ValueError: If ``value`` is not an integer, is negative or does not
        fit the field.
    """
    import operator

    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer")  # noqa: TRY004 - oemmpa's contract
    try:
        count = operator.index(value)
    except TypeError as exc:
        raise ValueError(f"{name} must be an integer") from exc
    if count < 0:
        raise ValueError(f"{name} must be non-negative")
    if count > _FRAGMENTATION_COUNT_LIMITS[name]:
        raise ValueError(f"{name} is too large")
    return count


def _molecule_row(row):
    """Split an ``add_molecules`` row into its molecule and ID."""
    if isinstance(row, str):
        return row, None
    get = getattr(row, "get", None)
    if callable(get):
        return row["smiles"], get("id")
    try:
        molecule = row[0]
    except (TypeError, IndexError) as exc:
        raise TypeError("molecule rows must contain a molecule") from exc
    try:
        return molecule, row[1]
    except IndexError:
        return molecule, None

# ---------------------------------------------------------------------------
# Lists
# ---------------------------------------------------------------------------
def _list_repr(self):
    return f"{type(self).__name__}({len(self)} rows)"


for _list in (
    GeneratedProductList,
    MatchedPairList,
    QueryEnvironmentList,
    RuleEnvironmentStatisticsList,
    SeriesList,
    TransformList,
    TransformStatisticsList,
):
    _list.__repr__ = _list_repr


def _to_dataframe_method(smiles_columns, smirks_columns):
    def to_dataframe(self, library="pandas", molecules=False):
        """Return the rows of ``to_dicts()`` as a pandas or polars dataframe.

        The library is imported only when this is called.

        :param library: ``"pandas"`` or ``"polars"``.
        :param molecules: Make the SMILES and SMIRKS columns OpenEye molecule
            columns (oepandas or oepolars).
        :returns: The dataframe.
        :raises ValueError: If ``library`` is unsupported.
        """
        from vallis.chem.mmpa._dataframe import dataframe_from_dicts

        return dataframe_from_dicts(
            self.to_dicts(), library=library, molecules=molecules,
            smiles_columns=smiles_columns, smirks_columns=smirks_columns)

    return to_dataframe


MatchedPairList.to_dataframe = _to_dataframe_method(
    ("constant", "source_variable", "target_variable"), ("transform",))
TransformList.to_dataframe = _to_dataframe_method((), ("transform",))
GeneratedProductList.to_dataframe = _to_dataframe_method(("smiles",), ("transform",))

# ---------------------------------------------------------------------------
# Transform application
# ---------------------------------------------------------------------------
def _product_smiles(products):
    return [product.get_smiles() for product in products]


def apply_transform_smirks(source, smirks, *, desalter=None):
    """Apply an explicit unimolecular SMIRKS transform.

    :param source: SMILES string or OpenEye molecule.
    :param smirks: Chemically explicit unimolecular transform SMIRKS.
    :param desalter: A :class:`vallis.chem.desalt.Desalter` applied to the
        source first, so it is desalted as the analysed molecules were.
    :returns: Deduplicated canonical product SMILES.
    :raises InvalidMoleculeError: If the source cannot be read.
    :raises InvalidQueryError: If the SMIRKS is invalid.
    """
    return _product_smiles(TransformApplicator.apply_smirks(source, str(smirks), desalter))


def build_variable_transform_smirks(transform):
    """Convert an observed variable transform to SMIRKS.

    :param transform: ``source_variable>>target_variable``, such as
        ``"C[*:1]>>O[*:1]"``.
    :returns: Chemically explicit unimolecular SMIRKS.
    :raises InvalidQueryError: If the transform is malformed or unsupported.
    :raises RingPerceptionError: If a variable fragment defeats ring perception.
    """
    return TransformApplicator.build_variable_transform_smirks(str(transform))


def apply_variable_transform(source, transform, *, desalter=None):
    """Apply an observed variable transform.

    :param source: SMILES string or OpenEye molecule.
    :param transform: ``source_variable>>target_variable``.
    :param desalter: A :class:`vallis.chem.desalt.Desalter` applied to the
        source first.
    :returns: Deduplicated canonical product SMILES.
    :raises InvalidMoleculeError: If the source cannot be read.
    :raises InvalidQueryError: If the transform is malformed or unsupported.
    :raises RingPerceptionError: If a variable fragment defeats ring perception.
    """
    return _product_smiles(
        TransformApplicator.apply_variable_transform(source, str(transform), desalter))


def apply_pair_transform(pair):
    """Apply the observed transform of a matched pair to its source molecule.

    :param pair: A :class:`MatchedPair`.
    :returns: Deduplicated canonical product SMILES.
    :raises InvalidMoleculeError: If the source cannot be read.
    :raises InvalidQueryError: If the transform is malformed or unsupported.
    :raises RingPerceptionError: If a variable fragment defeats ring perception.
    """
    return _product_smiles(TransformApplicator.apply_pair_transform(pair))


def _find_statistics(statistics, transform):
    if hasattr(statistics, "get"):
        return statistics.get(transform)
    return next((row for row in statistics if row.transform == transform), None)


def generate_products(source, transforms, min_evidence=1, skip_unsupported=True,
                      statistics=None, aggregation="avg", *, desalter=None):
    """Generate products from observed transforms.

    :param source: SMILES string or OpenEye molecule.
    :param transforms: A :class:`TransformList` or an iterable of
        :class:`Transform`.
    :param min_evidence: Least evidence a transform needs; ``0`` keeps all.
    :param skip_unsupported: Skip malformed or unsupported transforms, and
        those whose variable fragment defeats ring perception, rather than raise.
    :param statistics: :class:`TransformStatistics` rows, or a mapping from
        transform SMILES to a row, attached to the products of their transform.
    :param aggregation: Statistic the attached rows predict from: ``"avg"``,
        ``"mean"`` or ``"median"``.
    :param desalter: A :class:`vallis.chem.desalt.Desalter` applied to the
        source first.
    :returns: A :class:`GeneratedProductList`.
    :raises ValueError: If ``min_evidence`` is negative or ``aggregation``
        unsupported.
    :raises InvalidMoleculeError: If the source cannot be read.
    :raises InvalidQueryError: For an unsupported transform when
        ``skip_unsupported`` is false.
    :raises RingPerceptionError: For a variable fragment that defeats ring
        perception when ``skip_unsupported`` is false.
    """
    min_evidence = int(min_evidence)
    if min_evidence < 0:
        raise ValueError("min_evidence must be greater than or equal to zero")
    options = GenerationOptions()
    options.set_min_evidence(min_evidence)
    options.set_skip_unsupported_transforms(bool(skip_unsupported))
    if not isinstance(transforms, TransformList):
        transforms = list(transforms)
    products = TransformApplicator.generate_products(source, transforms, options, desalter)
    if statistics is None:
        return products
    # No C++ call attaches caller-supplied statistics, so the products are
    # rebuilt with them; only this path loops in Python.
    aggregation = _enum_value("aggregation", aggregation)
    return GeneratedProductList([
        GeneratedProduct(
            product.get_smiles(), product.get_transform_smiles(), product.get_evidence_count(),
            _find_statistics(statistics, product.get_transform_smiles()), None, aggregation)
        for product in products
    ])
%}
