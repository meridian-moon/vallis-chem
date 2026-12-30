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

#include <algorithm>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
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

/* The prediction columns oemmpa added to a generated product's or a ranked
   transform's row. Returns 0, or -1 with a Python error set. */
static int vallis_mmpa_set_prediction_columns(PyObject* row,
                                              const vallis::chem::mmpa::TransformStatistics& statistics,
                                              const std::optional<double>& predicted_delta) {
    if (vallis_mmpa_dict_set(row, "property", vallis_mmpa_str(statistics.property_name)) < 0 ||
        vallis_mmpa_dict_set(row, "predicted_delta", vallis_mmpa_optional_float(predicted_delta)) < 0 ||
        vallis_mmpa_dict_set(row, "count", PyLong_FromUnsignedLong(statistics.count)) < 0 ||
        vallis_mmpa_dict_set(row, "std", vallis_mmpa_optional_float(statistics.std)) < 0 ||
        vallis_mmpa_dict_set(row, "p_value", vallis_mmpa_optional_float(statistics.p_value)) < 0) {
        return -1;
    }
    return 0;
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
        vallis_mmpa_set_prediction_columns(row, *statistics, product.PredictedDelta()) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* oemmpa's AGGREGATE_FIELDS, the statistics columns of every statistics row,
   in its order. Returns 0, or -1 with a Python error set. */
static int vallis_mmpa_set_delta_statistics(PyObject* row,
                                            const vallis::chem::mmpa::DeltaStatistics& statistics) {
    if (vallis_mmpa_dict_set(row, "count", PyLong_FromUnsignedLong(statistics.count)) < 0 ||
        vallis_mmpa_dict_set(row, "avg", PyFloat_FromDouble(statistics.avg)) < 0 ||
        vallis_mmpa_dict_set(row, "std", vallis_mmpa_optional_float(statistics.std)) < 0 ||
        vallis_mmpa_dict_set(row, "kurtosis", vallis_mmpa_optional_float(statistics.kurtosis)) < 0 ||
        vallis_mmpa_dict_set(row, "skewness", vallis_mmpa_optional_float(statistics.skewness)) < 0 ||
        vallis_mmpa_dict_set(row, "min", PyFloat_FromDouble(statistics.min)) < 0 ||
        vallis_mmpa_dict_set(row, "q1", PyFloat_FromDouble(statistics.q1)) < 0 ||
        vallis_mmpa_dict_set(row, "median", PyFloat_FromDouble(statistics.median)) < 0 ||
        vallis_mmpa_dict_set(row, "q3", PyFloat_FromDouble(statistics.q3)) < 0 ||
        vallis_mmpa_dict_set(row, "max", PyFloat_FromDouble(statistics.max)) < 0 ||
        vallis_mmpa_dict_set(row, "paired_t", vallis_mmpa_optional_float(statistics.paired_t)) < 0 ||
        vallis_mmpa_dict_set(row, "p_value", vallis_mmpa_optional_float(statistics.p_value)) < 0) {
        return -1;
    }
    return 0;
}

/* oemmpa's KramerResult.as_dict() columns, keyed by KRAMER_FIELDS so the two
   cannot disagree on names or order (its views are of string literals, so
   data() is NUL-terminated). A null `kramer` sets every column to None, so the
   rows of one list keep one column set. Returns 0, or -1 with a Python error
   set. */
static int vallis_mmpa_set_kramer(PyObject* row, const vallis::chem::mmpa::KramerResult* kramer) {
    using vallis::chem::mmpa::KRAMER_FIELDS;
    if (kramer == nullptr) {
        for (const std::string_view field : KRAMER_FIELDS) {
            if (vallis_mmpa_dict_set(row, field.data(), SWIG_Py_Void()) < 0) {
                return -1;
            }
        }
        return 0;
    }
    PyObject* const values[] = {
        PyFloat_FromDouble(kramer->sigma_exp),
        PyFloat_FromDouble(kramer->experimental_se),
        PyFloat_FromDouble(kramer->minimum_significant_difference),
        PyBool_FromLong(kramer->significant ? 1 : 0),
        PyFloat_FromDouble(kramer->noise_p_value),
        vallis_mmpa_optional_float(kramer->sigma_true),
        PyBool_FromLong(kramer->variance_clamped ? 1 : 0),
        vallis_mmpa_optional_float(kramer->experimental_variance_fraction),
        vallis_mmpa_optional_float(kramer->mean_ci_low),
        vallis_mmpa_optional_float(kramer->mean_ci_high),
        vallis_mmpa_optional_float(kramer->q_value),
    };
    static_assert(std::size(values) == KRAMER_FIELDS.size(), "one value per KRAMER_FIELDS name");
    /* vallis_mmpa_dict_set takes each value, so after a failure the rest are
       released here. */
    int status = 0;
    for (std::size_t i = 0; i < KRAMER_FIELDS.size(); ++i) {
        if (status == 0) {
            status = vallis_mmpa_dict_set(row, KRAMER_FIELDS[i].data(), values[i]);
        } else {
            Py_XDECREF(values[i]);
        }
    }
    return status;
}

/* The Kramer columns of a statistics row: when it has a result, or as None
   when `kramer_columns` asks for them anyway. */
template <typename Row>
static int vallis_mmpa_set_row_kramer(PyObject* row, const Row& statistics, bool kramer_columns) {
    if (!statistics.kramer && !kramer_columns) {
        return 0;
    }
    return vallis_mmpa_set_kramer(row, statistics.kramer ? &*statistics.kramer : nullptr);
}

/* The keys and values of oemmpa's TransformStatisticsResult.to_dict(), then
   the Kramer columns as its uncertainty rows added them. */
static PyObject* vallis_mmpa_transform_statistics_dict(
    const vallis::chem::mmpa::TransformStatistics& statistics, bool kramer_columns) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(statistics.transform)) < 0 ||
        vallis_mmpa_dict_set(row, "property", vallis_mmpa_str(statistics.property_name)) < 0 ||
        vallis_mmpa_set_delta_statistics(row, statistics) < 0 ||
        vallis_mmpa_set_row_kramer(row, statistics, kramer_columns) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* RuleEnvironmentStatistics holds its statistics privately; its getters and
   Has methods give the same fields back. */
static vallis::chem::mmpa::DeltaStatistics vallis_mmpa_rule_environment_delta_statistics(
    const vallis::chem::mmpa::RuleEnvironmentStatistics& row) {
    vallis::chem::mmpa::DeltaStatistics statistics;
    statistics.count = row.GetCount();
    statistics.avg = row.GetAvg();
    if (row.HasStd()) {
        statistics.std = row.GetStd();
    }
    if (row.HasKurtosis()) {
        statistics.kurtosis = row.GetKurtosis();
    }
    if (row.HasSkewness()) {
        statistics.skewness = row.GetSkewness();
    }
    statistics.min = row.GetMin();
    statistics.q1 = row.GetQ1();
    statistics.median = row.GetMedian();
    statistics.q3 = row.GetQ3();
    statistics.max = row.GetMax();
    if (row.HasPairedT()) {
        statistics.paired_t = row.GetPairedT();
    }
    if (row.HasPValue()) {
        statistics.p_value = row.GetPValue();
    }
    return statistics;
}

/* The keys and values of oemmpa's RuleEnvironmentStatisticsResult.to_dict()
   (an empty environment SMIRKS is None), then the Kramer columns. */
static PyObject* vallis_mmpa_rule_environment_dict(
    const vallis::chem::mmpa::RuleEnvironmentStatistics& statistics, bool kramer_columns) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    const std::string& environment_smirks = statistics.GetEnvironmentSmirks();
    if (vallis_mmpa_dict_set(row, "rule_environment_id",
                             PyLong_FromUnsignedLongLong(statistics.GetRuleEnvironmentId())) < 0 ||
        vallis_mmpa_dict_set(row, "property", vallis_mmpa_str(statistics.GetPropertyName())) < 0 ||
        vallis_mmpa_dict_set(row, "from_smiles", vallis_mmpa_str(statistics.GetFromSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "to_smiles", vallis_mmpa_str(statistics.GetToSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(statistics.GetTransformSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "radius", PyLong_FromUnsignedLong(statistics.GetRadius())) < 0 ||
        vallis_mmpa_dict_set(row, "smarts", vallis_mmpa_str(statistics.GetSmarts())) < 0 ||
        vallis_mmpa_dict_set(row, "pseudosmiles", vallis_mmpa_str(statistics.GetPseudoSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "parent_smarts", vallis_mmpa_str(statistics.GetParentSmarts())) < 0 ||
        vallis_mmpa_set_delta_statistics(row, vallis_mmpa_rule_environment_delta_statistics(statistics)) < 0 ||
        vallis_mmpa_dict_set(row, "environment_smirks",
                             environment_smirks.empty() ? SWIG_Py_Void()
                                                        : vallis_mmpa_str(environment_smirks)) < 0 ||
        vallis_mmpa_set_row_kramer(row, statistics, kramer_columns) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's PredictionResult.to_dict(), then the
   Kramer columns when the prediction has them. */
static PyObject* vallis_mmpa_prediction_dict(const vallis::chem::mmpa::Prediction& prediction) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    const char* aggregation =
        prediction.aggregation == vallis::chem::mmpa::Aggregation::MEDIAN ? "median" : "avg";
    if (vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(prediction.transform)) < 0 ||
        vallis_mmpa_dict_set(row, "property", vallis_mmpa_str(prediction.property_name)) < 0 ||
        vallis_mmpa_dict_set(row, "aggregation", PyUnicode_FromString(aggregation)) < 0 ||
        vallis_mmpa_dict_set(row, "predicted_delta", PyFloat_FromDouble(prediction.predicted_delta)) < 0 ||
        vallis_mmpa_dict_set(row, "count", PyLong_FromUnsignedLong(prediction.count)) < 0 ||
        vallis_mmpa_dict_set(row, "std", vallis_mmpa_optional_float(prediction.std)) < 0 ||
        vallis_mmpa_dict_set(row, "p_value", vallis_mmpa_optional_float(prediction.p_value)) < 0 ||
        vallis_mmpa_set_row_kramer(row, prediction, false) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's ExperimentalUncertainty.to_dict(): one
   entry per property, sorted; df_exp and n_groups are None for a known value. */
static PyObject* vallis_mmpa_uncertainty_dict(
    const vallis::chem::mmpa::ExperimentalUncertainty& uncertainty) {
    PyObject* result = PyDict_New();
    if (result == NULL) {
        return NULL;
    }
    for (const std::string& name : uncertainty.Properties()) {
        const bool estimated = uncertainty.IsEstimated(name);
        const std::optional<unsigned int> degrees_of_freedom = uncertainty.DegreesOfFreedom(name);
        PyObject* entry = PyDict_New();
        if (entry == NULL ||
            vallis_mmpa_dict_set(entry, "sigma_exp", PyFloat_FromDouble(uncertainty.Sigma(name))) < 0 ||
            vallis_mmpa_dict_set(entry, "df_exp",
                                 degrees_of_freedom ? PyLong_FromUnsignedLong(*degrees_of_freedom)
                                                    : SWIG_Py_Void()) < 0 ||
            vallis_mmpa_dict_set(entry, "n_groups",
                                 estimated ? PyLong_FromUnsignedLong(uncertainty.NGroups(name))
                                           : SWIG_Py_Void()) < 0 ||
            vallis_mmpa_dict_set(entry, "is_estimated", PyBool_FromLong(estimated ? 1 : 0)) < 0) {
            Py_XDECREF(entry);
            Py_DECREF(result);
            return NULL;
        }
        PyObject* key = vallis_mmpa_str(name);
        const int status = key == NULL ? -1 : PyDict_SetItem(result, key, entry);
        Py_XDECREF(key);
        Py_DECREF(entry);
        if (status < 0) {
            Py_DECREF(result);
            return NULL;
        }
    }
    return result;
}

/* A list of one dict per index or element, `row` building each. Py_DECREF of
   a list whose tail slots are still NULL is safe, so a failure part way
   releases what was built. */
template <typename RowBuilder>
static PyObject* vallis_mmpa_indexed_dicts(std::size_t count, RowBuilder row) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(count));
    if (list == NULL) {
        return NULL;
    }
    for (std::size_t i = 0; i < count; ++i) {
        PyObject* item = row(i);
        if (item == NULL) {
            Py_DECREF(list);
            return NULL;
        }
        PyList_SET_ITEM(list, static_cast<Py_ssize_t>(i), item);
    }
    return list;
}

template <typename T, typename RowBuilder>
static PyObject* vallis_mmpa_dict_list(const std::vector<T>& items, RowBuilder row) {
    return vallis_mmpa_indexed_dicts(items.size(), [&](std::size_t i) { return row(items[i]); });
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

/* A statistics list's rows share one column set: when any row has Kramer
   statistics every row gets the Kramer columns, None where it has none, as
   oemmpa's uncertainty collections gave them. */
template <typename Row>
static PyObject* vallis_mmpa_statistics_dicts(const std::vector<Row>& rows,
                                              PyObject* (*row_dict)(const Row&, bool)) {
    const bool kramer_columns =
        std::any_of(rows.begin(), rows.end(), [](const Row& row) { return row.kramer.has_value(); });
    return vallis_mmpa_dict_list(
        rows, [row_dict, kramer_columns](const Row& row) { return row_dict(row, kramer_columns); });
}

/* The keys and values of oemmpa's QueryEnvironmentResult.to_dict(). */
static PyObject* vallis_mmpa_query_environment_dict(
    const vallis::chem::mmpa::QueryEnvironment& environment) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "constant_smiles", vallis_mmpa_str(environment.GetConstantSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "variable_smiles", vallis_mmpa_str(environment.GetVariableSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "cut_count", PyLong_FromUnsignedLong(environment.GetCutCount())) < 0 ||
        vallis_mmpa_dict_set(row, "radius", PyLong_FromUnsignedLong(environment.GetRadius())) < 0 ||
        vallis_mmpa_dict_set(row, "smarts", vallis_mmpa_str(environment.GetSmarts())) < 0 ||
        vallis_mmpa_dict_set(row, "pseudosmiles", vallis_mmpa_str(environment.GetPseudoSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "parent_smarts", vallis_mmpa_str(environment.GetParentSmarts())) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's QueryEnvironmentMatch.to_dict(). */
static PyObject* vallis_mmpa_query_environment_match_dict(
    const vallis::chem::mmpa::QueryEnvironmentMatch& match) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "query_environment",
                             vallis_mmpa_query_environment_dict(match.query_environment)) < 0 ||
        vallis_mmpa_dict_set(row, "statistics",
                             vallis_mmpa_rule_environment_dict(match.statistics, false)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's RuleEnvironmentPredictionResult.to_dict():
   the environments only when they are set. */
static PyObject* vallis_mmpa_rule_environment_prediction_dict(
    const vallis::chem::mmpa::RuleEnvironmentPrediction& prediction) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    const char* aggregation =
        prediction.aggregation == vallis::chem::mmpa::Aggregation::MEDIAN ? "median" : "avg";
    if (vallis_mmpa_dict_set(row, "rule_environment_id",
                             PyLong_FromUnsignedLongLong(prediction.rule_environment_id)) < 0 ||
        vallis_mmpa_dict_set(row, "transform", vallis_mmpa_str(prediction.transform)) < 0 ||
        vallis_mmpa_dict_set(row, "property", vallis_mmpa_str(prediction.property_name)) < 0 ||
        vallis_mmpa_dict_set(row, "aggregation", PyUnicode_FromString(aggregation)) < 0 ||
        vallis_mmpa_dict_set(row, "predicted_delta", PyFloat_FromDouble(prediction.predicted_delta)) < 0 ||
        vallis_mmpa_dict_set(row, "predicted_value", vallis_mmpa_optional_float(prediction.predicted_value)) < 0 ||
        vallis_mmpa_dict_set(row, "count", PyLong_FromUnsignedLong(prediction.count)) < 0 ||
        vallis_mmpa_dict_set(row, "radius", PyLong_FromUnsignedLong(prediction.radius)) < 0 ||
        vallis_mmpa_dict_set(row, "smarts", vallis_mmpa_str(prediction.smarts)) < 0 ||
        vallis_mmpa_dict_set(row, "pseudosmiles", vallis_mmpa_str(prediction.pseudosmiles)) < 0 ||
        vallis_mmpa_dict_set(row, "std", vallis_mmpa_optional_float(prediction.std)) < 0 ||
        vallis_mmpa_dict_set(row, "p_value", vallis_mmpa_optional_float(prediction.p_value)) < 0 ||
        (prediction.query_environment &&
         vallis_mmpa_dict_set(row, "query_environment",
                              vallis_mmpa_query_environment_dict(*prediction.query_environment)) < 0) ||
        (prediction.reference_environment &&
         vallis_mmpa_dict_set(row, "reference_environment",
                              vallis_mmpa_query_environment_dict(*prediction.reference_environment)) < 0)) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's DuckDBStore.summary(). */
static PyObject* vallis_mmpa_summary_dict(const vallis::chem::mmpa::DatabaseSummary& summary) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "compounds", PyLong_FromUnsignedLongLong(summary.GetNumCompounds())) < 0 ||
        vallis_mmpa_dict_set(row, "rules", PyLong_FromUnsignedLongLong(summary.GetNumRules())) < 0 ||
        vallis_mmpa_dict_set(row, "pairs", PyLong_FromUnsignedLongLong(summary.GetNumPairs())) < 0 ||
        vallis_mmpa_dict_set(row, "rule_environments",
                             PyLong_FromUnsignedLongLong(summary.GetNumRuleEnvironments())) < 0 ||
        vallis_mmpa_dict_set(row, "rule_environment_statistics",
                             PyLong_FromUnsignedLongLong(summary.GetNumRuleEnvironmentStatistics())) < 0 ||
        vallis_mmpa_dict_set(row, "series", PyLong_FromUnsignedLongLong(summary.GetNumSeries())) < 0 ||
        vallis_mmpa_dict_set(row, "series_members",
                             PyLong_FromUnsignedLongLong(summary.GetNumSeriesMembers())) < 0 ||
        vallis_mmpa_dict_set(row, "series_variant_members",
                             PyLong_FromUnsignedLongLong(summary.GetNumSeriesVariantMembers())) < 0 ||
        vallis_mmpa_dict_set(row, "series_source", vallis_mmpa_str(summary.GetSeriesSource())) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's AnalysisResult.summary(). */
static PyObject* vallis_mmpa_analysis_summary_dict(const vallis::chem::mmpa::AnalysisSummary& summary) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "method", vallis_mmpa_str(summary.method)) < 0 ||
        vallis_mmpa_dict_set(row, "molecules", PyLong_FromSize_t(summary.molecules)) < 0 ||
        vallis_mmpa_dict_set(row, "pairs", PyLong_FromSize_t(summary.pairs)) < 0 ||
        vallis_mmpa_dict_set(row, "transforms", PyLong_FromSize_t(summary.transforms)) < 0 ||
        vallis_mmpa_dict_set(row, "series", PyLong_FromSize_t(summary.series)) < 0 ||
        vallis_mmpa_dict_set(row, "properties", vallis_mmpa_str_list(summary.properties)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* oemmpa's PairQuery.to_dicts(): each pair's dict, then ``<property>_delta``
   for each property the query filtered on. */
static PyObject* vallis_mmpa_pair_query_dicts(const vallis::chem::mmpa::PairQuery& query) {
    const std::vector<std::string>& properties = query.GetDeltaProperties();
    std::vector<std::string> keys;
    keys.reserve(properties.size());
    for (const std::string& property : properties) {
        keys.push_back(property + "_delta");
    }
    return vallis_mmpa_indexed_dicts(query.Size(), [&](std::size_t index) -> PyObject* {
        const vallis::chem::mmpa::MatchedPair& pair = query.Get(index);
        PyObject* row = vallis_mmpa_pair_dict(pair);
        for (std::size_t i = 0; row != NULL && i < properties.size(); ++i) {
            if (vallis_mmpa_dict_set(row, keys[i].c_str(),
                                     PyFloat_FromDouble(pair.GetPropertyDelta(properties[i]))) < 0) {
                Py_CLEAR(row);
            }
        }
        return row;
    });
}

/* oemmpa's TransformQuery.to_dicts(): each transform's dict, with the
   prediction columns of its statistics row when the query has one. */
static PyObject* vallis_mmpa_transform_query_dicts(const vallis::chem::mmpa::TransformQuery& query) {
    const vallis::chem::mmpa::Aggregation aggregation = query.GetAggregation();
    return vallis_mmpa_indexed_dicts(query.Size(), [&](std::size_t index) -> PyObject* {
        PyObject* row = vallis_mmpa_transform_dict(query.Get(index));
        const vallis::chem::mmpa::TransformStatistics* statistics = query.FindStatistics(index);
        if (row != NULL && statistics != NULL &&
            vallis_mmpa_set_prediction_columns(row, *statistics,
                                               statistics->PredictedDelta(aggregation)) < 0) {
            Py_CLEAR(row);
        }
        return row;
    });
}

/* A copy of the first row of a transform, or null: oemmpa's statistics
   collections looked a transform up this way. */
template <typename Row, typename TransformOf>
static Row* vallis_mmpa_find_transform_row(const std::vector<Row>& rows, const std::string& transform,
                                           TransformOf transform_of) {
    const auto row = std::find_if(rows.begin(), rows.end(),
                                  [&](const Row& item) { return transform_of(item) == transform; });
    return row == rows.end() ? nullptr : new Row(*row);
}

/* oemmpa's RuleEnvironmentMatchCollection.to_transforms(): one transform per
   transform SMILES, in the order the rows first name it, holding the
   supporting pairs of its rows. The first row's pairs are taken whole, as
   oemmpa's to_transform() took them; a later row adds only the pairs its
   transform does not hold yet, compared by oemmpa's pair key. */
static std::vector<vallis::chem::mmpa::Transform> vallis_mmpa_rule_environment_transforms(
    const vallis::chem::mmpa::DuckDBStore& store,
    const std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>& rows) {
    using PairKey = std::tuple<unsigned int, unsigned int, std::string, std::string, std::string, std::string>;
    std::vector<vallis::chem::mmpa::Transform> transforms;
    std::vector<std::set<PairKey>> held;
    std::unordered_map<std::string, std::size_t> index;
    for (const vallis::chem::mmpa::RuleEnvironmentStatistics& row : rows) {
        const auto [position, first] = index.try_emplace(row.GetTransformSmiles(), transforms.size());
        if (first) {
            transforms.emplace_back(row.GetTransformSmiles());
            held.emplace_back();
        }
        vallis::chem::mmpa::Transform& transform = transforms[position->second];
        std::set<PairKey>& keys = held[position->second];
        for (vallis::chem::mmpa::MatchedPair& pair :
             store.GetPairsForRuleEnvironment(row.GetRuleEnvironmentId())) {
            const bool added = keys.emplace(pair.GetSourceMoleculeId(), pair.GetTargetMoleculeId(),
                                            pair.GetConstantSmiles(), pair.GetSourceVariableSmiles(),
                                            pair.GetTargetVariableSmiles(), pair.GetTransformSmiles())
                                   .second;
            if (first || added) {
                transform.AddPair(std::move(pair));
            }
        }
    }
    return transforms;
}

/* A transform-statistics row with a rule-environment row's statistics, for
   the products of generate_products_from_rule_environments: oemmpa read the
   same fields off either row type. */
static vallis::chem::mmpa::TransformStatistics vallis_mmpa_transform_statistics_of(
    const vallis::chem::mmpa::RuleEnvironmentStatistics& row) {
    vallis::chem::mmpa::TransformStatistics statistics;
    static_cast<vallis::chem::mmpa::DeltaStatistics&>(statistics) =
        vallis_mmpa_rule_environment_delta_statistics(row);
    statistics.transform = row.GetTransformSmiles();
    statistics.property_name = row.GetPropertyName();
    statistics.kramer = row.kramer;
    return statistics;
}

/* One of oemmpa's series rows (its SERIES_ROW_COLUMNS): compound `i` of a
   member. A member whose external ids or labels are shorter than its molecule
   ids is malformed; the guards keep the read in bounds and give oemmpa's ""
   and "none". */
static PyObject* vallis_mmpa_series_row(const vallis::chem::mmpa::Series& entry,
                                        const vallis::chem::mmpa::SeriesMember& member, std::size_t i) {
    using vallis::chem::mmpa::Fragmentation;
    const std::vector<std::string>& external_ids = member.GetExternalIds();
    const std::vector<Fragmentation::EnumerationLabel>& labels = member.GetEnumerationLabels();
    // An lvalue like external_ids[i], so the ternary below copies neither arm.
    const std::string missing_external_id;
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "series_id", PyLong_FromUnsignedLongLong(entry.GetSeriesId())) < 0 ||
        vallis_mmpa_dict_set(row, "constant", vallis_mmpa_str(entry.GetConstantSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "cut_count", PyLong_FromUnsignedLong(entry.GetCutCount())) < 0 ||
        vallis_mmpa_dict_set(row, "constant_num_heavies",
                             PyLong_FromUnsignedLong(entry.GetConstantHeavyAtomCount())) < 0 ||
        vallis_mmpa_dict_set(row, "num_members", PyLong_FromSize_t(entry.Size())) < 0 ||
        vallis_mmpa_dict_set(row, "rgroup", vallis_mmpa_str(member.GetVariableSmiles())) < 0 ||
        vallis_mmpa_dict_set(row, "rgroup_num_heavies",
                             PyLong_FromUnsignedLong(member.GetHeavyAtomCount())) < 0 ||
        vallis_mmpa_dict_set(row, "molecule_id", PyLong_FromUnsignedLong(member.GetMoleculeIds()[i])) < 0 ||
        vallis_mmpa_dict_set(row, "compound_id",
                             vallis_mmpa_str(i < external_ids.size() ? external_ids[i] : missing_external_id)) < 0 ||
        vallis_mmpa_dict_set(row, "enumeration_label",
                             PyUnicode_FromString(vallis::chem::mmpa::detail::enumeration_label_name(
                                 i < labels.size() ? labels[i] : Fragmentation::EnumerationLabel::NONE))) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* oemmpa's series_row_dicts: one row per (member, compound), the rows
   counted first so the list is allocated once. Py_DECREF of a list whose tail
   slots are still NULL is safe, so a failure part way releases what was built. */
static PyObject* vallis_mmpa_series_dicts(std::span<const vallis::chem::mmpa::Series> series) {
    std::size_t total = 0;
    for (const vallis::chem::mmpa::Series& entry : series) {
        for (const vallis::chem::mmpa::SeriesMember& member : entry.GetMembers()) {
            total += member.GetMoleculeIds().size();
        }
    }
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(total));
    if (list == NULL) {
        return NULL;
    }
    Py_ssize_t index = 0;
    for (const vallis::chem::mmpa::Series& entry : series) {
        for (const vallis::chem::mmpa::SeriesMember& member : entry.GetMembers()) {
            for (std::size_t i = 0; i < member.GetMoleculeIds().size(); ++i) {
                PyObject* row = vallis_mmpa_series_row(entry, member, i);
                if (row == NULL) {
                    Py_DECREF(list);
                    return NULL;
                }
                PyList_SET_ITEM(list, index++, row);
            }
        }
    }
    return list;
}

/* A Spearman value as oemmpa's rows gave it: None where it is undefined. */
static PyObject* vallis_mmpa_spearman(bool has_spearman, double spearman) {
    return has_spearman ? PyFloat_FromDouble(spearman) : SWIG_Py_Void();
}

/* The keys and values of oemmpa's SubstituentRankingCollection rows. */
static PyObject* vallis_mmpa_ranking_dict(const vallis::chem::mmpa::SubstituentRanking& ranking) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "rgroup", vallis_mmpa_str(ranking.variable_smiles)) < 0 ||
        vallis_mmpa_dict_set(row, "rgroup_num_heavies", PyLong_FromUnsignedLong(ranking.heavy_atom_count)) < 0 ||
        vallis_mmpa_dict_set(row, "wins", PyLong_FromUnsignedLong(ranking.wins)) < 0 ||
        vallis_mmpa_dict_set(row, "support", PyLong_FromUnsignedLong(ranking.support)) < 0 ||
        vallis_mmpa_dict_set(row, "fraction", PyFloat_FromDouble(ranking.fraction)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's RankingEvidenceCollection rows. */
static PyObject* vallis_mmpa_ranking_evidence_dict(
    const vallis::chem::mmpa::SubstituentRankingEvidence& evidence) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "series_id", PyLong_FromUnsignedLongLong(evidence.series_id)) < 0 ||
        vallis_mmpa_dict_set(row, "constant", vallis_mmpa_str(evidence.constant_smiles)) < 0 ||
        vallis_mmpa_dict_set(row, "role", vallis_mmpa_str(evidence.role)) < 0 ||
        vallis_mmpa_dict_set(row, "rgroup", vallis_mmpa_str(evidence.variable_smiles)) < 0 ||
        vallis_mmpa_dict_set(row, "value", PyFloat_FromDouble(evidence.value)) < 0 ||
        vallis_mmpa_dict_set(row, "position", PyLong_FromUnsignedLong(evidence.position)) < 0 ||
        vallis_mmpa_dict_set(row, "win", PyBool_FromLong(evidence.win)) < 0 ||
        vallis_mmpa_dict_set(row, "environment_fingerprint_id",
                             PyLong_FromUnsignedLongLong(evidence.environment_fingerprint_id)) < 0 ||
        vallis_mmpa_dict_set(row, "environment", vallis_mmpa_str(evidence.environment_smarts)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's SeriesSimilarityCollection rows. */
static PyObject* vallis_mmpa_similarity_dict(const vallis::chem::mmpa::SeriesSimilarity& match) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "series_id", PyLong_FromUnsignedLongLong(match.series_id)) < 0 ||
        vallis_mmpa_dict_set(row, "constant", vallis_mmpa_str(match.constant_smiles)) < 0 ||
        vallis_mmpa_dict_set(row, "cut_count", PyLong_FromUnsignedLong(match.cut_count)) < 0 ||
        vallis_mmpa_dict_set(row, "overlap", PyLong_FromUnsignedLong(match.overlap)) < 0 ||
        vallis_mmpa_dict_set(row, "spearman", vallis_mmpa_spearman(match.has_spearman, match.spearman)) < 0 ||
        vallis_mmpa_dict_set(row, "centred_rmsd", PyFloat_FromDouble(match.centred_rmsd)) < 0 ||
        vallis_mmpa_dict_set(row, "environment_fingerprint_id",
                             PyLong_FromUnsignedLongLong(match.environment_fingerprint_id)) < 0 ||
        vallis_mmpa_dict_set(row, "environment", vallis_mmpa_str(match.environment_smarts)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's SimilarityEvidenceCollection rows. */
static PyObject* vallis_mmpa_similarity_evidence_dict(
    const vallis::chem::mmpa::SeriesSimilarityEvidence& evidence) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "series_id", PyLong_FromUnsignedLongLong(evidence.series_id)) < 0 ||
        vallis_mmpa_dict_set(row, "rgroup", vallis_mmpa_str(evidence.variable_smiles)) < 0 ||
        vallis_mmpa_dict_set(row, "query_value", PyFloat_FromDouble(evidence.query_value)) < 0 ||
        vallis_mmpa_dict_set(row, "candidate_value", PyFloat_FromDouble(evidence.candidate_value)) < 0 ||
        vallis_mmpa_dict_set(row, "environment_fingerprint_id",
                             PyLong_FromUnsignedLongLong(evidence.environment_fingerprint_id)) < 0 ||
        vallis_mmpa_dict_set(row, "environment", vallis_mmpa_str(evidence.environment_smarts)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's SeriesNetworkNodeCollection rows. */
static PyObject* vallis_mmpa_network_node_dict(const vallis::chem::mmpa::SeriesNetworkNode& node) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "cut_count", PyLong_FromUnsignedLong(node.cut_count)) < 0 ||
        vallis_mmpa_dict_set(row, "id", PyLong_FromUnsignedLongLong(node.id)) < 0 ||
        vallis_mmpa_dict_set(row, "label", vallis_mmpa_str(node.label)) < 0 ||
        vallis_mmpa_dict_set(row, "size", PyLong_FromUnsignedLong(node.size)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* The keys and values of oemmpa's SeriesNetworkCollection (edge) rows. */
static PyObject* vallis_mmpa_network_edge_dict(const vallis::chem::mmpa::SeriesNetworkEdge& edge) {
    PyObject* row = PyDict_New();
    if (row == NULL) {
        return NULL;
    }
    if (vallis_mmpa_dict_set(row, "cut_count", PyLong_FromUnsignedLong(edge.cut_count)) < 0 ||
        vallis_mmpa_dict_set(row, "source_id", PyLong_FromUnsignedLongLong(edge.source_id)) < 0 ||
        vallis_mmpa_dict_set(row, "target_id", PyLong_FromUnsignedLongLong(edge.target_id)) < 0 ||
        vallis_mmpa_dict_set(row, "overlap", PyLong_FromUnsignedLong(edge.overlap)) < 0 ||
        vallis_mmpa_dict_set(row, "spearman", vallis_mmpa_spearman(edge.has_spearman, edge.spearman)) < 0 ||
        vallis_mmpa_dict_set(row, "centred_rmsd", PyFloat_FromDouble(edge.centred_rmsd)) < 0) {
        Py_DECREF(row);
        return NULL;
    }
    return row;
}

/* oemmpa's SubstituentRankingCollection.filter(): the candidates within every
   given bound, the metadata and evidence kept. The bounds are doubles so that
   oemmpa's int() and float() coercions compare as it compared them. */
static vallis::chem::mmpa::SubstituentRankingResult vallis_mmpa_filter_ranking(
    const vallis::chem::mmpa::SubstituentRankingResult& result, const std::optional<double>& min_support,
    const std::optional<double>& min_fraction, const std::optional<double>& max_rgroup_heavies) {
    vallis::chem::mmpa::SubstituentRankingResult filtered = result;
    std::erase_if(filtered.candidates, [&](const vallis::chem::mmpa::SubstituentRanking& candidate) {
        return (min_support && candidate.support < *min_support) ||
               (min_fraction && candidate.fraction < *min_fraction) ||
               (max_rgroup_heavies && candidate.heavy_atom_count > *max_rgroup_heavies);
    });
    return filtered;
}

/* oemmpa's SeriesSimilarityCollection.filter(): an undefined Spearman never
   passes min_spearman. */
static vallis::chem::mmpa::SeriesSimilarityResult vallis_mmpa_filter_similarity(
    const vallis::chem::mmpa::SeriesSimilarityResult& result, const std::optional<double>& min_overlap,
    const std::optional<double>& min_spearman, const std::optional<double>& max_centred_rmsd) {
    vallis::chem::mmpa::SeriesSimilarityResult filtered = result;
    std::erase_if(filtered.matches, [&](const vallis::chem::mmpa::SeriesSimilarity& match) {
        return (min_overlap && match.overlap < *min_overlap) ||
               (min_spearman && !(match.has_spearman && match.spearman >= *min_spearman)) ||
               (max_centred_rmsd && !(match.centred_rmsd <= *max_centred_rmsd));
    });
    return filtered;
}

/* oemmpa's evidence filter(): a new vector, which the caller owns, of the rows
   that `keep` accepts. Only those rows are copied, not every row then erased. */
template <typename Row, typename Keep>
static std::vector<Row>* vallis_mmpa_new_kept_rows(const std::vector<Row>& rows, Keep keep) {
    auto kept = std::make_unique<std::vector<Row>>();
    std::copy_if(rows.begin(), rows.end(), std::back_inserter(*kept), keep);
    return kept.release();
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
// SWIG_NO_EXPORT_ITERATOR_METHODS drops the begin/end/rbegin/rend, iterator
// insert/erase and __iter__ wrappers of the vectors. Each holds a C++
// iterator into the vector's buffer, which a later append or resize frees.
// Python then iterates through __getitem__, which bounds-checks every step
// and returns elements by value. It must precede the first container include.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "std_vector.i"
%include "stdint.i"
%include "exception.i"

// ============================================================================
// Version macros
// ============================================================================
// mmpa shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here. This precedes
// %import "io.i", which includes the header too: SWIG reads a file once, and
// read first under %import it would wrap nothing here.
%include "vallis/chem/io/version.h"

// ============================================================================
// io types
// ============================================================================
// The result lists export through io.ArrowStream, as the fingerprint batches
// do; Python hands it over as __arrow_c_stream__. This precedes the
// %exception below, which replaces io's for this module's wrappers.
%import "io.i"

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

# Marks a keyword the caller omitted where None means something else. Defined
# here because class bodies below use it as a default.
_UNSET = object()
%}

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
VALLIS_MMPA_RETURN_COPY(vallis::chem::mmpa::QueryEnvironmentMatch)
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

// SWIG_NO_EXPORT_ITERATOR_METHODS (above) also drops SWIG's __iter__, and the
// __getitem__ fallback then doubles the cost of iterating a list (30,476 pairs:
// 28.7 ms to 55.3 ms). __iter__ instead copies the list out in blocks:
// _elements(start, stop) converts the elements in [start, min(stop, size)) as
// __getitem__ does, into a tuple of owned copies, in one call that holds no C++
// iterator, so an append, resize or clear between blocks frees nothing the
// iteration still reads. Copying the whole list in one call made every partial
// read, such as next(iter(pairs)) or a notebook preview, as slow as a full one.
%define VALLIS_MMPA_FAST_ITER(TYPE)
%extend std::vector<TYPE> {
    PyObject* _elements(size_t start, size_t stop) const {
        const size_t end = std::min(stop, $self->size());
        const size_t begin = std::min(start, end);
        PyObject* elements = PyTuple_New(static_cast<Py_ssize_t>(end - begin));
        if (!elements) {
            return nullptr;
        }
        for (size_t index = begin; index < end; ++index) {
            PyObject* element = swig::from(static_cast<const TYPE&>((*$self)[index]));
            if (!element) {
                Py_DECREF(elements);
                return nullptr;
            }
            PyTuple_SET_ITEM(elements, static_cast<Py_ssize_t>(index - begin), element);
        }
        return elements;
    }
    %pythoncode %{
def __iter__(self):
    return _iterate_in_blocks(self)
    %}
}
%enddef

%pythoncode %{
# A short first block keeps reading the start of a long list cheap; doubling up
# to the cap keeps full iteration to a few dozen C++ calls, whatever the size.
_ITERATION_FIRST_BLOCK = 16
_ITERATION_MAX_BLOCK = 4096


def _iterate_in_blocks(items):
    """Yield the elements of an mmpa list, copied out a block at a time.

    The length is read again before each block, so iteration ends cleanly when
    the list shrinks and yields elements appended before it reaches them.
    """
    start = 0
    block = _ITERATION_FIRST_BLOCK
    while start < len(items):
        elements = items._elements(start, start + block)
        yield from elements
        start += len(elements)
        block = min(2 * block, _ITERATION_MAX_BLOCK)
%}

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
%template(QueryEnvironmentMatchList) std::vector<vallis::chem::mmpa::QueryEnvironmentMatch>;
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

// Every class above except StringVector, which is _io's: _mmpa imports it
// rather than wrapping it again.
VALLIS_MMPA_FAST_ITER(unsigned int)
VALLIS_MMPA_FAST_ITER(std::vector<unsigned int>)
VALLIS_MMPA_FAST_ITER(double)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::LoadError)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::AcceptedMolecule)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::CutBond)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::Fragmentation)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::EnvironmentFingerprint)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::QueryEnvironment)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::QueryEnvironmentMatch)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::PairEnvironmentSmirks)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::MatchedPair)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::RuleEnvironmentStatistics)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::Transform)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::TransformProduct)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::GeneratedProduct)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::TransformStatistics)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SeriesMember)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::Series)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SubstituentRanking)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SubstituentRankingEvidence)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SeriesSimilarity)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SeriesSimilarityEvidence)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SeriesNetworkNode)
VALLIS_MMPA_FAST_ITER(vallis::chem::mmpa::SeriesNetworkEdge)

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
%extend std::vector<vallis::chem::mmpa::Series> {
    /// \brief One dict per (member, compound), with oemmpa's series row keys.
    PyObject* ToDicts() const { return vallis_mmpa_series_dicts(*$self); }
}
%extend std::vector<vallis::chem::mmpa::SubstituentRanking> {
    /// \brief One dict per candidate, with the keys of SubstituentRanking.to_dict().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list(*$self, vallis_mmpa_ranking_dict); }
}
%extend std::vector<vallis::chem::mmpa::SubstituentRankingEvidence> {
    /// \brief One dict per row, with the keys of SubstituentRankingEvidence.to_dict().
    PyObject* ToDicts() const {
        return vallis_mmpa_dict_list(*$self, vallis_mmpa_ranking_evidence_dict);
    }
}
%extend std::vector<vallis::chem::mmpa::SeriesSimilarity> {
    /// \brief One dict per match, with the keys of SeriesSimilarity.to_dict().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list(*$self, vallis_mmpa_similarity_dict); }
}
%extend std::vector<vallis::chem::mmpa::SeriesSimilarityEvidence> {
    /// \brief One dict per row, with the keys of SeriesSimilarityEvidence.to_dict().
    PyObject* ToDicts() const {
        return vallis_mmpa_dict_list(*$self, vallis_mmpa_similarity_evidence_dict);
    }
}
%extend std::vector<vallis::chem::mmpa::SeriesNetworkNode> {
    /// \brief One dict per node, with the keys of SeriesNetworkNode.to_dict().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list(*$self, vallis_mmpa_network_node_dict); }
}
%extend std::vector<vallis::chem::mmpa::SeriesNetworkEdge> {
    /// \brief One dict per edge, with the keys of SeriesNetworkEdge.to_dict().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list(*$self, vallis_mmpa_network_edge_dict); }
}

// The Arrow C stream of a list's rows, whose columns are its to_dicts() keys
// (to_arrow in the row headers). Python reads it through __arrow_c_stream__;
// to_dataframe builds the frame from it.
%define VALLIS_MMPA_ARROW_LIST(ROW)
%rename(_to_arrow) std::vector<ROW>::ToArrow;
%extend std::vector<ROW> {
    /// \brief The rows as an Arrow C stream of one record batch, columns as in to_dicts().
    vallis::chem::io::ArrowStream ToArrow() const { return vallis::chem::mmpa::to_arrow(*$self); }
}
%enddef
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::MatchedPair)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::Transform)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::GeneratedProduct)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::TransformStatistics)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::RuleEnvironmentStatistics)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::Series)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::SubstituentRanking)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::SubstituentRankingEvidence)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::SeriesSimilarity)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::SeriesSimilarityEvidence)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::SeriesNetworkNode)
VALLIS_MMPA_ARROW_LIST(vallis::chem::mmpa::SeriesNetworkEdge)

// A notebook preview converts only the series it shows, one at a time.
%rename(_series_dicts) std::vector<vallis::chem::mmpa::Series>::SeriesDicts;
%extend std::vector<vallis::chem::mmpa::Series> {
    /// \brief The to_dicts() rows of series `index` alone.
    PyObject* SeriesDicts(std::size_t index) const {
        return vallis_mmpa_series_dicts(std::span(&$self->at(index), 1));
    }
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
VALLIS_MMPA_RETURN_LIST(vallis::chem::mmpa::QueryEnvironmentMatch)

// oemmpa's evidence collections filtered by series id and, for a ranking, role.
// The filtered rows stay the evidence vector, so to_dicts() and to_dataframe()
// still apply. An extension of a %template class is wrapped where the template
// is instantiated, ahead of the by-value return typemaps, so Filter returns an
// owned pointer instead. The series id arrives as a flag and a value because 0
// is a real id (a pooled profile's); the role does too, for the same reason of
// order: the optional typemaps come later.
%rename(_filter) std::vector<vallis::chem::mmpa::SubstituentRankingEvidence>::Filter;
%newobject std::vector<vallis::chem::mmpa::SubstituentRankingEvidence>::Filter;
%extend std::vector<vallis::chem::mmpa::SubstituentRankingEvidence> {
    /// \brief A copy of the rows of one series id and/or one role.
    std::vector<vallis::chem::mmpa::SubstituentRankingEvidence>* Filter(
        bool by_series, unsigned long long series_id, bool by_role, const std::string& role) const {
        return vallis_mmpa_new_kept_rows(
            *$self, [&](const vallis::chem::mmpa::SubstituentRankingEvidence& row) {
                return (!by_series || row.series_id == series_id) &&
                       (!by_role || row.role == role);
            });
    }

%pythoncode %{
def filter(self, *, series_id=None, role=None):
    """Return the rows of one series and/or one role.

    :param series_id: Keep only rows of this stored series (0 for pooled profiles).
    :param role: Keep only ``"query"`` or ``"candidate"`` rows.
    :returns: A new :class:`SubstituentRankingEvidenceVector`.
    """
    by_series, wanted = _evidence_series_id(series_id)
    if wanted is None:
        return type(self)()
    return self._filter(by_series, wanted, role is not None, "" if role is None else str(role))
%}
}

%rename(_filter) std::vector<vallis::chem::mmpa::SeriesSimilarityEvidence>::Filter;
%newobject std::vector<vallis::chem::mmpa::SeriesSimilarityEvidence>::Filter;
%extend std::vector<vallis::chem::mmpa::SeriesSimilarityEvidence> {
    /// \brief A copy of the rows of one series id.
    std::vector<vallis::chem::mmpa::SeriesSimilarityEvidence>* Filter(
        bool by_series, unsigned long long series_id) const {
        return vallis_mmpa_new_kept_rows(
            *$self, [&](const vallis::chem::mmpa::SeriesSimilarityEvidence& row) {
                return !by_series || row.series_id == series_id;
            });
    }

%pythoncode %{
def filter(self, *, series_id=None):
    """Return the rows of one series.

    :param series_id: Keep only rows of this stored series (0 for pooled profiles).
    :returns: A new :class:`SeriesSimilarityEvidenceVector`.
    """
    by_series, wanted = _evidence_series_id(series_id)
    if wanted is None:
        return type(self)()
    return self._filter(by_series, wanted)
%}
}

// A result member that the API map names as a list class reads as that class,
// a copy Python owns, rather than the tuple of SWIG's member typemap: the copy
// keeps to_dicts() and to_dataframe(), and outlives a temporary result.
%define VALLIS_MMPA_MEMBER_LIST(TYPE, NAME)
%typemap(out) const std::vector<TYPE>& NAME {
    $result = SWIG_NewPointerObj(new std::vector<TYPE>(*$1), $1_descriptor, SWIG_POINTER_OWN);
}
%enddef
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::GeneratedProduct, products)
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::SubstituentRanking, candidates)
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::SubstituentRankingEvidence, evidence)
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::SeriesSimilarity, matches)
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::SeriesSimilarityEvidence, evidence)
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::SeriesNetworkNode, nodes)
VALLIS_MMPA_MEMBER_LIST(vallis::chem::mmpa::SeriesNetworkEdge, edges)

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
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::QueryOptions)
VALLIS_MMPA_COPY_IN(vallis::chem::mmpa::RuleSelection)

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
VALLIS_MMPA_OPTIONAL_WRAPPED(vallis::chem::mmpa::KramerResult)
VALLIS_MMPA_OPTIONAL_WRAPPED(vallis::chem::mmpa::QueryEnvironment)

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

// TransformQuery::GetStatistics: a copy as a TransformStatisticsList, or None.
%typemap(out) const std::optional<std::vector<vallis::chem::mmpa::TransformStatistics>>& {
    $result = *$1 ? SWIG_NewPointerObj(
                        new std::vector<vallis::chem::mmpa::TransformStatistics>(**$1),
                        swig::type_info<std::vector<vallis::chem::mmpa::TransformStatistics>>(),
                        SWIG_POINTER_OWN)
                  : SWIG_Py_Void();
}

// ============================================================================
// ExperimentalUncertainty inputs
// ============================================================================
// The factories take oemmpa's dicts and long-table rows. Each converts into a
// local the wrapper owns in one call, rather than through a Python proxy per
// entry or row. The Python factories (ExperimentalUncertainty below) normalize
// oemmpa's argument forms into exactly these shapes.
%fragment("vallis_mmpa_uncertainty_inputs", "header", fragment=SWIG_AsVal_frag(double)) {
/* Returns 0, or -1 with a TypeError set. */
static int vallis_mmpa_as_str(PyObject* input, const char* what, std::string& out) {
    Py_ssize_t size = 0;
    const char* text = PyUnicode_Check(input) ? PyUnicode_AsUTF8AndSize(input, &size) : NULL;
    if (text == NULL) {
        if (!PyErr_Occurred()) {
            PyErr_Format(PyExc_TypeError, "%s must be a str", what);
        }
        return -1;
    }
    out.assign(text, static_cast<std::size_t>(size));
    return 0;
}

static int vallis_mmpa_as_float(PyObject* input, const char* what, double& out) {
    if (!SWIG_IsOK(SWIG_AsVal(double)(input, &out))) {
        PyErr_Format(PyExc_TypeError, "%s must be a number", what);
        return -1;
    }
    return 0;
}

/* Calls `read(key, value)` for each item of a mapping. Returns 0, or -1 with a
   Python error set. */
template <typename Read>
static int vallis_mmpa_for_each_item(PyObject* mapping, Read read) {
    PyObject* items = PyMapping_Items(mapping);
    if (items == NULL) {
        return -1;
    }
    /* The functions, not the macros: the module builds against the limited API. */
    const Py_ssize_t size = PyList_Size(items);
    int status = size < 0 ? -1 : 0;
    for (Py_ssize_t i = 0; status == 0 && i < size; ++i) {
        PyObject* item = PyList_GetItem(items, i);
        std::string key;
        if (item == NULL || vallis_mmpa_as_str(PyTuple_GetItem(item, 0), "a property name", key) < 0) {
            status = -1;
        } else {
            status = read(key, PyTuple_GetItem(item, 1));
        }
    }
    Py_DECREF(items);
    return status;
}

/* Calls `read(item)` for each item of an iterable. */
template <typename Read>
static int vallis_mmpa_for_each(PyObject* iterable, const char* what, Read read) {
    PyObject* iterator = PyObject_GetIter(iterable);
    if (iterator == NULL) {
        PyErr_Clear();
        PyErr_SetString(PyExc_TypeError, what);
        return -1;
    }
    int status = 0;
    PyObject* item = NULL;
    while (status == 0 && (item = PyIter_Next(iterator)) != NULL) {
        status = read(item);
        Py_DECREF(item);
    }
    Py_DECREF(iterator);
    return status == 0 && PyErr_Occurred() ? -1 : status;
}

/* {property: sigma}. */
static int vallis_mmpa_as_sigma_map(PyObject* input, std::map<std::string, double>& out) {
    return vallis_mmpa_for_each_item(input, [&out](const std::string& key, PyObject* value) {
        return vallis_mmpa_as_float(value, "a sigma", out[key]);
    });
}

/* {property: [[value, ...], ...]}. */
static int vallis_mmpa_as_group_map(PyObject* input,
                                    std::map<std::string, std::vector<std::vector<double>>>& out) {
    return vallis_mmpa_for_each_item(input, [&out](const std::string& key, PyObject* groups) {
        std::vector<std::vector<double>>& property_groups = out[key];
        return vallis_mmpa_for_each(groups, "replicate groups must be a sequence",
                                    [&property_groups](PyObject* group) {
            std::vector<double>& values = property_groups.emplace_back();
            return vallis_mmpa_for_each(group, "a replicate group must be a sequence",
                                        [&values](PyObject* value) {
                return vallis_mmpa_as_float(value, "a replicate value", values.emplace_back());
            });
        });
    });
}

/* [(compound_id, property, value, source or None), ...]. */
static int vallis_mmpa_as_measurements(PyObject* input,
                                       std::vector<vallis::chem::mmpa::Measurement>& out) {
    return vallis_mmpa_for_each(input, "measurements must be a sequence", [&out](PyObject* row) {
        if (!PyTuple_Check(row) || PyTuple_Size(row) != 4) {
            PyErr_SetString(PyExc_TypeError,
                            "a measurement must be a (compound_id, property, value, source) tuple");
            return -1;
        }
        vallis::chem::mmpa::Measurement& measurement = out.emplace_back();
        PyObject* source = PyTuple_GetItem(row, 3);
        if (vallis_mmpa_as_str(PyTuple_GetItem(row, 0), "a compound id", measurement.compound_id) < 0 ||
            vallis_mmpa_as_str(PyTuple_GetItem(row, 1), "a property name", measurement.property_name) < 0 ||
            vallis_mmpa_as_float(PyTuple_GetItem(row, 2), "a measured value", measurement.value) < 0) {
            return -1;
        }
        if (source != Py_None &&
            vallis_mmpa_as_str(source, "a measurement source", measurement.source.emplace()) < 0) {
            return -1;
        }
        return 0;
    });
}
}

%define VALLIS_MMPA_INPUT(TYPE, CONVERT, CHECK)
%typemap(in, fragment="vallis_mmpa_uncertainty_inputs") const TYPE& (TYPE temp) {
    if (CONVERT($input, temp) < 0) {
        SWIG_fail;
    }
    $1 = &temp;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) const TYPE& {
    $1 = CHECK;
}
%enddef
VALLIS_MMPA_INPUT(%arg(std::map<std::string, double>), vallis_mmpa_as_sigma_map,
                  PyDict_Check($input))
// Spelled with the default allocators because DoubleVector makes std::vector a
// wrapped template, whose default arguments SWIG writes out inside the map
// type; the shorter spelling would not match.
VALLIS_MMPA_INPUT(%arg(std::map<std::string, std::vector<std::vector<double, std::allocator<double>>,
                                                         std::allocator<std::vector<double, std::allocator<double>>>>>),
                  vallis_mmpa_as_group_map, PyDict_Check($input))
VALLIS_MMPA_INPUT(std::vector<vallis::chem::mmpa::Measurement>, vallis_mmpa_as_measurements,
                  PyList_Check($input))

// annotate_kramer_statistics takes its rows by value. SWIG converts a Python
// list into a new vector and would then copy it into the argument; this moves
// it instead. A *List proxy is copied once, which the GIL release needs.
%define VALLIS_MMPA_MOVE_IN_ROWS(TYPE)
%typemap(in) std::vector<TYPE> rows {
    std::vector<TYPE>* ptr = 0;
    const int res = swig::asptr($input, &ptr);
    if (!SWIG_IsOK(res) || !ptr) {
        %argument_fail((ptr ? res : SWIG_TypeError), "$type", $symname, $argnum);
    }
    if (SWIG_IsNewObj(res)) {
        $1 = std::move(*ptr);
        delete ptr;
    } else {
        $1 = *ptr;
    }
}
%enddef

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
// became DuckDBStore::SaveAnalyzer); tests/python/mmpa/test_mmpa_gil_release.py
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
// The store reads, the query-environment searches over them and the
// supporting-pair read of generate_products_from_rule_environments.
%threadallow vallis::chem::mmpa::DuckDBStore::GetPairs;
%threadallow vallis::chem::mmpa::DuckDBStore::GetPairsForRuleEnvironment;
%threadallow vallis::chem::mmpa::DuckDBStore::GetTransforms;
%threadallow vallis::chem::mmpa::DuckDBStore::GetRuleEnvironmentStatistics;
%threadallow vallis::chem::mmpa::DuckDBStore::PredictQueryPropertyDelta;
%threadallow vallis::chem::mmpa::DuckDBStore::FindQueryEnvironments;
%threadallow vallis::chem::mmpa::DuckDBStore::GetSummary;
%threadallow vallis::chem::mmpa::DuckDBStore::TransformsForRuleEnvironments;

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
// Python reads the Arrow exports through __arrow_c_stream__ and to_dataframe;
// the lists' own _to_arrow (above) wraps to_arrow.
%ignore vallis::chem::mmpa::to_arrow;
%rename(_to_arrow) vallis::chem::mmpa::PairQuery::ToArrow;
%rename(_to_arrow) vallis::chem::mmpa::TransformQuery::ToArrow;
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
// The lookup and the property the C++ to_dicts reads, which oemmpa's
// TransformQuery kept private (_find_statistics, _property_name).
%ignore vallis::chem::mmpa::TransformQuery::FindStatistics;
%ignore vallis::chem::mmpa::TransformQuery::GetPropertyName;
%ignore vallis::chem::mmpa::Fragmentation::GetVariableAttachmentLabels;

// Where the rename rule would split a name differently from oemmpa's.
%rename(n_groups) vallis::chem::mmpa::ExperimentalUncertainty::NGroups;
%rename(get_p_value) vallis::chem::mmpa::RuleEnvironmentStatistics::GetPValue;
%rename(has_p_value) vallis::chem::mmpa::RuleEnvironmentStatistics::HasPValue;

// A std::array of std::string_view. The Python tuple of the same name (map row
// KRAMER_FIELDS) is read from KramerResult.to_dict(), whose keys are this array.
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
VALLIS_MMPA_MOVE_IN_ROWS(vallis::chem::mmpa::TransformStatistics)
VALLIS_MMPA_MOVE_IN_ROWS(vallis::chem::mmpa::RuleEnvironmentStatistics)
%include "vallis/chem/mmpa/kramer.h"
%clear std::vector<vallis::chem::mmpa::TransformStatistics> rows;
%clear std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics> rows;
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
%include "vallis/chem/mmpa/opportunity.h"
%include "vallis/chem/mmpa/analysis_summary.h"
VALLIS_MMPA_COPY_IN_VECTOR(std::string, properties)
VALLIS_MMPA_COPY_IN_VECTOR(std::string, property_columns)
%include "vallis/chem/mmpa/analyzer.h"
// For the DuckDBStore %extend below, cleared after it.
VALLIS_MMPA_COPY_IN_VECTOR(vallis::chem::mmpa::RuleEnvironmentStatistics, rule_environments)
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

// ----------------------------------------------------------------------------
// Statistics, Kramer and experimental uncertainty
// ----------------------------------------------------------------------------
// Both statistics rows take oemmpa's aggregation strings as well as the
// Aggregation_* constants, as its result classes' predicted_delta did. CLASS is
// the proxy class name, which prefixes the native method SWIG generates.
%define VALLIS_MMPA_STATISTICS_PREDICTED_DELTA(CLASS)
%pythoncode %{
def predicted_delta(self, aggregation="avg"):
    """The predicted delta under an aggregation.

    :param aggregation: ``"avg"``, ``"mean"`` or ``"median"``, or an
        ``Aggregation_*`` constant.
    :returns: ``avg`` or ``median``.
    :raises ValueError: If ``aggregation`` is unsupported.
    """
    return _mmpa_ext.CLASS##_predicted_delta(
        self, _enum_value("aggregation", aggregation))
%}
%enddef

%extend vallis::chem::mmpa::TransformStatistics {
    /// \brief The row as a dict with the keys of oemmpa's
    /// TransformStatisticsResult.to_dict(), then the KRAMER_FIELDS columns
    /// when ``kramer`` is set.
    PyObject* ToDict() const { return vallis_mmpa_transform_statistics_dict(*$self, false); }

VALLIS_MMPA_STATISTICS_PREDICTED_DELTA(TransformStatistics)
}

%extend vallis::chem::mmpa::RuleEnvironmentStatistics {
    /// \brief The row as a dict with the keys of oemmpa's
    /// RuleEnvironmentStatisticsResult.to_dict(), then the KRAMER_FIELDS
    /// columns when ``kramer`` is set.
    PyObject* ToDict() const { return vallis_mmpa_rule_environment_dict(*$self, false); }

VALLIS_MMPA_STATISTICS_PREDICTED_DELTA(RuleEnvironmentStatistics)
}

%extend vallis::chem::mmpa::Prediction {
    /// \brief The prediction as a dict with the keys of oemmpa's
    /// PredictionResult.to_dict(), ``aggregation`` as ``"avg"`` or
    /// ``"median"``, then the KRAMER_FIELDS columns when ``kramer`` is set.
    PyObject* ToDict() const { return vallis_mmpa_prediction_dict(*$self); }
}

%extend vallis::chem::mmpa::KramerResult {
    /// \brief The fields as a dict in KRAMER_FIELDS order, as oemmpa's
    /// KramerResult.as_dict() gave them.
    PyObject* ToDict() const {
        PyObject* row = PyDict_New();
        if (row != NULL && vallis_mmpa_set_kramer(row, $self) < 0) {
            Py_CLEAR(row);
        }
        return row;
    }
}

%extend vallis::chem::mmpa::ExperimentalUncertainty {
    /// \brief Each covered property's ``sigma_exp``, ``df_exp``, ``n_groups``
    /// and ``is_estimated``, as oemmpa's to_dict() gave them; ``df_exp`` and
    /// ``n_groups`` are None for a known value.
    PyObject* ToDict() const { return vallis_mmpa_uncertainty_dict(*$self); }

%pythoncode %{
def properties(self):
    """The properties this uncertainty covers.

    Replaces the generated method, whose tuple would break oemmpa's set
    comparisons and operations.

    :returns: A ``set`` of property names, as oemmpa returned.
    """
    return set(_mmpa_ext.ExperimentalUncertainty_properties(self))

# These replace the generated static methods, taking oemmpa's argument forms.
@staticmethod
def from_sigma(sigma, property_name=None, *, scale=None):
    """Directly known ``sigma_exp`` values.

    :param sigma: A mapping of property name to ``sigma_exp``, or one value.
    :param property_name: The property a single value applies to.
    :param scale: Advisory scale label, such as ``"log10"``; not enforced.
    :returns: An :class:`ExperimentalUncertainty` whose values are all known.
    :raises ValueError: If ``sigma`` is a single value and ``property_name``
        is None, or a value is negative or not finite.
    """
    if not isinstance(sigma, _Mapping):
        if property_name is None:
            raise ValueError("property_name is required when sigma is a scalar")
        sigma = {property_name: sigma}
    return _mmpa_ext.ExperimentalUncertainty_from_sigma(
        {str(name): float(value) for name, value in sigma.items()}, scale)

@staticmethod
def from_replicate_groups(groups, property_name=None, *, min_groups=2, min_df=3, scale=None):
    """Estimate ``sigma_exp`` from pre-grouped replicate values.

    :param groups: A mapping of property name to replicate groups, or the
        replicate groups of one property; a group is a sequence of values.
    :param property_name: The property a bare list of groups measures.
    :param min_groups: Fewest usable groups (two or more values) a property needs.
    :param min_df: Fewest pooled degrees of freedom a property needs.
    :param scale: Advisory scale label.
    :returns: An :class:`ExperimentalUncertainty` whose values are all estimated.
    :raises ValueError: If ``groups`` is a bare list and ``property_name`` is
        None, or a property has too little replicate signal.
    """
    if not isinstance(groups, _Mapping):
        if property_name is None:
            raise ValueError("property_name is required when groups is a bare list")
        groups = {property_name: groups}
    return _mmpa_ext.ExperimentalUncertainty_from_replicate_groups(
        {str(name): value for name, value in groups.items()},
        ReplicateSettings(min_groups=min_groups, min_df=min_df, scale=scale))

@staticmethod
def from_measurements(rows, *, compound_key="compound_id", property_key="property",
                      value_key="value", source_key=None, stratify="pooled",
                      min_groups=2, min_df=3, scale=None):
    """Estimate ``sigma_exp`` from a long-format measurement table.

    Repeated measurements of one compound and property (from one source,
    under ``"within_source"``) form a replicate group.

    :param rows: Mappings, or a pandas or polars dataframe.
    :param compound_key: Column of compound identities.
    :param property_key: Column of property names.
    :param value_key: Column of measured values.
    :param source_key: Column of measurement sources.
    :param stratify: ``"pooled"`` or ``"within_source"``.
    :param min_groups: Fewest usable groups a property needs.
    :param min_df: Fewest pooled degrees of freedom a property needs.
    :param scale: Advisory scale label.
    :returns: An :class:`ExperimentalUncertainty` whose values are all estimated.
    :raises ValueError: On an unsupported ``stratify``, ``"within_source"``
        without ``source_key``, or too little replicate signal.
    """
    stratify = _enum_value("stratify", stratify)
    if stratify == ReplicateStratification_WITHIN_SOURCE and source_key is None:
        raise ValueError("stratify='within_source' requires source_key")
    if hasattr(rows, "to_dict") and not isinstance(rows, _Mapping):
        try:
            rows = rows.to_dict("records")  # pandas
        except TypeError:
            rows = rows.to_dicts()  # polars
    # One tuple per row, converted by the C++ wrapper in one call. A row
    # without a source keeps None, its own group under within_source.
    measurements = []
    for row in rows:
        source = None if source_key is None else row[source_key]
        measurements.append((
            str(row[compound_key]), str(row[property_key]), float(row[value_key]),
            None if source is None else str(source)))
    return _mmpa_ext.ExperimentalUncertainty_from_measurements(
        measurements, stratify,
        ReplicateSettings(min_groups=min_groups, min_df=min_df, scale=scale))
%}
}

// ----------------------------------------------------------------------------
// Rule environments, query environments and the store
// ----------------------------------------------------------------------------
%extend vallis::chem::mmpa::QueryEnvironment {
    /// \brief The environment as a dict with the keys of oemmpa's
    /// QueryEnvironmentResult.to_dict().
    PyObject* ToDict() const { return vallis_mmpa_query_environment_dict(*$self); }
}

%extend vallis::chem::mmpa::QueryEnvironmentMatch {
    /// \brief The match as a dict with the keys of oemmpa's
    /// QueryEnvironmentMatch.to_dict(): ``query_environment`` and ``statistics``.
    PyObject* ToDict() const { return vallis_mmpa_query_environment_match_dict(*$self); }
}

%extend vallis::chem::mmpa::RuleEnvironmentPrediction {
    /// \brief The prediction as a dict with the keys of oemmpa's
    /// RuleEnvironmentPredictionResult.to_dict(), ``aggregation`` as ``"avg"``
    /// or ``"median"``; the environments only when they are set.
    PyObject* ToDict() const { return vallis_mmpa_rule_environment_prediction_dict(*$self); }
}

%extend vallis::chem::mmpa::SeriesMember {
    /// \brief The compounds' enumeration labels as the store spells them:
    /// "none", "constant-up" or "variable-up", parallel to GetMoleculeIds().
    ///
    /// The raw label vector stays out of Python, as in oemmpa's binding.
    std::vector<std::string> GetEnumerationLabelNames() const {
        std::vector<std::string> names;
        names.reserve($self->GetEnumerationLabels().size());
        for (const auto label : $self->GetEnumerationLabels()) {
            names.emplace_back(vallis::chem::mmpa::detail::enumeration_label_name(label));
        }
        return names;
    }
}

%extend vallis::chem::mmpa::SubstituentRanking {
    /// \brief The fields as a dict with the keys of oemmpa's ranking rows.
    PyObject* ToDict() const { return vallis_mmpa_ranking_dict(*$self); }
}
%extend vallis::chem::mmpa::SubstituentRankingEvidence {
    /// \brief The fields as a dict with the keys of oemmpa's ranking evidence rows.
    PyObject* ToDict() const { return vallis_mmpa_ranking_evidence_dict(*$self); }
}
%extend vallis::chem::mmpa::SeriesSimilarity {
    /// \brief The fields as a dict with the keys of oemmpa's similarity rows.
    PyObject* ToDict() const { return vallis_mmpa_similarity_dict(*$self); }
}
%extend vallis::chem::mmpa::SeriesSimilarityEvidence {
    /// \brief The fields as a dict with the keys of oemmpa's similarity evidence rows.
    PyObject* ToDict() const { return vallis_mmpa_similarity_evidence_dict(*$self); }
}
%extend vallis::chem::mmpa::SeriesNetworkNode {
    /// \brief The fields as a dict with the keys of oemmpa's network node rows.
    PyObject* ToDict() const { return vallis_mmpa_network_node_dict(*$self); }
}
%extend vallis::chem::mmpa::SeriesNetworkEdge {
    /// \brief The fields as a dict with the keys of oemmpa's network edge rows.
    PyObject* ToDict() const { return vallis_mmpa_network_edge_dict(*$self); }
}

// The results are the rows of oemmpa's collections: to_dicts() reads the
// candidates, matches or edges in one crossing, and the bounds of filter() and
// top() take oemmpa's keywords in the %pythoncode below.
//
// oemmpa's collections were lists of their rows, so _row_sequence gives each
// result len, indexing and iteration over _size and _get. These read the member
// in place: a Python read of the member copies the whole vector
// (VALLIS_MMPA_MEMBER_LIST), which would make an indexed loop quadratic.
%define VALLIS_MMPA_RESULT_ROWS(RESULT, ROW, MEMBER)
%rename(_size) RESULT::Size;
%rename(_get) RESULT::Get;
%extend RESULT {
    /// \brief The number of rows.
    std::size_t Size() const { return $self->MEMBER.size(); }

    /// \brief Row `index`, which the caller has bounds-checked; Python receives a copy.
    const ROW& Get(std::size_t index) const { return $self->MEMBER.at(index); }
}
%enddef
VALLIS_MMPA_RESULT_ROWS(vallis::chem::mmpa::SubstituentRankingResult,
                        vallis::chem::mmpa::SubstituentRanking, candidates)
VALLIS_MMPA_RESULT_ROWS(vallis::chem::mmpa::SeriesSimilarityResult,
                        vallis::chem::mmpa::SeriesSimilarity, matches)
VALLIS_MMPA_RESULT_ROWS(vallis::chem::mmpa::SeriesNetworkResult,
                        vallis::chem::mmpa::SeriesNetworkEdge, edges)

%rename(_filter) vallis::chem::mmpa::SubstituentRankingResult::Filter;
%rename(_to_arrow) vallis::chem::mmpa::SubstituentRankingResult::ToArrow;
%extend vallis::chem::mmpa::SubstituentRankingResult {
    /// \brief One dict per candidate, as oemmpa's SubstituentRankingCollection.to_dicts().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list($self->candidates, vallis_mmpa_ranking_dict); }

    /// \brief The candidates as an Arrow C stream, columns as in to_dicts().
    vallis::chem::io::ArrowStream ToArrow() const { return vallis::chem::mmpa::to_arrow($self->candidates); }

    /// \brief A copy holding the candidates within every given bound.
    vallis::chem::mmpa::SubstituentRankingResult Filter(std::optional<double> min_support,
                                                        std::optional<double> min_fraction,
                                                        std::optional<double> max_rgroup_heavies) const {
        return vallis_mmpa_filter_ranking(*$self, min_support, min_fraction, max_rgroup_heavies);
    }

%pythoncode %{
def filter(self, *, min_support=None, min_fraction=None, max_rgroup_heavies=None):
    """Return the candidates meeting every given bound; the metadata and evidence are kept.

    :param min_support: Minimum matched series (pooled profiles, when pooled)
        the candidate appears in.
    :param min_fraction: Minimum win fraction.
    :param max_rgroup_heavies: Maximum heavy atoms of the candidate R-group.
    :returns: A new :class:`SubstituentRankingResult`.
    """
    return self._filter(
        None if min_support is None else int(min_support),
        None if min_fraction is None else float(min_fraction),
        None if max_rgroup_heavies is None else int(max_rgroup_heavies),
    )
%}
}

%rename(_filter) vallis::chem::mmpa::SeriesSimilarityResult::Filter;
%rename(_top) vallis::chem::mmpa::SeriesSimilarityResult::Top;
%rename(_to_arrow) vallis::chem::mmpa::SeriesSimilarityResult::ToArrow;
%extend vallis::chem::mmpa::SeriesSimilarityResult {
    /// \brief One dict per match, as oemmpa's SeriesSimilarityCollection.to_dicts().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list($self->matches, vallis_mmpa_similarity_dict); }

    /// \brief The matches as an Arrow C stream, columns as in to_dicts().
    vallis::chem::io::ArrowStream ToArrow() const { return vallis::chem::mmpa::to_arrow($self->matches); }

    /// \brief A copy holding the matches within every given bound.
    vallis::chem::mmpa::SeriesSimilarityResult Filter(std::optional<double> min_overlap,
                                                      std::optional<double> min_spearman,
                                                      std::optional<double> max_centred_rmsd) const {
        return vallis_mmpa_filter_similarity(*$self, min_overlap, min_spearman, max_centred_rmsd);
    }

    /// \brief A copy holding the first `count` matches.
    vallis::chem::mmpa::SeriesSimilarityResult Top(unsigned long long count) const {
        vallis::chem::mmpa::SeriesSimilarityResult kept = *$self;
        if (count < kept.matches.size()) {
            kept.matches.resize(static_cast<std::size_t>(count));
        }
        return kept;
    }

%pythoncode %{
def filter(self, *, min_overlap=None, min_spearman=None, max_centred_rmsd=None):
    """Return the matches meeting every given bound; the metadata and evidence are kept.

    An undefined Spearman never passes ``min_spearman``.

    :param min_overlap: Minimum shared valued R-groups.
    :param min_spearman: Minimum Spearman rank correlation.
    :param max_centred_rmsd: Maximum centred RMSD.
    :returns: A new :class:`SeriesSimilarityResult`.
    """
    return self._filter(
        None if min_overlap is None else int(min_overlap),
        None if min_spearman is None else float(min_spearman),
        None if max_centred_rmsd is None else float(max_centred_rmsd),
    )

def top(self, n):
    """Return the first ``n`` matches in the stored order.

    ``n == 0`` returns no match, unlike the ``top=0`` argument of
    :func:`find_similar_series`, which keeps every match.

    :param n: Number of matches to keep.
    :returns: A new :class:`SeriesSimilarityResult`.
    :raises ValueError: If ``n`` is not a non-negative integer.
    """
    # oemmpa sliced, so a count wider than the C++ argument keeps every match.
    return self._top(min(_integer("n", n, 0), _UINT64_MAX))
%}
}

%rename(_to_arrow) vallis::chem::mmpa::SeriesNetworkResult::ToArrow;
%extend vallis::chem::mmpa::SeriesNetworkResult {
    /// \brief One dict per edge, as oemmpa's SeriesNetworkCollection.to_dicts().
    PyObject* ToDicts() const { return vallis_mmpa_dict_list($self->edges, vallis_mmpa_network_edge_dict); }

    /// \brief The edges as an Arrow C stream, columns as in to_dicts().
    vallis::chem::io::ArrowStream ToArrow() const { return vallis::chem::mmpa::to_arrow($self->edges); }
}

%extend vallis::chem::mmpa::DatabaseSummary {
    /// \brief The totals as a dict with the keys of oemmpa's DuckDBStore.summary().
    PyObject* ToDict() const { return vallis_mmpa_summary_dict(*$self); }
}

%extend vallis::chem::mmpa::AnalysisSummary {
    /// \brief The counts as a dict with the keys of oemmpa's AnalysisResult.summary():
    /// ``method``, ``molecules``, ``pairs``, ``transforms``, ``series`` and
    /// ``properties`` (a list).
    PyObject* ToDict() const { return vallis_mmpa_analysis_summary_dict(*$self); }

%pythoncode %{
def __repr__(self):
    from vallis.chem.mmpa._display import text_summary

    return text_summary(type(self).__name__, self.to_dict())
%}
}

%extend vallis::chem::mmpa::FragmentationSettings {
%pythoncode %{
def to_dict(self):
    """The settings as a dict with the keys of oemmpa's DuckDBStore.fragment_options().

    :returns: ``cut_smarts`` (a list, or ``None`` for the default cut rule),
        the counts (``None`` for an unset bound), ``ring_perception`` as
        ``"consulted"`` or ``"strict"`` and ``rotatable_smarts``.
    """
    return _json.loads(fragment_options_json(self))
%}
}

%rename(_transforms_for_rule_environments) vallis::chem::mmpa::DuckDBStore::TransformsForRuleEnvironments;
%extend vallis::chem::mmpa::DuckDBStore {
    /// \brief The transforms of rule-environment rows, holding their supporting pairs.
    ///
    /// One transform per transform SMILES, in the order the rows first name
    /// it, as oemmpa's RuleEnvironmentMatchCollection.to_transforms() built
    /// them; generate_products_from_rule_environments applies them.
    ///
    /// \param rule_environments Rows of this store.
    std::vector<vallis::chem::mmpa::Transform> TransformsForRuleEnvironments(
        const std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>& rule_environments) const {
        return vallis_mmpa_rule_environment_transforms(*$self, rule_environments);
    }

%pythoncode %{
# These replace generated methods of the same names, giving them oemmpa's
# keywords and return values.
def __init__(self, path=":memory:", read_only=False):
    """Open a store, creating its schema unless it is opened read-only.

    :param path: Database file, or ``":memory:"`` (or ``None``) for an
        in-memory database.
    :param read_only: Open with DuckDB's read-only access mode, so several
        processes can read the file at once; the store must already exist.
    :raises StorageError: If the database cannot be opened.
    """
    path = ":memory:" if path is None else _os.fsdecode(path)
    _mmpa_ext.DuckDBStore_swiginit(self, _mmpa_ext.new_DuckDBStore(path, bool(read_only)))

def save_analyzer(self, analyzer, index_mode="mmpdb", query_options=None, *,
                  max_variable_heavies=_UNSET, min_variable_heavies=None,
                  max_variable_ratio=None, min_variable_ratio=None):
    """Save an analyzed :class:`Analyzer` into this store.

    :param analyzer: The analyzer.
    :param index_mode: ``"mmpdb"`` stores one orientation of each pair, as
        MMPDB's non-symmetric index does; ``"openeye-native"`` stores both.
    :param query_options: A ``QueryOptions`` that selects the saved pairs
        directly; ``index_mode`` is then ignored and the variable-fragment
        bounds may not be given.
    :param max_variable_heavies: Largest variable fragment, in heavy atoms;
        omitted keeps the default of 10, ``None`` removes the limit.
    :param min_variable_heavies: Smallest variable fragment, in heavy atoms.
    :param max_variable_ratio: Largest variable-to-molecule heavy-atom ratio.
    :param min_variable_ratio: Smallest variable-to-molecule heavy-atom ratio.
    :returns: ``self``.
    :raises ValueError: If a bound is out of range or inconsistent, is given
        with ``query_options``, or ``index_mode`` is unsupported.
    :raises StorageError: If the store refuses the save, as for a
        series-producing analysis saved into a store that holds rows.

    The save releases the GIL; use one store per thread.
    """
    has_variable_filter = max_variable_heavies is not _UNSET or any(
        value is not None
        for value in (min_variable_heavies, max_variable_ratio, min_variable_ratio))
    if query_options is not None:
        if has_variable_filter:
            raise ValueError(
                "variable-fragment filters cannot be combined with an explicit query_options")
        _mmpa_ext.DuckDBStore_save_analyzer(self, analyzer, query_options)
        return self
    index_mode = str(index_mode)
    if index_mode not in _INDEX_MODE_SYMMETRIC:
        raise ValueError(f"unsupported index_mode: {index_mode}")
    if not has_variable_filter and index_mode == "openeye-native":
        _mmpa_ext.DuckDBStore_save_analyzer(self, analyzer)
        return self
    options = QueryOptions()
    options.set_symmetric(_INDEX_MODE_SYMMETRIC[index_mode])
    _apply_variable_fragment_filters(
        options, max_variable_heavies=max_variable_heavies,
        min_variable_heavies=min_variable_heavies, max_variable_ratio=max_variable_ratio,
        min_variable_ratio=min_variable_ratio)
    _mmpa_ext.DuckDBStore_save_analyzer(self, analyzer, options)
    return self

def get_series(self, selection=None):
    """Rebuild the stored matched molecular series a selection keeps.

    Ordered by constant SMILES then cut count; members by R-group SMILES.

    :param selection: A :class:`SeriesSelection`, or ``None`` for its defaults.
    :returns: A :class:`SeriesList`; each series reads its stored id.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.

    The read releases the GIL and works from a copy of ``selection``.
    """
    return _read_series(_mmpa_ext.DuckDBStore_get_series, self, selection)

def get_fragment_options(self):
    """The fragmentation settings saved with the stored analysis.

    :returns: A ``FragmentationSettings``, whose ``to_dict()`` is oemmpa's
        dict, or ``None`` when the store records none (an MCS analysis saved
        without series, or no save yet).
    """
    record = _mmpa_ext.DuckDBStore_get_fragment_options(self)
    if not record:
        return None
    settings = FragmentationSettings()
    for name, value in _json.loads(record).items():
        setattr(settings, name, _enum_value(name, value))
    return settings

def get_rule_environment_statistics(self, property_name=None, *, uncertainty=None,
                                    config=None, **settings):
    """The stored rule-environment statistics.

    :param property_name: Property to read, or ``None`` for every property.
    :param uncertainty: An :class:`ExperimentalUncertainty`; when given, each
        row of a property it covers gets ``kramer`` set, and the others pass
        through unchanged.
    :param config: A :class:`KramerConfig` for the overlay.
    :param settings: :class:`KramerConfig` fields by keyword (``confidence``,
        ``alternative``, ``fdr``, ``fdr_scope``), in place of ``config``.
    :returns: A :class:`RuleEnvironmentStatisticsList`.
    :raises TypeError: For an unknown setting, or settings with ``config``.
    :raises ValueError: For an invalid setting.
    """
    config = _kramer_config(config, settings)
    if property_name is None:
        rows = _mmpa_ext.DuckDBStore_get_rule_environment_statistics(self)
    else:
        rows = _mmpa_ext.DuckDBStore_get_rule_environment_statistics(self, str(property_name))
    if uncertainty is None:
        return rows
    return _mmpa_ext.annotate_kramer_statistics(rows, uncertainty, config)
%}
}

// A %extend of a template wrapper is generated with the typemaps of its
// %template line, before the list and optional typemaps above existed, so
// these return new objects by pointer, which Python owns.
%newobject std::vector<vallis::chem::mmpa::TransformStatistics>::Get;
%newobject std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>::Get;
%newobject std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>::Filter;
%rename(_filter) std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>::Filter;
%newobject std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>::ToTransformStatistics;
%rename(_to_transform_statistics) std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>::ToTransformStatistics;
%extend std::vector<vallis::chem::mmpa::TransformStatistics> {
    /// \brief One dict per row, with the keys of TransformStatistics.to_dict().
    ///
    /// When any row has Kramer statistics, every row has the Kramer columns,
    /// None where it has none.
    PyObject* ToDicts() const {
        return vallis_mmpa_statistics_dicts(*$self, vallis_mmpa_transform_statistics_dict);
    }

    /// \brief A copy of the first row of a transform, or None.
    ///
    /// \param transform Transform SMIRKS, ``from>>to``.
    vallis::chem::mmpa::TransformStatistics* Get(const std::string& transform) const {
        return vallis_mmpa_find_transform_row(
            *$self, transform,
            [](const vallis::chem::mmpa::TransformStatistics& row) -> const std::string& {
                return row.transform;
            });
    }
}
%extend std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics> {
    /// \brief One dict per row, with the keys of RuleEnvironmentStatistics.to_dict().
    ///
    /// When any row has Kramer statistics, every row has the Kramer columns,
    /// None where it has none.
    PyObject* ToDicts() const {
        return vallis_mmpa_statistics_dicts(*$self, vallis_mmpa_rule_environment_dict);
    }

    /// \brief A copy of the first row of a transform, or None.
    ///
    /// \param transform Transform SMILES, ``from>>to``.
    vallis::chem::mmpa::RuleEnvironmentStatistics* Get(const std::string& transform) const {
        return vallis_mmpa_find_transform_row(
            *$self, transform,
            [](const vallis::chem::mmpa::RuleEnvironmentStatistics& row) -> const std::string& {
                return row.GetTransformSmiles();
            });
    }

    /// \brief The rows a selection keeps, Kramer statistics included.
    ///
    /// The transform arrives as a flag and a value, as the evidence filters'
    /// series id does: the std::optional typemaps come after this template's
    /// %template line, so they do not apply here.
    ///
    /// \param selection Filters to apply (filter_rule_environments).
    /// \param by_transform Whether to keep only the rows of ``transform``.
    /// \param transform Transform SMILES the rows must have.
    /// \throws std::invalid_argument When ``selection`` is invalid.
    /// \throws InvalidQueryError For an invalid SMARTS or ``where``.
    std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>* Filter(
        const vallis::chem::mmpa::RuleSelection& selection, bool by_transform,
        const std::string& transform) const {
        return new std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>(
            vallis::chem::mmpa::filter_rule_environments(
                *$self, selection,
                by_transform ? std::optional<std::string>(transform) : std::nullopt));
    }

    /// \brief The first row of each transform as a TransformStatistics row,
    /// the one a lookup by transform finds; for generate_products.
    std::vector<vallis::chem::mmpa::TransformStatistics>* ToTransformStatistics() const {
        auto* statistics = new std::vector<vallis::chem::mmpa::TransformStatistics>();
        std::set<std::string_view> transforms;
        for (const vallis::chem::mmpa::RuleEnvironmentStatistics& row : *$self) {
            if (transforms.insert(row.GetTransformSmiles()).second) {
                statistics->push_back(vallis_mmpa_transform_statistics_of(row));
            }
        }
        return statistics;
    }

%pythoncode %{
def filter(self, selection, transform=None):
    """The rows a selection keeps, Kramer statistics included.

    :param selection: A :class:`RuleSelection` of the filters to apply.
    :param transform: Transform SMILES, ``from>>to``, the rows must have, or
        ``None`` for every transform.
    :returns: A :class:`RuleEnvironmentStatisticsList`.
    :raises TypeError: If ``transform`` is neither a str nor ``None``.
    :raises ValueError: If ``selection`` is invalid.
    :raises InvalidQueryError: For an invalid SMARTS or ``where``.
    """
    if transform is None:
        return self._filter(selection, False, "")
    return self._filter(selection, True, transform)

def select_rule_view(self, rule_view="mmpdb-compatible"):
    """The rows of a rule identity view.

    :param rule_view: ``"mmpdb-compatible"`` keeps one direction of each
        reversible rule and environment; ``"openeye-native"`` keeps every row.
    :returns: A :class:`RuleEnvironmentStatisticsList`.
    :raises ValueError: If ``rule_view`` is unsupported.
    """
    return _mmpa_ext.select_rule_view(self, _enum_value("rule_view", rule_view))
%}
}
%extend std::vector<vallis::chem::mmpa::QueryEnvironment> {
    /// \brief One dict per environment, with the keys of QueryEnvironment.to_dict().
    PyObject* ToDicts() const {
        return vallis_mmpa_dict_list(*$self, vallis_mmpa_query_environment_dict);
    }
}
%extend std::vector<vallis::chem::mmpa::QueryEnvironmentMatch> {
    /// \brief One dict per match, with the keys of QueryEnvironmentMatch.to_dict().
    PyObject* ToDicts() const {
        return vallis_mmpa_dict_list(*$self, vallis_mmpa_query_environment_match_dict);
    }
}
%clear const std::vector<vallis::chem::mmpa::RuleEnvironmentStatistics>& rule_environments;

// ----------------------------------------------------------------------------
// Queries and opportunities
// ----------------------------------------------------------------------------
%extend vallis::chem::mmpa::PairQuery {
    /// \brief One dict per selected pair, as oemmpa's PairQuery.to_dicts():
    /// each pair's dict, then ``<property>_delta`` for each property the query
    /// filtered on or named in with_delta.
    PyObject* ToDicts() const { return vallis_mmpa_pair_query_dicts(*$self); }

%pythoncode %{
def where_variables_match(self, *, from_smarts=None, to_smarts=None):
    """Pairs whose source and target variables match the given SMARTS.

    :param from_smarts: SMARTS the source variable must match, or ``None``.
    :param to_smarts: SMARTS the target variable must match, or ``None``.
    :returns: A :class:`PairQuery`; an omitted side is not filtered.
    :raises InvalidQueryError: If a SMARTS is invalid.
    """
    return _mmpa_ext.PairQuery_where_variables_match(self, from_smarts, to_smarts)
%}
}

%extend vallis::chem::mmpa::TransformQuery {
    /// \brief One dict per selected transform, as oemmpa's
    /// TransformQuery.to_dicts(): each transform's dict, then ``property``,
    /// ``predicted_delta``, ``count``, ``std`` and ``p_value`` when the query
    /// has statistics for it.
    PyObject* ToDicts() const { return vallis_mmpa_transform_query_dicts(*$self); }

%pythoncode %{
# These replace generated methods of the same names, giving them oemmpa's
# argument order and conversions.
def with_statistics(self, property_name, min_count=1, higher_is_better=None, aggregation=None):
    """The same transforms with statistics of one property attached.

    :param property_name: Property to aggregate.
    :param min_count: Fewest deltas a transform needs to get a row.
    :param higher_is_better: Direction to keep, or ``None`` for this query's.
    :param aggregation: ``"avg"``, ``"mean"`` or ``"median"``, or ``None``
        for this query's.
    :returns: A :class:`TransformQuery`.
    :raises ValueError: If ``min_count`` is below one or ``aggregation`` unsupported.
    """
    # A negative count gets the C++ check's message rather than an
    # OverflowError from the unsigned argument.
    return _mmpa_ext.TransformQuery_with_statistics(
        self, str(property_name),
        None if higher_is_better is None else bool(higher_is_better),
        _enum_value("aggregation", aggregation), max(int(min_count), 0))

def top(self, n):
    """The first ``n`` transforms in the current order.

    :param n: Count; a negative ``n`` drops that many from the end, as
        oemmpa's list slice ``[:n]`` did.
    :returns: A :class:`TransformQuery`.
    """
    n = int(n)
    return _mmpa_ext.TransformQuery_top(self, n if n >= 0 else max(self.size() + n, 0))
%}
}

%extend vallis::chem::mmpa::Opportunity {
%pythoncode %{
def to_dict(self):
    """The opportunity as a dict with the keys of oemmpa's OpportunityResult.to_dict().

    :returns: ``molecule_id``, ``source_smiles``, then the ``to_dicts()``
        rows of ``pairs``, ``products`` and ``rules``.
    """
    return {
        "molecule_id": self.molecule_id,
        "source_smiles": self.source_smiles,
        "pairs": self.pairs.to_dicts(),
        "products": self.products.to_dicts(),
        "rules": self.rules.to_dicts(),
    }

def summary(self):
    """The opportunity's counts, as oemmpa's OpportunityResult.summary().

    :returns: ``molecule_id``, ``source_smiles`` and the numbers of ``rules``,
        ``pairs`` and ``products``.
    """
    return {
        "molecule_id": self.molecule_id,
        "source_smiles": self.source_smiles,
        "rules": len(self.rules),
        "pairs": len(self.pairs),
        "products": len(self.products),
    }

def __repr__(self):
    from vallis.chem.mmpa._display import text_summary

    return text_summary(type(self).__name__, self.summary())

def _repr_html_(self):
    """A summary card and bounded previews of the rules, pairs and products."""
    from vallis.chem.mmpa._display import html_collection_preview, html_summary_card

    return (
        html_summary_card(type(self).__name__, self.summary())
        + html_collection_preview("Rules", self.rules)
        + html_collection_preview("Pairs", self.pairs)
        + html_collection_preview("Products", self.products)
    )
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
        stop the rows after it, and is also recorded in
        :meth:`get_load_report`. An error raised by ``molecules`` itself
        propagates, as in oemmpa.
    """
    from vallis.chem.mmpa._loading import coerce_molecule_row, load_rows

    return load_rows(self, enumerate(molecules, start=1), coerce_molecule_row)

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
        properties fail is rejected whole, and is also recorded in
        :meth:`get_load_report`.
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

def get_series(self, selection=None):
    """Return the analysed matched molecular series a selection keeps.

    One series per constant with at least two R-groups over at least two
    distinct observed compounds; empty for an analysis that does not
    enumerate series (see :meth:`produces_series`). In-memory series read
    ``0`` as their id.

    :param selection: A :class:`SeriesSelection`, applied as
        :meth:`DuckDBStore.get_series` applies it, so an analysis and the store
        it is saved to keep the same series; its ``include_up_enumerated`` adds
        the guessed stereo-variant rows. ``None`` reads every observed series.
    :returns: A :class:`SeriesList`.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`;
        oemmpa's ``include_up_enumerated`` flag is now its field.
    :raises AnalysisStateError: If :meth:`analyze` has not run since the last
        mutation.

    The read releases the GIL.
    """
    return _read_series(_mmpa_ext.Analyzer_get_series, self, selection)

def _repr_html_(self):
    """A summary card of the analysis and the calls that read it, for notebooks.

    Before an analysis the card shows the method alone.
    """
    from vallis.chem.mmpa._display import html_summary_card

    try:
        summary = self.get_summary().to_dict()
    except AnalysisStateError:
        return html_summary_card(
            type(self).__name__, {"method": self.get_method_name(), "analyzed": False},
            actions=["analyzer.analyze()"])
    actions = [
        "analyzer.get_pairs().to_dataframe()",
        "analyzer.get_transforms().to_dataframe()",
        "analyzer.save(...)",
    ]
    if summary["properties"]:
        actions.insert(2, f'analyzer.generate(..., property_name="{summary["properties"][0]}")')
        return html_summary_card(type(self).__name__, summary, actions=actions)
    return (
        html_summary_card(type(self).__name__, summary, actions=actions)
        + '<p class="vallis-mmpa-note">properties are optional</p>'
    )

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

def generate(self, source, options=None, **kwargs):
    """Products of applying the analysed transforms to a molecule.

    :param source: SMILES string or OpenEye molecule.
    :param options: A ``GenerateOptions``, or ``None`` to build one from ``kwargs``.
    :param kwargs: ``GenerateOptions`` fields by keyword (``objective``,
        ``property_name``, ``higher_is_better``, ``aggregation``,
        ``min_evidence``, ``skip_unsupported``, ``transforms``).
    :returns: A :class:`GeneratedProductList`.
    :raises TypeError: For an unknown keyword, or keywords with ``options``.
    :raises ValueError: For an option the struct refuses.
    :raises InvalidMoleculeError: If the source cannot be read.
    """
    return _mmpa_ext.Analyzer_generate(
        self, _source_smiles(source), _options_from_keywords(GenerateOptions, options, kwargs))

def find_opportunities(self, source, options=None, **kwargs):
    """The improving transforms, products and observed pairs for one molecule.

    :param source: An analysed molecule's ID, a SMILES string or an OpenEye molecule.
    :param options: An ``OpportunityOptions``, or ``None`` to build one from ``kwargs``.
    :param kwargs: ``OpportunityOptions`` fields by keyword (``objective``,
        ``property_name``, ``higher_is_better``, ``aggregation``,
        ``min_evidence``, ``skip_unsupported``, ``source_id``).
    :returns: An :class:`Opportunity`.
    :raises TypeError: For an unknown keyword, or keywords with ``options``.
    :raises ValueError: For an option the struct refuses.
    :raises InvalidMoleculeError: If a source that is not an ID cannot be read.
    """
    return _mmpa_ext.Analyzer_find_opportunities(
        self, _source_smiles(source), _options_from_keywords(OpportunityOptions, options, kwargs))

def save(self, path, **kwargs):
    """Save the analysis into a DuckDB store at ``path``.

    :param path: Database file, created when missing.
    :param kwargs: Keywords of :meth:`DuckDBStore.save_analyzer`.
    :returns: The open :class:`DuckDBStore`.
    """
    return DuckDBStore(path).save_analyzer(self, **kwargs)
%}
}

%pythoncode %{
import errno as _errno
import json as _json
import math as _math
import operator as _operator
import os as _os
from collections.abc import Mapping as _Mapping
from itertools import pairwise as _pairwise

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
    "stratify": (
        str,
        {
            "pooled": ReplicateStratification_POOLED,
            "within_source": ReplicateStratification_WITHIN_SOURCE,
        },
        "unsupported stratify: {value!r}",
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


def _keyword_constructor(cls, convert=_enum_value):
    """Give a wrapped struct oemmpa's keyword constructor.

    The constructor takes the fields positionally, in declaration order, or by
    keyword; converts each value with ``convert`` (by default oemmpa's strings
    for enumerator fields); and calls ``validate()`` when the struct has one.
    Shared by every option and result struct that replaces an oemmpa dataclass.

    :param cls: The SWIG proxy class.
    :param convert: ``convert(field, value)`` returns the value to set, or
        raises ``ValueError`` with oemmpa's message.
    :returns: ``cls``, with ``__init__`` replaced.
    """
    name = cls.__name__
    new = getattr(_mmpa_ext, "new_" + name)
    swiginit = getattr(_mmpa_ext, name + "_swiginit")
    # Base-class fields first, as C++ declares them (TransformStatistics
    # inherits the DeltaStatistics fields).
    fields = tuple(dict.fromkeys(
        key
        for klass in reversed(cls.__mro__)
        for key, value in vars(klass).items()
        if isinstance(value, property) and key != "thisown"
    ))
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
            setattr(self, key, convert(key, value))
        if validate is not None:
            validate(self)

    __init__.__doc__ = (
        f"Create a {name} from its fields, by position or keyword: "
        f"{', '.join(fields)}. Unset fields keep their defaults.\n\n"
        f":raises TypeError: For an unknown keyword.\n"
        f":raises ValueError: For a value the struct refuses."
    )
    cls.__init__ = __init__
    cls._field_names = fields
    return cls


for _struct in (
    AnalysisSummary,
    FragmentationUpdate,
    GenerateOptions,
    KramerConfig,
    KramerResult,
    Objective,
    Opportunity,
    OpportunityOptions,
    Prediction,
    QueryEnvironmentMatch,
    ReplicateSettings,
    RuleEnvironmentPrediction,
    RuleSelection,
    SmilesFileOptions,
    TransformStatistics,
):
    _keyword_constructor(_struct)

# ---------------------------------------------------------------------------
# Series
# ---------------------------------------------------------------------------
# The widest values the unsigned request and selection fields hold; a wider one
# would reach the SWIG setter and raise OverflowError instead of ValueError.
_UINT32_MAX = 2**32 - 1
_UINT64_MAX = 2**64 - 1


def _integer(name, value, minimum, maximum=None, too_small=None):
    """Return ``value`` as an ``int`` in ``[minimum, maximum]``, with oemmpa's messages.

    :param name: Argument name for the message.
    :param maximum: Largest value, or ``None`` for no bound.
    :param too_small: Message for a value below ``minimum``, in place of
        ``"{name} must be at least {minimum}"``.
    :returns: The integer.
    :raises ValueError: For a bool, a non-integer or a value out of range.
    """
    # bool is an int subclass, so it would otherwise pass as 0 or 1.
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer, not bool")
    try:
        normalized = _operator.index(value)
    except TypeError:
        raise ValueError(f"{name} must be an integer") from None
    if normalized < minimum:
        raise ValueError(too_small or f"{name} must be at least {minimum}")
    if maximum is not None and normalized > maximum:
        raise ValueError(f"{name} must be at most {maximum}")
    return normalized


def _evidence_series_id(series_id):
    """Return ``(by_series, id)`` for an evidence ``filter(series_id=...)``.

    oemmpa compared ``int(series_id)`` with each row's id, so an id no row can
    carry (negative, or wider than 64 bits) keeps nothing: ``id`` is then ``None``.
    """
    if series_id is None:
        return False, 0
    wanted = int(series_id)
    if not 0 <= wanted <= _UINT64_MAX:
        return True, None
    return True, wanted


def _series_selection_value(field, value):
    """Check one :class:`SeriesSelection` field as oemmpa's SeriesSelectionOptions did.

    :returns: The value to set; ``None`` for ``constant`` is ``""``, any constant.
    :raises ValueError: For a bound that is not a non-negative 32-bit integer,
        or an ``include_up_enumerated`` that is not a bool.
    """
    if field == "include_up_enumerated":
        if not isinstance(value, bool):
            raise ValueError("include_up_enumerated must be a bool")  # noqa: TRY004 - oemmpa's contract
        return value
    if field == "constant":
        return "" if value is None else str(value)
    if field == "min_series_length":
        too_small = "min_series_length must be zero (equivalent to one) or positive"
    else:
        too_small = f"{field} must be zero (unbounded) or positive"
    return _integer(field, value, 0, _UINT32_MAX, too_small)


_keyword_constructor(SeriesSelection, _series_selection_value)


def _checked_selection(selection):
    """Return ``selection``, a :class:`SeriesSelection` or ``None``.

    :raises TypeError: For anything else, such as oemmpa's
        ``include_up_enumerated`` flag, which is now the selection's field.
    """
    if selection is not None and not isinstance(selection, SeriesSelection):
        raise TypeError("selection must be a SeriesSelection")
    return selection


def _read_series(read, owner, selection):
    """Call a GetSeries wrapper with ``selection``, or without one for ``None``."""
    if _checked_selection(selection) is None:
        return read(owner)
    return read(owner, selection)


def _pin_selection(cls):
    """Make a request's ``selection`` view keep the request alive (oemmpa.i:570-624).

    The view stays live, so ``request.selection.cut_count = 2`` still reaches
    the request, but SWIG's getter hands out a bare pointer into the request
    without retaining it: a view read off a temporary request outlives the
    record it points into and then reads and writes whatever the allocator
    gives the next request. The generated getter and setter are kept; only the
    request is pinned to the view, which is the one thing that can reach it.

    :param cls: A request class with a ``selection`` member.
    :returns: ``cls``.
    """
    get = getattr(_mmpa_ext, cls.__name__ + "_selection_get")

    def selection(self):
        view = get(self)
        view._owner = self
        return view

    cls.selection = property(
        selection, getattr(_mmpa_ext, cls.__name__ + "_selection_set"),
        doc="Series bounds, a live view into this request that keeps it alive.")
    return cls


for _request in (SubstituentRankingRequest, SeriesSimilarityRequest, SeriesNetworkRequest):
    _pin_selection(_request)


def _options_from_keywords(cls, options, keywords, name="options"):
    """``options``, or a ``cls`` built from ``keywords``.

    oemmpa took options as keywords; the C++ calls take one struct. Either is
    accepted, not both.

    :raises TypeError: For an unknown keyword, or keywords with ``options``.
    :raises ValueError: For a value the struct refuses.
    """
    if options is None:
        return cls(**keywords)
    if keywords:
        raise TypeError(f"pass {name} or {', '.join(sorted(keywords))}, not both")
    return options


def _source_smiles(source):
    """A molecule argument as SMILES: a str as given, an OpenEye molecule as its SMILES.

    :param source: SMILES string, analysed molecule ID or OpenEye molecule.
    :returns: The string the C++ call takes.
    """
    if isinstance(source, str):
        return source
    # Imported only for a non-str source, so that importing mmpa imports no
    # openeye module.
    from openeye import oechem

    if isinstance(source, oechem.OEMolBase):
        return oechem.OECreateSmiString(source)
    return str(source)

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


# ---------------------------------------------------------------------------
# Lists
# ---------------------------------------------------------------------------
def _list_repr(self):
    from vallis.chem.mmpa._display import text_collection_summary

    return text_collection_summary(type(self).__name__, len(self))


def _repr_html_(self):
    """Return a bounded HTML preview of the first rows, for notebooks.

    Only the rows shown are converted; a class whose rows are not its
    elements gives them through ``_preview_rows()``.
    """
    from vallis.chem.mmpa._display import html_collection_preview

    preview_rows = getattr(self, "_preview_rows", None)
    return html_collection_preview(
        type(self).__name__, self if preview_rows is None else preview_rows())


for _list in (
    GeneratedProductList,
    MatchedPairList,
    PairQuery,
    QueryEnvironmentList,
    QueryEnvironmentMatchList,
    RuleEnvironmentStatisticsList,
    SeriesList,
    SeriesNetworkEdgeVector,
    SeriesNetworkNodeVector,
    SeriesNetworkResult,
    SeriesSimilarityEvidenceVector,
    SeriesSimilarityResult,
    SeriesSimilarityVector,
    SubstituentRankingEvidenceVector,
    SubstituentRankingResult,
    SubstituentRankingVector,
    TransformList,
    TransformQuery,
    TransformStatisticsList,
):
    _list.__repr__ = _list_repr
    _list._repr_html_ = _repr_html_


def _series_preview_rows(self):
    """The rows of each series in turn, converting one series per step."""
    for index in range(len(self)):
        yield from self._series_dicts(index)


SeriesList._preview_rows = _series_preview_rows


def _row_sequence(cls, size, get):
    """Give a query or result the sequence behaviour of oemmpa's, whose rows were a list.

    Rows are read one at a time through ``size`` and ``get``, as copies; a
    slice is a ``list``, as oemmpa's was.

    :param cls: :class:`PairQuery`, :class:`TransformQuery` or a series result.
    :param size: ``size(self)``, the row count.
    :param get: ``get(self, index)``, a copy of one row.
    :returns: ``cls``.
    """
    def __len__(self):
        return size(self)

    def __getitem__(self, key):
        count = size(self)
        if isinstance(key, slice):
            return [get(self, index) for index in range(*key.indices(count))]
        index = _operator.index(key)
        if index < 0:
            index += count
        # Checked here: the C++ Get raises std::out_of_range, which is a KeyError.
        if not 0 <= index < count:
            raise IndexError(f"{cls.__name__} index out of range")
        return get(self, index)

    def __iter__(self):
        return (get(self, index) for index in range(size(self)))

    cls.__len__ = __len__
    cls.__getitem__ = __getitem__
    cls.__iter__ = __iter__
    return cls


for _rows in (PairQuery, TransformQuery):
    _row_sequence(_rows, _rows.size, _rows.get)
for _rows in (SubstituentRankingResult, SeriesSimilarityResult, SeriesNetworkResult):
    _row_sequence(_rows, _rows._size, _rows._get)


def _arrow_c_stream(self, requested_schema=None):
    """Export the rows as an Arrow C stream PyCapsule.

    The columns are the keys of ``to_dicts()``, in their order, typed as their
    values: ``int64`` (``uint64`` for the 64-bit IDs), ``double``,
    ``large_string`` and ``bool``, a list as a ``large_list``, ``None`` as a
    null. The stream holds a copy of the rows, so a table made from it
    (``pyarrow.table(rows)``) outlives the collection and does not change with it.

    :param requested_schema: ``None``, or an ``arrow_schema`` PyCapsule naming
        the same fields in the same order; the stream cannot be cast.
    :returns: A PyCapsule named ``"arrow_array_stream"``.
    :raises ValueError: When the requested schema has other fields.
    """
    return self._to_arrow().__arrow_c_stream__(requested_schema)


def _to_dataframe_method(smiles_columns=(), smirks_columns=()):
    def to_dataframe(self, library="pandas", molecules=False):
        """Return the rows as a pandas or polars dataframe, read from ``__arrow_c_stream__``.

        The columns are those of ``to_dicts()``, also when there are no rows.
        The library is imported only when this is called; pandas reads the
        stream through pyarrow.

        :param library: ``"pandas"`` or ``"polars"``.
        :param molecules: Make the SMILES and SMIRKS columns OpenEye molecule
            columns (oepandas or oepolars).
        :returns: The dataframe.
        :raises ValueError: If ``library`` is unsupported.
        :raises ImportError: If ``molecules`` is set and oepandas or oepolars
            is missing.
        """
        from vallis.chem.mmpa._dataframe import dataframe_from_arrow

        return dataframe_from_arrow(
            self, library=library, molecules=molecules,
            smiles_columns=smiles_columns, smirks_columns=smirks_columns)

    return to_dataframe


# Each Arrow-exported collection, and its SMILES and SMIRKS columns, which
# to_dataframe(molecules=True) makes molecule columns.
_PAIR_MOLECULES = (("constant", "source_variable", "target_variable"), ("transform",))
_TRANSFORM_MOLECULES = ((), ("transform",))
_RANKING_MOLECULES = (("rgroup",), ())
_SIMILARITY_MOLECULES = (("constant",), ())
for _table, (_smiles, _smirks) in {
    MatchedPairList: _PAIR_MOLECULES,
    PairQuery: _PAIR_MOLECULES,
    TransformList: _TRANSFORM_MOLECULES,
    TransformQuery: _TRANSFORM_MOLECULES,
    TransformStatisticsList: _TRANSFORM_MOLECULES,
    GeneratedProductList: (("smiles",), ("transform",)),
    RuleEnvironmentStatisticsList: (("from_smiles", "to_smiles"), ("transform",)),
    SeriesList: (("constant", "rgroup"), ()),
    SubstituentRankingVector: _RANKING_MOLECULES,
    SubstituentRankingResult: _RANKING_MOLECULES,
    SubstituentRankingEvidenceVector: (("constant", "rgroup"), ()),
    SeriesSimilarityVector: _SIMILARITY_MOLECULES,
    SeriesSimilarityResult: _SIMILARITY_MOLECULES,
    SeriesSimilarityEvidenceVector: (("rgroup",), ()),
    SeriesNetworkNodeVector: ((), ()),
    SeriesNetworkEdgeVector: ((), ()),
    SeriesNetworkResult: ((), ()),
}.items():
    _table.__arrow_c_stream__ = _arrow_c_stream
    _table.to_dataframe = _to_dataframe_method(_smiles, _smirks)

# oemmpa's series column tuples, read from the C++ row builders, so they
# cannot disagree with to_dicts(); the CLI writes its TSV columns in this order.
SERIES_ROW_COLUMNS = tuple(
    SeriesList([Series(0, "", 0, 0, [SeriesMember("", 0, [0], [""])])]).to_dicts()[0])
RANKING_ROW_COLUMNS = tuple(SubstituentRanking().to_dict())
RANKING_EVIDENCE_COLUMNS = tuple(SubstituentRankingEvidence().to_dict())
SIMILARITY_ROW_COLUMNS = tuple(SeriesSimilarity().to_dict())
SIMILARITY_EVIDENCE_COLUMNS = tuple(SeriesSimilarityEvidence().to_dict())
NETWORK_NODE_COLUMNS = tuple(SeriesNetworkNode().to_dict())
NETWORK_EDGE_COLUMNS = tuple(SeriesNetworkEdge().to_dict())


def _index_by_transform(cls):
    """Let a statistics list be looked up by transform, as oemmpa's collections were.

    ``get(transform, default=None)`` returns a copy of the first row of the
    transform. A ``str`` key returns that row and raises ``KeyError`` when no
    row has the transform; an int or slice keeps the generated sequence
    indexing. Shared by the statistics lists, whose C++ ``Get`` finds the row.

    :param cls: The SWIG proxy list class.
    :returns: ``cls``, with ``get`` and ``__getitem__`` replaced.
    """
    find = getattr(_mmpa_ext, cls.__name__ + "_get")
    generated = cls.__getitem__

    def get(self, transform, default=None):
        """The first row of a transform.

        :param transform: Transform SMIRKS, ``from>>to``.
        :param default: Returned when no row has the transform.
        :returns: A copy of the row, or ``default``.
        """
        row = find(self, str(transform))
        return default if row is None else row

    def __getitem__(self, key):
        if isinstance(key, str):
            row = find(self, key)
            if row is None:
                raise KeyError(key)
            return row
        return generated(self, key)

    __getitem__.__doc__ = generated.__doc__
    cls.get = get
    cls.__getitem__ = __getitem__
    return cls


_index_by_transform(TransformStatisticsList)
_index_by_transform(RuleEnvironmentStatisticsList)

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


# ---------------------------------------------------------------------------
# Statistics and Kramer uncertainty
# ---------------------------------------------------------------------------
# oemmpa's tuple, read from the C++ KRAMER_FIELDS through the one dict builder.
KRAMER_FIELDS = tuple(KramerResult().to_dict())


def _kramer_config(config, settings):
    """The overlay settings: ``config``, or a :class:`KramerConfig` of ``settings``.

    :raises TypeError: For an unknown setting, or settings with ``config``.
    :raises ValueError: For an invalid setting.
    """
    return _options_from_keywords(KramerConfig, config, settings, "config")


def _rows(rows, list_type):
    """``rows`` as a list SWIG converts: a ``*List`` as it is, else a list."""
    return rows if isinstance(rows, list_type) else list(rows)


def compute_transform_statistics(transforms, property_name, min_count=1, *, uncertainty=None,
                                 config=None, **settings):
    """Property-delta statistics for each transform.

    A pair whose source or target lacks the property contributes no delta.
    Runs with the GIL released.

    :param transforms: A :class:`TransformList` or an iterable of :class:`Transform`.
    :param property_name: Property to aggregate.
    :param min_count: Fewest deltas a transform needs to get a row.
    :param uncertainty: An :class:`ExperimentalUncertainty`; when given, every
        row gets ``kramer`` set. ``None`` leaves ``kramer`` unset.
    :param config: A :class:`KramerConfig` for the overlay.
    :param settings: :class:`KramerConfig` fields by keyword (``confidence``,
        ``alternative``, ``fdr``, ``fdr_scope``), in place of ``config``.
    :returns: A :class:`TransformStatisticsList`, sorted by transform SMIRKS.
    :raises ValueError: If ``min_count`` is below one, a setting is invalid,
        or ``uncertainty`` does not cover ``property_name``.
    :raises TypeError: For an unknown setting, or settings with ``config``.
    """
    config = _kramer_config(config, settings)
    transforms = _rows(transforms, TransformList)
    # A negative count gets the C++ check's message rather than an
    # OverflowError from the unsigned argument.
    min_count = max(int(min_count), 0)
    if uncertainty is None:
        return _mmpa_ext.compute_transform_statistics(transforms, str(property_name), min_count)
    return _mmpa_ext.compute_transform_statistics(
        transforms, str(property_name), min_count, uncertainty, config)


def annotate_kramer_statistics(rows, uncertainty, *, config=None, **settings):
    """Set each statistics row's Kramer uncertainty statistics.

    A row of a property ``uncertainty`` covers gets ``kramer`` set; any other
    row's is cleared. Runs with the GIL released.

    :param rows: A :class:`TransformStatisticsList` or
        :class:`RuleEnvironmentStatisticsList`, or an iterable of either row type.
    :param uncertainty: An :class:`ExperimentalUncertainty`.
    :param config: A :class:`KramerConfig`.
    :param settings: :class:`KramerConfig` fields by keyword, in place of ``config``.
    :returns: Copies of the rows, in their order, in a list of their type.
    :raises ValueError: For an invalid setting, or a covered row with a count of zero.
    :raises TypeError: For an unknown setting, or settings with ``config``.
    """
    config = _kramer_config(config, settings)
    if not isinstance(rows, (TransformStatisticsList, RuleEnvironmentStatisticsList)):
        rows = list(rows)
    return _mmpa_ext.annotate_kramer_statistics(rows, uncertainty, config)


def predict_transform_delta(statistics, transform, aggregation="avg"):
    """Predict a property delta for a transform from its statistics.

    :param statistics: A :class:`TransformStatisticsList`, an iterable of
        :class:`TransformStatistics`, or a mapping from transform SMIRKS to a row.
    :param transform: Transform SMIRKS, ``from>>to``.
    :param aggregation: ``"avg"``, ``"mean"`` or ``"median"``.
    :returns: A :class:`Prediction` with the row's count, std, p-value and
        Kramer statistics.
    :raises KeyError: If no row has ``transform``.
    :raises ValueError: If ``aggregation`` is unsupported.
    """
    if isinstance(statistics, _Mapping):
        statistics = statistics.values()
    return _mmpa_ext.predict_transform_delta(
        _rows(statistics, TransformStatisticsList), str(transform),
        _enum_value("aggregation", aggregation))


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
    products = TransformApplicator.generate_products(
        source, _rows(transforms, TransformList), options, desalter)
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


# ---------------------------------------------------------------------------
# Stores
# ---------------------------------------------------------------------------
# Whether each of oemmpa's index modes saves both orientations of a pair.
_INDEX_MODE_SYMMETRIC = {"mmpdb": False, "openeye-native": True}


def _apply_variable_fragment_filters(options, *, max_variable_heavies=_UNSET,
                                     min_variable_heavies=None, max_variable_ratio=None,
                                     min_variable_ratio=None):
    """Set the variable-fragment bounds of a ``QueryOptions``, with oemmpa's checks.

    The heavy-atom maximum keeps the default of 10 when omitted, and ``None``
    removes the limit; the other bounds are not applied when ``None``.

    :raises ValueError: If a bound is out of range or a minimum exceeds its maximum.
    """
    if max_variable_heavies is _UNSET:
        effective_max = int(options.get_max_variable_heavies())
    elif max_variable_heavies is None:
        effective_max = -1
    else:
        effective_max = int(max_variable_heavies)
        if effective_max < 0:
            raise ValueError("max_variable_heavies must be non-negative")

    if min_variable_heavies is not None and effective_max >= 0:
        minimum = int(min_variable_heavies)
        if minimum > effective_max:
            if max_variable_heavies is _UNSET:
                raise ValueError(
                    f"min_variable_heavies={minimum} exceeds the default "
                    f"max_variable_heavies of {effective_max}; pass "
                    "max_variable_heavies=None for no limit or a value of at "
                    f"least {minimum}")
            raise ValueError(
                "min_variable_heavies must be less than or equal to max_variable_heavies")
    if (max_variable_ratio is not None and min_variable_ratio is not None
            and float(min_variable_ratio) > float(max_variable_ratio)):
        raise ValueError("min_variable_ratio must be less than or equal to max_variable_ratio")

    if max_variable_heavies is not _UNSET:
        options.set_max_variable_heavies(effective_max)
    if min_variable_heavies is not None:
        value = int(min_variable_heavies)
        if value < 0:
            raise ValueError("min_variable_heavies must be non-negative")
        options.set_min_variable_heavies(value)
    for name, value, setter in (
        ("max_variable_ratio", max_variable_ratio, options.set_max_variable_ratio),
        ("min_variable_ratio", min_variable_ratio, options.set_min_variable_ratio),
    ):
        if value is not None:
            value = float(value)
            if not 0.0 <= value <= 1.0:
                raise ValueError(f"{name} must be between 0 and 1")
            setter(value)


def open_store(path, read_only=False):
    """Open a persisted store.

    :param path: Database file.
    :param read_only: Open with DuckDB's read-only access mode, so several
        processes can read the store at once; it must already exist.
    :returns: A :class:`DuckDBStore`.
    :raises StorageError: If the database cannot be opened.
    """
    return DuckDBStore(path, read_only=read_only)


# ---------------------------------------------------------------------------
# Rule environments
# ---------------------------------------------------------------------------
def _rule_selection(selection=None, **overrides):
    """A :class:`RuleSelection`: ``selection`` with the non-None ``overrides`` set.

    :param selection: A :class:`RuleSelection`, or ``None`` for the defaults.
    :param overrides: :class:`RuleSelection` fields by keyword; ``None`` keeps
        the selection's value, as oemmpa's filters did.
    :raises TypeError: If ``selection`` is not a :class:`RuleSelection`, or for
        an unknown keyword.
    :raises ValueError: For a value the selection refuses.
    """
    overrides = {name: value for name, value in overrides.items() if value is not None}
    if selection is None:
        return RuleSelection(**overrides)
    if not isinstance(selection, RuleSelection):
        raise TypeError("selection must be a RuleSelection")
    if not overrides:
        return selection
    values = {name: getattr(selection, name) for name in RuleSelection._field_names}
    return RuleSelection(**{**values, **overrides})


def find_transform_environments(store, transform=None, *, selection=None, **filters):
    """The best stored rule environment of each property and transform.

    :param store: A :class:`DuckDBStore`.
    :param transform: Transform SMILES to select, or ``None`` for every transform.
    :param selection: A :class:`RuleSelection`.
    :param filters: :class:`RuleSelection` fields by keyword, over ``selection``.
    :returns: A :class:`RuleEnvironmentStatisticsList`, sorted by property,
        transform and rule-environment id.
    :raises ValueError: For an invalid selection, SMARTS or ``where``.
    """
    options = _rule_selection(selection, **filters)
    rows = store.get_rule_environment_statistics(options.property_name)
    return select_rule_environments(rows, options, None if transform is None else str(transform))


def find_query_environments(store, smiles, *, selection=None, desalter=None, **filters):
    """The stored rule environments that apply to a query molecule.

    :param store: A :class:`DuckDBStore`.
    :param smiles: Query molecule SMILES.
    :param selection: A :class:`RuleSelection`.
    :param desalter: A :class:`vallis.chem.desalt.Desalter` applied to the
        query first, so its environments match the desalted corpus.
    :param filters: :class:`RuleSelection` fields by keyword, over ``selection``.
    :returns: A :class:`QueryEnvironmentMatchList`, the best match of each
        property and transform, sorted by property and transform.
    :raises ValueError: For an invalid selection, SMARTS or ``where``.
    """
    return store.find_query_environments(
        str(smiles), _rule_selection(selection, **filters), desalter)


def predict_query_property_delta(store, smiles, reference, property_name, value=None, *,
                                 selection=None, desalter=None, **filters):
    """Predict a property delta from the rule environments that turn ``reference`` into ``smiles``.

    :param store: A :class:`DuckDBStore`.
    :param smiles: Query molecule SMILES.
    :param reference: Reference molecule SMILES, expected to transform into ``smiles``.
    :param property_name: Property to predict.
    :param value: Starting property value, for ``predicted_value``.
    :param selection: A :class:`RuleSelection`.
    :param desalter: A :class:`vallis.chem.desalt.Desalter` applied to
        ``smiles`` only; the reference is a library structure.
    :param filters: :class:`RuleSelection` fields by keyword, over ``selection``.
    :returns: A :class:`RuleEnvironmentPrediction` with both environments.
    :raises KeyError: If no rule environment turns ``reference`` into ``smiles``.
    :raises ValueError: For an invalid selection, SMARTS or ``where``.
    """
    options = _rule_selection(selection, property_name=property_name, **filters)
    return store.predict_query_property_delta(
        str(smiles), str(reference), options, None if value is None else float(value), desalter)


# ---------------------------------------------------------------------------
# Series queries
# ---------------------------------------------------------------------------
# oemmpa's keywords over the store's request methods. Each function checks its
# keywords with oemmpa's messages, fills the request struct and calls the store
# method, which releases the GIL. The store's own validation failures are
# ValueError already (the C++ std::invalid_argument), so nothing is translated.
_DIRECTIONS = {
    "higher": PropertyDirection_HIGHER_IS_BETTER,
    "higher_is_better": PropertyDirection_HIGHER_IS_BETTER,
    "lower": PropertyDirection_LOWER_IS_BETTER,
    "lower_is_better": PropertyDirection_LOWER_IS_BETTER,
}
_MEASURES = {
    "spearman": SimilarityMeasure_SPEARMAN,
    "crmsd": SimilarityMeasure_CENTRED_RMSD,
    "centred_rmsd": SimilarityMeasure_CENTRED_RMSD,
    "centered_rmsd": SimilarityMeasure_CENTRED_RMSD,
}
# Every stored constant has environment rows for radii 0 to 5 (seams spec 10.1).
_MAX_ENVIRONMENT_RADIUS = 5


def _enumerator(kind, value, names, spellings, enum, accepted, refusal=""):
    """Return the enumerator a name or an enumerator value stands for.

    :param kind: ``"direction"`` or ``"measure"``, for the messages.
    :param value: A key of ``names`` (case-insensitive, ``-`` read as ``_``) or
        one of ``accepted``.
    :param names: Name to enumerator.
    :param spellings: The two names the messages offer.
    :param enum: The C++ enum's name, for the messages.
    :param accepted: The enumerators accepted as values.
    :param refusal: Appended to the message for an int outside ``accepted``.
    :raises ValueError: For anything else, with oemmpa's message.
    """
    first, second = spellings
    if isinstance(value, str):
        key = value.strip().lower().replace("-", "_")
        if key not in names:
            raise ValueError(f"{kind} must be {first!r} or {second!r}, not {value!r}")
        return names[key]
    loose = f"{kind} must be {first!r}, {second!r} or a {enum} constant"
    # bool is an int subclass, so the test below would read True as an
    # enumerator and run a real query on a malformed request.
    if isinstance(value, bool):
        raise ValueError(f"{loose}, not {value!r}")
    # The enumerators are plain ints, so a float equal to one would compare equal
    # and then fail in the SWIG setter with a TypeError. Normalising first keeps
    # the failure a ValueError and makes the returned value the enumerator itself.
    try:
        normalized = _operator.index(value)
    except TypeError:
        raise ValueError(f"{loose}, not {value!r}") from None
    if normalized in accepted:
        return normalized
    raise ValueError(loose + refusal)


def _direction_constant(direction):
    """Return the ``PropertyDirection`` enumerator for a name or enumerator."""
    return _enumerator(
        "direction",
        direction,
        _DIRECTIONS,
        ("higher", "lower"),
        "PropertyDirection",
        (PropertyDirection_HIGHER_IS_BETTER, PropertyDirection_LOWER_IS_BETTER),
        " other than UNSPECIFIED",
    )


def _measure_constant(measure):
    """Return the ``SimilarityMeasure`` enumerator for a name or enumerator."""
    return _enumerator(
        "measure",
        measure,
        _MEASURES,
        ("spearman", "crmsd"),
        "SimilarityMeasure",
        (SimilarityMeasure_SPEARMAN, SimilarityMeasure_CENTRED_RMSD),
    )


def _query_source(series_id, rgroups):
    """Return ``(series_id, smiles, values)`` from exactly one query source."""
    if (series_id is None) == (rgroups is None):
        raise ValueError("exactly one of series_id and rgroups is required")
    if series_id is not None:
        return _integer("series_id", series_id, 1, _UINT64_MAX), [], []
    # Callers meet a uniform ValueError at this boundary, so the TypeError of a
    # non-iterable argument or entry must not escape as itself.
    try:
        items = (
            list(rgroups.items())
            if isinstance(rgroups, _Mapping)
            else [tuple(item) for item in rgroups]
        )
    except (TypeError, ValueError, OverflowError):
        raise ValueError(
            "rgroups must be a mapping or a sequence of (smiles, value) pairs"
        ) from None
    smiles = []
    values = []
    for item in items:
        if len(item) != 2:
            raise ValueError("rgroups entries must be (smiles, value) pairs")
        # float() raises TypeError for a non-number and OverflowError for an
        # integer too large to represent; both are shape failures, not bugs.
        try:
            smiles.append(str(item[0]))
            values.append(float(item[1]))
        except (TypeError, ValueError, OverflowError):
            raise ValueError(
                "rgroups entries must pair a SMILES string with a finite value"
            ) from None
    if len(smiles) < 2:
        raise ValueError("rgroups needs at least two entries")
    if not all(_math.isfinite(value) for value in values):
        raise ValueError("rgroups values must be finite")
    return 0, smiles, values


def _validated_ladder(support_ladder):
    """Return the support ladder as a strictly decreasing list of positive ints."""
    try:
        levels = list(support_ladder)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("support_ladder must be a sequence of positive integers") from None
    ladder = [_integer("support_ladder", level, 1, _UINT32_MAX) for level in levels]
    if not ladder:
        raise ValueError("support_ladder must not be empty")
    if any(later >= earlier for earlier, later in _pairwise(ladder)):
        raise ValueError("support_ladder must be strictly decreasing")
    return ladder


def _environment_radius(value):
    """Return the request's radius: -1 for ``None`` (stored series), else 0 to 5.

    -1 is the request's spelling, not an argument: only ``None`` asks for
    stored series, as in oemmpa.
    """
    if value is None:
        return -1
    return _integer("environment_radius", value, 0, _MAX_ENVIRONMENT_RADIUS)


def _threshold(value):
    """Return a network threshold as a finite float."""
    if isinstance(value, bool):
        raise ValueError("threshold must be a number, not bool")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("threshold must be a finite number") from None
    if not _math.isfinite(number):
        raise ValueError("threshold must be a finite number")
    return number


def rank_next_substituents(
    store,
    property_name,
    direction,
    *,
    series_id=None,
    rgroups=None,
    support_ladder=(20, 10, 5),
    shorten=True,
    min_query_length=3,
    selection=None,
    evidence=False,
    environment_radius=None,
):
    """Rank candidate next substituents for a query series (Matsy).

    A candidate is never a member of the original query, not even one that
    shortening dropped.

    :param store: :class:`DuckDBStore`.
    :param property_name: Stored property the series are ordered by.
    :param direction: ``"higher"`` or ``"lower"`` (case-insensitive) or a
        ``PropertyDirection_*`` constant; which end of the scale is better.
    :param series_id: Stored series to use as the query (its members' medians
        become the query values; when pooled, its pooled profile's). Exactly one
        of ``series_id`` and ``rgroups``.
    :param rgroups: Mapping of R-group SMILES to value, or a sequence of
        ``(smiles, value)`` pairs; at least two, values finite and distinct.
    :param support_ladder: Strictly decreasing positive support levels.
    :param shorten: Drop the least common query member and retry when no
        candidate reaches the last level (never below ``min_query_length``).
    :param min_query_length: Floor of the shortening (at least 2).
    :param selection: Optional :class:`SeriesSelection`; its
        ``include_up_enumerated`` reads the guessed stereo-variant rows too. Its
        ``constant`` must be empty: the store refuses it for a query.
    :param evidence: Also return the per-profile evidence rows, ordered by
        profile, then role (query before candidate), then position or SMILES.
    :param environment_radius: ``None`` ranks over stored series; 0 to 5 pools
        every series of one cut count whose constant shares its attachment
        environment at that radius into one profile, valued by the median over
        its distinct compounds. Pooled evidence reports ``series_id`` 0 and names
        the profile by ``environment_fingerprint_id`` and ``environment``.
    :returns: A :class:`SubstituentRankingResult`. Its ``environment_radius``
        reads ``-1`` for stored series, where oemmpa's collection read ``None``.
    :raises ValueError: For every documented request-validation failure, with
        the store's message.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.
    """
    request = SubstituentRankingRequest()
    request.property_name = str(property_name)
    request.direction = _direction_constant(direction)
    query_series_id, smiles, values = _query_source(series_id, rgroups)
    request.query_series_id = query_series_id
    request.query_variable_smiles = smiles
    request.query_values = values
    request.support_ladder = _validated_ladder(support_ladder)
    request.shorten = bool(shorten)
    request.min_query_length = _integer("min_query_length", min_query_length, 2, _UINT32_MAX)
    if selection is not None:
        request.selection = _checked_selection(selection)
    request.include_evidence = bool(evidence)
    request.environment_radius = _environment_radius(environment_radius)
    return store.rank_next_substituents(request)


def find_similar_series(
    store,
    property_name,
    *,
    series_id=None,
    rgroups=None,
    min_overlap=3,
    measure="spearman",
    top=None,
    selection=None,
    evidence=False,
    environment_radius=None,
):
    """Find stored series, or pooled profiles, whose shared R-groups order like the query's.

    :param store: :class:`DuckDBStore`.
    :param property_name: Stored property the series are compared on.
    :param series_id: Stored query series (its own series, or when pooled its own
        profile, is excluded from the results). Exactly one of ``series_id`` and
        ``rgroups``.
    :param rgroups: Mapping of R-group SMILES to value, or ``(smiles, value)``
        pairs; ties are allowed.
    :param min_overlap: Minimum shared valued R-groups (at least 2).
    :param measure: ``"spearman"`` (descending) or ``"crmsd"`` (centred RMSD,
        ascending), or a ``SimilarityMeasure_*`` constant.
    :param top: Keep this many matches after sorting; ``None`` or 0 keeps all.
        The truncation only shortens the output, never the work.
    :param selection: Optional :class:`SeriesSelection`; its
        ``include_up_enumerated`` reads the guessed stereo-variant rows too. Its
        ``constant`` must be empty: the store refuses it for a query.
    :param evidence: Also return one row per (reported match, shared R-group),
        ordered by series id, fingerprint id, then R-group SMILES rather than in
        match order.
    :param environment_radius: ``None`` compares stored series; 0 to 5 pools them
        by attachment environment at that radius, as for
        :func:`rank_next_substituents`. Pooled matches report ``series_id`` 0, an
        empty ``constant``, and the profile's ``environment_fingerprint_id`` and
        ``environment``.
    :returns: A :class:`SeriesSimilarityResult`. Its ``environment_radius``
        reads ``-1`` for stored series, where oemmpa's collection read ``None``.
    :raises ValueError: For every documented request-validation failure, with
        the store's message.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.
    """
    request = SeriesSimilarityRequest()
    request.property_name = str(property_name)
    query_series_id, smiles, values = _query_source(series_id, rgroups)
    request.query_series_id = query_series_id
    request.query_variable_smiles = smiles
    request.query_values = values
    request.min_overlap = _integer("min_overlap", min_overlap, 2, _UINT32_MAX)
    request.measure = _measure_constant(measure)
    request.top = 0 if top is None else _integer("top", top, 0, _UINT32_MAX)
    if selection is not None:
        request.selection = _checked_selection(selection)
    request.include_evidence = bool(evidence)
    request.environment_radius = _environment_radius(environment_radius)
    return store.find_similar_series(request)


def series_network(
    store,
    property_name,
    *,
    measure="spearman",
    min_overlap=3,
    top=10,
    threshold=None,
    environment_radius=None,
    selection=None,
    threads=None,
):
    """Build the bounded all-pairs similarity network of the stored series (seams spec 11).

    Every eligible profile (a stored series, or a pooled profile when
    ``environment_radius`` is given) keeps its ``top`` best neighbours by the
    measure among the profiles of its cut count that share at least
    ``min_overlap`` valued R-groups with it, after the threshold; the network is
    the union of those selections as undirected edges. Each profile's
    selections are exactly the first ``top`` matches :func:`find_similar_series`
    returns for it with the same settings. The result does not depend on
    ``threads``.

    :param store: :class:`DuckDBStore`.
    :param property_name: Stored property the profiles are compared on.
    :param measure: ``"spearman"`` (descending) or ``"crmsd"`` (centred RMSD,
        ascending), or a ``SimilarityMeasure_*`` constant.
    :param min_overlap: Minimum shared valued R-groups (at least 2).
    :param top: Neighbours each profile keeps before the union (at least 1).
    :param threshold: Keep only pairs whose Spearman is defined and at least
        this (``"spearman"``), or whose centred RMSD is at most this
        (``"crmsd"``); ``None`` keeps all.
    :param environment_radius: ``None`` for stored series; 0 to 5 pools them by
        attachment environment at that radius, as for
        :func:`rank_next_substituents`.
    :param selection: Optional :class:`SeriesSelection`; ``cut_count`` 0 reads
        every cut count, and profiles of different cut counts never meet. Its
        ``constant`` must be empty: the store refuses it for a query.
    :param threads: Scoring threads; ``None`` uses every CPU.
    :returns: A :class:`SeriesNetworkResult` of the edges and nodes. The
        measure, ``top`` and threshold are the request's, not the result's; its
        ``environment_radius`` reads ``-1`` for stored series, where oemmpa's
        collection read ``None``.
    :raises ValueError: For every documented request-validation failure, with
        the store's message.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.
    """
    request = SeriesNetworkRequest()
    request.property_name = str(property_name)
    request.measure = _measure_constant(measure)
    request.min_overlap = _integer("min_overlap", min_overlap, 2, _UINT32_MAX)
    request.top = _integer("top", top, 1, _UINT32_MAX)
    if threshold is not None:
        request.has_threshold = True
        request.threshold = _threshold(threshold)
    request.environment_radius = _environment_radius(environment_radius)
    if selection is not None:
        request.selection = _checked_selection(selection)
    if threads is None:
        threads = _os.cpu_count() or 1
    request.threads = _integer("threads", threads, 1, _UINT32_MAX)
    return store.build_series_network(request)


def predict_property_delta(store, transform, property_name=None, *, value=None, selection=None,
                           **filters):
    """Predict a property delta from the best stored rule environment of a transform.

    :param store: A :class:`DuckDBStore`.
    :param transform: Transform SMILES, ``from>>to``.
    :param property_name: Property to predict, over the selection's.
    :param value: Starting property value, for ``predicted_value``.
    :param selection: A :class:`RuleSelection`.
    :param filters: :class:`RuleSelection` fields by keyword, over ``selection``.
    :returns: A :class:`RuleEnvironmentPrediction`, without environments.
    :raises ValueError: If no property is named, or for an invalid selection.
    :raises KeyError: If no rule environment of the transform is selected.
    """
    options = _rule_selection(selection, property_name=property_name, **filters)
    if options.property_name is None:
        raise ValueError("property_name is required")
    return predict_rule_environment_delta(
        store.get_rule_environment_statistics(options.property_name), str(transform), options,
        None if value is None else float(value))


def generate_products_from_rule_environments(source, rule_environments, *, store=None,
                                             transform=None, selection=None, min_evidence=None,
                                             skip_unsupported=True, statistics=None,
                                             desalter=None, **filters):
    """Generate products from selected rule environments.

    :param source: SMILES string or OpenEye molecule.
    :param rule_environments: A :class:`DuckDBStore` to select from, or rows
        :func:`find_transform_environments` selected.
    :param store: The store the rows came from; required with rows, which
        hold no store.
    :param transform: Transform SMILES to select from a store.
    :param selection: A :class:`RuleSelection`.
    :param min_evidence: Least evidence a transform needs; ``None`` uses the
        selection's ``min_pairs``.
    :param skip_unsupported: As for :func:`generate_products`.
    :param statistics: Statistics attached to the products, as for
        :func:`generate_products`, or a :class:`RuleEnvironmentStatisticsList`;
        ``None`` attaches the rows' own.
    :param desalter: A :class:`vallis.chem.desalt.Desalter` applied to the
        source first.
    :param filters: :class:`RuleSelection` fields by keyword, over ``selection``.
    :returns: A :class:`GeneratedProductList`.
    :raises TypeError: If rows are given without ``store``.
    :raises ValueError: For an invalid selection or ``min_evidence``.
    :raises InvalidMoleculeError: If the source cannot be read.
    """
    options = _rule_selection(selection, **filters)
    if isinstance(rule_environments, DuckDBStore):
        store = rule_environments
        rows = find_transform_environments(store, transform, selection=options)
    elif store is None:
        raise TypeError(
            "rule-environment rows hold no store: pass the store they came from as store=")
    elif isinstance(rule_environments, RuleEnvironmentStatisticsList):
        rows = rule_environments
    else:
        rows = RuleEnvironmentStatisticsList(list(rule_environments))
    if min_evidence is None:
        min_evidence = options.min_pairs
    if statistics is None:
        statistics = rows
    if isinstance(statistics, RuleEnvironmentStatisticsList):
        statistics = statistics._to_transform_statistics()
    return generate_products(
        source, store._transforms_for_rule_environments(rows), min_evidence=min_evidence,
        skip_unsupported=skip_unsupported, statistics=statistics, desalter=desalter)
%}
