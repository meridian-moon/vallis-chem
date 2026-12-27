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
// conversion (std::optional, std::map, std::set, a vector with no %template,
// the desalter pointer). SWIG
// would return an opaque view that dangles once Python collects the owner. The
// tasks that give each its Python shape lift the ignore.
%ignore vallis::chem::mmpa::Analyzer::GetDesalter;
%ignore vallis::chem::mmpa::Analyzer::GetMolecules;
%ignore vallis::chem::mmpa::Analyzer::GetExternalIds;
%ignore vallis::chem::mmpa::Analyzer::GetProperties;
%ignore vallis::chem::mmpa::Analyzer::GetInputSmiles;
%ignore vallis::chem::mmpa::GeneratedProduct::GetKnownProductIds;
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
