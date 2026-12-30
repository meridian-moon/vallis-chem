// swig/health.i
// SWIG interface file for the vallis.chem.health Python bindings
%module(package="vallis.chem") _health

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/health.h"
#include <oechem.h>
#include <oegrid.h>

#include <stdexcept>

using namespace vallis::chem::health;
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
%include "stdint.i"
%include "exception.i"
%include "std_vector.i"
%include "std_shared_ptr.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::invalid_argument (bad options, 2D input, null suite child) becomes
// ValueError; every other C++ exception becomes RuntimeError.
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

// ============================================================================
// Version macros
// ============================================================================
// health shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Wrapped API
// ============================================================================
// Assessments are held by shared_ptr so Python and C++ suites can share them.
%shared_ptr(vallis::chem::health::Assessment)
%shared_ptr(vallis::chem::health::Suite)
%shared_ptr(vallis::chem::health::ClashAssessment)
%shared_ptr(vallis::chem::health::ValenceAssessment)
%shared_ptr(vallis::chem::health::AtomIntegrityAssessment)
%shared_ptr(vallis::chem::health::LigandBondLengthAssessment)
%shared_ptr(vallis::chem::health::LigandPlanarityAssessment)

// The context borrows a molecule that Python could collect while the context
// lives, so Python gets run(mol) and Assess(ctx) is not wrapped.
%ignore vallis::chem::health::Context;
%ignore vallis::chem::health::ResidueInfo;
%ignore vallis::chem::health::Assessment::Assess;

// Declare the element types before the vector templates, so the templates
// exist when the result structs' vector members are wrapped.
namespace vallis::chem::health {
struct AtomRef;
struct Metric;
struct Point;
struct Finding;
struct Result;
class Assessment;
struct LocatedFinding;
struct AtomSeverity;
struct ResidueSeverity;
} // namespace vallis::chem::health

// Member variables are read by value, so a field such as result.metrics stays
// valid after the result it came from is collected.
%feature("naturalvar", "1");

// Return options by copy for the same reason: a reference into a temporary
// assessment would dangle once Python collects it. (get_children already
// returns a tuple, which std_vector.i builds from a copy.)
%define VALLIS_HEALTH_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
VALLIS_HEALTH_RETURN_COPY(vallis::chem::health::ClashOptions)
VALLIS_HEALTH_RETURN_COPY(vallis::chem::health::AtomIntegrityOptions)
VALLIS_HEALTH_RETURN_COPY(vallis::chem::health::LigandBondLengthOptions)
VALLIS_HEALTH_RETURN_COPY(vallis::chem::health::LigandPlanarityOptions)
// LocatedFinding::finding and AtomSeverity::atom are struct members, which SWIG
// would return as views into a parent that Python may collect first.
VALLIS_HEALTH_RETURN_COPY(vallis::chem::health::Finding)
VALLIS_HEALTH_RETURN_COPY(vallis::chem::health::AtomRef)

// SWIG cannot convert None to an assessment, so check here and raise the
// ValueError that C++ raises for a null child.
%pythonprepend vallis::chem::health::Suite::Suite %{
    if any(child is None for child in children):
        raise ValueError("an assessment suite child is None")
%}

%template(StringVector) std::vector<std::string>;
%template(AtomRefVector) std::vector<vallis::chem::health::AtomRef>;
%template(MetricVector) std::vector<vallis::chem::health::Metric>;
%template(PointVector) std::vector<vallis::chem::health::Point>;
%template(FindingVector) std::vector<vallis::chem::health::Finding>;
%template(ResultVector) std::vector<vallis::chem::health::Result>;
%template(AssessmentVector) std::vector<std::shared_ptr<vallis::chem::health::Assessment>>;
%template(LocatedFindingVector) std::vector<vallis::chem::health::LocatedFinding>;
%template(AtomSeverityVector) std::vector<vallis::chem::health::AtomSeverity>;
%template(ResidueSeverityVector) std::vector<vallis::chem::health::ResidueSeverity>;

%include "vallis/chem/health/result.h"
%include "vallis/chem/health/assessment.h"
%include "vallis/chem/health/suite.h"
%include "vallis/chem/health/assessments/clashes.h"
%include "vallis/chem/health/assessments/valence.h"
%include "vallis/chem/health/assessments/atom_integrity.h"
%include "vallis/chem/health/assessments/ligand_bond_lengths.h"
%include "vallis/chem/health/assessments/ligand_planarity.h"
%include "vallis/chem/health/json.h"
%include "vallis/chem/health/index.h"

%extend vallis::chem::health::Result {
%pythoncode %{
    def to_dict(self):
        """Return this result as a dictionary, parsed from ``to_json(self)``."""
        import json

        return json.loads(to_json(self))
%}
}
