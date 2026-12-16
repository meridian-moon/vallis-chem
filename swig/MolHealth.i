// swig/MolHealth.i
// SWIG interface file for the vallis.chem.MolHealth Python bindings
%module(package="vallis.chem") _MolHealth

%{
#include "vallis/chem/MolHealth/MolHealth.h"
#include <oechem.h>
#include <oegrid.h>

#include <stdexcept>

using namespace Vallis::MolHealth;
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ============================================================================
// Include STL typemaps
// ============================================================================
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
// MolHealth shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/MolIO/version.h"

// ============================================================================
// Wrapped API
// ============================================================================
// Assessments are held by shared_ptr so Python and C++ suites can share them.
%shared_ptr(Vallis::MolHealth::Assessment)
%shared_ptr(Vallis::MolHealth::AssessmentSuite)
%shared_ptr(Vallis::MolHealth::ClashAssessment)
%shared_ptr(Vallis::MolHealth::ValenceAssessment)
%shared_ptr(Vallis::MolHealth::AtomIntegrityAssessment)
%shared_ptr(Vallis::MolHealth::LigandBondLengthAssessment)
%shared_ptr(Vallis::MolHealth::LigandPlanarityAssessment)

// The context borrows a molecule that Python could collect while the context
// lives, so Python calls Run(mol) instead of Assess(ctx).
%ignore Vallis::MolHealth::StructureContext;
%ignore Vallis::MolHealth::ResidueInfo;
%ignore Vallis::MolHealth::Assessment::Assess;

// Declare the element types before the vector templates, so the templates
// exist when the result structs' vector members are wrapped.
namespace Vallis {
namespace MolHealth {
struct AtomRef;
struct Metric;
struct Point;
struct Finding;
struct AssessmentResult;
class Assessment;
struct LocatedFinding;
struct AtomSeverity;
struct ResidueSeverity;
}
}

// Member variables are read by value, so a field such as result.metrics stays
// valid after the result it came from is collected.
%feature("naturalvar", "1");

// Return options by copy for the same reason: a reference into a temporary
// assessment would dangle once Python collects it. (GetChildren already
// returns a tuple, which std_vector.i builds from a copy.)
%define MOLHEALTH_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
MOLHEALTH_RETURN_COPY(Vallis::MolHealth::ClashOptions)
MOLHEALTH_RETURN_COPY(Vallis::MolHealth::AtomIntegrityOptions)
MOLHEALTH_RETURN_COPY(Vallis::MolHealth::LigandBondLengthOptions)
MOLHEALTH_RETURN_COPY(Vallis::MolHealth::LigandPlanarityOptions)
// LocatedFinding::finding and AtomSeverity::atom are struct members, which SWIG
// would return as views into a parent that Python may collect first.
MOLHEALTH_RETURN_COPY(Vallis::MolHealth::Finding)
MOLHEALTH_RETURN_COPY(Vallis::MolHealth::AtomRef)

// SWIG cannot convert None to an assessment, so check here and raise the
// ValueError that C++ raises for a null child.
%pythonprepend Vallis::MolHealth::AssessmentSuite::AssessmentSuite %{
    if any(child is None for child in children):
        raise ValueError("an assessment suite child is None")
%}

%template(StringVector) std::vector<std::string>;
%template(AtomRefVector) std::vector<Vallis::MolHealth::AtomRef>;
%template(MetricVector) std::vector<Vallis::MolHealth::Metric>;
%template(PointVector) std::vector<Vallis::MolHealth::Point>;
%template(FindingVector) std::vector<Vallis::MolHealth::Finding>;
%template(AssessmentResultVector) std::vector<Vallis::MolHealth::AssessmentResult>;
%template(AssessmentVector) std::vector<std::shared_ptr<Vallis::MolHealth::Assessment>>;
%template(LocatedFindingVector) std::vector<Vallis::MolHealth::LocatedFinding>;
%template(AtomSeverityVector) std::vector<Vallis::MolHealth::AtomSeverity>;
%template(ResidueSeverityVector) std::vector<Vallis::MolHealth::ResidueSeverity>;

%include "vallis/chem/MolHealth/result.h"
%include "vallis/chem/MolHealth/assessment.h"
%include "vallis/chem/MolHealth/suite.h"
%include "vallis/chem/MolHealth/assessments/clashes.h"
%include "vallis/chem/MolHealth/assessments/valence.h"
%include "vallis/chem/MolHealth/assessments/atom_integrity.h"
%include "vallis/chem/MolHealth/assessments/ligand_bond_lengths.h"
%include "vallis/chem/MolHealth/assessments/ligand_planarity.h"
%include "vallis/chem/MolHealth/json.h"
%include "vallis/chem/MolHealth/index.h"

%extend Vallis::MolHealth::AssessmentResult {
%pythoncode %{
    def to_dict(self):
        """Return this result as a dictionary, parsed from ``to_json(self)``."""
        import json

        return json.loads(to_json(self))
%}
}
