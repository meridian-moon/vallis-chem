// swig/select.i
// SWIG interface file for the vallis.chem.select Python bindings
%module(package="vallis.chem") _select

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper and of the %inline helpers.
%{
#include "vallis/chem/select.h"
#include <oechem.h>

#include <stdexcept>
#include <string>
#include <vector>
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ============================================================================
// Include STL typemaps
// ============================================================================
// SWIG_NO_EXPORT_ITERATOR_METHODS drops the begin/end/rbegin/rend, iterator
// insert/erase and __iter__ wrappers of every container in the module, the
// std::set wrappers (SelectorSet, StringSet) included; it cannot be scoped to
// one template. Each holds a C++ iterator into the container, which a later
// append, resize or erase invalidates. Python then iterates through
// __getitem__, which bounds-checks every step and returns elements by value.
// It must precede the first container include.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "std_vector.i"
%include "std_set.i"
%include "stdint.i"
%include "exception.i"

// ============================================================================
// Exception handling
// ============================================================================
// A selection that fails to parse becomes ValueError, carrying the C++
// message; every other C++ exception becomes RuntimeError.
%exception {
    try {
        $action
    } catch (const vallis::chem::select::SelectionError& e) {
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
// select shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Python naming
// ============================================================================
// Methods are snake_case in Python; classes keep their C++ names.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// The predicate adapters are wrapped without their OEUnaryPredicate base,
// which lives in OpenEye's SWIG runtime and is unknown to this one.
%warnfilter(SWIGWARN_TYPE_UNDEFINED_CLASS) vallis::chem::select::Select;
%warnfilter(SWIGWARN_TYPE_UNDEFINED_CLASS) vallis::chem::select::ResidueSelector;
%warnfilter(SWIGWARN_TYPE_UNDEFINED_CLASS) vallis::chem::select::HasResidueName;
%warnfilter(SWIGWARN_TYPE_UNDEFINED_CLASS) vallis::chem::select::HasAtomName;

%rename(__call__) vallis::chem::select::Select::operator();
%rename(__call__) vallis::chem::select::ResidueSelector::operator();
%rename(__call__) vallis::chem::select::HasResidueName::operator();
%rename(__call__) vallis::chem::select::HasAtomName::operator();

// ============================================================================
// Unwrapped API
// ============================================================================
// Only the Python adapters implement OpenEye's copy protocol.
%ignore vallis::chem::select::Select::CreateCopy;
%ignore vallis::chem::select::ResidueSelector::CreateCopy;
%ignore vallis::chem::select::HasResidueName::CreateCopy;
%ignore vallis::chem::select::HasAtomName::CreateCopy;
// Root would hand Python a reference into a Selection it may collect first.
%ignore vallis::chem::select::Selection::Root;
// The cross-runtime typemaps convert OpenEye arguments but not return values,
// so the adapter returns the Python molecule it holds instead.
%ignore vallis::chem::select::Select::GetMol;
%ignore vallis::chem::select::Predicate;
%ignore vallis::chem::select::Tagger;
%ignore vallis::chem::select::ComponentFlag;
// Parse failures are raised as ValueError, so the class has no Python use.
%ignore vallis::chem::select::SelectionError;
// These return OEAtomBondSet by value; the %inline helpers below return it on
// the heap instead, for the out-typemap to hand to OpenEye's runtime.
%ignore vallis::chem::select::atom_bond_set;
// Python has no assignment operator or move constructor.
%ignore vallis::chem::select::Selection::operator=;
%ignore vallis::chem::select::Select::operator=;
%ignore vallis::chem::select::Selection::Selection(Selection&&);

// The C++ Select holds a reference to its molecule, which Python may collect
// while the Select is still in use. Each Select therefore keeps the Python
// molecule alive: Select(mol, sele) takes args[0], and the copy Select(other)
// takes other's.
%pythonappend vallis::chem::select::Select::Select %{
    self._mol = args[0]._mol if len(args) == 1 else args[0]
%}

// GetSelection returns a copy, so a Selection taken from a Select stays valid
// after the Select is collected.
%typemap(out) const vallis::chem::select::Selection& {
    $result = SWIG_NewPointerObj(new vallis::chem::select::Selection(*$1),
                                 $descriptor(vallis::chem::select::Selection*),
                                 SWIG_POINTER_OWN);
}

// ============================================================================
// Wrapped API
// ============================================================================
// Declare the element type before the set template, so the template exists
// when the functions returning sets of it are wrapped.
namespace vallis::chem::select {
struct Selector;
}

%template(UnsignedIntVector) std::vector<unsigned int>;
%template(SelectorSet) std::set<vallis::chem::select::Selector>;
%template(StringSet) std::set<std::string>;

// The headers document these two classes with C++ examples.
%feature("docstring") vallis::chem::select::Selection "
Parsed selection, which does not change once made.

A selection holds no molecule, so one selection can be used with many.
:func:`parse` makes one; :class:`Select` binds it to a molecule.

Example::

    sele = parse('protein and chain A')
    sele.contains_predicate(PredicateType.AROUND)  # False
    sele.to_canonical()  # normalized form, for comparison
"
%feature("docstring") vallis::chem::select::Selector "
Identifies a residue by name, number, chain and insertion code, or every
residue that fits a pattern.

As text it reads ``NAME:NUMBER:ICODE:CHAIN``. An empty field is a wildcard in
``matches`` and :class:`ResidueSelector`: ``:300::`` is residue 300 of every
chain. One space stands for a blank name, insertion code or chain. Equality,
order and hashing compare the fields as they are.

Example::

    selector = Selector.from_string('ALA:123: :A')
    selector.residue_number  # 123
    selector.to_string()  # 'ALA:123: :A'
    Selector.from_string(':::A').matches(selector)  # True
"

%include "vallis/chem/select/predicate.h"
%include "vallis/chem/select/selection.h"
%include "vallis/chem/select/select.h"
%include "vallis/chem/select/residue_selector.h"
%include "vallis/chem/select/custom_predicates.h"
%include "vallis/chem/select/atom_bond_set.h"

// ============================================================================
// Internal helpers
// ============================================================================
// vallis.chem.select builds select, count and atom_bond_set on these; they are
// not exported from it. The atom-bond-set helpers return a heap set, which
// the OEAtomBondSet* out-typemap hands to a native openeye.oechem object that
// owns it.
%inline %{
std::vector<unsigned int> _select_indices(OEChem::OEMolBase& mol, const std::string& selection) {
    const vallis::chem::select::Select selector(mol, selection);
    std::vector<unsigned int> result;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (selector(*atom)) {
            result.push_back(atom->GetIdx());
        }
    }
    return result;
}

unsigned int _select_count(OEChem::OEMolBase& mol, const std::string& selection) {
    const vallis::chem::select::Select selector(mol, selection);
    unsigned int count = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (selector(*atom)) {
            ++count;
        }
    }
    return count;
}

OEChem::OEAtomBondSet* _atom_bond_set_from_string(OEChem::OEMolBase& mol,
                                                  const std::string& selection) {
    return new OEChem::OEAtomBondSet(vallis::chem::select::atom_bond_set(mol, selection));
}

OEChem::OEAtomBondSet* _atom_bond_set_from_selection(
    OEChem::OEMolBase& mol, const vallis::chem::select::Selection& selection) {
    return new OEChem::OEAtomBondSet(vallis::chem::select::atom_bond_set(mol, selection));
}

OEChem::OEAtomBondSet* _atom_bond_set_from_select(const vallis::chem::select::Select& select) {
    return new OEChem::OEAtomBondSet(vallis::chem::select::atom_bond_set(select));
}
%}

// ============================================================================
// Python extensions
// ============================================================================
%extend vallis::chem::select::Selection {
%pythoncode %{
def __repr__(self):
    return f"Selection('{self.to_canonical()}')"

def __str__(self):
    return self.to_canonical()
%}
}

%extend vallis::chem::select::Select {
%pythoncode %{
def __repr__(self):
    return f"Select('{self.get_selection().to_canonical()}')"
%}
}

%extend vallis::chem::select::Selector {
%pythoncode %{
def __repr__(self):
    return f"Selector('{self.to_string()}')"

def __str__(self):
    return self.to_string()

def __hash__(self):
    return hash(
        (self.name, self.residue_number, self.any_residue_number, self.chain, self.insert_code)
    )
%}
}
