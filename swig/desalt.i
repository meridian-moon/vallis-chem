// swig/desalt.i
// SWIG interface file for the vallis.chem.desalt Python bindings
%module(package="vallis.chem") _desalt

// %include below only parses declarations; this block makes them visible to
// the compiler of the generated wrapper.
%{
#include "vallis/chem/desalt.h"
#include <oechem.h>

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

/* Python exception objects, created on the first %init. Module-level statics:
   the interpreter owns the references for the life of the process.

   Sharing one set of classes across every interpreter makes this module unsafe
   under subinterpreters, as in grid.i. */
static PyObject* g_desalt_error = NULL;
static PyObject* g_pattern_file_error = NULL;
static PyObject* g_invalid_pattern_error = NULL;

/* Create one exception class, or reuse the cached one, then bind it on the
   module being executed. Returns 0 on success, or -1 with a Python error
   already set.

   SWIG emits %init into a Py_mod_exec slot that can run more than once per
   process: dropping the desalt keys from sys.modules and importing again is
   enough. Reusing the cached object keeps an `except` clause bound before the
   second import catching what %exception raises after it.

   PyModule_AddObjectRef does not steal, so the module takes its own reference
   and the static keeps the one PyErr_NewExceptionWithDoc returned. */
static int vallis_desalt_add_exception(PyObject* module, const char* qualified_name,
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
    /* SWIG emits this block into SWIG_mod_exec, a Py_mod_exec slot returning
       int -- 0 for success, -1 for failure. Returning NULL here would be 0,
       i.e. a successful import with NULL exception statics. */
    if (vallis_desalt_add_exception(m, "vallis.chem.desalt.DesaltError", "DesaltError",
                                    "Base class of all desalt errors.", NULL,
                                    &g_desalt_error) < 0) {
        return -1;
    }
    if (vallis_desalt_add_exception(m, "vallis.chem.desalt.PatternFileError", "PatternFileError",
                                    "Raised when a salt or solvent pattern file cannot be opened.",
                                    g_desalt_error, &g_pattern_file_error) < 0) {
        return -1;
    }
    if (vallis_desalt_add_exception(m, "vallis.chem.desalt.InvalidPatternError",
                                    "InvalidPatternError",
                                    "Raised when a SMARTS line in a pattern file fails to parse.",
                                    g_desalt_error, &g_invalid_pattern_error) < 0) {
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
// insert/erase and __iter__ wrappers of the vector class. Each holds a C++
// iterator into the vector, which a later append, resize or erase invalidates.
// Python then iterates through __getitem__, which bounds-checks every step and
// returns elements by value. It must precede the first container include.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "std_vector.i"
%include "stdint.i"
%include "exception.i"

%template(StringVector) std::vector<std::string>;

// ============================================================================
// Exception handling
// ============================================================================
// The desalt exceptions become the module's own classes, created in %init
// above; every other C++ exception becomes RuntimeError. The base class comes
// last, or it would catch the other two.
%exception {
    try {
        $action
    } catch (const vallis::chem::desalt::PatternFileError& e) {
        PyErr_SetString(g_pattern_file_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::desalt::InvalidPatternError& e) {
        PyErr_SetString(g_invalid_pattern_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::desalt::DesaltError& e) {
        PyErr_SetString(g_desalt_error, e.what());
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

%pythoncode %{
import os

# The exception classes are created in the extension module's init function.
# SWIG's proxy module does not mirror arbitrary extension attributes, so alias
# them here; vallis/chem/desalt/__init__.py re-exports from this module.
DesaltError = _desalt_ext.DesaltError
PatternFileError = _desalt_ext.PatternFileError
InvalidPatternError = _desalt_ext.InvalidPatternError


class DesaltResult:
    """Outcome of desalting a molecule.

    :ivar mol: The surviving molecule (an empty molecule when every component
        matched a salt or solvent pattern).
    :ivar stripped_names: Names of the patterns that removed a component.
    """

    # The class is public only through the package that re-exports it.
    __module__ = "vallis.chem.desalt"
    __slots__ = ("mol", "stripped_names")

    def __init__(self, mol, stripped_names):
        self.mol = mol
        self.stripped_names = stripped_names

    def __repr__(self):
        return (
            f"DesaltResult(stripped_names={self.stripped_names!r}, "
            f"mol=<{type(self.mol).__name__}>)"
        )
%}

// ============================================================================
// Version macros
// ============================================================================
// desalt shares libvallis_chem's version, so the macros come from the one
// header that defines it rather than from a second copy here.
%include "vallis/chem/io/version.h"

// ============================================================================
// Python naming
// ============================================================================
// Methods are snake_case in Python; classes keep their C++ names.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// ============================================================================
// Unwrapped API
// ============================================================================
// SaltPattern holds an OESubSearch and DesaltResult an OEGraphMol, and neither
// can cross into OpenEye's own SWIG runtime. The %extend block below replaces
// everything that takes or returns them.
%ignore vallis::chem::desalt::SaltPattern;
%ignore vallis::chem::desalt::DesaltResult;
%ignore vallis::chem::desalt::load_salt_patterns;
%ignore vallis::chem::desalt::bundled_salt_patterns;
%ignore vallis::chem::desalt::bundled_solvent_patterns;
// By exact signature, because a broader %ignore would also drop the
// constructor that %extend adds. The default value belongs to the signature:
// without it SWIG still wraps the one-argument overload.
%ignore vallis::chem::desalt::Desalter::Desalter(std::vector<SaltPattern>, bool = false);
%ignore vallis::chem::desalt::Desalter::FromFiles;
%ignore vallis::chem::desalt::Desalter::WithBundledPatterns;
%ignore vallis::chem::desalt::Desalter::Desalt;
// Python reads these two as properties.
%ignore vallis::chem::desalt::Desalter::PatternCount;
%ignore vallis::chem::desalt::Desalter::IsAggressive;

// ============================================================================
// Wrapped API
// ============================================================================
// Setting any public attribute of a Desalter raises AttributeError.
%pythonnondynamic vallis::chem::desalt::Desalter;

%feature("docstring") vallis::chem::desalt::Desalter "
Immutable remover of salt and solvent components.

A component is removed when one pattern matches all of its heavy atoms. A bare
``Desalter()`` uses the salt patterns compiled into the library, so the common
case needs no data files. The settings are fixed at construction; build a new
``Desalter`` to change them.

:param salt_file: Path of a salt pattern file (``str``, ``bytes`` or
    :class:`os.PathLike`), or ``None`` for the bundled salts.
:param solvent_file: Path of a solvent pattern file, or ``None``. A path
    replaces the bundled solvents and implies ``strip_solvents=True``; an empty
    path adds no solvent patterns.
:param strip_solvents: Also strip solvent components, with the bundled solvents
    unless ``solvent_file`` is given. Off by default, because removing a solvate
    is a scientific choice.
:param aggressive: Strip matching components even from single-component inputs,
    which can empty the molecule.
:raises TypeError: If a file argument is not a path, or if its name is not valid
    UTF-8.
:raises PatternFileError: If a pattern file cannot be opened, or if its path
    names a directory or contains an embedded NUL.
:raises InvalidPatternError: If a pattern file has a malformed SMARTS line.
";

%extend vallis::chem::desalt::Desalter {
    Desalter(bool custom_salts, const std::string& salt_path, bool strip_solvents,
             bool custom_solvents, const std::string& solvent_path, bool aggressive) {
        namespace desalt = vallis::chem::desalt;
        std::vector<desalt::SaltPattern> patterns = custom_salts
                                                        ? desalt::load_salt_patterns(salt_path)
                                                        : desalt::bundled_salt_patterns();
        /* An empty custom path means "no solvents", as in Desalter::FromFiles. */
        if (strip_solvents && !(custom_solvents && solvent_path.empty())) {
            std::vector<desalt::SaltPattern> solvents =
                custom_solvents ? desalt::load_salt_patterns(solvent_path)
                                : desalt::bundled_solvent_patterns();
            for (desalt::SaltPattern& solvent : solvents) {
                patterns.push_back(std::move(solvent));
            }
        }
        return new desalt::Desalter(std::move(patterns), aggressive);
    }

    /* Python allocates `out` and C++ fills it: a molecule created here could
       not be handed to OpenEye's own SWIG runtime. */
    std::vector<std::string> _desalt_into(const OEChem::OEMolBase& mol,
                                          OEChem::OEMolBase& out) const {
        vallis::chem::desalt::DesaltResult result = $self->Desalt(mol);
        out.Clear();
        OEChem::OEAddMols(out, result.mol);
        out.SetTitle(result.mol.GetTitle());
        return result.stripped_names;
    }

    std::size_t _pattern_count() const { return $self->PatternCount(); }

    bool _is_aggressive() const { return $self->IsAggressive(); }

%pythoncode %{
# Replaces the generated __init__, whose parameters are the plain C++ values.
def __init__(self, salt_file=None, solvent_file=None, strip_solvents=False, aggressive=False):
    custom_salts = salt_file is not None
    custom_solvents = solvent_file is not None
    _desalt_ext.Desalter_swiginit(self, _desalt_ext.new_Desalter(
        custom_salts,
        os.fsdecode(salt_file) if custom_salts else "",
        bool(strip_solvents) or custom_solvents,
        custom_solvents,
        os.fsdecode(solvent_file) if custom_solvents else "",
        bool(aggressive),
    ))

def desalt(self, mol):
    """Remove the salt components, and the solvents if enabled, from a molecule.

    :param mol: An OpenEye molecule with any number of disconnected components.
        It is not modified.
    :returns: A :class:`DesaltResult` with the surviving molecule, a new
        ``OEGraphMol``, and the names of the patterns that removed a component.
        The molecule keeps the input's title, SD data and generic data. For an
        ``OEMol`` that includes the data of the active conformer and not that of
        the others. When every component matched, only the title remains.
    :raises TypeError: If ``mol`` is not an OpenEye molecule.
    """
    # Imported here so that importing vallis.chem.desalt loads no openeye module.
    from openeye import oechem

    out = oechem.OEGraphMol()
    names = self._desalt_into(mol, out)
    return DesaltResult(mol=out, stripped_names=list(names))

@property
def pattern_count(self):
    """Number of loaded salt and solvent patterns."""
    return self._pattern_count()

@property
def aggressive(self):
    """Whether single-component inputs are desalted."""
    return self._is_aggressive()
%}
}

%include "vallis/chem/desalt/desalter.h"
