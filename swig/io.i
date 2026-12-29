// swig/io.i
// SWIG interface file for the vallis.chem.io Python bindings
%module(package="vallis.chem") _io

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/io.h"
#include <oechem.h>
#include <cstring>
#include <exception>
#include <memory>
#include <stdexcept>
#include <oegrid.h>
#include <oesystem.h>

using namespace vallis::chem::io;
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ---- Grid-list input typemaps (cross-runtime) ----
// Convert a Python sequence of native openeye.oegrid.OEScalarGrid objects into a
// std::vector of (const) OEScalarGrid* by extracting each element's underlying
// pointer with the same proven primitives the single-grid typemaps use. We do
// NOT use SWIG %template vectors here: SWIG has no native knowledge of the
// cross-runtime OEScalarGrid type, and the OEScalarGrid* out-typemap transfers
// ownership (wrong for a borrowed vector element). Building the vector by hand
// keeps ownership with Python and lets the reader fill the caller's grids
// in-place (fill-through).
%typemap(in) const std::vector<OESystem::OEScalarGrid*>&
        (std::vector<OESystem::OEScalarGrid*> tmp, PyObject* keepalive = NULL) {
    // Materialize the sequence into a real tuple (keepalive) so every element
    // stays alive for the duration of the C++ call. Extracting a raw C++ pointer
    // and DECREF-ing the element first would be unsafe for a sequence whose
    // __getitem__ returns a fresh owning wrapper each call (the only reference
    // would drop and the pointer would dangle). PySequence_Tuple also rejects
    // non-sequences and reports a size error for us.
    keepalive = PySequence_Tuple($input);
    if (!keepalive) SWIG_exception_fail(SWIG_TypeError, "Expected a sequence of OEScalarGrid.");
    Py_ssize_t n = PyTuple_GET_SIZE(keepalive);
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject* item = PyTuple_GET_ITEM(keepalive, i);  // borrowed (keepalive owns it)
        if (!_vallis_is_oescalargrid(item)) {
            Py_DECREF(keepalive); keepalive = NULL;
            SWIG_exception_fail(SWIG_TypeError, "Expected OEScalarGrid in sequence.");
        }
        void* p = _vallis_extract_oescalargrid(item);
        if (!p) {
            Py_DECREF(keepalive); keepalive = NULL;
            if (PyErr_Occurred()) SWIG_fail;  // keep the extractor's TypeError
            SWIG_exception_fail(SWIG_RuntimeError, "failed to extract grid pointer");
        }
        tmp.push_back(reinterpret_cast<OESystem::OEScalarGrid*>(p));
    }
    $1 = &tmp;
}
// Free the keepalive tuple after the wrapped call has consumed the pointers.
// Null-out on the in-typemap error paths above makes this a safe no-op there.
%typemap(freearg) const std::vector<OESystem::OEScalarGrid*>& {
    Py_XDECREF(keepalive$argnum);
}

%typemap(in) const std::vector<const OESystem::OEScalarGrid*>&
        (std::vector<const OESystem::OEScalarGrid*> tmp, PyObject* keepalive = NULL) {
    // See the non-const overload above: hold a tuple reference so no element is
    // freed before the C++ call reads its extracted pointer.
    keepalive = PySequence_Tuple($input);
    if (!keepalive) SWIG_exception_fail(SWIG_TypeError, "Expected a sequence of OEScalarGrid.");
    Py_ssize_t n = PyTuple_GET_SIZE(keepalive);
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject* item = PyTuple_GET_ITEM(keepalive, i);  // borrowed (keepalive owns it)
        if (!_vallis_is_oescalargrid(item)) {
            Py_DECREF(keepalive); keepalive = NULL;
            SWIG_exception_fail(SWIG_TypeError, "Expected OEScalarGrid in sequence.");
        }
        void* p = _vallis_extract_oescalargrid(item);
        if (!p) {
            Py_DECREF(keepalive); keepalive = NULL;
            if (PyErr_Occurred()) SWIG_fail;  // keep the extractor's TypeError
            SWIG_exception_fail(SWIG_RuntimeError, "failed to extract grid pointer");
        }
        tmp.push_back(reinterpret_cast<const OESystem::OEScalarGrid*>(p));
    }
    $1 = &tmp;
}
%typemap(freearg) const std::vector<const OESystem::OEScalarGrid*>& {
    Py_XDECREF(keepalive$argnum);
}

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

// ============================================================================
// Exception handling
// ============================================================================
// Python exception objects populated at module-load time via %init below.
// The %exception block raises the most-specific Python subclass that matches
// the C++ type, falling back to RuntimeError for foreign std::exceptions.
%{
static PyObject* _io_py_Error        = nullptr;
static PyObject* _io_py_FormatError  = nullptr;
static PyObject* _io_py_FileError    = nullptr;

/// Install the Python exception classes so %exception can raise them.
/// Called once from %pythoncode at module-import time.
static void _io_set_exception_types(PyObject* err,
                                      PyObject* fmt_err,
                                      PyObject* file_err) {
    Py_XINCREF(err);      _io_py_Error       = err;
    Py_XINCREF(fmt_err);  _io_py_FormatError = fmt_err;
    Py_XINCREF(file_err); _io_py_FileError   = file_err;
}
%}

%inline %{
void _install_exception_types(PyObject* err,
                              PyObject* fmt_err,
                              PyObject* file_err) {
    _io_set_exception_types(err, fmt_err, file_err);
}
%}

%exception {
    try {
        $action
    } catch (const vallis::chem::io::FormatError& e) {
        PyErr_SetString(_io_py_FormatError, e.what());
        SWIG_fail;
    } catch (const vallis::chem::io::FileError& e) {
        PyErr_SetString(_io_py_FileError, e.what());
        SWIG_fail;
    } catch (const vallis::chem::io::Error& e) {
        PyErr_SetString(_io_py_Error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::io::HandoffKindError& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

// ============================================================================
// Additional STL typemaps
// ============================================================================
%include "std_vector.i"

// ============================================================================
// Version macros
// ============================================================================
// The one definition lives in version.h, which vrzn keeps current.
%include "vallis/chem/io/version.h"

// ============================================================================
// Header includes for SWIG compilation
// ============================================================================
%{
#include "vallis/chem/io.h"
#include "vallis/chem/io/format_handler.h"
#include "vallis/chem/io/format_registry.h"
#include "vallis/chem/io/oechem_config.h"
using namespace vallis::chem::io;

// Force the linker to include the built-in handlers' objects from
// libvallis_chem so that their VALLIS_IO_REGISTER_FORMAT static initializers run.
namespace vallis::chem::io { void io_force_link_oechem_handler(); void io_force_link_cube_handler(); void io_force_link_fchk_handler(); void io_force_link_mmcif_handler(); void force_link_maestro_handler(); }
static struct _IoForceLink {
    _IoForceLink() {
        vallis::chem::io::io_force_link_oechem_handler();
        vallis::chem::io::io_force_link_cube_handler();
        vallis::chem::io::io_force_link_fchk_handler();
        vallis::chem::io::io_force_link_mmcif_handler();
        vallis::chem::io::force_link_maestro_handler();
    }
} _io_force_link;
%}

// ============================================================================
// FormatInfo struct
// ============================================================================
namespace vallis::chem::io {

/// \brief One molecule file format and what this build can do with it.
struct FormatInfo {
    /// Format name.
    std::string name;
    /// File extensions, each with its leading dot.
    std::vector<std::string> extensions;
    /// Short description of the format.
    std::string description;
    /// Whether files of this format can be read.
    bool supports_read;
    /// Whether files of this format can be written.
    bool supports_write;
    /// Whether the format has a threaded reader.
    bool supports_threaded_read;
    /// Whether the format has a threaded writer.
    bool supports_threaded_write;
};

}  // namespace vallis::chem::io

// Template instantiations for STL containers
%template(FormatInfoVector) std::vector<vallis::chem::io::FormatInfo>;
%template(StringVector) std::vector<std::string>;

// ============================================================================
// FormatRegistry (limited API for Python)
// ============================================================================
namespace vallis::chem::io {

class FormatRegistry {
public:
    static FormatRegistry& Instance();
    std::vector<FormatInfo> Formats() const;

private:
    FormatRegistry();
};

}  // namespace vallis::chem::io

// ============================================================================
// OEChem config structs
// ============================================================================
namespace vallis::chem::io {
namespace oechem {

const unsigned int CONF_TEST_DEFAULT = 0;
const unsigned int CONF_TEST_OMEGA = 1;
const unsigned int CONF_TEST_ABSOLUTE = 2;
const unsigned int CONF_TEST_ISOMERIC = 3;
const unsigned int CONF_TEST_ABS_CANONICAL = 4;

/// \brief OEChem settings for reading: the format, its input flavor and the conformer test.
struct ReaderConfig {
    /// ``oechem.OEFormat_*`` constant; 0 takes the format from the file name.
    unsigned int format;
    /// Format that ``iflavor`` applies to; 0 is the format being read.
    unsigned int iflavor_format;
    /// ``oechem.OEIFlavor_*`` flags; 0 keeps the format's default flavor.
    unsigned int iflavor;
    /// How records are grouped into conformers, one of the ``CONF_TEST_*`` constants.
    ///
    /// With ``CONF_TEST_DEFAULT`` every record is a molecule of its own. The
    /// setting has no effect when reading into an ``OEGraphMol``.
    unsigned int conf_test;
};

/// \brief OEChem settings for writing: the format and its output flavor.
struct WriterConfig {
    /// ``oechem.OEFormat_*`` constant; 0 takes the format from the file name.
    unsigned int format;
    /// Format that ``oflavor`` applies to; 0 is the format being written.
    unsigned int oflavor_format;
    /// ``oechem.OEOFlavor_*`` flags; 0 keeps the format's default flavor.
    unsigned int oflavor;
};

}  // namespace oechem
}  // namespace vallis::chem::io

// ============================================================================
// Chains
// ============================================================================
// A chain the molecule lacks and a name it cannot take are bad arguments, so
// std::invalid_argument is a ValueError here; elsewhere in this module it stays a
// RuntimeError.
%define IO_CHAIN_FUNCTION(NAME)
%feature("kwargs") NAME;
%feature("compactdefaultargs") NAME;
%exception NAME {
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const vallis::chem::io::FormatError& e) {
        PyErr_SetString(_io_py_FormatError, e.what());
        SWIG_fail;
    } catch (const vallis::chem::io::Error& e) {
        PyErr_SetString(_io_py_Error, e.what());
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef
IO_CHAIN_FUNCTION(vallis::chem::io::rename_chains)
IO_CHAIN_FUNCTION(vallis::chem::io::remove_chains)

%include "sequence_in.i"
VALLIS_CHAIN_ARGUMENTS

// Python passes an enumerator as an int, so a value outside the enumeration is
// refused here.
%typemap(check) vallis::chem::io::AttachedAnnotations {
    if (static_cast<int>($1) < 0 ||
        static_cast<int>($1) > static_cast<int>(vallis::chem::io::AttachedAnnotations::REWRITE)) {
        SWIG_exception_fail(
            SWIG_ValueError,
            "in method '$symname', argument $argnum is not a value of AttachedAnnotations");
    }
}

%include "vallis/chem/io/chains.h"

// ============================================================================
// Assemblies and symmetry mates
// ============================================================================
// crystal_symmetry and symmetry_images are C++ only. The results come back as
// plain tuples and lists, which the package turns into NamedTuples: ChainCopy
// holds a geometry.RigidTransform, which the geometry extension alone wraps,
// and nothing here refers into a C++ object.
IO_CHAIN_FUNCTION(vallis::chem::io::_list_assemblies)
IO_CHAIN_FUNCTION(vallis::chem::io::_expand_assembly)
IO_CHAIN_FUNCTION(vallis::chem::io::_symmetry_mates)

%{
#include "vallis/chem/io/assembly.h"
#include "vallis/chem/io/symmetry.h"

namespace vallis::chem::io {
namespace {

/// New reference to a str, or nullptr with the Python error set.
PyObject* assembly_text(const std::string& text) {
    return PyUnicode_FromStringAndSize(text.data(), static_cast<Py_ssize_t>(text.size()));
}

/// New reference to a list of \p values converted by \p convert, which returns a new reference or
/// nullptr; nullptr with the Python error set when one fails.
template <typename T, typename Convert>
PyObject* assembly_list(const std::vector<T>& values, Convert convert) {
    PyObject* list = PyList_New(static_cast<Py_ssize_t>(values.size()));
    if (list == nullptr) return nullptr;
    for (std::size_t i = 0; i < values.size(); ++i) {
        PyObject* item = convert(values[i]);
        if (item == nullptr) {
            Py_DECREF(list);
            return nullptr;
        }
        PyList_SetItem(list, static_cast<Py_ssize_t>(i), item);
    }
    return list;
}

PyObject* assembly_texts(const std::vector<std::string>& values) {
    return assembly_list(values, assembly_text);
}

PyObject* assembly_numbers(const std::array<double, 3>& values) {
    return Py_BuildValue("[ddd]", values[0], values[1], values[2]);
}

/// (chain, source, operation, rotation, translation) for each copy.
PyObject* chain_copies(const std::vector<ChainCopy>& copies) {
    return assembly_list(copies, [](const ChainCopy& c) -> PyObject* {
        const auto& r = c.transform.rotation;
        PyObject* rotation =
            Py_BuildValue("[[ddd][ddd][ddd]]", r[0][0], r[0][1], r[0][2], r[1][0], r[1][1],
                          r[1][2], r[2][0], r[2][1], r[2][2]);
        if (rotation == nullptr) return nullptr;
        return Py_BuildValue("(NNNNN)", assembly_text(c.chain), assembly_text(c.source),
                             assembly_text(c.operation), rotation,
                             assembly_numbers(c.transform.translation));
    });
}

}  // namespace
}  // namespace vallis::chem::io
%}

%inline %{
namespace vallis::chem::io {
// (id, author_unit, software_unit, [(chains, operations), ...]) for each assembly.
PyObject* _list_assemblies(const OEChem::OEMolBase& mol) {
    const std::vector<AssemblyInfo> assemblies = list_assemblies(mol);
    return assembly_list(assemblies, [](const AssemblyInfo& a) -> PyObject* {
        PyObject* parts = assembly_list(a.parts, [](const AssemblyPart& p) -> PyObject* {
            PyObject* chains = assembly_texts(p.chains);
            PyObject* operations = chains == nullptr ? nullptr : assembly_texts(p.operations);
            if (operations == nullptr) {
                Py_XDECREF(chains);
                return nullptr;
            }
            return Py_BuildValue("(NN)", chains, operations);
        });
        if (parts == nullptr) return nullptr;
        return Py_BuildValue("(NNNN)", assembly_text(a.id), assembly_text(a.author_unit),
                             assembly_text(a.software_unit), parts);
    });
}

// (chain, source, operation, rotation, translation) for each chain of the result.
PyObject* _expand_assembly(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                           const std::string& id, bool short_names) {
    return chain_copies(
        expand_assembly(mol, result, id, short_names ? CopyNames::SHORT : CopyNames::NUMBERED));
}

// As _expand_assembly, for the symmetry mates within distance.
PyObject* _symmetry_mates(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                          double distance, bool short_names) {
    return chain_copies(symmetry_mates(mol, result, distance,
                                       short_names ? CopyNames::SHORT : CopyNames::NUMBERED));
}
}  // namespace vallis::chem::io
%}

// ============================================================================
// In-memory serialization (Capability A)
// ============================================================================
%{
#include "vallis/chem/io/serialize.h"
%}

// Binary-safe payload type: a std::string carrying raw bytes. Distinct typemaps
// convert it to/from Python `bytes`, never `str`. These attach only to the
// specially-named vallis::chem::io::Bytes typedef, so the default std::string<->str mapping
// used elsewhere in this module is untouched.
%typemap(out) vallis::chem::io::Bytes {
    $result = PyBytes_FromStringAndSize($1.data(), (Py_ssize_t)$1.size());
}
%typemap(in) const vallis::chem::io::Bytes& (vallis::chem::io::Bytes tmp) {
    char* buf = nullptr; Py_ssize_t len = 0;
    if (PyBytes_AsStringAndSize($input, &buf, &len) != 0) SWIG_fail;
    // The copy runs in the input typemap, before the %exception try/catch wraps
    // the wrapped call, so a std::bad_alloc/length_error from a huge payload
    // would otherwise escape uncaught through the Python C API and abort. Convert
    // it to a Python exception here instead.
    try {
        tmp.assign(buf, (size_t)len);
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
        SWIG_fail;
    } catch (const std::exception& e) {
        PyErr_SetString(PyExc_ValueError, e.what());
        SWIG_fail;
    }
    $1 = &tmp;
}
// The `in` typemap above uses a stack-local buffer, so nothing needs freeing.
// Override the default std_string freearg (reached via the Bytes->std::string
// typedef) which would reference an undeclared res$argnum for this type.
%typemap(freearg) const vallis::chem::io::Bytes& "";

%{
#include <optional>

namespace vallis::chem::io {

/// \brief Raised for a hand-off kind other than "mc" or "graph".
///
/// %exception maps it to ValueError; every other std::invalid_argument keeps
/// its RuntimeError mapping.
class HandoffKindError : public std::invalid_argument {
public:
    using std::invalid_argument::invalid_argument;
};

namespace {

const char* const HANDOFF_FAILED = "io: static-build molecule hand-off failed";

/// \brief A molecule owned by this module's OEChem, for the static-build
/// hand-off.
///
/// On a static OpenEye link, _io_ext and Python's openeye.oechem are separate
/// OEChem copies whose tag registries give the same name different integers,
/// so a molecule touched by both holds data neither side can find. The
/// hand-off keeps each molecule on one side: C++ reads into or writes from a
/// HandoffMol, and the molecule crosses the boundary as OEB bytes. The kind
/// names the caller's molecule class: "mc" builds an OEMol, so the sources'
/// and sinks' OEMCMolBase dispatch (conf_test, conformer titles and data)
/// runs as it does for a Python OEMol on a shared build; "graph" builds an
/// OEGraphMol.
class HandoffMol {
public:
    explicit HandoffMol(const std::string& kind) {
        if (kind == "mc") {
            mc_.emplace();
        } else if (kind == "graph") {
            graph_.emplace();
        } else {
            throw HandoffKindError("io: unknown molecule kind '" + kind +
                                   "' (expected \"mc\" or \"graph\")");
        }
    }

    /// \brief The molecule, for sources, sinks and serializers.
    ///
    /// For "mc" this is the OEMCMolBase itself seen through its OEMolBase
    /// base, the same object a Python OEMol hands over on a shared build:
    /// sources and sinks dynamic_cast it back to OEMCMolBase, so conformers
    /// and their titles and data are kept.
    OEChem::OEMolBase& Mol() {
        if (mc_) return static_cast<OEChem::OEMolBase&>(mc_->MCMol());
        return graph_->SCMol();
    }

    /// \brief Encode the molecule as OEB.
    /// \throws FormatError When OEChem cannot encode it.
    std::string Encode() const {
        std::string data;
        const bool ok =
            mc_ ? OEChem::OEWriteMolToString(data, OEChem::OEFormat::OEB, false, mc_->MCMol())
                : OEChem::OEWriteMolToString(data, OEChem::OEFormat::OEB, false, graph_->SCMol());
        if (!ok) throw FormatError(HANDOFF_FAILED);
        return data;
    }

    /// \brief Replace the molecule with one decoded from OEB.
    /// \throws FormatError When `data` is not an OEB molecule.
    void Decode(const std::string& data) {
        const bool ok =
            mc_ ? OEChem::OEReadMolFromString(mc_->MCMol(), OEChem::OEFormat::OEB, false, data)
                : OEChem::OEReadMolFromString(graph_->SCMol(), OEChem::OEFormat::OEB, false, data);
        if (ok) return;
        // OEChem reports an atomless molecule as a failed read even after
        // decoding its title and data, and shared builds write such
        // molecules, so accept one that re-encodes to exactly these bytes.
        // This assumes the SDK linked here and the openeye-toolkits wheel
        // that produced `data` are the same version.
        if (Mol().NumAtoms() == 0 && Encode() == data) return;
        throw FormatError(HANDOFF_FAILED);
    }

private:
    std::optional<OEChem::OEMol> mc_;
    std::optional<OEChem::OEGraphMol> graph_;
};

/// \brief New reference to a Python bytes object holding `data`.
PyObject* handoff_bytes(const std::string& data) {
    return PyBytes_FromStringAndSize(data.data(), static_cast<Py_ssize_t>(data.size()));
}

}  // namespace
}  // namespace vallis::chem::io
%}

%inline %{
namespace vallis::chem::io {
// Alias so the typemaps above bind only to the bytes entry points.
using Bytes = std::string;

// --- string (text) entry points: default std::string<->str typemaps apply ---
std::string _mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                           unsigned flavor) {
    return to_string(mol, fmt, flavor);
}
bool _mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                      unsigned fmt, unsigned flavor) {
    return from_string(mol, data, fmt, flavor);
}

// --- bytes entry points: Bytes typemaps apply (binary-safe) ---
Bytes _mol_to_bytes(const OEChem::OEMolBase& mol, unsigned fmt,
                    unsigned flavor, bool gzip) {
    return to_bytes(mol, fmt, flavor, gzip);
}
bool _mol_from_bytes(OEChem::OEMolBase& mol, const Bytes& data, unsigned fmt,
                     unsigned flavor, bool gzip) {
    return from_bytes(mol, data, fmt, flavor, gzip);
}

// --- format-token entry points: the C++ string overloads, which send the
// mmCIF tokens to io's adapter. Python calls these for "cif"/"mmcif" only.
std::string _mol_to_string_token(const OEChem::OEMolBase& mol, const std::string& fmt,
                                 unsigned flavor) {
    return to_string(mol, fmt, flavor);
}
bool _mol_from_string_token(OEChem::OEMolBase& mol, const std::string& data,
                            const std::string& fmt, unsigned flavor) {
    return from_string(mol, data, fmt, flavor);
}
Bytes _mol_to_bytes_token(const OEChem::OEMolBase& mol, const std::string& fmt,
                          unsigned flavor, bool gzip) {
    return to_bytes(mol, fmt, flavor, gzip);
}
bool _mol_from_bytes_token(OEChem::OEMolBase& mol, const Bytes& data,
                           const std::string& fmt, unsigned flavor, bool gzip) {
    return from_bytes(mol, data, fmt, flavor, gzip);
}

// --- static-build hand-off serializers (see HandoffMol): the molecule crosses
// as OEB bytes, so each OEChem copy only touches molecules it built. The
// parsing forms return the parsed molecule as OEB bytes, or None when parsing
// fails.
Bytes _mol_to_bytes_oeb(const Bytes& data, const std::string& kind, unsigned fmt,
                        unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    local.Decode(data);
    return to_bytes(local.Mol(), fmt, flavor, gzip);
}
std::string _mol_to_string_oeb(const Bytes& data, const std::string& kind, unsigned fmt,
                               unsigned flavor) {
    HandoffMol local(kind);
    local.Decode(data);
    return to_string(local.Mol(), fmt, flavor);
}
Bytes _mol_to_bytes_token_oeb(const Bytes& data, const std::string& kind,
                              const std::string& fmt, unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    local.Decode(data);
    return to_bytes(local.Mol(), fmt, flavor, gzip);
}
std::string _mol_to_string_token_oeb(const Bytes& data, const std::string& kind,
                                     const std::string& fmt, unsigned flavor) {
    HandoffMol local(kind);
    local.Decode(data);
    return to_string(local.Mol(), fmt, flavor);
}
PyObject* _mol_from_bytes_oeb(const std::string& kind, const Bytes& payload, unsigned fmt,
                              unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    if (!from_bytes(local.Mol(), payload, fmt, flavor, gzip)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_string_oeb(const std::string& kind, const std::string& payload,
                               unsigned fmt, unsigned flavor) {
    HandoffMol local(kind);
    if (!from_string(local.Mol(), payload, fmt, flavor)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_bytes_token_oeb(const std::string& kind, const Bytes& payload,
                                    const std::string& fmt, unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    if (!from_bytes(local.Mol(), payload, fmt, flavor, gzip)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_string_token_oeb(const std::string& kind, const std::string& payload,
                                     const std::string& fmt, unsigned flavor) {
    HandoffMol local(kind);
    if (!from_string(local.Mol(), payload, fmt, flavor)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}

unsigned _resolve_format(const std::string& fmt) { return resolve_format(fmt); }
}  // namespace vallis::chem::io
%}

// ============================================================================
// Reader and Writer handles (Python-specific wrappers)
// ============================================================================
%newobject vallis::chem::io::_open_reader;
%newobject vallis::chem::io::_open_writer;

// Declare the classes for SWIG without constructors (Python never calls them directly)
// Note: Next() takes OEMolBase& (not OEGraphMol&) because the cross-SWIG-runtime
// pointer extracted from Python openeye.oechem.OEGraphMol objects points to an
// internal OEMolBase implementation, NOT to an OEGraphMol handle.
namespace vallis::chem::io {
class _ReaderHandle {
public:
    bool Next(OEChem::OEMolBase& mol);
    // Position in the input, or -1 when the source does not track one.
    long long Tell();
    // Records the source has reported, and the zero-based source position of
    // the last one (not rolled back if a later step fails). Tell()
    // style: RecordIndex() throws std::logic_error (Python RuntimeError)
    // before the first record.
    unsigned long long RecordsReported();
    unsigned long long RecordIndex();
    // Read mol + up to grids.size() grids (filled in place via the grid-list
    // input typemap). Returns N (>=0), the record's grid count, or -1 at EOF.
    int NextGrids(OEChem::OEMolBase& mol,
                  const std::vector<OESystem::OEScalarGrid*>& grids);
    // Read mol + all N grids; returns a Python tuple of native OEScalarGrid
    // objects, or None at end-of-stream. Used by with_grids().
    PyObject* NextGridTuple(OEChem::OEMolBase& mol);
    // Static-build hand-off (see HandoffMol): read the next record into a
    // molecule of `kind` ("mc" or "graph") owned by this module's OEChem and
    // return it as OEB bytes, or None at end of stream.
    PyObject* NextOeb(const std::string& kind);
    // As NextGrids, for the hand-off: returns (n, bytes), or None at EOF.
    PyObject* NextGridsOeb(const std::string& kind,
                           const std::vector<OESystem::OEScalarGrid*>& grids);
    // As NextGridTuple, for the hand-off: returns (bytes, grids), or None.
    PyObject* NextGridTupleOeb(const std::string& kind);
private:
    _ReaderHandle();
};

class _WriterHandle {
public:
    // Molecule-only write (renamed from append so the Python `append` added via
    // %extend can dispatch without hiding this path). CUBE raises here.
    bool AppendMol(const OEChem::OEMolBase& mol);
    // Write mol + grids (converted from a Python sequence via the input typemap).
    bool AppendGrids(const OEChem::OEMolBase& mol,
                     const std::vector<const OESystem::OEScalarGrid*>& grids);
    // Static-build hand-off (see HandoffMol): decode OEB bytes made by
    // Python's OEChem into a molecule of `kind` owned by this module's
    // OEChem, then write it as AppendMol / AppendGrids would.
    bool AppendOeb(const Bytes& data, const std::string& kind);
    bool AppendGridsOeb(const Bytes& data, const std::string& kind,
                        const std::vector<const OESystem::OEScalarGrid*>& grids);
    void Close();
    ~_WriterHandle();
private:
    _WriterHandle();
};
_ReaderHandle* _open_reader(const std::string& path);
_ReaderHandle* _open_reader(const std::string& path, const oechem::ReaderConfig& config);
_WriterHandle* _open_writer(const std::string& path);
_WriterHandle* _open_writer(const std::string& path, const oechem::WriterConfig& config);
// Raise FormatError when `path` names a table format. Python's io.read and
// io.write call it before consulting their plugin registry.
void _reject_table_path(const std::string& path);
// Raise FormatError when `path` does not name a table format, as write_table
// does. Python's io.write_table calls it before consuming the producer.
void _check_table_path(const std::string& path);

}  // namespace vallis::chem::io

// Full C++ definitions and factory functions (compiled but not parsed by SWIG)
%{
#include "vallis/chem/detail/record_producer.h"

namespace vallis::chem::io {

const char* const READER_IN_BUILD = "io: the reader is in use by a batch build";

namespace detail {
// Defined and exported by libvallis_chem (src/io/table.cpp), as io::read and
// io::write use it; the handles below open files themselves, so they call it
// too and Python's io.read/io.write point table paths to the table functions.
void reject_table_path(const std::string& path);
// Likewise (src/io/table_internal.h): the format an extension names, or nullopt.
enum class TableFormat { PARQUET, IPC };
std::optional<TableFormat> table_format(const std::string& path);
}  // namespace detail

/// The capsule name the fingerprint and descriptor extensions look for.
const char* const READER_PRODUCER_CAPSULE = "vallis.chem.io._ReaderProducer";

class _ReaderHandle {
public:
    _ReaderHandle(std::unique_ptr<Source> source)
        : source_(std::move(source)) {}

    /// Read the next molecule into an OEMolBase reference.
    ///
    /// Dispatches to Source::Next(OEMolBase&) which is overridden by
    /// oechem::Source for zero-copy reading directly into the Python
    /// molecule's OEMolBase implementation. The source is responsible
    /// for clearing the molecule before reading.
    bool Next(OEChem::OEMolBase& mol) {
        Source* source = Idle();
        if (!source) return false;
        const bool ok = source->Next(mol);
        if (ok) ++reported_;
        return ok;
    }

    /// Records the Source has reported so far, matching
    /// io::Reader::RecordsReported(); this handle reads the Source directly,
    /// so it keeps its own count. The count is taken as soon as the Source
    /// reports a record and is deliberately not rolled back if wrapping or
    /// encoding fails afterwards: the index is a source position, and a
    /// rollback would shift every later record off its own.
    unsigned long long RecordsReported() {
        Idle();
        return reported_;
    }

    /// Zero-based index of the last record read.
    unsigned long long RecordIndex() {
        Idle();
        if (reported_ == 0) {
            throw std::logic_error("no record has been read yet");
        }
        return reported_ - 1;
    }

    /// Position in the input, or -1 when the source does not track one.
    long long Tell() {
        Source* source = Idle();
        if (!source) return -1;
        auto pos = source->Position();
        return pos ? static_cast<long long>(*pos) : -1;
    }

    /// Read mol + fill up to grids.size() caller-owned grids in place.
    /// Returns N (the record's grid count, >= 0) or -1 at end-of-stream.
    int NextGrids(OEChem::OEMolBase& mol,
                  const std::vector<OESystem::OEScalarGrid*>& grids) {
        Source* source = Idle();
        if (!source) return -1;
        int n = 0;
        if (!source->Next(mol, grids, &n)) return -1;
        ++reported_;
        return n;
    }

    /// Read mol + all N grids and wrap them as a Python tuple of native
    /// openeye.oegrid.OEScalarGrid objects. Returns a new reference to the
    /// tuple, or a new reference to Py_None at end-of-stream. Ownership of each
    /// heap grid transfers to the Python object via _vallis_wrap_as_oe_grid.
    PyObject* NextGridTuple(OEChem::OEMolBase& mol) {
        Source* source = Idle();
        if (!source) Py_RETURN_NONE;
        std::vector<OESystem::OEScalarGrid> owned;
        if (!source->Next(mol, owned)) Py_RETURN_NONE;
        ++reported_;
        PyObject* tup = PyTuple_New(static_cast<Py_ssize_t>(owned.size()));
        if (!tup) return NULL;
        for (std::size_t i = 0; i < owned.size(); ++i) {
            // Copy each grid onto the heap; _vallis_wrap_as_oe_grid adopts it. The
            // copy allocates, so guard against a throw leaving the partially
            // built tuple (and its already-inserted wrappers) leaked.
            OESystem::OEScalarGrid* heap = nullptr;
            try {
                heap = new OESystem::OEScalarGrid(owned[i]);
            } catch (...) {
                Py_DECREF(tup);
                throw;
            }
            PyObject* py = _vallis_wrap_as_oe_grid(heap);
            if (!py) { Py_DECREF(tup); return NULL; }
            PyTuple_SET_ITEM(tup, static_cast<Py_ssize_t>(i), py);  // steals ref
        }
        return tup;
    }

    /// Hand-off read: the next record as OEB bytes, or None at end of stream.
    PyObject* NextOeb(const std::string& kind) {
        HandoffMol local(kind);
        if (!Next(local.Mol())) Py_RETURN_NONE;
        return handoff_bytes(local.Encode());
    }

    /// Hand-off read with caller-owned grids: (n, bytes), or None at EOF.
    PyObject* NextGridsOeb(const std::string& kind,
                           const std::vector<OESystem::OEScalarGrid*>& grids) {
        HandoffMol local(kind);
        const int n = NextGrids(local.Mol(), grids);
        if (n < 0) Py_RETURN_NONE;
        PyObject* data = handoff_bytes(local.Encode());
        if (!data) return NULL;
        return Py_BuildValue("(iN)", n, data);
    }

    /// Hand-off read with all grids: (bytes, grids), or None at EOF.
    PyObject* NextGridTupleOeb(const std::string& kind) {
        HandoffMol local(kind);
        PyObject* grids = NextGridTuple(local.Mol());
        if (grids == NULL || grids == Py_None) return grids;
        PyObject* data = NULL;
        try {
            data = handoff_bytes(local.Encode());
        } catch (...) {
            Py_DECREF(grids);
            throw;
        }
        if (!data) {
            Py_DECREF(grids);
            return NULL;
        }
        return Py_BuildValue("(NN)", data, grids);
    }

    /// Read the next record for a batch build, as io::Reader::TryReadInto does: a
    /// record that fails to parse still takes its index.
    ///
    /// Only the build's reader thread calls this, while InBuild() holds, so no
    /// Python call reads the source or the count at the same time.
    ReadResult TryNextForBuild(OEChem::OEMolBase& mol) {
        if (!source_) return read_end();
        ReadResult result = source_->TryNext(mol);
        if (result.status != ReadStatus::END_OF_STREAM) ++reported_;
        return result;
    }

    /// The index TryNextForBuild gave the record it just reported.
    unsigned long long RecordIndexForBuild() const { return reported_ - 1; }

    /// Whether a batch build is reading this handle. Set and cleared with the
    /// GIL held, by the producer _reader_producer makes.
    bool InBuild() const { return in_build_; }
    void SetInBuild(bool in_build) { in_build_ = in_build; }

private:
    /// The source, for a read from Python. A build reads the source and the count
    /// from its own thread with the GIL released, so while one runs every Python
    /// entry point refuses rather than race it.
    Source* Idle() {
        if (in_build_) {
            throw std::runtime_error(READER_IN_BUILD);
        }
        return source_.get();
    }

    std::unique_ptr<Source> source_;
    unsigned long long reported_ = 0;
    bool in_build_ = false;
};

class _WriterHandle {
public:
    _WriterHandle(std::unique_ptr<Sink> sink)
        : sink_(std::move(sink)) {}

    bool AppendMol(const OEChem::OEMolBase& mol) {
        return sink_ ? sink_->Write(mol) : false;
    }

    bool AppendGrids(const OEChem::OEMolBase& mol,
                     const std::vector<const OESystem::OEScalarGrid*>& grids) {
        return sink_ ? sink_->Write(mol, grids) : false;
    }

    bool AppendOeb(const Bytes& data, const std::string& kind) {
        HandoffMol local(kind);
        local.Decode(data);
        return AppendMol(local.Mol());
    }

    bool AppendGridsOeb(const Bytes& data, const std::string& kind,
                        const std::vector<const OESystem::OEScalarGrid*>& grids) {
        HandoffMol local(kind);
        local.Decode(data);
        return AppendGrids(local.Mol(), grids);
    }

    void Close() {
        if (sink_) {
            sink_->Close();
            sink_.reset();
        }
    }

    ~_WriterHandle() {
        Close();
    }

private:
    std::unique_ptr<Sink> sink_;
};

/// Produces a batch build's records from a Python reader's handle.
///
/// It reads the handle's own source and count, so a partly read Python reader
/// continues its record indices, and records read by the build stay read. Like
/// chem::detail::ReaderProducer, it reads each record into the multi-conformer
/// molecule an OEMol wraps, through Source::TryNext, so a record that fails to
/// parse takes its index. Until it is released the handle refuses every Python
/// read, and it holds a reference to the handle's Python object, so closing the
/// Python reader during a build cannot free the source. It is made, released and
/// destroyed with the GIL held.
class _ReaderHandleProducer final : public vallis::chem::detail::RecordProducer {
public:
    _ReaderHandleProducer(_ReaderHandle& handle, PyObject* owner)
        : handle_(handle), owner_(owner) {
        Py_INCREF(owner_);
        handle_.SetInBuild(true);
    }

    ~_ReaderHandleProducer() override { Release(); }

    _ReaderHandleProducer(const _ReaderHandleProducer&) = delete;
    _ReaderHandleProducer& operator=(const _ReaderHandleProducer&) = delete;
    _ReaderHandleProducer(_ReaderHandleProducer&&) = delete;
    _ReaderHandleProducer& operator=(_ReaderHandleProducer&&) = delete;

    /// End the hold on the handle once the build has returned. A Python
    /// traceback can keep the capsule alive long after the build, so the reader
    /// must not wait for the capsule's destructor to become readable again.
    void Release() {
        if (owner_ == nullptr) {
            return;
        }
        handle_.SetInBuild(false);
        PyObject* owner = owner_;
        owner_ = nullptr;
        Py_DECREF(owner);
    }

    bool Next(vallis::chem::detail::ProducedRecord& out) override {
        // Once released, handle_ may already be freed.
        if (owner_ == nullptr) {
            throw std::runtime_error("io: the reader's build producer was released");
        }
        std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMCMolBase());
        ReadResult result = handle_.TryNextForBuild(*mol);
        switch (result.status) {
            case ReadStatus::END_OF_STREAM:
                return false;
            case ReadStatus::OK:
                out.record_index = handle_.RecordIndexForBuild();
                out.title = mol->GetTitle();
                out.mol = std::move(mol);
                out.error.clear();
                out.ends_input = false;
                return true;
            case ReadStatus::RECORD_ERROR:
                out.record_index = handle_.RecordIndexForBuild();
                out.title.clear();
                out.mol.reset();
                out.error = std::move(result.message);
                out.ends_input = !result.resynchronized;
                return true;
        }
        return false;
    }

private:
    _ReaderHandle& handle_;
    PyObject* owner_;
};

void _reader_producer_destroy(PyObject* capsule) {
    delete static_cast<vallis::chem::detail::RecordProducer*>(
        PyCapsule_GetPointer(capsule, READER_PRODUCER_CAPSULE));
}

/// Create a reader handle for a file path, handing ``config`` to the handler.
_ReaderHandle* _open_reader_with(const std::string& path, const std::any& config) {
    detail::reject_table_path(path);
    auto* handler = FormatRegistry::Instance().Lookup(path);
    if (!handler) {
        throw FormatError(
            "io: unrecognized file extension for '" + path + "'");
    }
    auto source = handler->MakeReader(path, config);
    if (!source) {
        throw FileError(
            "io: failed to create reader for '" + path + "'");
    }
    return new _ReaderHandle(std::move(source));
}

/// Create a writer handle for a file path, handing ``config`` to the handler.
_WriterHandle* _open_writer_with(const std::string& path, const std::any& config) {
    detail::reject_table_path(path);
    auto* handler = FormatRegistry::Instance().Lookup(path);
    if (!handler) {
        throw FormatError(
            "io: unrecognized file extension for '" + path + "'");
    }
    auto sink = handler->MakeWriter(path, config);
    if (!sink) {
        throw FileError(
            "io: failed to create writer for '" + path + "'");
    }
    return new _WriterHandle(std::move(sink));
}

/// Raise FormatError, pointing to read_table/write_table, when `path` names a
/// table format. Python's io.read and io.write call this before their plugin
/// registry, so the C++ list of table extensions is the only one and a plugin
/// registered for one of them cannot take its paths.
void _reject_table_path(const std::string& path) {
    detail::reject_table_path(path);
}

/// Raise FormatError when `path` does not name a table format. It asks the
/// same C++ function as write_table, so the extension list lives only there.
void _check_table_path(const std::string& path) {
    if (!detail::table_format(path)) {
        throw FormatError("io: '" + path +
                          "' is not a table file; read_table and write_table accept "
                          ".parquet, .arrow and .feather");
    }
}

/// Create a reader handle for a file path with the handler's default config.
_ReaderHandle* _open_reader(const std::string& path) {
    return _open_reader_with(path, std::any{});
}

/// Create a reader handle for a file path with an OEChem reader config.
_ReaderHandle* _open_reader(const std::string& path, const oechem::ReaderConfig& config) {
    return _open_reader_with(path, std::any(config));
}

/// Create a writer handle for a file path with the handler's default config.
_WriterHandle* _open_writer(const std::string& path) {
    return _open_writer_with(path, std::any{});
}

/// Create a writer handle for a file path with an OEChem writer config.
_WriterHandle* _open_writer(const std::string& path, const oechem::WriterConfig& config) {
    return _open_writer_with(path, std::any(config));
}

}  // namespace vallis::chem::io
%}

// ============================================================================
// Batch builds from a reader (vallis/chem/_build.py)
// ============================================================================
// The fingerprint and descriptor extensions cannot see _ReaderHandle's C++
// definition, which lives in this module, so this module hands them the
// handle's producer in a capsule they read through RecordProducer's virtual
// interface. The capsule owns the producer; _reader_producer_release, or
// destroying the capsule, ends the build's hold on the handle.
%typemap(in, numinputs=1) (vallis::chem::io::_ReaderHandle* reader_handle, PyObject* reader_owner) {
    void* handle_ptr = nullptr;
    if (!SWIG_IsOK(SWIG_ConvertPtr($input, &handle_ptr, $descriptor(vallis::chem::io::_ReaderHandle*), 0)) ||
        !handle_ptr) {
        SWIG_exception_fail(SWIG_TypeError, "$symname expects a reader handle.");
    }
    $1 = static_cast<vallis::chem::io::_ReaderHandle*>(handle_ptr);
    $2 = $input;
}

%inline %{
namespace vallis::chem::io {
// A new producer capsule over reader_handle, whose Python object is reader_owner.
PyObject* _reader_producer(_ReaderHandle* reader_handle, PyObject* reader_owner) {
    if (reader_handle->InBuild()) {
        throw std::runtime_error(READER_IN_BUILD);
    }
    auto producer = std::make_unique<_ReaderHandleProducer>(*reader_handle, reader_owner);
    PyObject* capsule = PyCapsule_New(
        static_cast<vallis::chem::detail::RecordProducer*>(producer.get()),
        READER_PRODUCER_CAPSULE, &_reader_producer_destroy);
    if (capsule) {
        producer.release();
    }
    return capsule;
}

// End the hold a capsule from _reader_producer has on its reader. The build that
// read it must have returned.
void _reader_producer_release(PyObject* capsule) {
    if (!PyCapsule_IsValid(capsule, READER_PRODUCER_CAPSULE)) {
        throw std::runtime_error("io: not a reader producer");
    }
    auto* producer = static_cast<vallis::chem::detail::RecordProducer*>(
        PyCapsule_GetPointer(capsule, READER_PRODUCER_CAPSULE));
    static_cast<_ReaderHandleProducer*>(producer)->Release();
}
}  // namespace vallis::chem::io
%}

// ============================================================================
// Context manager protocol for _WriterHandle
// ============================================================================
%extend vallis::chem::io::_WriterHandle {
%pythoncode %{
    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def append(self, mol, *grids):
        """Write a molecule, optionally with one or more scalar grids.

        Without grids, this writes the molecule via the molecule-only path
        (formats with no grid support write as before; the CUBE format, which
        requires at least one grid, raises ``FormatError``). With grids, it
        writes the molecule plus grids in one record.

        :param mol: An ``oechem`` molecule to write.
        :param grids: Zero or more ``oegrid.OEScalarGrid`` to write alongside.
        :returns: ``True`` on success.
        :raises FormatError: If the format cannot represent the request (e.g.
            a grid-less CUBE write).
        """
        if _crosses_as_oeb(mol):
            data, kind = _encode_oeb(mol), _handoff_kind(mol)
            if not grids:
                return self.append_oeb(data, kind)
            return self.append_grids_oeb(data, kind, list(grids))
        if not grids:
            return self.append_mol(mol)
        return self.append_grids(mol, list(grids))
%}
}

// ============================================================================
// Maestro readers and writer (io.MaestroReader, io.MaestroWriter,
// io.MaestroDesignUnitReader)
// ============================================================================
%include "io_maestro.i"

// ============================================================================
// Arrow tables (io.read_table, io.write_table, io.ArrowStream)
// ============================================================================
// Streams cross into and out of Python as Arrow PyCapsules
// ("arrow_array_stream"), per the Arrow PyCapsule interface, so any Arrow
// implementation works with them and vallis-chem's private Arrow never meets
// pyarrow's. The fingerprint and descriptor extensions %import this file and
// return the same io.ArrowStream from their batches.
%{
namespace {

const char* const VALLIS_ARROW_STREAM_CAPSULE = "arrow_array_stream";
const char* const VALLIS_ARROW_SCHEMA_CAPSULE = "arrow_schema";
const char* const VALLIS_STREAM_CONSUMED = "io: the Arrow stream was already consumed";

/// The destructor the PyCapsule interface prescribes: release the stream if
/// no consumer has moved it out (a consumer sets release to null), then free
/// the struct this module allocated.
void vallis_arrow_stream_capsule_destroy(PyObject* capsule) {
    auto* raw = static_cast<ArrowArrayStream*>(
        PyCapsule_GetPointer(capsule, VALLIS_ARROW_STREAM_CAPSULE));
    if (raw == nullptr) {
        PyErr_Clear();
        return;
    }
    if (raw->release != nullptr) {
        raw->release(raw);
    }
    delete raw;
}

std::string vallis_field_names(const ArrowSchema& schema) {
    std::string names;
    for (std::int64_t i = 0; i < schema.n_children; ++i) {
        if (i > 0) names += ", ";
        const char* name = schema.children[i]->name;
        names += name != nullptr ? name : "";
    }
    return "(" + names + ")";
}

bool vallis_same_fields(const ArrowSchema& a, const ArrowSchema& b) {
    if (a.n_children != b.n_children) return false;
    for (std::int64_t i = 0; i < a.n_children; ++i) {
        const char* x = a.children[i]->name;
        const char* y = b.children[i]->name;
        if (std::strcmp(x != nullptr ? x : "", y != nullptr ? y : "") != 0) return false;
    }
    return true;
}

/// Check a requested_schema against the stream's own schema.
///
/// This producer cannot cast (vallis-chem's Arrow is built without compute
/// kernels), and the PyCapsule interface lets a producer that cannot provide
/// the requested schema return its own instead. It also says a request that
/// is not compatible with the data, such as one with a different number of
/// fields, should raise. So a request with the same field names in the same
/// order is accepted and the stream keeps its own types; any other request
/// raises ValueError. Returns false with a Python error set.
bool vallis_check_requested_schema(vallis::chem::io::ArrowStream& stream, PyObject* requested) {
    if (requested == Py_None) return true;
    if (!PyCapsule_IsValid(requested, VALLIS_ARROW_SCHEMA_CAPSULE)) {
        PyErr_SetString(PyExc_TypeError,
                        "requested_schema must be None or an 'arrow_schema' PyCapsule");
        return false;
    }
    const auto* wanted = static_cast<const ArrowSchema*>(
        PyCapsule_GetPointer(requested, VALLIS_ARROW_SCHEMA_CAPSULE));
    ArrowArrayStream* raw = stream.Get();
    // A C++ extension can hand Python a stream from any producer, which may
    // leave get_schema null; calling it would crash instead of raising.
    if (raw->get_schema == nullptr) {
        PyErr_SetString(PyExc_ValueError, "io: the Arrow stream has no get_schema callback");
        return false;
    }
    ArrowSchema actual{};
    if (raw->get_schema(raw, &actual) != 0) {
        const char* detail = raw->get_last_error != nullptr ? raw->get_last_error(raw) : nullptr;
        PyErr_Format(_io_py_FileError, "io: cannot read the stream's schema: %s",
                     detail != nullptr ? detail : "unknown error");
        return false;
    }
    const bool struct_request = wanted->format != nullptr && std::strcmp(wanted->format, "+s") == 0;
    const bool compatible = struct_request && vallis_same_fields(*wanted, actual);
    if (!compatible) {
        const std::string message = "io: requested_schema has fields " +
            (struct_request ? vallis_field_names(*wanted) : std::string("(not a struct)")) +
            " but the table has fields " + vallis_field_names(actual);
        actual.release(&actual);
        PyErr_SetString(PyExc_ValueError, message.c_str());
        return false;
    }
    actual.release(&actual);
    return true;
}

/// Move `stream` into a new "arrow_array_stream" capsule that owns it.
PyObject* vallis_export_arrow_stream(vallis::chem::io::ArrowStream& stream, PyObject* requested) {
    if (!stream.Valid()) {
        PyErr_SetString(PyExc_ValueError, VALLIS_STREAM_CONSUMED);
        return NULL;
    }
    if (!vallis_check_requested_schema(stream, requested)) {
        return NULL;
    }
    // The capsule is made around an empty struct first, so if making it fails
    // the stream stays here; once it exists, moving the stream in cannot fail.
    auto holder = std::make_unique<ArrowArrayStream>();
    *holder = ArrowArrayStream{};
    PyObject* capsule = PyCapsule_New(holder.get(), VALLIS_ARROW_STREAM_CAPSULE,
                                      &vallis_arrow_stream_capsule_destroy);
    if (capsule == NULL) {
        return NULL;
    }
    *holder.release() = stream.Release();
    return capsule;
}

}  // namespace
%}

// ArrowStream is move-only, and SWIG copies a value it returns; move it into
// the new Python object instead.
%typemap(out) vallis::chem::io::ArrowStream {
    $result = SWIG_NewPointerObj(new vallis::chem::io::ArrowStream(std::move($1)),
                                 $descriptor(vallis::chem::io::ArrowStream*), SWIG_POINTER_OWN);
}

namespace vallis::chem::io {

enum class Compression { NONE, ZSTD, LZ4, SNAPPY };

// Python never constructs one; read_table and the batches return them.
%nodefaultctor ArrowStream;
/// \brief A table as an Arrow stream, which can be read once.
///
/// ``read_table`` returns one. pyarrow, polars and the batches' ``from_arrow``
/// take it directly, through ``__arrow_c_stream__``.
class ArrowStream {
public:
    /// \brief Return whether the stream can still be read.
    bool Valid() const;
};

}  // namespace vallis::chem::io


%extend vallis::chem::io::ArrowStream {
    // Python's __arrow_c_stream__ (below) calls this.
    PyObject* _Export(PyObject* requested_schema) {
        return vallis_export_arrow_stream(*$self, requested_schema);
    }

%pythoncode %{
    def __arrow_c_stream__(self, requested_schema=None):
        """Hand the table over as an Arrow C stream PyCapsule.

        The stream can be consumed once: afterwards :meth:`valid` is
        ``False`` and another call raises ``ValueError``. A capsule that is
        never consumed releases the stream when it is garbage collected.

        :param requested_schema: ``None``, or an ``arrow_schema`` PyCapsule.
            The stream cannot be cast, so a request naming the same fields in
            the same order returns the stream in its own types (the PyCapsule
            interface allows this); a request with other fields raises.
        :returns: A PyCapsule named ``"arrow_array_stream"``.
        :raises ValueError: If the stream was already consumed, or the
            requested schema has other fields.
        :raises TypeError: If ``requested_schema`` is not a schema capsule.
        """
        return self._export(requested_schema)

    def __repr__(self):
        state = "valid" if self.valid() else "consumed"
        return f"<vallis.chem.io.ArrowStream ({state})>"
%}
}

%inline %{
namespace vallis::chem::io {

// Open a table file for io.read_table.
ArrowStream _read_table(const std::string& path) {
    return read_table(path);
}

// Write the stream inside an "arrow_array_stream" capsule for io.write_table.
//
// The stream is moved out of the capsule (its release left null, so the
// capsule's own destructor frees only the struct) into an ArrowStream that
// write_table consumes on every path. The write runs without the GIL: it
// touches no Python object, and a producer that needs Python (a pyarrow
// reader over a Python iterator, say) takes the GIL in its own callbacks.
PyObject* _write_table(const std::string& path, PyObject* capsule, int compression,
                       long long row_group_size) {
    if (!PyCapsule_IsValid(capsule, VALLIS_ARROW_STREAM_CAPSULE)) {
        PyErr_SetString(PyExc_TypeError,
                        "__arrow_c_stream__ did not return an 'arrow_array_stream' PyCapsule");
        return NULL;
    }
    if (compression < static_cast<int>(Compression::NONE) ||
        compression > static_cast<int>(Compression::SNAPPY)) {
        PyErr_SetString(PyExc_ValueError, "io: unknown table compression");
        return NULL;
    }
    auto* raw = static_cast<ArrowArrayStream*>(
        PyCapsule_GetPointer(capsule, VALLIS_ARROW_STREAM_CAPSULE));
    if (raw->release == nullptr) {
        PyErr_SetString(PyExc_ValueError, VALLIS_STREAM_CONSUMED);
        return NULL;
    }
    TableOptions options;
    options.compression = static_cast<Compression>(compression);
    options.parquet_row_group_size = static_cast<std::int64_t>(row_group_size);
    ArrowStream stream(std::move(*raw));

    // Nothing may propagate while the GIL is released: catch everything and
    // rethrow once it is held again, for %exception to map.
    std::exception_ptr failure;
    PyThreadState* thread_state = PyEval_SaveThread();
    try {
        write_table(path, std::move(stream), options);
    } catch (...) {
        failure = std::current_exception();
    }
    PyEval_RestoreThread(thread_state);
    if (failure) {
        try {
            std::rethrow_exception(failure);
        } catch (const std::invalid_argument& e) {
            PyErr_SetString(PyExc_ValueError, e.what());
            return NULL;
        }
    }
    Py_RETURN_NONE;
}

}  // namespace vallis::chem::io
%}

// ============================================================================
// Module-level Python convenience API
// ============================================================================
%pythoncode %{
import enum as _enum
import os as _os


class Error(RuntimeError):
    """Base class for all io exceptions."""


class FormatError(Error):
    """Raised when a file extension or format hint is not registered."""


class FileError(Error):
    """Raised when a file cannot be opened or a reader/writer cannot be created."""


def _static_link():
    """True when ``_io_ext`` links OpenEye statically (the Windows wheel).

    A static link gives ``_io_ext`` its own OEChem beside the one in Python's
    ``openeye`` package, and the two key generic data by different integer
    tags. Molecules then cross between them as OEB bytes (see
    :func:`_encode_oeb`); a shared link passes them directly. Unknown builds
    count as static (correctness over speed). Evaluated once at import.
    """
    try:
        from . import _build_info
    except Exception:
        return True
    return getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") != "SHARED"


_STATIC_LINK = _static_link()

_HANDOFF_FAILED = "io: static-build molecule hand-off failed"


def _require_mol(mol):
    """Raise ``TypeError`` unless ``mol`` is an ``oechem.OEMolBase``.

    The hand-off helpers call this first, so a bad argument fails with
    io's message before a reader consumes a record, as it does on a shared
    build, rather than with OEChem's overload error after.

    :param mol: The object to check.
    :raises TypeError: If ``mol`` is not an ``OEMolBase``.
    """
    from openeye import oechem

    if not isinstance(mol, oechem.OEMolBase):
        raise TypeError("Expected OEMolBase-derived object.")


def _handoff_kind(mol):
    """Return the hand-off kind of ``mol``.

    :param mol: An ``oechem`` molecule.
    :returns: ``"mc"`` for an ``OEMCMolBase``, ``"graph"`` otherwise.
    :raises TypeError: If ``mol`` is not an ``OEMolBase``.
    """
    from openeye import oechem

    _require_mol(mol)
    return "mc" if isinstance(mol, oechem.OEMCMolBase) else "graph"


def _crosses_as_oeb(mol):
    """Whether a read into or a write of ``mol`` takes the OEB hand-off.

    Only on a static link, and never for a query molecule: query reads and
    writes keep the direct path, where the C++ source and sink use OEChem's
    query overloads.

    :param mol: An ``oechem`` molecule.
    :returns: ``True`` when the molecule crosses as OEB bytes.
    :raises TypeError: On a static link, if ``mol`` is not an ``OEMolBase``.
    """
    if not _STATIC_LINK:
        return False
    from openeye import oechem

    _require_mol(mol)
    return not isinstance(mol, oechem.OEQMolBase)


def _encode_oeb(mol):
    """Encode ``mol`` as OEB with Python's OEChem for the static-build hand-off.

    :param mol: An ``oechem`` molecule.
    :returns: The OEB bytes.
    :raises FormatError: If OEChem cannot encode the molecule.
    :raises TypeError: If ``mol`` is not an ``OEMolBase``.
    """
    from openeye import oechem

    _require_mol(mol)
    data = oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol)
    if not data:
        raise FormatError(_HANDOFF_FAILED)
    return data


def _decode_oeb(mol, data):
    """Decode OEB bytes from ``_io_ext``'s OEChem into ``mol`` with Python's OEChem.

    OEChem reports an atomless molecule as a failed read even after decoding
    its title and data, so a molecule that re-encodes to exactly ``data`` is
    accepted. This assumes the SDK ``_io_ext`` links and the installed
    ``openeye-toolkits`` encode an atomless record identically, which holds
    while they are the same version.

    :param mol: The molecule to fill; its previous contents are replaced.
    :param data: OEB bytes from a hand-off function.
    :raises FormatError: If ``data`` is not an OEB molecule.
    """
    from openeye import oechem

    if oechem.OEReadMolFromBytes(mol, oechem.OEFormat_OEB, False, data):
        return
    if mol.NumAtoms() == 0 and oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol) == data:
        return
    raise FormatError(_HANDOFF_FAILED)


class Reader:
    """Iterable, closeable molecule reader.

    Returned by :func:`io.read`. Can be iterated directly or used as a
    context manager for deterministic cleanup::

        with io.read("mols.sdf") as reader:
            for mol in reader:
                ...

    A reader can also be passed to a batch build such as
    ``fingerprint.Batch.from_reader``. The build reads it from a worker
    thread with the GIL released; while it runs, every read or position
    query on the reader, from any thread, raises ``RuntimeError`` instead of
    racing the build. Afterwards the reader resumes after the last record
    the build took, and :meth:`records_reported` and :meth:`record_index`
    count those records. A build that stops early (``on_error="raise"`` or
    an interrupt) may have read a few records past the one it stopped on;
    they stay consumed.
    """

    # _handle is the _ReaderHandle, or None once close() has set _closed.
    def __init__(self, handle):
        self._handle = handle
        self._closed = False

    def _next_into(self, mol):
        """Read the next record into ``mol``.

        :param mol: The molecule to fill.
        :returns: ``True`` while records remain, ``False`` at end of stream.
        """
        if not _crosses_as_oeb(mol):
            return self._handle.next(mol)
        data = self._handle.next_oeb(_handoff_kind(mol))
        if data is None:
            return False
        _decode_oeb(mol, data)
        return True

    def _next_grids_into(self, mol, grids):
        """Read the next record into ``mol`` and up to ``len(grids)`` grids.

        :param mol: The molecule to fill.
        :param grids: A list of ``oegrid.OEScalarGrid`` filled in place.
        :returns: The record's grid count, or ``-1`` at end of stream.
        """
        if not _crosses_as_oeb(mol):
            return self._handle.next_grids(mol, grids)
        record = self._handle.next_grids_oeb(_handoff_kind(mol), grids)
        if record is None:
            return -1
        n, data = record
        _decode_oeb(mol, data)
        return n

    def _next_grid_tuple_into(self, mol):
        """Read the next record into ``mol`` and return all of its grids.

        :param mol: The molecule to fill.
        :returns: A tuple of ``oegrid.OEScalarGrid``, or ``None`` at end of
            stream.
        """
        if not _crosses_as_oeb(mol):
            return self._handle.next_grid_tuple(mol)
        record = self._handle.next_grid_tuple_oeb(_handoff_kind(mol))
        if record is None:
            return None
        data, grids = record
        _decode_oeb(mol, data)
        return grids

    def __iter__(self):
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        mol = oechem.OEMol()
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            if not self._next_into(mol):
                break
            yield mol
            mol = oechem.OEMol()

    def __next__(self):
        """Return the next molecule, raising ``StopIteration`` at end-of-stream.

        Lets a reader be advanced one molecule at a time with the built-in
        ``next()``. Each call allocates and returns a fresh ``OEMol``.

        :returns: The next ``OEMol``.
        :raises StopIteration: At end-of-stream.
        :raises ValueError: If the reader is closed.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        mol = oechem.OEMol()
        if not self._next_into(mol):
            raise StopIteration
        return mol

    def read_into(self, mol, *grids):
        """Read the next molecule (and optionally grids) into caller-owned objects.

        Without grids, this reuses ``mol`` as the buffer and returns ``True``
        while records remain, ``False`` at end-of-stream. With one or more
        grids, it additionally fills ``min(len(grids), N)`` of them and returns
        ``N`` (the record's grid count) on success, or ``None`` at
        end-of-stream. ``N == 0`` is a valid non-EOF read (a molecule with no
        grids), distinct from ``None``.

        :param mol: An ``oechem`` molecule to populate.
        :param grids: Zero or more ``oegrid.OEScalarGrid`` to fill in place.
        :returns: ``bool`` when no grids are passed; ``int`` or ``None`` when
            grids are passed.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if not grids:
            return self._next_into(mol)
        n = self._next_grids_into(mol, list(grids))
        return None if n < 0 else n

    def with_grids(self):
        """Iterate ``(molecule, grids)`` records, ``grids`` being all N grids.

        Each record yields a fresh ``OEMol`` and a tuple of native
        ``oegrid.OEScalarGrid`` objects (empty for a molecule with no grids).
        Only valid directly on a ``read(...)`` range, not after
        ``filter``/``transform`` (which yield molecules only).

        :returns: Generator of ``(OEMol, tuple-of-OEScalarGrid)``.
        :raises ValueError: If the reader is closed.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            mol = oechem.OEMol()
            grids = self._next_grid_tuple_into(mol)
            if grids is None:
                break
            yield mol, grids

    def as_type(self, cls):
        """Iterate molecules as instances of ``cls``.

        :param cls: An ``oechem`` molecule class (``OEMol``, ``OEGraphMol``,
            or ``OEQMol``).
        :returns: A generator yielding fresh ``cls`` instances.
        :raises ValueError: If the reader is closed.
        :raises TypeError: If ``cls`` is not an ``OEMolBase`` subclass.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if not (isinstance(cls, type) and issubclass(cls, oechem.OEMolBase)):
            raise TypeError(
                "as_type() requires an oechem OEMolBase subclass, "
                "got {!r}".format(cls))
        mol = cls()
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            if not self._next_into(mol):
                break
            yield mol
            mol = cls()

    def tell(self):
        """Return the reader's position in the input, or ``None``.

        For OEChem formats this is ``oemolistream.tell()``: the offset of the
        next record in the uncompressed input. Formats that do not track a
        position return ``None``.

        :returns: An ``int`` offset, or ``None``.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        pos = self._handle.tell()
        return None if pos < 0 else pos

    @property
    def records_reported(self):
        """The number of records the source has reported so far.

        A record counts once the source has read it, even if a later step
        (grid wrapping or the OEB hand-off) then raises; the count does not
        roll back.

        :returns: ``0`` before the first read.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        return self._handle.records_reported()

    @property
    def record_index(self):
        """The zero-based source position of the record last read.

        The index is taken when the source reports a record, whichever read
        method asked for it. It is a position in the source, not a count of
        records the caller received: if a later step (grid wrapping or the
        OEB hand-off) raises, the index is not given back, so the next record
        keeps its own source position. A read at end of stream, or one whose
        source raises, takes none. A record that OEChem skips internally is
        never seen and takes none.

        :returns: An ``int`` index.
        :raises RuntimeError: If no record has been read yet.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        return self._handle.record_index()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def close(self):
        """Release the underlying reader. Idempotent."""
        if not self._closed:
            self._handle = None
            self._closed = True


def read(path, config=None):
    """Open a molecule reader for ``path``.

    :param path: Path to a molecular file.
    :param config: Optional :class:`ReaderConfig` (format override, input
        flavor, and ``conf_test`` for OEChem-native formats; other built-in
        formats ignore it). ``conf_test`` applies when reading ``OEMol`` (the
        default); ``OEGraphMol`` reads, e.g. ``as_type(oechem.OEGraphMol)``,
        ignore it.
    :returns: A :class:`Reader` that is both iterable and a context manager.
    :raises TypeError: If ``config`` is not a :class:`ReaderConfig`.
    :raises FormatError: If the extension is unknown or names a format OEChem
        cannot read (e.g. ``.inchikey``).

    Example::

        with io.read("input.sdf") as reader:
            for mol in reader:
                print(mol.GetTitle())
    """
    if config is None:
        handle = _open_reader(str(path))
    else:
        handle = _open_reader(str(path), config)
    return Reader(handle)


def write(path, config=None):
    """Create a molecule writer for a file path.

    Returns a context manager that wraps a _WriterHandle.

    :param path: Path to write to.
    :param config: Optional :class:`WriterConfig` (format override and output
        flavor for OEChem-native formats; other built-in formats ignore it).
    :returns: _WriterHandle context manager.
    :raises TypeError: If ``config`` is not a :class:`WriterConfig`.
    :raises FormatError: If the extension is unknown or names a format OEChem
        cannot write (e.g. ``.rdf``).

    Example::

        with io.write("output.sdf") as writer:
            for mol in io.read("input.sdf"):
                writer.append(mol)
    """
    if config is None:
        return _open_writer(str(path))
    return _open_writer(str(path), config)


class Compression(_enum.IntEnum):
    """Compression codec for :func:`write_table`.

    Parquet supports every codec; Arrow IPC files (``.arrow``, ``.feather``)
    support ``NONE``, ``ZSTD`` and ``LZ4``.
    """

    NONE = Compression_NONE
    ZSTD = Compression_ZSTD
    LZ4 = Compression_LZ4
    SNAPPY = Compression_SNAPPY


def _compression_code(compression):
    """Map a codec name (any case) or :class:`Compression` to its C++ value.

    :raises ValueError: If the name is not a codec.
    :raises TypeError: If ``compression`` is neither a string nor a
        :class:`Compression`.
    """
    if isinstance(compression, Compression):
        return int(compression)
    if isinstance(compression, str):
        try:
            return int(Compression[compression.upper()])
        except KeyError:
            names = ", ".join(member.name.lower() for member in Compression)
            raise ValueError(
                f"unknown compression {compression!r}; expected one of {names}"
            ) from None
    raise TypeError(
        f"compression must be a string or io.Compression, not {type(compression).__name__}"
    )


def write_table(path, obj, *, compression="zstd", row_group_size=65536):
    """Write a table to a Parquet or Arrow IPC file.

    The format comes from the extension, in any case: ``.parquet`` for
    Parquet, ``.arrow`` or ``.feather`` for an Arrow IPC file. The table's
    schema and metadata are written as they are. The write runs with the GIL
    released.

    The table is written to a temporary file next to ``path`` (``path`` plus a
    random suffix and ``.tmp``), which then replaces ``path``. A file already
    at ``path`` is left unchanged when the write fails, and no temporary file
    is left behind. Rewriting a file from its own stream, for example
    ``io.write_table(path, io.read_table(path), compression="lz4")``, is
    supported.

    The new file takes the permission bits of the file it replaces, or, when
    there was none, those any newly created file gets (``0666`` less the
    umask on POSIX). While it is being written the temporary file is readable
    and writable by its owner only. The replaced file's owner, group, ACLs,
    extended attributes and hard links are not carried over, and a symbolic
    link at ``path`` is replaced, not written through.

    :param path: Output path (``str`` or ``os.PathLike``).
    :param obj: Any object implementing ``__arrow_c_stream__``: a pyarrow
        Table or RecordBatchReader, a polars DataFrame, an
        :class:`ArrowStream`, a vallis-chem batch. Its stream is consumed.
    :param compression: ``"zstd"``, ``"lz4"``, ``"snappy"`` (Parquet only) or
        ``"none"``, in any case, or a :class:`Compression`.
    :param row_group_size: Maximum rows per Parquet row group.
    :raises TypeError: If ``obj`` does not implement ``__arrow_c_stream__``.
    :raises ValueError: For an unknown compression, SNAPPY for an IPC file,
        or a row group size that is not positive.
    :raises FormatError: If the extension is not a table extension.
    :raises FileError: If the file cannot be written, or the producer reports
        an error while streaming. On POSIX it is also raised after ``path``
        was replaced when its directory cannot be synced to disk.

    Example::

        io.write_table("table.parquet", pyarrow.table({"x": [1, 2]}))
    """
    export = getattr(type(obj), "__arrow_c_stream__", None)
    if export is None:
        raise TypeError(
            "write_table() needs an object implementing __arrow_c_stream__, "
            f"not {type(obj).__name__}"
        )
    code = _compression_code(compression)
    if isinstance(row_group_size, bool) or not isinstance(row_group_size, int):
        raise TypeError(f"row_group_size must be an int, not {type(row_group_size).__name__}")
    if row_group_size <= 0:
        raise ValueError(f"row_group_size must be positive, not {row_group_size}")
    target = _os.fsdecode(path)
    # Check the path first: the producer's export may consume it, and a wrong
    # extension must leave it usable.
    _check_table_path(target)
    _write_table(target, obj.__arrow_c_stream__(), code, row_group_size)


def read_table(path):
    """Open a Parquet or Arrow IPC file as an Arrow stream.

    The format comes from the extension, as for :func:`write_table`. The
    file's schema is read now and its record batches as the consumer pulls
    them, so ``pyarrow.table(io.read_table(path))`` reads the whole file.

    :param path: Input path (``str`` or ``os.PathLike``).
    :returns: An :class:`ArrowStream`, consumable once through
        ``__arrow_c_stream__``.
    :raises FormatError: If the extension is not a table extension.
    :raises FileError: If the file cannot be opened or is not a valid table
        file of that format.

    Example::

        table = pyarrow.table(io.read_table("table.parquet"))
    """
    return _read_table(_os.fsdecode(path))


def filter(iterable, predicate):
    """Filter molecules from an iterable by a predicate.

    :param iterable: An iterable of molecules (e.g., from read()).
    :param predicate: Function that takes an OEMolBase and returns bool.
    :returns: Generator yielding molecules that satisfy the predicate.

    Example::

        heavy = io.filter(io.read("in.sdf"),
            lambda mol: mol.NumAtoms() > 10)
    """
    for mol in iterable:
        if predicate(mol):
            yield type(mol)(mol)


def transform(iterable, func):
    """Transform molecules from an iterable in-place.

    :param iterable: An iterable of molecules (e.g., from read()).
    :param func: Function that takes a molecule (OEMolBase) and modifies it in-place.
    :returns: Generator yielding transformed molecules.

    Example::

        prepared = io.transform(io.read("in.sdf"),
            lambda mol: oechem.OEAddExplicitHydrogens(mol))
    """
    for mol in iterable:
        func(mol)
        yield type(mol)(mol)


def formats():
    """List all registered molecular file formats.

    :returns: List of FormatInfo objects.
    """
    return list(FormatRegistry.instance().formats())


__version__ = (
    f"{VALLIS_CHEM_VERSION_MAJOR}.{VALLIS_CHEM_VERSION_MINOR}.{VALLIS_CHEM_VERSION_PATCH}"
)

_install_exception_types(Error, FormatError, FileError)
%}
