// swig/annotation.i
// SWIG interface file for the vallis.chem.annotation Python bindings
%module(package="vallis.chem") _annotation

// C++ methods are PascalCase; Python sees them as snake_case. The explicit
// %rename directives below take precedence.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
#include "vallis/chem/annotation.h"

#include <stdexcept>
#include <string>
#include <vector>

using namespace vallis::chem::annotation;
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
%include "std_pair.i"
%include "sequence_in.i"

// annotation shares libvallis_chem's version, so the macros come from the
// one header that defines it rather than from a second copy here. It precedes
// the %import below, which reads it too: SWIG reads a file once, and a file
// first read under %import wraps nothing here.
%include "vallis/chem/io/version.h"

// ResidueKey, SameName, normalize_insertion_code, residue_order and
// ResidueRenumbering belong to the hierarchy extension, which alone wraps them.
// The import comes after the library files above, for the same reason, and
// before %exception, because hierarchy.i installs its own.
%import "hierarchy.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::invalid_argument (a malformed annotation or reference) becomes
// ValueError and std::out_of_range (an unknown id or index) becomes
// IndexError; every other C++ exception becomes RuntimeError. The out_of_range
// handler precedes the generic one because it is also a std::exception.
%exception {
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::out_of_range& e) {
        SWIG_exception(SWIG_IndexError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

// ============================================================================
// Wrapped API
// ============================================================================
// Struct members are returned by value, not as views into a parent that Python
// may collect first.
%feature("naturalvar", "1");

// Return by copy for the same reason: a reference into a temporary would
// dangle once Python collects it.
%define ANNOTATION_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef

// The typemaps must precede the %template lines below so vector element access
// (a const reference into the vector) copies as well.
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Point3)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Value)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Blob)
ANNOTATION_RETURN_COPY(vallis::chem::hierarchy::ResidueKey)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::AtomKey)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Target)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Provenance)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Reference)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Annotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::ReferenceSequence)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Run)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::ConstructResidue)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::SequenceMap)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::RegionAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::SegmentAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::SiteAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::ConnectionAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::InteractionAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::VariantAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::MissingAnnotation)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Query)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::AtomPosition)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::UnresolvedTarget)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::ResolveOptions)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::Resolution)
ANNOTATION_RETURN_COPY(vallis::chem::annotation::MirrorOptions)

// Blob bytes can hold NUL bytes and are not text, so they cross as Python
// bytes through the extensions below rather than as a std::string member.
%ignore vallis::chem::annotation::Blob::bytes;

// Only bytes are accepted, never a str or bytearray, so a text value cannot be
// stored as binary data by accident.
%typemap(in) PyObject* data {
    if (!PyBytes_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError, "data must be bytes");
    }
    $1 = $input;
}

// The structs are aggregates, which SWIG gives only a default constructor.
%extend vallis::chem::annotation::Point3 {
    Point3(double x = 0.0, double y = 0.0, double z = 0.0) {
        return new vallis::chem::annotation::Point3{x, y, z};
    }
}

%extend vallis::chem::annotation::Blob {
    Blob(PyObject* data, const std::string& mime_type) {
        char* buffer = nullptr;
        Py_ssize_t length = 0;
        if (PyBytes_AsStringAndSize(data, &buffer, &length) != 0) {
            throw std::runtime_error("could not read the bytes of data");
        }
        auto* blob = new vallis::chem::annotation::Blob();
        blob->bytes.assign(buffer, static_cast<std::size_t>(length));
        blob->mime_type = mime_type;
        return blob;
    }

    /// \brief The data, as bytes.
    PyObject* GetBytes() const {
        return PyBytes_FromStringAndSize(
            $self->bytes.data(), static_cast<Py_ssize_t>($self->bytes.size()));
    }

    /// \brief Replace the data; throws TypeError when it is not bytes.
    void SetBytes(PyObject* data) {
        char* buffer = nullptr;
        Py_ssize_t length = 0;
        if (PyBytes_AsStringAndSize(data, &buffer, &length) != 0) {
            throw std::runtime_error("could not read the bytes of data");
        }
        $self->bytes.assign(buffer, static_cast<std::size_t>(length));
    }
}

// Value is recursive through its list alternative, so the vector template
// needs the class declared before value.h is parsed.
namespace vallis::chem::annotation { class Value; }
%template(ValueVector) std::vector<vallis::chem::annotation::Value>;

ANNOTATION_RETURN_COPY(std::vector<vallis::chem::annotation::Value>)

// The shared molecule pointer is for C++ callers; Python gets copies through
// get_molecule.
%ignore vallis::chem::annotation::Value::MoleculePtr;

%include "vallis/chem/annotation/value.h"

// ============================================================================
// Provenance, keys and targets
// ============================================================================
%template(StringVector) std::vector<std::string>;
%template(ReferenceVector) std::vector<vallis::chem::annotation::Reference>;
%template(ResidueKeyVector) std::vector<vallis::chem::hierarchy::ResidueKey>;
%template(AtomKeyVector) std::vector<vallis::chem::annotation::AtomKey>;
%template(TargetVector) std::vector<vallis::chem::annotation::Target>;
%template(AnnotationVector) std::vector<vallis::chem::annotation::Annotation>;
%template(ReferenceSequenceVector) std::vector<vallis::chem::annotation::ReferenceSequence>;

// GetTargets returns a reference into the annotation, so it copies too.
ANNOTATION_RETURN_COPY(std::vector<vallis::chem::annotation::Target>)


// The hash specializations are for C++ containers; the ordering operators have
// no Python spelling SWIG can wrap.
%ignore std::hash;
%ignore vallis::chem::annotation::AtomKey::operator<;

// In snake_case these factories would share a name with a field of Target, and
// SWIG drops the later of the two (warning 302) instead of failing.
%rename(of_atom) vallis::chem::annotation::Target::Atom;
%rename(of_residue) vallis::chem::annotation::Target::Residue;
%rename(of_component) vallis::chem::annotation::Target::Component;
%rename(of_point) vallis::chem::annotation::Target::Point;

%include "vallis/chem/annotation/provenance.h"
%include "vallis/chem/annotation/target.h"

// ============================================================================
// Annotation
// ============================================================================
%ignore vallis::chem::annotation::Annotation::Annotation(Annotation&&);
%ignore vallis::chem::annotation::Annotation::operator=;

// The views write through to the annotation; the helpers live in _views.py.
%extend vallis::chem::annotation::Annotation {
%pythoncode %{
    @property
    def properties(self):
        from vallis.chem.annotation._views import PropertiesView
        return PropertiesView(self)

    @property
    def tags(self):
        from vallis.chem.annotation._views import TagsView
        return TagsView(self)
%}
}

%include "vallis/chem/annotation/annotation.h"

// ============================================================================
// Kinds
// ============================================================================
// The registry holds C++ validators, so it stays out of Python; the typed
// classes inherit the properties and tags views from Annotation.
%ignore vallis::chem::annotation::RegionAnnotation::RegionAnnotation(RegionAnnotation&&);
%ignore vallis::chem::annotation::SegmentAnnotation::SegmentAnnotation(SegmentAnnotation&&);
%ignore vallis::chem::annotation::SiteAnnotation::SiteAnnotation(SiteAnnotation&&);
%ignore vallis::chem::annotation::ConnectionAnnotation::ConnectionAnnotation(ConnectionAnnotation&&);
%ignore vallis::chem::annotation::InteractionAnnotation::InteractionAnnotation(
    InteractionAnnotation&&);
%ignore vallis::chem::annotation::VariantAnnotation::VariantAnnotation(VariantAnnotation&&);
%ignore vallis::chem::annotation::MissingAnnotation::MissingAnnotation(MissingAnnotation&&);

// The pointer overload is for C++ callers; Python uses residues_between,
// residues_after and residues_before.
%ignore vallis::chem::annotation::MissingAnnotation::Residues;

// The undercased name would be the Python keyword for.
%rename(for_target) vallis::chem::annotation::InteractionAnnotation::For;

%include "vallis/chem/annotation/kinds.h"

// ============================================================================
// Annotation set
// ============================================================================
// The typed Get is for C++ callers; Python converts with typed().
%ignore vallis::chem::annotation::AnnotationSet::Get(const std::string&) const;
%rename(_get_annotation) vallis::chem::annotation::AnnotationSet::Get(const std::string&) const;

// These methods return generic annotations; the wrappers below convert each to
// the typed class of its kind, so the direct wrappers are private.
%rename(_annotations) vallis::chem::annotation::AnnotationSet::Annotations;
%rename(_find) vallis::chem::annotation::AnnotationSet::Find;
%rename(_for_residue) vallis::chem::annotation::AnnotationSet::ForResidue;
%rename(_for_atom) vallis::chem::annotation::AnnotationSet::ForAtom;
%rename(_for_interaction) vallis::chem::annotation::AnnotationSet::ForInteraction;
%rename(_of_kind) vallis::chem::annotation::AnnotationSet::OfKind;
%rename(_with_tag) vallis::chem::annotation::AnnotationSet::WithTag;

// Moves are a C++ optimization; Python copies.
%ignore vallis::chem::annotation::AnnotationSet::AnnotationSet(AnnotationSet&&);
%ignore vallis::chem::annotation::AnnotationSet::operator=;

%extend vallis::chem::annotation::AnnotationSet {
%pythoncode %{
    def annotations(self):
        """Return a list of typed copies of every annotation, in insertion order.

        The copies stay valid after the set changes or is collected.
        """
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._annotations()]

    def for_residue(self, *args):
        """Return typed copies of the annotations on a residue key or an OEAtom's residue."""
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._for_residue(*args)]

    def for_atom(self, *args):
        """Return typed copies of the annotations on an atom key or an OEAtom."""
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._for_atom(*args)]

    def for_interaction(self, hint):
        """Return typed copies of the annotations matching an OEInteractionHint."""
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._for_interaction(hint)]

    def of_kind(self, kind, type=""):
        """Return typed copies of the annotations of a kind and, when given, a type."""
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._of_kind(kind, type)]

    def with_tag(self, tag):
        """Return typed copies of the annotations carrying a tag."""
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._with_tag(tag)]

    def find(
        self,
        *,
        kind=None,
        type=None,
        tags=None,
        tags_any=None,
        source=None,
        residue=None,
        atom=None,
        chain=None,
        reference=None,
        label_contains=None,
    ):
        """Return typed copies of the annotations meeting every given criterion.

        :param kind: Exact kind.
        :param type: Exact type.
        :param tags: Tags that must all be present.
        :param tags_any: Tags of which at least one must be present.
        :param source: Exact provenance source.
        :param residue: A :class:`ResidueKey`; matches residue, atom and fragment
            targets on it and residue ranges containing it.
        :param atom: An :class:`AtomKey`.
        :param chain: A chain id; matches annotations with a target on it.
        :param reference: ``(reference_id, begin, end)``; matches reference ranges
            overlapping the 1-based inclusive range.
        :param label_contains: Case-sensitive substring of the label.
        :returns: The matching annotations in insertion order.
        :raises TypeError: If ``tags`` or ``tags_any`` is a string.
        :raises ValueError: If ``reference`` is not a three-item sequence.
        """
        query = Query()
        if kind is not None:
            query.kind = kind
        if type is not None:
            query.type = type
        for name, value in (("tags", tags), ("tags_any", tags_any)):
            if isinstance(value, str):
                raise TypeError(f"{name} must be a list of strings, not a string")
        if tags is not None:
            query.tags_all = StringVector(list(tags))
        if tags_any is not None:
            query.tags_any = StringVector(list(tags_any))
        if source is not None:
            query.source = source
        if residue is not None:
            query.use_residue = True
            query.residue = residue
        if atom is not None:
            query.use_atom = True
            query.atom = atom
        if chain is not None:
            query.chain = chain
        if reference is not None:
            try:
                reference_id, begin, end = reference
            except (TypeError, ValueError):
                raise ValueError("reference must be (reference_id, begin, end)") from None
            query.reference_id = reference_id
            query.reference_begin = begin
            query.reference_end = end
        if label_contains is not None:
            query.label_contains = label_contains
        from vallis.chem.annotation._typed import typed

        return [typed(a) for a in self._find(query)]

    def get(self, id):
        """Return a copy of the annotation as the typed class of its kind."""
        from vallis.chem.annotation._typed import typed

        return typed(self._get_annotation(id))

    def to_json(self, options=None):
        """Return the set as a JSON document.

        :param options: A :class:`JsonWriteOptions`, or ``None`` for the defaults.
        :returns: The document text.
        :raises ValueError: If text is not valid UTF-8 or a molecule cannot be written.
        """
        if options is None:
            return to_json(self)
        return to_json(self, options)

    @staticmethod
    def from_json(text):
        """Read a set from a JSON document.

        :param text: A document written by :meth:`to_json`.
        :returns: The new set; typed classes come back when it is iterated.
        :raises ValueError: If the document is invalid; the message starts with
            the JSON path of the problem.
        """
        return from_json(text)

    def __len__(self):
        return self.size()

    def __contains__(self, id):
        return self.contains(id)

    def __iter__(self):
        return iter(self.annotations())
%}
}

// The getters return references into the map, so the vectors are copied too.
ANNOTATION_RETURN_COPY(std::vector<vallis::chem::annotation::Run>)
ANNOTATION_RETURN_COPY(std::vector<vallis::chem::annotation::ConstructResidue>)

%template(RunVector) std::vector<vallis::chem::annotation::Run>;
%template(ConstructResidueVector) std::vector<vallis::chem::annotation::ConstructResidue>;
%template(SequenceMapVector) std::vector<vallis::chem::annotation::SequenceMap>;

// sequence_map_from_pairs takes a list of (int, ResidueKey) tuples.
%template(PositionResiduePair) std::pair<int, vallis::chem::hierarchy::ResidueKey>;
%template(PositionResiduePairVector)
    std::vector<std::pair<int, vallis::chem::hierarchy::ResidueKey>>;

%ignore vallis::chem::annotation::SequenceMap::SequenceMap(SequenceMap&&);
%ignore vallis::chem::annotation::SequenceMap::operator=;

%include "vallis/chem/annotation/sequence.h"
%include "vallis/chem/annotation/query.h"
%include "vallis/chem/annotation/annotation_set.h"
%include "vallis/chem/annotation/differences.h"
%include "vallis/chem/annotation/motifs.h"

// ============================================================================
// Renumbering and renaming chains
// ============================================================================
// Python names the component by keyword. SWIG supports keywords for one signature
// only, so the default must not become an overload.
%feature("kwargs") vallis::chem::annotation::renumber_residues;
%feature("compactdefaultargs") vallis::chem::annotation::renumber_residues;
%feature("kwargs") vallis::chem::annotation::rename_chains;
%feature("compactdefaultargs") vallis::chem::annotation::rename_chains;
VALLIS_CHAIN_ARGUMENTS

%include "vallis/chem/annotation/renumber.h"

// ============================================================================
// Resolution
// ============================================================================
// A Resolution owns its positions and unresolved targets as plain values, so
// it stays valid after Python collects the set and the molecule. Unresolved
// returns a reference into the Resolution, so the vector is copied as well.
ANNOTATION_RETURN_COPY(std::vector<vallis::chem::annotation::UnresolvedTarget>)

%template(AtomPositionVector) std::vector<vallis::chem::annotation::AtomPosition>;
%template(UnresolvedTargetVector) std::vector<vallis::chem::annotation::UnresolvedTarget>;

%ignore vallis::chem::annotation::AtomPosition::operator<;

// Every cross-runtime OpenEye type checks at the same precedence, so SWIG
// would treat the molecule and design-unit overloads of resolve as one
// signature and drop the second. A distinct precedence for the design unit
// keeps both; the check itself is unchanged.
%typemap(typecheck, precedence=11) const OEBio::OEDesignUnit& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : _vallis_is_oedesignunit($input) ? 1 : 0;
}

%include "vallis/chem/annotation/resolve.h"

// ============================================================================
// Attaching sets and the atom mirror
// ============================================================================
// set_annotations and clear_annotations take a non-const design unit, whose
// typecheck the shared typemaps also leave at precedence 10; raising it as for
// the const one above keeps the molecule and design-unit overloads apart.
// get_annotations uses the const typecheck above.
%typemap(typecheck, precedence=11) OEBio::OEDesignUnit& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : _vallis_is_oedesignunit($input) ? 1 : 0;
}

%include "vallis/chem/annotation/attach.h"

// ============================================================================
// Interaction matching
// ============================================================================
// annotations_for_hint returns generic annotations and find_hint a pointer into
// the container; the Python package wraps the first to return typed copies and
// implements find_hint from find_hint_index, so the C++ names stay private.
%rename(_annotations_for_hint) vallis::chem::annotation::annotations_for_hint;
%ignore vallis::chem::annotation::find_hint;

%include "vallis/chem/annotation/interactions.h"

// ============================================================================
// Molecule formats and MIME types
// ============================================================================
%include "vallis/chem/annotation/mime.h"

// ============================================================================
// JSON documents
// ============================================================================
// File errors are std::runtime_error, which becomes RuntimeError.
%include "vallis/chem/annotation/json.h"

// ============================================================================
// Annotations from mmCIF and PDB headers
// ============================================================================
%include "vallis/chem/annotation/header.h"
