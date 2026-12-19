// swig/MolAnnotation.i
// SWIG interface file for the vallis.chem.MolAnnotation Python bindings
%module(package="vallis.chem") _MolAnnotation

%{
#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include <stdexcept>
#include <string>
#include <vector>

using namespace Vallis::MolAnnotation;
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
%include "std_pair.i"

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
// Version macros
// ============================================================================
// MolAnnotation shares libvallis_chem's version, so the macros come from the
// one header that defines it rather than from a second copy here.
%include "vallis/chem/MolIO/version.h"

// ============================================================================
// Wrapped API
// ============================================================================
// Struct members are returned by value, not as views into a parent that Python
// may collect first.
%feature("naturalvar", "1");

// Return by copy for the same reason: a reference into a temporary would
// dangle once Python collects it.
%define MOLANNOTATION_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef

// The typemaps must precede the %template lines below so vector element access
// (a const reference into the vector) copies as well.
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Point3)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Value)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Blob)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::ResidueKey)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::AtomKey)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Target)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Provenance)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Reference)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Annotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::ReferenceSequence)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Run)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::ConstructResidue)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::SequenceMap)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::RegionAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::SegmentAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::SiteAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::ConnectionAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::InteractionAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::VariantAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::MissingAnnotation)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Query)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::AtomPosition)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::UnresolvedTarget)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::ResolveOptions)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::Resolution)
MOLANNOTATION_RETURN_COPY(Vallis::MolAnnotation::MirrorOptions)

// Blob bytes can hold NUL bytes and are not text, so they cross as Python
// bytes through the extensions below rather than as a std::string member.
%ignore Vallis::MolAnnotation::Blob::bytes;

// Only bytes are accepted, never a str or bytearray, so a text value cannot be
// stored as binary data by accident.
%typemap(in) PyObject* data {
    if (!PyBytes_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError, "data must be bytes");
    }
    $1 = $input;
}

// The structs are aggregates, which SWIG gives only a default constructor.
%extend Vallis::MolAnnotation::Point3 {
    Point3(double x = 0.0, double y = 0.0, double z = 0.0) {
        return new Vallis::MolAnnotation::Point3{x, y, z};
    }
}

%extend Vallis::MolAnnotation::Blob {
    Blob(PyObject* data, const std::string& mime_type) {
        char* buffer = nullptr;
        Py_ssize_t length = 0;
        if (PyBytes_AsStringAndSize(data, &buffer, &length) != 0) {
            throw std::runtime_error("could not read the bytes of data");
        }
        auto* blob = new Vallis::MolAnnotation::Blob();
        blob->bytes.assign(buffer, static_cast<std::size_t>(length));
        blob->mime_type = mime_type;
        return blob;
    }

    PyObject* GetBytes() const {
        return PyBytes_FromStringAndSize(
            $self->bytes.data(), static_cast<Py_ssize_t>($self->bytes.size()));
    }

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
namespace Vallis { namespace MolAnnotation { class Value; } }
%template(ValueVector) std::vector<Vallis::MolAnnotation::Value>;

MOLANNOTATION_RETURN_COPY(std::vector<Vallis::MolAnnotation::Value>)

// The shared molecule pointer is for C++ callers; Python gets copies through
// GetMolecule.
%ignore Vallis::MolAnnotation::Value::MoleculePtr;

%include "vallis/chem/MolAnnotation/value.h"

// ============================================================================
// Provenance, keys and targets
// ============================================================================
%template(StringVector) std::vector<std::string>;
%template(ReferenceVector) std::vector<Vallis::MolAnnotation::Reference>;
%template(ResidueKeyVector) std::vector<Vallis::MolAnnotation::ResidueKey>;
%template(AtomKeyVector) std::vector<Vallis::MolAnnotation::AtomKey>;
%template(TargetVector) std::vector<Vallis::MolAnnotation::Target>;
%template(AnnotationVector) std::vector<Vallis::MolAnnotation::Annotation>;
%template(ReferenceSequenceVector) std::vector<Vallis::MolAnnotation::ReferenceSequence>;

// GetTargets returns a reference into the annotation, so it copies too.
MOLANNOTATION_RETURN_COPY(std::vector<Vallis::MolAnnotation::Target>)


// The hash specializations are for C++ containers; the ordering operators have
// no Python spelling SWIG can wrap.
%ignore std::hash;
%ignore Vallis::MolAnnotation::ResidueKey::operator<;
%ignore Vallis::MolAnnotation::AtomKey::operator<;

%include "vallis/chem/MolAnnotation/provenance.h"
%include "vallis/chem/MolAnnotation/target.h"

// ============================================================================
// Annotation
// ============================================================================
%ignore Vallis::MolAnnotation::Annotation::Annotation(Annotation&&);
%ignore Vallis::MolAnnotation::Annotation::operator=;

// The views write through to the annotation; the helpers live in _views.py.
%extend Vallis::MolAnnotation::Annotation {
%pythoncode %{
    @property
    def properties(self):
        from vallis.chem.MolAnnotation._views import PropertiesView
        return PropertiesView(self)

    @property
    def tags(self):
        from vallis.chem.MolAnnotation._views import TagsView
        return TagsView(self)
%}
}

%include "vallis/chem/MolAnnotation/annotation.h"

// ============================================================================
// Kinds
// ============================================================================
// The registry holds C++ validators, so it stays out of Python; the typed
// classes inherit the properties and tags views from Annotation.
%ignore Vallis::MolAnnotation::RegionAnnotation::RegionAnnotation(RegionAnnotation&&);
%ignore Vallis::MolAnnotation::SegmentAnnotation::SegmentAnnotation(SegmentAnnotation&&);
%ignore Vallis::MolAnnotation::SiteAnnotation::SiteAnnotation(SiteAnnotation&&);
%ignore Vallis::MolAnnotation::ConnectionAnnotation::ConnectionAnnotation(ConnectionAnnotation&&);
%ignore Vallis::MolAnnotation::InteractionAnnotation::InteractionAnnotation(
    InteractionAnnotation&&);
%ignore Vallis::MolAnnotation::VariantAnnotation::VariantAnnotation(VariantAnnotation&&);
%ignore Vallis::MolAnnotation::MissingAnnotation::MissingAnnotation(MissingAnnotation&&);

// The pointer overload is for C++ callers; Python uses ResiduesBetween,
// ResiduesAfter and ResiduesBefore.
%ignore Vallis::MolAnnotation::MissingAnnotation::Residues;

%include "vallis/chem/MolAnnotation/kinds.h"

// ============================================================================
// Annotation set
// ============================================================================
// The typed Get is for C++ callers; Python converts with typed().
%ignore Vallis::MolAnnotation::AnnotationSet::Get(const std::string&) const;
%rename(_GetAnnotation) Vallis::MolAnnotation::AnnotationSet::Get(const std::string&) const;

// The query methods return generic annotations; the wrappers below convert each
// to the typed class of its kind, so the C++ names are kept private.
%rename(_Find) Vallis::MolAnnotation::AnnotationSet::Find;
%rename(_ForResidue) Vallis::MolAnnotation::AnnotationSet::ForResidue;
%rename(_ForAtom) Vallis::MolAnnotation::AnnotationSet::ForAtom;
%rename(_ForInteraction) Vallis::MolAnnotation::AnnotationSet::ForInteraction;
%rename(_OfKind) Vallis::MolAnnotation::AnnotationSet::OfKind;
%rename(_WithTag) Vallis::MolAnnotation::AnnotationSet::WithTag;

// Moves are a C++ optimization; Python copies.
%ignore Vallis::MolAnnotation::AnnotationSet::AnnotationSet(AnnotationSet&&);
%ignore Vallis::MolAnnotation::AnnotationSet::operator=;

%extend Vallis::MolAnnotation::AnnotationSet {
%pythoncode %{
    def Find(self, query):
        """Return typed copies of the annotations meeting a :class:`Query`."""
        from vallis.chem.MolAnnotation._typed import typed

        return [typed(a) for a in self._Find(query)]

    def ForResidue(self, *args):
        """Return typed copies of the annotations on a residue key or an OEAtom's residue."""
        from vallis.chem.MolAnnotation._typed import typed

        return [typed(a) for a in self._ForResidue(*args)]

    def ForAtom(self, *args):
        """Return typed copies of the annotations on an atom key or an OEAtom."""
        from vallis.chem.MolAnnotation._typed import typed

        return [typed(a) for a in self._ForAtom(*args)]

    def ForInteraction(self, hint):
        """Return typed copies of the annotations matching an OEInteractionHint."""
        from vallis.chem.MolAnnotation._typed import typed

        return [typed(a) for a in self._ForInteraction(hint)]

    def OfKind(self, kind, type=""):
        """Return typed copies of the annotations of a kind and, when given, a type."""
        from vallis.chem.MolAnnotation._typed import typed

        return [typed(a) for a in self._OfKind(kind, type)]

    def WithTag(self, tag):
        """Return typed copies of the annotations carrying a tag."""
        from vallis.chem.MolAnnotation._typed import typed

        return [typed(a) for a in self._WithTag(tag)]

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
        return self.Find(query)

    def Get(self, id):
        """Return a copy of the annotation as the typed class of its kind."""
        from vallis.chem.MolAnnotation._typed import typed

        return typed(self._GetAnnotation(id))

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
        return self.Size()

    def __contains__(self, id):
        return self.Contains(id)

    def __iter__(self):
        from vallis.chem.MolAnnotation._typed import typed

        return iter([typed(a) for a in self.Annotations()])
%}
}

// The getters return references into the map, so the vectors are copied too.
MOLANNOTATION_RETURN_COPY(std::vector<Vallis::MolAnnotation::Run>)
MOLANNOTATION_RETURN_COPY(std::vector<Vallis::MolAnnotation::ConstructResidue>)

%template(RunVector) std::vector<Vallis::MolAnnotation::Run>;
%template(ConstructResidueVector) std::vector<Vallis::MolAnnotation::ConstructResidue>;
%template(SequenceMapVector) std::vector<Vallis::MolAnnotation::SequenceMap>;

// sequence_map_from_pairs takes a list of (int, ResidueKey) tuples.
%template(PositionResiduePair) std::pair<int, Vallis::MolAnnotation::ResidueKey>;
%template(PositionResiduePairVector)
    std::vector<std::pair<int, Vallis::MolAnnotation::ResidueKey>>;

%ignore Vallis::MolAnnotation::SequenceMap::SequenceMap(SequenceMap&&);
%ignore Vallis::MolAnnotation::SequenceMap::operator=;

%include "vallis/chem/MolAnnotation/sequence.h"
%include "vallis/chem/MolAnnotation/query.h"
%include "vallis/chem/MolAnnotation/annotation_set.h"
%include "vallis/chem/MolAnnotation/differences.h"
%include "vallis/chem/MolAnnotation/motifs.h"

// ============================================================================
// Resolution
// ============================================================================
// A Resolution owns its positions and unresolved targets as plain values, so
// it stays valid after Python collects the set and the molecule. Unresolved
// returns a reference into the Resolution, so the vector is copied as well.
MOLANNOTATION_RETURN_COPY(std::vector<Vallis::MolAnnotation::UnresolvedTarget>)

%template(AtomPositionVector) std::vector<Vallis::MolAnnotation::AtomPosition>;
%template(UnresolvedTargetVector) std::vector<Vallis::MolAnnotation::UnresolvedTarget>;

%ignore Vallis::MolAnnotation::AtomPosition::operator<;

// Every cross-runtime OpenEye type checks at the same precedence, so SWIG
// would treat the molecule and design-unit overloads of resolve as one
// signature and drop the second. A distinct precedence for the design unit
// keeps both; the check itself is unchanged.
%typemap(typecheck, precedence=11) const OEBio::OEDesignUnit& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : _vallis_is_oedesignunit($input) ? 1 : 0;
}

%include "vallis/chem/MolAnnotation/resolve.h"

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

%include "vallis/chem/MolAnnotation/attach.h"

// ============================================================================
// Interaction matching
// ============================================================================
// annotations_for_hint returns generic annotations and find_hint a pointer into
// the container; the Python package wraps the first to return typed copies and
// implements find_hint from find_hint_index, so the C++ names stay private.
%rename(_annotations_for_hint) Vallis::MolAnnotation::annotations_for_hint;
%ignore Vallis::MolAnnotation::find_hint;

%include "vallis/chem/MolAnnotation/interactions.h"

// ============================================================================
// Molecule formats and MIME types
// ============================================================================
%include "vallis/chem/MolAnnotation/mime.h"

// ============================================================================
// JSON documents
// ============================================================================
// File errors are std::runtime_error, which becomes RuntimeError.
%include "vallis/chem/MolAnnotation/json.h"

// ============================================================================
// Annotations from mmCIF and PDB headers
// ============================================================================
%include "vallis/chem/MolAnnotation/header.h"
