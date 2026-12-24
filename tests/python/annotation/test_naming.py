"""Tests for the names of the annotation classes' Python methods."""

import ast
import gc
from pathlib import Path


def _public_classes():
    from vallis.chem import annotation

    classes = [getattr(annotation, name) for name in annotation.__all__]
    return [c for c in classes if isinstance(c, type)]


def _members_by_class():
    """Return each generated class's fields and methods, read from its source.

    A class keeps only the last definition of a name, so a method written in
    ``%pythoncode`` that hides a field shows in the source but not on the class.
    """
    from vallis.chem import _annotation

    members = {}
    for node in ast.parse(Path(_annotation.__file__).read_text()).body:
        if not isinstance(node, ast.ClassDef):
            continue
        fields, methods = set(), set()
        for item in node.body:
            if isinstance(item, ast.Assign):
                fields.update(t.id for t in item.targets if isinstance(t, ast.Name))
            elif isinstance(item, ast.FunctionDef):
                is_property = any(ast.unparse(d) == "property" for d in item.decorator_list)
                (fields if is_property else methods).add(item.name)
        members[node.name] = (fields, methods)
    return members


def test_public_annotation_methods_are_snake_case():
    classes = _public_classes()
    assert len(classes) > 40
    names = [
        f"{cls.__name__}.{name}"
        for cls in classes
        for name in dir(cls)
        if not name.startswith("_") and callable(getattr(cls, name)) and name != name.lower()
    ]
    assert names == []


def test_no_method_shadows_an_attribute():
    members = _members_by_class()
    assert "atom" in members["Target"][0]
    assert "properties" in members["Annotation"][0]
    clashes = {}
    for cls in _public_classes():
        parts = [members[base.__name__] for base in cls.__mro__ if base.__name__ in members]
        fields = set().union(*(p[0] for p in parts))
        methods = set().union(*(p[1] for p in parts))
        if fields & methods:
            clashes[cls.__name__] = sorted(fields & methods)
    assert clashes == {}


def test_factories_with_reserved_names_are_renamed():
    # SWIG drops a C++ method whose Python name is already a field, so a missing
    # rename loses the factory without a duplicate in the generated source.
    from vallis.chem.annotation import InteractionAnnotation, Target

    for field in ("atom", "residue", "component", "point"):
        assert isinstance(getattr(Target, field), property)
        assert callable(getattr(Target, f"of_{field}", None)), field
    assert callable(getattr(InteractionAnnotation, "for_target", None))


def test_annotations_returns_typed_objects():
    from vallis.chem.annotation import (
        Annotation,
        AnnotationSet,
        AtomKey,
        ResidueKey,
        SiteAnnotation,
    )

    residue = ResidueKey()
    residue.chain = "A"
    residue.number = 145
    atom = AtomKey()
    atom.residue = residue
    atom.atom_name = "SG"
    s = AnnotationSet()
    s.add(SiteAnnotation.catalytic(residue, atom))
    s.add(Annotation("note"))

    found = s.annotations()
    assert type(found[0]) is SiteAnnotation
    assert type(found[0]) is type(next(iter(s)))
    assert [type(a) for a in found] == [SiteAnnotation, Annotation]
    assert len(found) == 2

    # The elements are copies that outlive the set and the returned list.
    site, note = found
    del s, found
    gc.collect()
    assert site.get_site_type() == "catalytic"
    assert note.get_kind() == "note"
