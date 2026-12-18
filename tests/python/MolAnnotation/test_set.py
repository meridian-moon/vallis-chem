"""Tests for the annotation set."""

import gc

import pytest


def _set_with_region():
    from vallis.chem.MolAnnotation import Annotation, AnnotationSet, RegionAnnotation

    s = AnnotationSet()
    s.Add(Annotation("note"))
    s.Add(RegionAnnotation.Domain("UniProtKB:P00533", 712, 979, "Protein kinase"))
    return s


def test_add_returns_generated_ids():
    from vallis.chem.MolAnnotation import Annotation, AnnotationSet

    s = AnnotationSet()
    assert s.Add(Annotation("note")) == "a1"
    assert s.Add(Annotation("note")) == "a2"
    assert len(s) == 2


def test_iteration_yields_typed_copies_in_insertion_order():
    from vallis.chem.MolAnnotation import Annotation, RegionAnnotation

    items = list(_set_with_region())
    assert [a.GetId() for a in items] == ["a1", "a2"]
    assert type(items[0]) is Annotation
    assert isinstance(items[1], RegionAnnotation)


def test_get_returns_typed_class_and_membership():
    from vallis.chem.MolAnnotation import RegionAnnotation

    s = _set_with_region()
    assert isinstance(s.Get("a2"), RegionAnnotation)
    assert "a2" in s
    assert "a9" not in s
    assert s.Contains("a1")


def test_annotation_survives_the_set():
    s = _set_with_region()
    region = s.Get("a2")
    first = next(iter(s))
    refs = s.References()
    del s
    gc.collect()
    assert region.GetLabel() == "Protein kinase"
    assert first.GetKind() == "note"
    assert len(refs) == 0


def test_get_is_a_copy():
    s = _set_with_region()
    a = s.Get("a1")
    a.SetLabel("changed")
    assert s.Get("a1").GetLabel() == ""


def test_invalid_annotation_raises_value_error():
    from vallis.chem.MolAnnotation import AnnotationSet, RegionAnnotation

    with pytest.raises(ValueError):
        AnnotationSet().Add(RegionAnnotation())


def test_reserved_and_duplicate_ids_raise_value_error():
    from vallis.chem.MolAnnotation import Annotation, AnnotationSet

    s = AnnotationSet()
    a = Annotation("note")
    a.SetId("a7")
    with pytest.raises(ValueError, match="reserved"):
        s.Add(a)
    a.SetId("kinase")
    s.Add(a)
    with pytest.raises(ValueError, match="already used"):
        s.Add(a)


def test_unknown_id_raises_index_error():
    from vallis.chem.MolAnnotation import AnnotationSet

    s = AnnotationSet()
    with pytest.raises(IndexError):
        s.Remove("missing")
    with pytest.raises(IndexError):
        s.Get("missing")


def test_references_round_trip_and_survive_the_set():
    from vallis.chem.MolAnnotation import AnnotationSet, Provenance, ReferenceSequence

    s = AnnotationSet()
    r = ReferenceSequence()
    r.id = "UniProtKB:P1"
    r.sequence = "MKV"
    r.organism = "Homo sapiens"
    r.taxon_id = 9606
    provenance = Provenance()
    provenance.source = "UniProtKB"
    r.provenance = provenance
    s.AddReference(r)
    s.AddReference(r)
    assert s.HasReference("UniProtKB:P1")
    got = s.GetReference("UniProtKB:P1")
    refs = s.References()
    prov = got.provenance
    del s
    gc.collect()
    assert got == r
    assert refs[0].sequence == "MKV"
    assert prov.source == "UniProtKB"
    r.organism = "Mus musculus"
    with pytest.raises(ValueError):
        AnnotationSet().AddReference(ReferenceSequence())
    s2 = AnnotationSet()
    s2.AddReference(got)
    with pytest.raises(ValueError, match="different content"):
        s2.AddReference(r)
