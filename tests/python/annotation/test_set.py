"""Tests for the annotation set."""

import gc

import pytest


def _set_with_region():
    from vallis.chem.annotation import Annotation, AnnotationSet, RegionAnnotation

    s = AnnotationSet()
    s.add(Annotation("note"))
    s.add(RegionAnnotation.domain("UniProtKB:P00533", 712, 979, "Protein kinase"))
    return s


def test_add_returns_generated_ids():
    from vallis.chem.annotation import Annotation, AnnotationSet

    s = AnnotationSet()
    assert s.add(Annotation("note")) == "a1"
    assert s.add(Annotation("note")) == "a2"
    assert len(s) == 2


def test_iteration_yields_typed_copies_in_insertion_order():
    from vallis.chem.annotation import Annotation, RegionAnnotation

    items = list(_set_with_region())
    assert [a.get_id() for a in items] == ["a1", "a2"]
    assert type(items[0]) is Annotation
    assert isinstance(items[1], RegionAnnotation)


def test_get_returns_typed_class_and_membership():
    from vallis.chem.annotation import RegionAnnotation

    s = _set_with_region()
    assert isinstance(s.get("a2"), RegionAnnotation)
    assert "a2" in s
    assert "a9" not in s
    assert s.contains("a1")


def test_annotation_survives_the_set():
    s = _set_with_region()
    region = s.get("a2")
    first = next(iter(s))
    refs = s.references()
    del s
    gc.collect()
    assert region.get_label() == "Protein kinase"
    assert first.get_kind() == "note"
    assert len(refs) == 0


def test_get_is_a_copy():
    s = _set_with_region()
    a = s.get("a1")
    a.set_label("changed")
    assert s.get("a1").get_label() == ""


def test_invalid_annotation_raises_value_error():
    from vallis.chem.annotation import AnnotationSet, RegionAnnotation

    with pytest.raises(ValueError):
        AnnotationSet().add(RegionAnnotation())


def test_reserved_and_duplicate_ids_raise_value_error():
    from vallis.chem.annotation import Annotation, AnnotationSet

    s = AnnotationSet()
    a = Annotation("note")
    a.set_id("a7")
    with pytest.raises(ValueError, match="reserved"):
        s.add(a)
    a.set_id("kinase")
    s.add(a)
    with pytest.raises(ValueError, match="already used"):
        s.add(a)


def test_unknown_id_raises_index_error():
    from vallis.chem.annotation import AnnotationSet

    s = AnnotationSet()
    with pytest.raises(IndexError):
        s.remove("missing")
    with pytest.raises(IndexError):
        s.get("missing")


def test_references_round_trip_and_survive_the_set():
    from vallis.chem.annotation import AnnotationSet, Provenance, ReferenceSequence

    s = AnnotationSet()
    r = ReferenceSequence()
    r.id = "UniProtKB:P1"
    r.sequence = "MKV"
    r.organism = "Homo sapiens"
    r.taxon_id = 9606
    provenance = Provenance()
    provenance.source = "UniProtKB"
    r.provenance = provenance
    s.add_reference(r)
    s.add_reference(r)
    assert s.has_reference("UniProtKB:P1")
    got = s.get_reference("UniProtKB:P1")
    refs = s.references()
    prov = got.provenance
    del s
    gc.collect()
    assert got == r
    assert refs[0].sequence == "MKV"
    assert prov.source == "UniProtKB"
    r.organism = "Mus musculus"
    with pytest.raises(ValueError):
        AnnotationSet().add_reference(ReferenceSequence())
    s2 = AnnotationSet()
    s2.add_reference(got)
    with pytest.raises(ValueError, match="different content"):
        s2.add_reference(r)


def _catalytic_site_and_deletion():
    from vallis.chem.annotation import (
        ORIGIN_CONFLICT,
        AnnotationSet,
        AtomKey,
        ResidueKey,
        SiteAnnotation,
        VariantAnnotation,
    )

    s = AnnotationSet()
    residue = ResidueKey()
    residue.chain = "A"
    residue.number = 145
    atom = AtomKey()
    atom.residue = residue
    atom.atom_name = "SG"
    s.add(SiteAnnotation.catalytic(residue, atom))
    s.add(VariantAnnotation.deletion("UniProtKB:P1", 100, 104, "ABCDE", ORIGIN_CONFLICT))
    return s, residue, atom


def test_find_by_kind_and_type_returns_typed_copies():
    from vallis.chem.annotation import SiteAnnotation

    s, _, _ = _catalytic_site_and_deletion()
    found = s.find(kind="site", type="catalytic")
    assert len(found) == 1
    assert isinstance(found[0], SiteAnnotation)
    assert found[0].thisown
    assert s.find(kind="site", type="binding") == []


def test_find_by_reference_overlap_residue_and_atom():
    from vallis.chem.annotation import VariantAnnotation

    s, residue, atom = _catalytic_site_and_deletion()
    found = s.find(reference=("UniProtKB:P1", 103, 110))
    assert [type(a) for a in found] == [VariantAnnotation]
    assert s.find(reference=("UniProtKB:P1", 105, 110)) == []
    assert len(s.find(residue=residue)) == 1
    assert len(s.find(atom=atom)) == 1
    assert len(s.for_residue(residue)) == 1
    assert len(s.for_atom(atom)) == 1
    assert len(s.of_kind("variant")) == 1
    assert s.find(chain="A")[0].get_kind() == "site"


def test_find_tags_source_and_label():
    from vallis.chem.annotation import Annotation, AnnotationSet, Provenance

    s = AnnotationSet()
    a = Annotation("note")
    a.tags.add("x")
    a.tags.add("y")
    a.set_label("Protein kinase")
    provenance = Provenance()
    provenance.source = "UniProtKB"
    a.set_provenance(provenance)
    s.add(a)
    s.add(Annotation("note"))
    assert len(s.find(tags=["x", "y"])) == 1
    assert len(s.find(tags_any=["zzz", "y"])) == 1
    assert len(s.find(source="UniProtKB")) == 1
    assert len(s.find(label_contains="kinase")) == 1
    assert s.find(label_contains="Kinase") == []
    assert len(s.with_tag("x")) == 1
    assert len(s.find()) == 2
    with pytest.raises(TypeError):
        s.find(tags="x")
    with pytest.raises(ValueError):
        s.find(reference=("UniProtKB:P1", 1))


def test_query_field_survives_its_parent():
    from vallis.chem.annotation import Query, ResidueKey

    q = Query()
    key = ResidueKey()
    key.chain = "A"
    q.residue = key
    taken = q.residue
    tags = q.tags_all
    del q
    gc.collect()
    assert taken.chain == "A"
    assert taken.thisown
    assert len(tags) == 0


def test_copied_set_keeps_working_queries():
    from vallis.chem.annotation import AnnotationSet

    s, residue, _ = _catalytic_site_and_deletion()
    c = AnnotationSet(s)
    s.remove("a1")
    assert len(c.find(residue=residue)) == 1
    assert s.find(residue=residue) == []


def test_merge_renumbers_reserved_ids():
    from vallis.chem.annotation import Annotation, AnnotationSet

    a = AnnotationSet()
    a.add(Annotation("note"))
    b = AnnotationSet()
    b.add(Annotation("note"))
    a.merge(b)
    assert [x.get_id() for x in a.annotations()] == ["a1", "a2"]


def test_merge_given_id_clash_raises_value_error_and_keeps_the_set():
    from vallis.chem.annotation import Annotation, AnnotationSet

    a = AnnotationSet()
    first = Annotation("note")
    first.set_id("kinase")
    a.add(first)
    b = AnnotationSet()
    b.add(Annotation("note"))
    second = Annotation("note")
    second.set_id("kinase")
    b.add(second)
    with pytest.raises(ValueError, match="kinase"):
        a.merge(b)
    assert len(a) == 1
