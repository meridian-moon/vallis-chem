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


def _catalytic_site_and_deletion():
    from vallis.chem.MolAnnotation import (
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
    s.Add(SiteAnnotation.Catalytic(residue, atom))
    s.Add(VariantAnnotation.Deletion("UniProtKB:P1", 100, 104, "ABCDE", ORIGIN_CONFLICT))
    return s, residue, atom


def test_find_by_kind_and_type_returns_typed_copies():
    from vallis.chem.MolAnnotation import SiteAnnotation

    s, _, _ = _catalytic_site_and_deletion()
    found = s.find(kind="site", type="catalytic")
    assert len(found) == 1
    assert isinstance(found[0], SiteAnnotation)
    assert found[0].thisown
    assert s.find(kind="site", type="binding") == []


def test_find_by_reference_overlap_residue_and_atom():
    from vallis.chem.MolAnnotation import VariantAnnotation

    s, residue, atom = _catalytic_site_and_deletion()
    found = s.find(reference=("UniProtKB:P1", 103, 110))
    assert [type(a) for a in found] == [VariantAnnotation]
    assert s.find(reference=("UniProtKB:P1", 105, 110)) == []
    assert len(s.find(residue=residue)) == 1
    assert len(s.find(atom=atom)) == 1
    assert len(s.ForResidue(residue)) == 1
    assert len(s.ForAtom(atom)) == 1
    assert len(s.OfKind("variant")) == 1
    assert s.find(chain="A")[0].GetKind() == "site"


def test_find_tags_source_and_label():
    from vallis.chem.MolAnnotation import Annotation, AnnotationSet, Provenance

    s = AnnotationSet()
    a = Annotation("note")
    a.tags.add("x")
    a.tags.add("y")
    a.SetLabel("Protein kinase")
    provenance = Provenance()
    provenance.source = "UniProtKB"
    a.SetProvenance(provenance)
    s.Add(a)
    s.Add(Annotation("note"))
    assert len(s.find(tags=["x", "y"])) == 1
    assert len(s.find(tags_any=["zzz", "y"])) == 1
    assert len(s.find(source="UniProtKB")) == 1
    assert len(s.find(label_contains="kinase")) == 1
    assert s.find(label_contains="Kinase") == []
    assert len(s.WithTag("x")) == 1
    assert len(s.find()) == 2
    with pytest.raises(TypeError):
        s.find(tags="x")
    with pytest.raises(ValueError):
        s.find(reference=("UniProtKB:P1", 1))


def test_query_field_survives_its_parent():
    from vallis.chem.MolAnnotation import Query, ResidueKey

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
    from vallis.chem.MolAnnotation import AnnotationSet

    s, residue, _ = _catalytic_site_and_deletion()
    c = AnnotationSet(s)
    s.Remove("a1")
    assert len(c.find(residue=residue)) == 1
    assert s.find(residue=residue) == []


def test_merge_renumbers_reserved_ids():
    from vallis.chem.MolAnnotation import Annotation, AnnotationSet

    a = AnnotationSet()
    a.Add(Annotation("note"))
    b = AnnotationSet()
    b.Add(Annotation("note"))
    a.Merge(b)
    assert [x.GetId() for x in a.Annotations()] == ["a1", "a2"]


def test_merge_given_id_clash_raises_value_error_and_keeps_the_set():
    from vallis.chem.MolAnnotation import Annotation, AnnotationSet

    a = AnnotationSet()
    first = Annotation("note")
    first.SetId("kinase")
    a.Add(first)
    b = AnnotationSet()
    b.Add(Annotation("note"))
    second = Annotation("note")
    second.SetId("kinase")
    b.Add(second)
    with pytest.raises(ValueError, match="kinase"):
        a.Merge(b)
    assert len(a) == 1
