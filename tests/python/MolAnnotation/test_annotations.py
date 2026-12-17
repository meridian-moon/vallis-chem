"""Tests for the Annotation record and its property and tag views."""

import gc

import pytest


def test_properties_view_writes_through_to_the_annotation():
    from vallis.chem.MolAnnotation import Annotation

    ann = Annotation("note")
    ann.properties["pKa"] = 8.3
    assert ann.GetProperty("pKa").AsReal() == 8.3
    assert dict(ann.properties) == {"pKa": 8.3}
    assert len(ann.properties) == 1
    del ann.properties["pKa"]
    assert "pKa" not in ann.properties
    with pytest.raises(KeyError):
        ann.properties["pKa"]


def test_tags_view_is_a_mutable_set():
    from vallis.chem.MolAnnotation import Annotation

    ann = Annotation("note")
    ann.tags.add("fusion")
    assert ann.HasTag("fusion")
    assert set(ann.tags) == {"fusion"}
    ann.tags.discard("fusion")
    assert not ann.HasTag("fusion")


def test_missing_property_raises_index_error():
    from vallis.chem.MolAnnotation import Annotation

    with pytest.raises(IndexError, match="no property 'x'"):
        Annotation("note").GetProperty("x")


def test_target_from_get_targets_survives_deleting_the_annotation():
    from vallis.chem import MolAnnotation

    ann = MolAnnotation.Annotation("note")
    ann.AddTarget(MolAnnotation.Target.ReferenceRange("P1", 1, 2, MolAnnotation.ROLE_SUBJECT))
    targets = ann.GetTargets()
    assert targets.thisown
    target = targets[0]
    assert target.thisown
    del ann, targets
    gc.collect()
    _ = [bytearray(1024) for _ in range(2000)]
    assert target.reference_id == "P1"


def test_provenance_from_an_annotation_is_an_owned_copy():
    from vallis.chem import MolAnnotation

    ann = MolAnnotation.Annotation("note")
    prov = MolAnnotation.Provenance()
    prov.source = "src"
    ann.SetProvenance(prov)
    child = ann.GetProvenance()
    assert child.thisown
    del ann
    gc.collect()
    assert child.source == "src"


def test_annotation_vector_holds_annotations():
    from vallis.chem import MolAnnotation

    vec = MolAnnotation.AnnotationVector()
    vec.push_back(MolAnnotation.Annotation("note"))
    element = vec[0]
    assert element.thisown
    del vec
    gc.collect()
    assert element.GetKind() == "note"
