"""Tests for the typed region and segment annotations."""

import gc

import pytest


def test_typed_returns_the_registered_class():
    from vallis.chem.MolAnnotation import Annotation, RegionAnnotation, typed

    region = RegionAnnotation.Domain("UniProtKB:P00533", 712, 979, "Protein kinase")
    assert isinstance(typed(Annotation(region)), RegionAnnotation)
    assert type(typed(Annotation("note"))) is Annotation


def test_typed_builds_a_segment():
    from vallis.chem.MolAnnotation import Annotation, SegmentAnnotation, typed

    segment = SegmentAnnotation.OfResidues("linker", "A", 1, " ", 4, " ")
    assert isinstance(typed(Annotation(segment)), SegmentAnnotation)


def test_subclasses_have_property_and_tag_views():
    from vallis.chem.MolAnnotation import RegionAnnotation, SegmentAnnotation

    region = RegionAnnotation.Domain("UniProtKB:P00533", 712, 979, "Protein kinase")
    region.properties["score"] = 0.5
    region.tags.add("kinase")
    assert region.GetProperty("score").AsReal() == 0.5
    assert region.HasTag("kinase")

    segment = SegmentAnnotation()
    segment.SetOrganism("Homo sapiens")
    assert segment.properties["organism"] == "Homo sapiens"


def test_validate_reports_through_value_error():
    from vallis.chem.MolAnnotation import RegionAnnotation

    with pytest.raises(ValueError, match=r"annotation \(no id\):"):
        RegionAnnotation().Validate()


def test_from_annotation_refuses_another_kind():
    from vallis.chem.MolAnnotation import Annotation, RegionAnnotation

    with pytest.raises(ValueError, match="not 'region'"):
        RegionAnnotation.FromAnnotation(Annotation("site"))


def test_typed_rejects_an_invalid_annotation_of_the_kind():
    from vallis.chem.MolAnnotation import Annotation, typed

    with pytest.raises(ValueError):
        typed(Annotation("region"))
    with pytest.raises(ValueError):
        typed(Annotation("segment"))


def test_constants_and_segment_accessors():
    from vallis.chem.MolAnnotation import (
        KIND_REGION,
        REGION_ZINC_FINGER,
        SEGMENT_REFERENCE,
        SegmentAnnotation,
    )

    assert KIND_REGION == "region"
    assert REGION_ZINC_FINGER == "zinc_finger"
    segment = SegmentAnnotation.OfResidues(SEGMENT_REFERENCE, "A", 1, " ", 306, " ")
    with pytest.raises(ValueError):
        segment.Validate()
    segment.SetSourceReference("UniProtKB:P0DTD1")
    segment.SetSourceRange(3264, 3569)
    segment.Validate()
    assert (segment.GetSourceBegin(), segment.GetSourceEnd()) == (3264, 3569)


def test_from_annotation_result_is_owned():
    from vallis.chem.MolAnnotation import RegionAnnotation

    region = RegionAnnotation.Domain("UniProtKB:P1", 1, 5, "d")
    assert region.thisown
    target = region.GetTargets()[0]
    del region
    gc.collect()
    assert target.begin == 1
