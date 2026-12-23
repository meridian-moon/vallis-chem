"""Tests for the typed region and segment annotations."""

import gc

import pytest


def test_typed_returns_the_registered_class():
    from vallis.chem.annotation import Annotation, RegionAnnotation, typed

    region = RegionAnnotation.Domain("UniProtKB:P00533", 712, 979, "Protein kinase")
    assert isinstance(typed(Annotation(region)), RegionAnnotation)
    assert type(typed(Annotation("note"))) is Annotation


def test_typed_builds_a_segment():
    from vallis.chem.annotation import Annotation, SegmentAnnotation, typed

    segment = SegmentAnnotation.OfResidues("linker", "A", 1, " ", 4, " ")
    assert isinstance(typed(Annotation(segment)), SegmentAnnotation)


def test_subclasses_have_property_and_tag_views():
    from vallis.chem.annotation import RegionAnnotation, SegmentAnnotation

    region = RegionAnnotation.Domain("UniProtKB:P00533", 712, 979, "Protein kinase")
    region.properties["score"] = 0.5
    region.tags.add("kinase")
    assert region.GetProperty("score").AsReal() == 0.5
    assert region.HasTag("kinase")

    segment = SegmentAnnotation()
    segment.SetOrganism("Homo sapiens")
    assert segment.properties["organism"] == "Homo sapiens"


def test_segment_taxon_keeps_sixty_four_bits():
    from vallis.chem.annotation import SegmentAnnotation, Value

    segment = SegmentAnnotation.OfResidues("linker", "A", 1, " ", 4, " ")
    segment.SetProperty("taxon_id", Value.FromInt(5_000_000_000))
    assert segment.GetTaxonId() == 5_000_000_000


def test_validate_reports_through_value_error():
    from vallis.chem.annotation import RegionAnnotation

    with pytest.raises(ValueError, match=r"annotation \(no id\):"):
        RegionAnnotation().Validate()


def test_from_annotation_refuses_another_kind():
    from vallis.chem.annotation import Annotation, RegionAnnotation

    with pytest.raises(ValueError, match="not 'region'"):
        RegionAnnotation.FromAnnotation(Annotation("site"))


def test_typed_rejects_an_invalid_annotation_of_the_kind():
    from vallis.chem.annotation import Annotation, typed

    with pytest.raises(ValueError):
        typed(Annotation("region"))
    with pytest.raises(ValueError):
        typed(Annotation("segment"))


def test_constants_and_segment_accessors():
    from vallis.chem.annotation import (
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
    from vallis.chem.annotation import RegionAnnotation

    region = RegionAnnotation.Domain("UniProtKB:P1", 1, 5, "d")
    assert region.thisown
    target = region.GetTargets()[0]
    del region
    gc.collect()
    assert target.begin == 1


def test_typed_builds_site_connection_and_interaction():
    from vallis.chem.annotation import (
        Annotation,
        AtomKey,
        ConnectionAnnotation,
        InteractionAnnotation,
        ResidueKey,
        SiteAnnotation,
        Target,
        typed,
    )

    cys = ResidueKey()
    cys.chain, cys.number = "A", 145
    sg = AtomKey()
    sg.residue, sg.atom_name = cys, "SG"
    site = SiteAnnotation.Catalytic(cys, sg)
    assert isinstance(typed(Annotation(site)), SiteAnnotation)

    conn = ConnectionAnnotation.BetweenPositions("disulfide", "UniProtKB:P1", 31, "SG", 85, "SG")
    assert isinstance(typed(Annotation(conn)), ConnectionAnnotation)

    begin = AtomKey()
    begin.atom_name = "N"
    end = AtomKey()
    end.atom_name = "O"
    target = Target.Interaction("hbond", [begin], [end])
    assert isinstance(typed(Annotation(InteractionAnnotation.For(target))), InteractionAnnotation)


def test_site_connection_interaction_constants():
    from vallis.chem.annotation import (
        CONNECTION_CROSS_LINK,
        CONNECTION_DISULFIDE,
        SITE_BINDING,
        SITE_CATALYTIC,
        SITE_MODIFIED_RESIDUE,
    )

    assert SITE_CATALYTIC == "catalytic"
    assert SITE_BINDING == "binding"
    assert SITE_MODIFIED_RESIDUE == "modified_residue"
    assert CONNECTION_DISULFIDE == "disulfide"
    assert CONNECTION_CROSS_LINK == "cross_link"


def test_site_accessors_and_properties():
    import math

    from vallis.chem.annotation import ConnectionAnnotation, ResidueKey, SiteAnnotation

    residue = ResidueKey()
    residue.chain, residue.number = "A", 1
    site = SiteAnnotation.Binding([residue], "ATP")
    assert site.GetLigandName() == "ATP"
    assert site.properties["ligand_name"] == "ATP"
    site.SetMechanism("nucleophile")
    assert site.properties["mechanism"] == "nucleophile"
    assert len(site.ReactiveAtoms()) == 0

    conn = ConnectionAnnotation.BetweenPositions("disulfide", "UniProtKB:P1", 31, "SG", 85, "SG")
    assert math.isnan(conn.GetDistance())
    conn.SetDistance(2.05)
    assert conn.GetDistance() == 2.05


def test_invalid_site_connection_interaction_raise_value_error():
    from vallis.chem.annotation import (
        Annotation,
        ConnectionAnnotation,
        InteractionAnnotation,
        SiteAnnotation,
        typed,
    )

    for cls in (SiteAnnotation, ConnectionAnnotation, InteractionAnnotation):
        with pytest.raises(ValueError, match=r"annotation \(no id\):"):
            cls().Validate()
    for kind in ("site", "connection", "interaction"):
        with pytest.raises(ValueError):
            typed(Annotation(kind))


def test_site_connection_interaction_results_are_owned():
    from vallis.chem.annotation import ConnectionAnnotation, ResidueKey, SiteAnnotation

    residue = ResidueKey()
    residue.number = 5
    site = SiteAnnotation.Binding([residue], "ATP")
    assert site.thisown
    target = site.GetTargets()[0]
    del site
    gc.collect()
    assert target.residue.number == 5

    conn = ConnectionAnnotation.BetweenPositions("disulfide", "UniProtKB:P1", 1, "SG", 2, "SG")
    assert conn.thisown
    target = conn.GetTargets()[0]
    del conn
    gc.collect()
    assert target.begin == 1


def test_typed_builds_variant_and_missing():
    from vallis.chem.annotation import (
        ORIGIN_ENGINEERED,
        Annotation,
        MissingAnnotation,
        ResidueKey,
        VariantAnnotation,
        typed,
    )

    variant = VariantAnnotation.Substitution("UniProtKB:P00720", 54, "C", "T", ORIGIN_ENGINEERED)
    assert isinstance(typed(Annotation(variant)), VariantAnnotation)
    assert variant.properties["origin"] == "engineered"

    key = ResidueKey()
    key.chain, key.number = "A", 10
    missing = MissingAnnotation.ResiduesAfter("c_terminal", 3, key)
    assert isinstance(typed(Annotation(missing)), MissingAnnotation)
    assert len(missing.Anchors()) == 1


def test_variant_reference_range_and_validation():
    from vallis.chem.annotation import ORIGIN_NATURAL, Target, VariantAnnotation

    insertion = VariantAnnotation.Insertion("UniProtKB:P1", 230, "GG", ORIGIN_NATURAL)
    out = Target()
    assert insertion.GetReferenceRange(out)
    assert (out.begin, out.end) == (231, 230)
    assert not VariantAnnotation().GetReferenceRange(Target())
    with pytest.raises(ValueError, match=r"annotation \(no id\):"):
        VariantAnnotation.Deletion("r", 10, 12, "AB", ORIGIN_NATURAL).Validate()


def test_missing_length_atom_names_and_validation():
    from vallis.chem.annotation import MissingAnnotation, ResidueKey

    key = ResidueKey()
    key.chain, key.number = "A", 4
    other = ResidueKey()
    other.chain, other.number = "A", 9
    loop = MissingAnnotation.ResiduesBetween("internal", -1, key, other)
    assert loop.GetLength() == -1
    assert len(loop.Anchors()) == 2
    loop.SetLength(4)
    assert loop.GetLength() == 4

    atoms = MissingAnnotation.Atoms(key, ["CG", "CD"])
    assert list(atoms.GetAtomNames()) == ["CG", "CD"]
    atoms.SetAtomNames(["CB"])
    assert list(atoms.GetAtomNames()) == ["CB"]
    atoms.SetAtomNames([])
    with pytest.raises(ValueError):
        atoms.Validate()
    with pytest.raises(ValueError):
        MissingAnnotation.ResiduesAfter("middle", 1, key).Validate()


def test_variant_and_missing_results_are_owned():
    from vallis.chem.annotation import (
        ORIGIN_NATURAL,
        MissingAnnotation,
        ResidueKey,
        VariantAnnotation,
    )

    variant = VariantAnnotation.Substitution("UniProtKB:P1", 7, "C", "T", ORIGIN_NATURAL)
    assert variant.thisown
    target = variant.GetTargets()[0]
    del variant
    gc.collect()
    assert target.begin == 7

    key = ResidueKey()
    key.number = 5
    missing = MissingAnnotation.ResiduesBefore("n_terminal", 2, key)
    assert missing.thisown
    anchor = missing.Anchors()[0]
    del missing
    gc.collect()
    assert anchor.atom.residue.number == 5
