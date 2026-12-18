"""Tests for sequence maps."""

import gc

import pytest


def _key(number, chain="A"):
    from vallis.chem.MolAnnotation import ResidueKey

    key = ResidueKey()
    key.chain = chain
    key.number = number
    return key


def _set_with_reference():
    from vallis.chem.MolAnnotation import AnnotationSet, ReferenceSequence

    s = AnnotationSet()
    r = ReferenceSequence()
    r.id = "r"
    r.sequence = "M" * 30
    s.AddReference(r)
    return s


def test_map_from_pairs_is_added_and_looked_up():
    from vallis.chem.MolAnnotation import sequence_map_from_pairs

    s = _set_with_reference()
    s.AddSequenceMap(sequence_map_from_pairs("r", "A", [(10, _key(1)), (11, _key(2))]))
    m = s.GetSequenceMap("r", "A")
    assert m.ReferenceToConstruct(11) == 2
    assert m.ReferenceToConstruct(12) == -1
    assert m.ResidueToReference(_key(1)) == 10
    assert len(s.GetSequenceMaps("r")) == 1
    assert s.HasSequenceMap("r", "A")


def test_unknown_reference_and_missing_map_raise():
    from vallis.chem.MolAnnotation import AnnotationSet, sequence_map_from_pairs

    with pytest.raises(ValueError, match="unknown reference"):
        AnnotationSet().AddSequenceMap(sequence_map_from_pairs("r", "A", [(1, _key(1))]))
    with pytest.raises(IndexError):
        _set_with_reference().GetSequenceMap("r", "A")
    with pytest.raises(ValueError):
        sequence_map_from_pairs("r", "A", [(2, _key(1)), (1, _key(2))])


def test_residue_query_goes_through_the_map_and_json_round_trips():
    from vallis.chem.MolAnnotation import (
        AnnotationSet,
        RegionAnnotation,
        sequence_map_from_pairs,
    )

    s = _set_with_reference()
    s.AddSequenceMap(sequence_map_from_pairs("r", "A", [(10, _key(1)), (11, _key(2))]))
    s.Add(RegionAnnotation.Domain("r", 11, 12, "d"))
    assert len(s.ForResidue(_key(2))) == 1
    assert s.ForResidue(_key(1)) == []
    back = AnnotationSet.from_json(s.to_json())
    assert back.GetSequenceMap("r", "A").SameContent(s.GetSequenceMap("r", "A"))
    assert len(back.ForResidue(_key(2))) == 1


def test_map_parts_survive_their_parent():
    from vallis.chem.MolAnnotation import sequence_map_from_pairs

    m = sequence_map_from_pairs("r", "A", [(10, _key(1)), (12, _key(2))])
    runs = m.GetRuns()
    residues = m.GetResidues()
    first = runs[0]
    residue = residues[0]
    del m, runs, residues
    gc.collect()
    assert first.reference_begin == 10
    assert residue.observed
    assert residue.key.number == 1
