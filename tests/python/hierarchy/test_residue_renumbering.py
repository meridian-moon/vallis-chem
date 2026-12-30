"""Tests for vallis.chem.hierarchy's old-to-new residue map."""

import gc

import pytest

pytest.importorskip("openeye.oechem")


def _key(number, insertion_code=" ", name="", chain="A"):
    from vallis.chem.hierarchy import ResidueKey

    key = ResidueKey()
    key.chain = chain
    key.number = number
    key.insertion_code = insertion_code
    key.name = name
    return key


def _moved(old, new, name="GLY", polymer=True):
    from vallis.chem.hierarchy import RenumberedResidue

    return RenumberedResidue(from_=_key(old, name=name), to=_key(new, name=name), polymer=polymer)


def _renumbering():
    from vallis.chem.hierarchy import ResidueRenumbering

    pairs = [(10, 110), (11, 111), (14, 114), (15, 115)]
    residues = [_moved(old, new) for old, new in pairs]
    return ResidueRenumbering([*residues, _moved(401, 401, "HOH", polymer=False)])


def _fields(key):
    return (key.chain, key.number, key.insertion_code, key.name, key.component)


def test_residue_fields_and_keywords():
    from vallis.chem.hierarchy import RenumberedResidue

    residue = RenumberedResidue()
    assert residue.polymer is True
    residue.from_ = _key(1, name="GLY")
    residue.to = _key(2, name="GLY")
    residue.polymer = False
    for made in (residue, _moved(1, 2, polymer=False)):
        assert _fields(made.from_) == ("A", 1, " ", "GLY", "")
        assert _fields(made.to) == ("A", 2, " ", "GLY", "")
        assert made.polymer is False
    assert RenumberedResidue(_key(1), _key(2)).polymer is True
    with pytest.raises(TypeError):
        RenumberedResidue(old=_key(1))


def test_a_key_outlives_its_residue():
    key = _moved(1, 2).to
    gc.collect()
    assert _fields(key) == ("A", 2, " ", "GLY", "")


def test_find_returns_none_for_an_absent_residue():
    renumbering = _renumbering()
    asked = _key(10, name="ALA")
    asked.component = "protein"
    assert _fields(renumbering.find(asked)) == ("A", 110, " ", "ALA", "protein")
    assert renumbering.find(_key(12)) is None


def test_place_uses_the_neighbours():
    from vallis.chem.hierarchy import ResidueRenumbering

    renumbering = _renumbering()
    assert _fields(renumbering.place(_key(12, "B"))) == ("A", 112, "B", "", "")
    assert _fields(renumbering.place(_key(16))) == ("A", 116, " ", "", "")
    split = ResidueRenumbering([_moved(11, 111), _moved(14, 112)])
    assert split.place(_key(12)) is None


def test_changes_anything():
    from vallis.chem.hierarchy import ResidueRenumbering

    assert _renumbering().changes_anything() is True
    assert ResidueRenumbering().changes_anything() is False
    assert ResidueRenumbering([]).residues() == []


def test_bad_pairs_raise_value_error():
    from vallis.chem.hierarchy import RenumberedResidue, ResidueRenumbering

    with pytest.raises(ValueError, match="chain"):
        ResidueRenumbering([RenumberedResidue(_key(1), _key(1, chain="B"))])
    with pytest.raises(ValueError, match="twice"):
        ResidueRenumbering([_moved(1, 2), _moved(1, 3)])


def test_takes_any_iterable_of_residues():
    from vallis.chem.hierarchy import ResidueRenumbering

    renumbering = ResidueRenumbering(_moved(n, n + 1) for n in (1, 2))
    assert [r.to.number for r in renumbering.residues()] == [2, 3]
    for bad in (None, 5, "AB", [_key(1)], [None]):
        with pytest.raises(TypeError):
            ResidueRenumbering(bad)


def test_residues_are_copies():
    renumbering = _renumbering()
    residues = renumbering.residues()
    assert type(residues) is list
    assert [r.polymer for r in residues] == [True, True, True, True, False]
    residues[0].to = _key(999, name="GLY")
    residues.clear()
    assert renumbering.residues()[0].to.number == 110

    first = _renumbering().residues()[0]
    gc.collect()
    assert first.from_.number == 10
