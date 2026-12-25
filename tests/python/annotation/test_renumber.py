"""Renumbering the residues of an annotation set."""

import pytest

pytest.importorskip("openeye.oechem")


def _key(number, chain="A", component=""):
    from vallis.chem.annotation import ResidueKey

    key = ResidueKey()
    key.chain = chain
    key.number = number
    key.name = "GLY"
    key.component = component
    return key


def _renumbering(*pairs):
    from vallis.chem.hierarchy import RenumberedResidue, ResidueRenumbering

    return ResidueRenumbering([RenumberedResidue(_key(old), _key(new)) for old, new in pairs])


def _set_on(*keys):
    from vallis.chem.annotation import AnnotationSet, SiteAnnotation

    s = AnnotationSet()
    for key in keys:
        s.add(SiteAnnotation.binding([key], "STI"))
    return s


def _numbers(s):
    return [[t.residue.number for t in a.get_targets()] for a in s]


def test_renumber_residues_returns_a_new_set():
    from vallis.chem.annotation import AnnotationSet, SiteAnnotation, renumber_residues

    s = _set_on(_key(10), _key(11))
    out = renumber_residues(s, _renumbering((10, 110), (11, 111)))
    assert isinstance(out, AnnotationSet)
    assert _numbers(out) == [[110], [111]]
    assert _numbers(s) == [[10], [11]]
    assert [a.get_id() for a in out] == ["a1", "a2"]
    assert all(isinstance(a, SiteAnnotation) for a in out)


def test_component_selects_the_keys():
    from vallis.chem.annotation import renumber_residues

    s = _set_on(_key(10, component="protein"), _key(10))
    renumbering = _renumbering((10, 110))
    assert _numbers(renumber_residues(s, renumbering)) == [[10], [110]]
    assert _numbers(renumber_residues(s, renumbering, "protein")) == [[110], [10]]
    assert _numbers(renumber_residues(s, renumbering, component="protein")) == [[110], [10]]


def test_no_place_raises_value_error():
    from vallis.chem.annotation import renumber_residues

    s = _set_on(_key(11), _key(12))
    with pytest.raises(ValueError, match=r"annotation a2: .*A:12"):
        renumber_residues(s, _renumbering((11, 111), (14, 112)))
    assert _numbers(s) == [[11], [12]]


def test_wrong_types_raise_type_error():
    from vallis.chem.annotation import AnnotationSet, renumber_residues

    with pytest.raises(TypeError):
        renumber_residues(AnnotationSet(), [])
    with pytest.raises(TypeError):
        renumber_residues("not a set", _renumbering((1, 2)))
    with pytest.raises(TypeError):
        renumber_residues(AnnotationSet(), _renumbering((1, 2)), 3)
