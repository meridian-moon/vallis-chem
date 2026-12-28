"""Renaming and removing the chains of a molecule."""

import locale
from pathlib import Path

import pytest

oechem = pytest.importorskip("openeye.oechem")

from vallis.chem import annotation, io  # noqa: E402

DATA = Path(__file__).parents[2] / "data"


@pytest.fixture(params=["4INS.pdb", "mmcif/4INS.cif"])
def insulin(request):
    """Insulin with its header, as a PDB file and as an mmCIF file."""
    (mol,) = io.read(str(DATA / request.param))
    return mol


def _chains(mol):
    return {oechem.OEAtomGetResidue(atom).GetExtChainID() for atom in mol.GetAtoms()}


def _annotate(mol):
    key = annotation.ResidueKey()
    key.chain = "A"
    key.number = 1
    key.name = "GLY"
    annotations = annotation.AnnotationSet()
    annotations.add(annotation.SiteAnnotation.binding([key], "STI"))
    annotation.set_annotations(mol, annotations)


def _annotated_chain(mol):
    (site,) = annotation.get_annotations(mol)
    return site.get_targets()[0].residue.chain


def _chain_columns(mol, tag, column):
    lines = io.to_string(mol, "pdb").splitlines()
    return {line[column - 1] for line in lines if line.startswith(tag)}


def test_rename_chains_changes_atoms_and_header(insulin):
    assert io.rename_chains(insulin, {"A": "X", "C": "A"}) is None
    assert _chains(insulin) == {"X", "B", "A", "D"}
    assert _chain_columns(insulin, "SEQRES", 12) == {"X", "B", "A", "D"}
    assert _chain_columns(insulin, "HELIX", 20) == {"X", "B", "A", "D"}


def test_remove_chains_takes_any_iterable(insulin):
    assert io.remove_chains(insulin, (chain for chain in "CD")) is None
    assert _chains(insulin) == {"A", "B"}
    assert _chain_columns(insulin, "SEQRES", 12) == {"A", "B"}
    io.remove_chains(insulin, chains=["A"])
    assert _chains(insulin) == {"B"}
    io.remove_chains(insulin, [])
    assert _chains(insulin) == {"B"}


def test_bad_names_raise_value_error(insulin):
    for names in (
        {"Z": "Y"},
        {"A": ""},
        {"A": "A B"},
        {"A": "A;B"},
        {"A": "C"},
        {"A": "X", "B": "X"},
    ):
        with pytest.raises(ValueError, match="rename_chains"):
            io.rename_chains(insulin, names)
    with pytest.raises(ValueError, match="there is no chain 'Z'; the chains are 'A', 'B'"):
        io.remove_chains(insulin, {"A", "Z"})
    assert _chains(insulin) == {"A", "B", "C", "D"}


def test_control_characters_raise_value_error(insulin):
    _annotate(insulin)
    before = io.to_string(insulin, "pdb")
    # The NUL reaches C++, which refuses it, rather than cutting the name to "X".
    for names in ({"A": "X\x00A"}, {"A": "X\x00A", "B": "X\x00B"}, {"A": "\x01"}):
        with pytest.raises(ValueError, match="control character"):
            io.rename_chains(insulin, names, attached=io.AttachedAnnotations_REWRITE)
    assert _chains(insulin) == {"A", "B", "C", "D"}
    assert io.to_string(insulin, "pdb") == before
    assert _annotated_chain(insulin) == "A"
    # The message writes the NUL out, because a C++ message would end at it.
    with pytest.raises(ValueError, match=r"new name 'X\\x00A' of chain 'A' .*control character"):
        annotation.rename_chains(annotation.get_annotations(insulin), {"A": "X\x00A"})


@pytest.fixture
def utf8_locale():
    """LC_CTYPE as a UTF-8 locale, as Python sets it from the environment, for the test's length."""
    previous = locale.setlocale(locale.LC_CTYPE)
    if "utf8" not in previous.lower().replace("-", ""):
        for name in ("C.UTF-8", "en_US.UTF-8"):
            try:
                locale.setlocale(locale.LC_CTYPE, name)
                break
            except locale.Error:
                pass
        else:
            pytest.skip("no UTF-8 locale")
    yield
    locale.setlocale(locale.LC_CTYPE, previous)


@pytest.mark.usefixtures("utf8_locale")
def test_utf8_names_under_a_utf8_locale(insulin):
    # Some of these bytes are control characters or white space to a UTF-8 locale on macOS:
    # 0x80 of "\u03c0", 0x85 of "\u00c5" and 0xa0 of "\u00e0". The message keeps them whole.
    with pytest.raises(ValueError, match="there is no chain '\u03c0'") as raised:
        io.remove_chains(insulin, {"\u03c0"})
    assert not isinstance(raised.value, UnicodeDecodeError)
    io.rename_chains(insulin, {"A": "\u03c0", "B": "\u00c5", "C": "\u00e0"})
    assert _chains(insulin) == {"\u03c0", "\u00c5", "\u00e0", "D"}
    io.remove_chains(insulin, {"\u03c0"})
    assert _chains(insulin) == {"\u00c5", "\u00e0", "D"}


def test_wrong_types_raise_type_error(insulin):
    for names in ("AB", [("A", "B")], {"A": 1}, {1: "A"}, None):
        with pytest.raises(TypeError, match="dict of str"):
            io.rename_chains(insulin, names)
    # The characters of a string would be taken for chains.
    for chains in ("CD", b"CD", ["C", 1]):
        with pytest.raises(TypeError, match="iterable of str"):
            io.remove_chains(insulin, chains)
    assert _chains(insulin) == {"A", "B", "C", "D"}


def test_attached_annotations(insulin):
    _annotate(insulin)
    with pytest.raises(ValueError, match="annotation set"):
        io.rename_chains(insulin, {"A": "X"})
    assert _chains(insulin) == {"A", "B", "C", "D"}

    io.rename_chains(insulin, {"A": "X"}, io.AttachedAnnotations_REWRITE)
    assert _chains(insulin) == {"X", "B", "C", "D"}
    assert _annotated_chain(insulin) == "X"

    # A set that stays names a chain the molecule no longer has.
    io.remove_chains(insulin, ["X"])
    assert _annotated_chain(insulin) == "X"

    io.rename_chains(insulin, names={"B": "Y"}, attached=io.AttachedAnnotations_CLEAR)
    assert not insulin.HasData(annotation.ANNOTATIONS_TAG)


def test_attached_outside_the_enumeration(insulin):
    _annotate(insulin)
    for attached in (-1, 3, 7):
        with pytest.raises(ValueError, match="AttachedAnnotations"):
            io.rename_chains(insulin, {"A": "X"}, attached)
    assert _chains(insulin) == {"A", "B", "C", "D"}
    assert _annotated_chain(insulin) == "A"


def test_long_name_reaches_every_record():
    (mol,) = io.read(str(DATA / "4INS.pdb"))
    io.rename_chains(mol, {"A": "A-2"})
    text = io.to_string(mol, "mmcif")
    again = io.from_string(text, "mmcif")
    assert _chains(again) == {"A-2", "B", "C", "D"}
    io.rename_chains(again, {"A-2": "A"})
    assert _chain_columns(again, "SEQRES", 12) == {"A", "B", "C", "D"}


def test_conformers_change_together():
    (single,) = io.read(str(DATA / "4INS.pdb"))
    mol = oechem.OEMol(single)
    mol.NewConf(mol.GetActive())
    first, second = mol.GetConfs()
    io.rename_chains(second, {"A": "X"})
    assert _chains(mol) == _chains(first) == {"X", "B", "C", "D"}
    io.remove_chains(first, ["X"])
    assert mol.NumConfs() == 2
    assert _chains(mol) == _chains(second) == {"B", "C", "D"}


def test_design_unit_is_refused():
    du = oechem.OEDesignUnit()
    with pytest.raises(TypeError):
        io.rename_chains(du, {"A": "B"})
    with pytest.raises(TypeError):
        io.remove_chains(du, ["A"])


def test_set_rename_chains():
    key = annotation.ResidueKey()
    key.chain = "A"
    key.number = 1
    key.component = "protein"
    annotations = annotation.AnnotationSet()
    annotations.add(annotation.SiteAnnotation.binding([key], "STI"))

    def chain_of(renamed):
        (site,) = renamed
        return site.get_targets()[0].residue.chain

    assert chain_of(annotation.rename_chains(annotations, {"A": "X"})) == "A"
    assert chain_of(annotation.rename_chains(annotations, {"A": "X"}, "protein")) == "X"
    assert chain_of(annotation.rename_chains(annotations, {"A": "X"}, component="protein")) == "X"
    assert chain_of(annotations) == "A"
    with pytest.raises(ValueError, match="rename_chains"):
        annotation.rename_chains(annotations, {"A": "A,B"})
    with pytest.raises(TypeError, match="dict of str"):
        annotation.rename_chains(annotations, ["A"])
