"""std::optional crosses into Python as a value or None (swig/std_optional.i)."""

from pathlib import Path

import pytest

oechem = pytest.importorskip("openeye.oechem")

DATA = Path(__file__).resolve().parents[2] / "data"


def _crambin():
    from vallis.chem.hierarchy import ResidueTable

    mol = oechem.OEGraphMol()
    with oechem.oemolistream(str(DATA / "1crn.pdb")) as stream:
        assert oechem.OEReadMolecule(stream, mol)
    return ResidueTable(mol)


def _key(number, name):
    from vallis.chem.hierarchy import ResidueKey

    key = ResidueKey()
    key.chain = "A"
    key.number = number
    key.name = name
    return key


def test_missing_value_is_none():
    assert _crambin().find_named(_key(99, "GLY")) is None


def test_present_value_is_int():
    index = _crambin().find_named(_key(1, "THR"))
    assert type(index) is int
    assert index == 0
