"""Tests for selecting residues of a table by selector and by distance."""

from pathlib import Path

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem")

DATA = Path(__file__).resolve().parents[2] / "data"


@pytest.fixture(scope="module")
def mol():
    mol = oechem.OEGraphMol()
    with oechem.oemolistream(str(DATA / "1crn.pdb")) as stream:
        assert oechem.OEReadMolecule(stream, mol)
    return mol


@pytest.fixture(scope="module")
def table(mol):
    from vallis.chem.hierarchy import ResidueTable

    return ResidueTable(mol)


def test_select_by_selector(table):
    from vallis.chem.hierarchy import select_residues
    from vallis.chem.select import Selector

    assert select_residues(table, Selector.from_string(":10::")) == [9]


def test_select_by_set(table):
    from vallis.chem.hierarchy import select_residues
    from vallis.chem.select import Selector, parse_selector_set

    assert select_residues(table, parse_selector_set(":12::,:10::")) == [9, 11]
    python_set = {Selector.from_string(":12::"), Selector.from_string(":10::")}
    assert select_residues(table, python_set) == [9, 11]
    assert select_residues(table, set()) == []


def test_selector_of_is_the_select_class(table):
    import vallis.chem.select
    from vallis.chem.hierarchy import selector_of

    selector = selector_of(table.residues()[9].key)
    assert type(selector) is vallis.chem.select.Selector
    assert selector.to_string() == "ARG:10: :A"


def test_selector_of_is_exact_without_residue_data():
    from vallis.chem.hierarchy import ResidueTable, select_residues, selector_of
    from vallis.chem.select import Selector, parse_selector_set

    mol = oechem.OEGraphMol()
    mol.NewAtom(6)
    residue = oechem.OEResidue()
    residue.SetName("GLY")
    residue.SetResidueNumber(0)
    oechem.OEAtomSetResidue(mol.NewAtom(6), residue)
    table = ResidueTable(mol)

    selectors = [selector_of(r.key) for r in table.residues()]
    assert [s.to_string() for s in selectors] == [" :0: : ", "GLY:0: : "]
    assert [select_residues(table, s) for s in selectors] == [[0], [1]]
    # A list of selectors cannot hold a blank name, but a set can.
    assert select_residues(table, {Selector.from_string(" :0: : ")}) == [0]
    assert select_residues(table, parse_selector_set(" :0: : ")) == [0, 1]


@pytest.mark.parametrize("selector", [":10::", "", b"", ["ARG:10: :A"], None, 10])
def test_select_residues_needs_selectors(table, selector):
    from vallis.chem.hierarchy import select_residues

    with pytest.raises(TypeError):
        select_residues(table, selector)


def test_select_residues_refuses_an_iterator(table):
    from vallis.chem.hierarchy import select_residues
    from vallis.chem.select import Selector

    # Overload resolution would use the iterator up and then select nothing.
    with pytest.raises(TypeError):
        select_residues(table, iter([Selector.from_string(":10::")]))


def test_selector_of_needs_a_key():
    from vallis.chem.hierarchy import selector_of

    with pytest.raises(TypeError):
        selector_of("ARG:10: :A")


def test_residues_near(mol, table):
    from vallis.chem.hierarchy import NearOptions, residues_near

    query = table.residues()[9].atom_indices
    near = residues_near(table, mol, query, 5.0)
    assert isinstance(near, list)
    assert 8 in near and 10 in near and 9 not in near
    for same in (set(query), iter(query), np.array(query), np.array(query, dtype=np.uint32)):
        assert residues_near(table, mol, same, 5.0) == near

    options = NearOptions()
    assert options.heavy_atoms_only and options.exclude_residues_of_query
    options.exclude_residues_of_query = False
    assert residues_near(table, mol, query, 5.0, options) == sorted([*near, 9])
    assert residues_near(table, mol, [], 5.0) == []


@pytest.mark.parametrize("radius", [-1.0, float("nan"), float("inf")])
def test_bad_radius_raises_value_error(mol, table, radius):
    from vallis.chem.hierarchy import residues_near

    with pytest.raises(ValueError, match="radius"):
        residues_near(table, mol, [0], radius)


def test_unknown_atom_raises_value_error(mol, table):
    from vallis.chem.hierarchy import residues_near

    with pytest.raises(ValueError, match="query atom index 999"):
        residues_near(table, mol, [999], 5.0)
    with pytest.raises(ValueError, match="residue table"):
        small = oechem.OEGraphMol()
        small.NewAtom(6)
        residues_near(table, small, [0], 5.0)


def test_missing_coordinates_raise_value_error():
    from vallis.chem.hierarchy import ResidueTable, residues_near

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, "C.C")
    with pytest.raises(ValueError, match="no coordinates for atom index 1"):
        residues_near(ResidueTable(mol), mol, [1], 5.0)


@pytest.mark.parametrize("atoms", ["12", b"12", [1.5], ["1"], 5, None])
def test_atom_indices_must_be_integers(mol, table, atoms):
    from vallis.chem.hierarchy import residues_near

    with pytest.raises(TypeError, match=r"int|iterable"):
        residues_near(table, mol, atoms, 5.0)


def test_negative_atom_index_overflows(mol, table):
    from vallis.chem.hierarchy import residues_near

    with pytest.raises(OverflowError):
        residues_near(table, mol, [-1], 5.0)
