"""Tests for vallis.chem.hierarchy's residue table and keys."""

import gc
from pathlib import Path

import pytest

oechem = pytest.importorskip("openeye.oechem")

DATA = Path(__file__).resolve().parents[2] / "data"


def _read(name):
    mol = oechem.OEGraphMol()
    with oechem.oemolistream(str(DATA / name)) as stream:
        flavor = oechem.OEIFlavor_Generic_Default | oechem.OEIFlavor_PDB_Default
        stream.SetFlavor(oechem.OEFormat_PDB, flavor | oechem.OEIFlavor_PDB_ALTLOC)
        assert oechem.OEReadMolecule(stream, mol)
    return mol


def _key(number, name=""):
    from vallis.chem.hierarchy import ResidueKey

    key = ResidueKey()
    key.chain = "A"
    key.number = number
    key.name = name
    return key


def test_records_outlive_the_molecule():
    from vallis.chem.hierarchy import ResidueTable

    mol = _read("1crn.pdb")
    table = ResidueTable(mol)
    del mol
    gc.collect()
    assert table.residues()[0].key.name == "THR"


def test_records_outlive_a_temporary_table():
    from vallis.chem.hierarchy import ResidueTable

    residue = ResidueTable(_read("1CBN.pdb")).residues()[0]
    key = ResidueTable(_read("1CBN.pdb")).residues()[0].key
    gc.collect()
    assert (key.chain, key.number, key.insertion_code, key.name) == ("A", 1, " ", "THR")
    assert residue.atom_indices == list(range(21))
    assert residue.alt_locs == ["A", "B"]


def test_annotation_uses_the_same_residue_key_class():
    from vallis.chem import annotation, hierarchy

    assert annotation.ResidueKey is hierarchy.ResidueKey


def test_annotation_exports_the_functions_that_moved():
    from vallis.chem import annotation, hierarchy

    assert annotation.SameName is hierarchy.SameName
    assert annotation.residue_order is hierarchy.residue_order


def test_key_functions():
    from vallis.chem.hierarchy import SameName, normalize_insertion_code, residue_order

    assert normalize_insertion_code("a") == "A"
    assert residue_order(52, "a") == (52, 1)
    assert SameName(_key(1, "SER"), _key(2))
    assert not SameName(_key(1, "SER"), _key(1, "PRO"))


def test_annotation_key_finds_its_residue():
    from vallis.chem.annotation import residue_key_of
    from vallis.chem.hierarchy import ResidueTable

    mol = _read("1CBN.pdb")
    table = ResidueTable(mol)
    residues = table.residues()
    for atom in mol.GetAtoms():
        index = table.find_named(residue_key_of(atom))
        assert atom.GetIdx() in residues[index].atom_indices


def test_microheterogeneous_position():
    from vallis.chem.hierarchy import ResidueTable

    table = ResidueTable(_read("1CBN.pdb"))
    found = table.find(_key(22))
    residues = table.residues()
    assert [residues[i].key.name for i in found] == ["SER", "PRO"]
    assert [residues[i].alternate_residues for i in found] == [[found[1]], [found[0]]]
    assert table.find(_key(99)) == []
    assert table.chains() == ["A"]
    assert table.residues_in_chain("A") == list(range(len(residues)))


def test_results_are_copies():
    from vallis.chem.hierarchy import ResidueTable

    table = ResidueTable(_read("1CBN.pdb"))
    residues = table.residues()
    first = residues[0]
    first.key.name = "XXX"
    first.atom_indices.append(999)
    first.alt_locs.clear()
    first.alternate_residues.append(5)
    residues.clear()
    table.chains().append("Z")
    for residue in (first, table.residues()[0]):
        assert residue.key.name == "THR"
        assert residue.atom_indices == list(range(21))
        assert residue.alt_locs == ["A", "B"]
        assert residue.alternate_residues == []
    assert table.chains() == ["A"]


def test_residue_fields_are_read_only():
    from vallis.chem.hierarchy import ResidueTable

    residue = ResidueTable(_read("1crn.pdb")).residues()[0]
    for field in ("key", "atom_indices", "alt_locs", "alternate_residues"):
        with pytest.raises(AttributeError):
            setattr(residue, field, getattr(residue, field))


def test_find_atoms():
    from vallis.chem.hierarchy import ResidueTable

    table = ResidueTable(_read("1CBN.pdb"))
    assert table.find_atoms(0, " CA ") == [2, 3]
    assert table.find_atoms(0, "XX") == []
    with pytest.raises(IndexError, match="residue index 49"):
        table.find_atoms(49, "CA")
    with pytest.raises(OverflowError):
        table.find_atoms(-1, "CA")
    with pytest.raises(TypeError):
        table.find_atoms("0", "CA")


def test_table_needs_a_molecule():
    from vallis.chem.hierarchy import ResidueTable

    with pytest.raises(TypeError):
        ResidueTable("1crn.pdb")
