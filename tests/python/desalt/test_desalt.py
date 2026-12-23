"""Tests of the ``vallis.chem.desalt`` Python API."""

import pytest
from openeye import oechem

from vallis.chem import desalt, io


def _smiles(mol):
    return oechem.OEMolToSmiles(mol)


def _sd_pairs(mol):
    return [(pair.GetTag(), pair.GetValue()) for pair in oechem.OEGetSDDataPairs(mol)]


def test_bare_desalter_strips_halide(aspirin_hcl_mol):
    result = desalt.Desalter().desalt(aspirin_hcl_mol)
    assert "Halides" in result.stripped_names
    assert "." not in _smiles(result.mol)


def test_desalt_returns_result_object(aspirin_hcl_mol):
    result = desalt.Desalter().desalt(aspirin_hcl_mol)
    assert isinstance(result, desalt.DesaltResult)
    assert isinstance(result.mol, oechem.OEMolBase)
    assert isinstance(result.stripped_names, list)


def test_solvents_off_by_default(drug_water_mol):
    # Bare Desalter() must NOT strip the water component, and must strip nothing.
    result = desalt.Desalter().desalt(drug_water_mol)
    assert "." in _smiles(result.mol)
    assert result.stripped_names == []


def test_strip_solvents_removes_water(drug_water_mol):
    result = desalt.Desalter(strip_solvents=True).desalt(drug_water_mol)
    assert "." not in _smiles(result.mol)


def test_single_component_salt_former_survives_by_default(pyridine_mol):
    result = desalt.Desalter().desalt(pyridine_mol)
    assert result.stripped_names == []
    assert _smiles(result.mol) == _smiles(pyridine_mol)


def test_aggressive_strips_single_component_salt_former(pyridine_mol):
    result = desalt.Desalter(aggressive=True).desalt(pyridine_mol)
    # Pyridine matches a bundled pattern; aggressive empties the molecule.
    assert result.mol.NumAtoms() == 0
    assert result.stripped_names


def test_pattern_count_and_aggressive_properties():
    salts_only = desalt.Desalter()
    with_solvents = desalt.Desalter(strip_solvents=True)
    assert salts_only.pattern_count > 0
    assert with_solvents.pattern_count > salts_only.pattern_count
    assert desalt.Desalter(aggressive=True).aggressive is True
    assert salts_only.aggressive is False


def test_immutable_facade():
    d = desalt.Desalter()
    with pytest.raises(AttributeError):
        d.aggressive = True


def test_custom_salt_file_override(tmp_path, mol_factory):
    salt_file = tmp_path / "mini.smarts"
    salt_file.write_text("[F,Cl,Br,I]   Halides\n", encoding="utf-8")
    result = desalt.Desalter(salt_file=salt_file).desalt(
        mol_factory("CC(=O)Oc1ccccc1C(=O)O.Cl")
    )
    assert "Halides" in result.stripped_names


def test_custom_salt_file_with_bundled_solvents(tmp_path, drug_water_mol):
    # Custom salts + strip_solvents=True (no solvent_file) must still pull in the
    # bundled solvents and strip the water.
    salt_file = tmp_path / "mini.smarts"
    salt_file.write_text("[F,Cl,Br,I]   Halides\n", encoding="utf-8")
    result = desalt.Desalter(salt_file=salt_file, strip_solvents=True).desalt(drug_water_mol)
    assert "." not in _smiles(result.mol)


def test_missing_file_raises_pattern_file_error():
    with pytest.raises(desalt.PatternFileError):
        desalt.Desalter(salt_file="/no/such/file.smarts")


def test_malformed_smarts_raises_invalid_pattern_error(tmp_path):
    bad = tmp_path / "bad.smarts"
    bad.write_text("[Cl   Halide\n", encoding="utf-8")
    with pytest.raises(desalt.InvalidPatternError):
        desalt.Desalter(salt_file=bad)


def test_errors_share_base_class(tmp_path):
    with pytest.raises(desalt.DesaltError):
        desalt.Desalter(salt_file="/no/such/file.smarts")


@pytest.mark.parametrize("value", [None, "CCO", 3])
def test_non_molecule_raises_type_error(value):
    with pytest.raises(TypeError):
        desalt.Desalter().desalt(value)


def test_multi_conformer_molecule():
    mol = oechem.OEMol()
    oechem.OESmilesToMol(mol, "c1ccncc1C(=O)NC.Cl")
    coords = oechem.OEFloatArray(mol.NumAtoms() * 3)
    mol.GetCoords(coords)
    mol.NewConf(coords)
    assert mol.NumConfs() == 2

    result = desalt.Desalter().desalt(mol)
    assert result.stripped_names == ["Halides"]
    assert isinstance(result.mol, oechem.OEGraphMol)


def test_result_repr(aspirin_hcl_mol):
    result = desalt.Desalter().desalt(aspirin_hcl_mol)
    assert repr(result) == "DesaltResult(stripped_names=['Halides'], mol=<OEGraphMol>)"


def test_sd_data_is_not_repeated(mol_factory):
    mol = mol_factory("c1ccccc1CCN.Cl.c1ccccc1CCO", "t")
    oechem.OEAddSDData(mol, "ID", "42")
    oechem.OEAddSDData(mol, "ID", "43")
    mol.AddData("multi", 1)
    mol.AddData("multi", 2)

    result = desalt.Desalter().desalt(mol)

    assert _sd_pairs(result.mol) == [("ID", "42"), ("ID", "43")]
    assert [d.GetData() for d in result.mol.GetDataIter(oechem.OEGetTag("multi"))] == [1, 2]


@pytest.mark.parametrize("smiles", ["c1ccccc1CCN.Cl", "c1ccccc1CCN.Cl.c1ccccc1CCO", "c1ccccc1CCN"])
def test_sd_data_survives_a_file_round_trip(smiles, tmp_path, mol_factory):
    record = mol_factory(smiles, "t")
    oechem.OESetSDData(record, "IC50", "42")
    oechem.OESetSDData(record, "ASSAY", "binding")
    source, output = tmp_path / "in.sdf", tmp_path / "out.sdf"
    with io.write(source) as writer:
        writer.append(record)

    # io.read gives an OEMol by default, and OEChem puts the SD data on its conformer.
    (mol,) = list(io.read(source))
    assert isinstance(mol, oechem.OEMol)
    result = desalt.Desalter().desalt(mol)
    with io.write(output) as writer:
        writer.append(result.mol)

    expected = [("IC50", "42"), ("ASSAY", "binding")]
    assert _sd_pairs(result.mol) == expected
    (written,) = list(io.read(output).as_type(oechem.OEGraphMol))
    assert _sd_pairs(written) == expected
