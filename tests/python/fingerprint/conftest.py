"""Shared fixtures for the vallis.chem.fingerprint Python tests."""

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _smiles_mol(smiles: str):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


@pytest.fixture
def aspirin_mol():
    """Create an aspirin molecule (C9H8O4) for testing."""
    return _smiles_mol("CC(=O)OC1=CC=CC=C1C(=O)O")


@pytest.fixture
def aspirin(aspirin_mol):
    """Return the aspirin molecule under the shorter name the newer tests use."""
    return aspirin_mol


@pytest.fixture
def benzene():
    """Create a benzene molecule (C6H6) for testing."""
    return _smiles_mol("c1ccccc1")


@pytest.fixture
def ethanol_mol():
    """Create an ethanol molecule (C2H6O) for testing."""
    return _smiles_mol("CCO")


@pytest.fixture
def panel_mols():
    """Create a feature-diverse four-molecule panel for batch tests."""
    return [_smiles_mol(smiles) for smiles in ("CCO", "c1ccccc1", "CC(=O)O", "CCN")]
