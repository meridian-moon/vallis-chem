"""Shared fixtures for the vallis.chem.descriptor tests."""

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


@pytest.fixture
def aspirin_mol():
    """Create an aspirin molecule (C9H8O4) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")
    return mol


@pytest.fixture
def ethanol_mol():
    """Create an ethanol molecule (C2H6O) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    return mol


@pytest.fixture
def panel_mols():
    """Create a feature-diverse four-molecule panel for batch tests."""
    from openeye import oechem

    mols = []
    for smiles in ("CCO", "c1ccccc1", "CC(=O)O", "CCN"):
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mols.append(mol)
    return mols


@pytest.fixture
def kallisto_molecules():
    """Read three 3D molecules from the kallisto panel, titled after their files."""
    from pathlib import Path

    from openeye import oechem

    panel = Path(__file__).resolve().parents[2] / "data" / "descriptor" / "kallisto_panel"
    mols = []
    for name in ("ethane", "methanol", "toluene"):
        ifs = oechem.oemolistream(str(panel / f"{name}.sdf"))
        mol = oechem.OEGraphMol()
        assert oechem.OEReadMolecule(ifs, mol)
        ifs.close()
        mol.SetTitle(name)
        mols.append(mol)
    return mols
