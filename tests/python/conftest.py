"""Shared fixtures and configuration for the vallis-chem Python tests."""

import importlib
import warnings
from pathlib import Path

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

from _openeye_modules import OPENEYE_MODULES

# OpenEye's own SWIG modules (not vallis-chem's) raise this DeprecationWarning when
# first imported under Python 3.12+. Importing them once here, with only that message
# ignored, keeps it from reaching the report without hiding the same message from
# vallis-chem's proxies; Python caches modules, so later imports do not warn again.
with warnings.catch_warnings():
    warnings.filterwarnings(
        "ignore",
        message=r"builtin type (SwigPyPacked|SwigPyObject|swigvarlink) has no __module__ attribute",
        category=DeprecationWarning,
    )
    for _module in OPENEYE_MODULES:
        importlib.import_module(f"openeye.{_module}")

# The copied oefp tests in these directories still import oefp, so collecting them
# would fail the whole run. Each of the porting tasks (14-16) removes its entry once
# that directory's tests import vallis.chem instead.
collect_ignore = ["fingerprint", "descriptor", "similarity"]

DATA_DIR = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture
def crambin():
    """Read PDB entry 1CRN (crambin, 46 residues, no hydrogens)."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    stream = oechem.oemolistream(str(DATA_DIR / "1crn.pdb"))
    assert oechem.OEReadMolecule(stream, mol)
    return mol


@pytest.fixture
def ethanol_2d():
    """Create ethanol from SMILES, which has atoms but no 3D coordinates."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    return mol
