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

DATA_DIR = Path(__file__).resolve().parents[1] / "data"

# The tests copied from oecluster still import oecluster, so they are not collected
# until each module's tests are ported. The distance files listed need
# distance.pdist, distance.cdist or the matrix files, which Task 16 ports.
collect_ignore = [
    "cluster",
    *(
        f"distance/{name}.py"
        for name in (
            "test_archive_counts",
            "test_cdist",
            "test_comparison_list_errors",
            "test_comparison_registry",
            "test_dependency_pins",
            "test_descriptor_comparison",
            "test_fingerprint_storage",
            "test_from_condensed",
            "test_mcs",
            "test_null_self",
            "test_oecluster",
            "test_package_imports",
            "test_pdist",
            "test_rmsd",
            "test_rocs_conformer_order",
            "test_stability",
        )
    ),
]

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
