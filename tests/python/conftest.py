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

# The cluster tests copied from oecluster still import oecluster, so each file is
# left out until the task that ports the functions it calls (Tasks 20 to 26).
# test_streaming_clustering also calls k_medoids, so it moves to Task 20 whole.
collect_ignore = [
    f"cluster/{name}.py"
    for name in (
        "test_agglomerative",
        "test_bitbirch",
        "test_bitbirch_benchmark",
        "test_bounded_scans",
        "test_cluster_binding_lifetime",
        "test_cluster_caller_pool_mode",
        "test_cluster_cdist",
        "test_cluster_cli",
        "test_cluster_descriptor_comparison",
        "test_cluster_from_condensed",
        "test_cluster_gil_release",
        "test_cluster_mcs",
        "test_cluster_native_bindings",
        "test_cluster_pool_mode",
        "test_cluster_report",
        "test_cluster_rmsd",
        "test_cluster_sparse_accessors",
        "test_cluster_stability",
        "test_cluster_swig_type_verification",
        "test_consensus",
        "test_examples",
        "test_hdbscan",
        "test_integer_arguments",
        "test_isim_report",
        "test_kmedoids",
        "test_lazy_metrics",
        "test_metric_gate",
        "test_murcko",
        "test_parameter_selection",
        "test_partition_agreement",
        "test_representative",
        "test_sar_coherence",
        "test_selection",
        "test_set_diversity",
        "test_streaming_benchmark",
        "test_streaming_clustering",
        "test_streaming_mst",
        "test_streaming_mst_benchmark",
    )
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
