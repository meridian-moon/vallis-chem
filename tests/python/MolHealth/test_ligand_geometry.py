"""Tests for the ligand geometry assessments and suite in the Python bindings."""

import json
from pathlib import Path

import pytest

from vallis.chem import MolHealth

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


@pytest.fixture
def covalent_complex():
    """Read PDB entry 6LU7 (SARS-CoV-2 main protease with the covalent inhibitor N3)."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    stream = oechem.oemolistream(str(DATA_DIR / "6LU7.pdb"))
    assert oechem.OEReadMolecule(stream, mol)
    return mol


class TestLigandAssessments:
    """Each assessment runs on 6LU7 and reports what the C++ tests pin."""

    def test_bond_lengths(self, covalent_complex):
        result = MolHealth.LigandBondLengthAssessment().Run(covalent_complex)
        assert result.assessment == "ligand_bond_lengths"
        assert result.status == MolHealth.Status_WARN
        metrics = {metric.name: metric.value for metric in result.metrics}
        assert metrics["n_ligands"] == 3
        assert metrics["n_bonds"] == 33
        assert metrics["n_assessed"] == 22
        assert metrics["n_unmatched"] == 11
        assert metrics["n_outliers"] == 3
        assert {finding.code for finding in result.findings} == {"ligand_bond_length_outlier"}
        names = [detail.name for detail in result.findings[0].details]
        assert names == ["sigma", "sigma_eff", "n", "allen_row"]

    def test_planarity(self, covalent_complex):
        result = MolHealth.LigandPlanarityAssessment().Run(covalent_complex)
        assert result.assessment == "ligand_planarity"
        assert result.status == MolHealth.Status_FAIL
        metrics = {metric.name: metric.value for metric in result.metrics}
        assert metrics["n_groups"] == 6
        assert metrics["n_outliers"] == 1
        assert metrics["max_distance"] == pytest.approx(0.272, abs=0.0005)
        assert result.findings[0].code == "ligand_planarity_outlier"

    def test_crambin_is_not_applicable(self, crambin):
        for factory in (MolHealth.LigandBondLengthAssessment, MolHealth.LigandPlanarityAssessment):
            result = factory().Run(crambin)
            assert result.status == MolHealth.Status_NOT_APPLICABLE
            assert result.message == "no small-molecule residues"

    def test_json_carries_the_new_metrics(self, covalent_complex):
        report = json.loads(
            MolHealth.to_json(MolHealth.LigandPlanarityAssessment().Run(covalent_complex))
        )
        assert set(report["metrics"]) == {
            "n_ligands",
            "n_groups",
            "n_assessed",
            "n_outliers",
            "max_distance",
        }
        assert report["findings"][0]["code"] == "ligand_planarity_outlier"


class TestLigandOptions:
    """Ligand options come back by value and are validated in C++."""

    def test_bond_length_options(self):
        assessment = MolHealth.LigandBondLengthAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.slop == pytest.approx(0.02)
        assert options.warning_z == pytest.approx(4.0)
        assert options.error_z == pytest.approx(10.0)
        options.slop = 0.05
        assert assessment.GetOptions().slop == pytest.approx(0.02)
        assert MolHealth.LigandBondLengthAssessment(options).GetOptions().slop == pytest.approx(
            0.05
        )
        options.slop = -0.01
        with pytest.raises(ValueError):
            MolHealth.LigandBondLengthAssessment(options)

    def test_planarity_options(self):
        assessment = MolHealth.LigandPlanarityAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.warning_distance == pytest.approx(0.10)
        assert options.error_distance == pytest.approx(0.25)
        options.warning_distance = 0.3
        with pytest.raises(ValueError):
            MolHealth.LigandPlanarityAssessment(options)


class TestLigandGeometrySuite:
    """make_ligand_geometry_suite builds the two-check suite."""

    def test_children(self):
        suite = MolHealth.make_ligand_geometry_suite()
        assert suite.GetName() == "ligand_geometry"
        assert [child.GetName() for child in suite.GetChildren()] == [
            "ligand_bond_lengths",
            "ligand_planarity",
        ]

    def test_status_is_the_worse_child(self, covalent_complex):
        result = MolHealth.make_ligand_geometry_suite().Run(covalent_complex)
        assert [child.status for child in result.children] == [
            MolHealth.Status_WARN,
            MolHealth.Status_FAIL,
        ]
        assert result.status == MolHealth.Status_FAIL
