"""Tests for AtomIntegrityAssessment in the Python bindings.

These cases come from oehealth's protein health tests: atom integrity is the
one check of that file that stays in vallis-chem.
"""

import pytest

from vallis.chem import MolHealth

HEALTH_ASSESSMENTS = [
    (MolHealth.AtomIntegrityAssessment, "atom_integrity"),
]


class TestHealthAssessments:
    """The atom integrity assessment runs on crambin and passes."""

    @pytest.mark.parametrize(("factory", "name"), HEALTH_ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().Run(crambin)
        assert result.assessment == name
        assert result.status == MolHealth.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.Run(crambin).metrics}

        assert metrics(MolHealth.AtomIntegrityAssessment())["n_atoms_checked"] == 327


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    def test_atom_integrity_options(self):
        assessment = MolHealth.AtomIntegrityAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.coincident_distance == pytest.approx(0.5)
        options.coincident_distance = 0.3
        assert assessment.GetOptions().coincident_distance == pytest.approx(0.5)
        assert MolHealth.AtomIntegrityAssessment(options).GetOptions().coincident_distance == (
            pytest.approx(0.3)
        )
        options.coincident_distance = 0.0
        with pytest.raises(ValueError):
            MolHealth.AtomIntegrityAssessment(options)
