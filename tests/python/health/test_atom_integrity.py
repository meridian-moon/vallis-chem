"""Tests for AtomIntegrityAssessment in the Python bindings.

These cases come from oehealth's protein health tests: atom integrity is the
one check of that file that stays in vallis-chem.
"""

import pytest

from vallis.chem import health

HEALTH_ASSESSMENTS = [
    (health.AtomIntegrityAssessment, "atom_integrity"),
]


class TestHealthAssessments:
    """The atom integrity assessment runs on crambin and passes."""

    @pytest.mark.parametrize(("factory", "name"), HEALTH_ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().run(crambin)
        assert result.assessment == name
        assert result.status == health.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.run(crambin).metrics}

        assert metrics(health.AtomIntegrityAssessment())["n_atoms_checked"] == 327


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    def test_atom_integrity_options(self):
        assessment = health.AtomIntegrityAssessment()
        options = assessment.get_options()
        assert options.this.own()
        assert options.coincident_distance == pytest.approx(0.5)
        options.coincident_distance = 0.3
        assert assessment.get_options().coincident_distance == pytest.approx(0.5)
        assert health.AtomIntegrityAssessment(options).get_options().coincident_distance == (
            pytest.approx(0.3)
        )
        options.coincident_distance = 0.0
        with pytest.raises(ValueError):
            health.AtomIntegrityAssessment(options)
