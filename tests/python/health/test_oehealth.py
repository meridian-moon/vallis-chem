"""Tests for the vallis.chem.health Python bindings."""

import gc

import pytest

import vallis.chem
from vallis.chem import health

ASSESSMENTS = [
    (health.ClashAssessment, "clashes"),
    (health.ValenceAssessment, "valence"),
]

LIGAND_SUITE_CHILDREN = ["ligand_bond_lengths", "ligand_planarity"]


class TestAssessments:
    """Each assessment runs on a native openeye.oechem molecule."""

    @pytest.mark.parametrize(("factory", "name"), ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().run(crambin)
        assert result.assessment == name
        assert result.status in (health.Status_PASS, health.Status_WARN)
        assert len(result.metrics) > 0
        for finding in result.findings:
            assert finding.severity != health.Severity_ERROR

    def test_finding_fields_survive_collection(self, crambin_with_hydrogens):
        findings = health.ClashAssessment().run(crambin_with_hydrogens).findings
        gc.collect()
        assert len(findings) > 0
        atom = findings[0].atoms[0]
        assert atom.chain_id == "A"
        assert atom.residue_number > 0
        assert atom.atom_name != ""

    def test_vector_fields_are_owning_copies(self, crambin_with_hydrogens):
        # SWIG converts std::vector members to tuples of owning element proxies
        # (naturalvar). A regression to references would make these proxies
        # non-owning views into the result, which they would outlive.
        result = health.ClashAssessment().run(crambin_with_hydrogens)
        assert isinstance(result.findings, tuple)
        assert isinstance(result.metrics, tuple)
        assert len(result.findings) > 0
        assert result.findings[0].this.own()
        assert isinstance(result.findings[0].atoms, tuple)
        assert result.findings[0].atoms[0].this.own()
        assert result.metrics[0].this.own()

    def test_rejects_2d_molecule(self, ethanol_2d):
        with pytest.raises(ValueError, match="3D"):
            health.ClashAssessment().run(ethanol_2d)

    def test_rejects_non_molecule(self):
        with pytest.raises(TypeError):
            health.ClashAssessment().run("not a molecule")


class TestOptions:
    """Options structs are editable from Python and validated in C++."""

    def test_defaults(self):
        options = health.ClashAssessment().get_options()
        assert options.warning_overlap == pytest.approx(0.4)
        assert options.error_overlap == pytest.approx(1.0)
        assert options.polar_contact_distance == pytest.approx(2.9)
        assert options.hbond_contact_distance == pytest.approx(1.9)

    def test_get_options_returns_an_owning_copy(self):
        assessment = health.ClashAssessment()
        options = assessment.get_options()
        assert options.this.own()
        # Mutating the copy must not change the assessment that produced it.
        options.warning_overlap = 0.9
        assert assessment.get_options().warning_overlap == pytest.approx(0.4)

    def test_invalid_options_raise_value_error(self):
        options = health.ClashOptions()
        options.polar_contact_distance = 0.0
        with pytest.raises(ValueError):
            health.ClashAssessment(options)
        bad_hbond = health.ClashOptions()
        bad_hbond.hbond_contact_distance = 0.0
        with pytest.raises(ValueError):
            health.ClashAssessment(bad_hbond)


class TestSuites:
    """Suites compose assessments in C++ and from Python."""

    def test_get_children_returns_a_tuple_of_owning_proxies(self):
        children = health.ligand_geometry_suite().get_children()
        gc.collect()
        assert isinstance(children, tuple)
        assert len(children) == len(LIGAND_SUITE_CHILDREN)
        assert all(child.this.own() for child in children)
        assert children[0].get_name() == LIGAND_SUITE_CHILDREN[0]

    def test_custom_suite_from_python(self, crambin):
        suite = health.Suite(
            "custom",
            "Clashes and valence.",
            [health.ClashAssessment(), health.ValenceAssessment()],
        )
        result = suite.run(crambin)
        assert result.assessment == "custom"
        assert [child.assessment for child in result.children] == ["clashes", "valence"]

    def test_empty_suite_name_raises_value_error(self):
        with pytest.raises(ValueError):
            health.Suite("", "", [])

    def test_none_child_raises_value_error(self):
        with pytest.raises(ValueError):
            health.Suite("s", "", [health.ClashAssessment(), None])


class TestJson:
    """Results serialize to JSON and to dictionaries."""

    def test_to_dict(self, crambin):
        data = health.ClashAssessment().run(crambin).to_dict()
        assert data["schema_version"] == health.JSON_SCHEMA_VERSION
        assert data["health_version"] == health.__version__
        assert data["assessment"] == "clashes"
        assert list(data["metrics"]) == [
            "n_clashes",
            "clashscore",
            "max_overlap",
            "hydrogens_present",
        ]

    def test_to_json_compact(self, crambin):
        text = health.to_json(health.ValenceAssessment().run(crambin), -1)
        assert "\n" not in text

    def test_suite_children_omit_version_keys(self, crambin):
        data = health.ligand_geometry_suite().run(crambin).to_dict()
        assert len(data["children"]) == len(LIGAND_SUITE_CHILDREN)
        assert "schema_version" not in data["children"][0]


def test_result_and_suite_have_simple_names():
    from vallis.chem import health

    suite = health.ligand_geometry_suite()
    assert type(suite).__name__ == "Suite"
    assert suite.get_name() == "ligand_geometry"


def test_version_available():
    """Verify version info is accessible."""
    assert hasattr(health, "__version__")
    assert hasattr(health, "__version_info__")
    # The health module re-exports the package's version; comparing with the package
    # rather than a literal keeps this test green across vrzn bumps.
    assert health.__version__ == vallis.chem.__version__
    assert health.__version_info__ == vallis.chem.__version_info__


STATUS_ORDER = [
    health.Status_NOT_APPLICABLE,
    health.Status_PASS,
    health.Status_WARN,
    health.Status_FAIL,
    health.Status_ERROR,
]


class TestWorstStatus:
    """worst_status returns the later of two statuses in declaration order."""

    @pytest.mark.parametrize("first", range(5))
    @pytest.mark.parametrize("second", range(5))
    def test_returns_the_later_status(self, first, second):
        a, b = STATUS_ORDER[first], STATUS_ORDER[second]
        assert health.worst_status(a, b) == STATUS_ORDER[max(first, second)]

    def test_error_dominates_and_not_applicable_yields(self):
        assert health.worst_status(health.Status_ERROR, health.Status_PASS) == (
            health.Status_ERROR
        )
        assert health.worst_status(health.Status_NOT_APPLICABLE, health.Status_PASS) == (
            health.Status_PASS
        )
