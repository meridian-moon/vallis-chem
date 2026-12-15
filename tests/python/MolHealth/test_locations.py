"""Tests for finding locations, the finding index and annotation in the Python bindings."""

import gc

import pytest

import oehealth
from oehealth import _build_info

# Generic data written by the extension is visible to openeye.oechem only when both
# use the same OpenEye libraries, as wheels do; a static development build keeps its
# own tag table.
SHARED_RUNTIME = getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") == "SHARED"


def atom_named(mol, residue_number, name):
    """Return the atom of a residue with a trimmed name."""
    from openeye import oechem

    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


class TestDataModel:
    """Kinds, roles, points and missing names read by value."""

    def test_enums_are_exposed(self):
        kinds = [
            oehealth.FindingKind_ATOM,
            oehealth.FindingKind_BOND,
            oehealth.FindingKind_ANGLE,
            oehealth.FindingKind_TORSION,
            oehealth.FindingKind_CONTACT,
            oehealth.FindingKind_LINK,
            oehealth.FindingKind_GROUP,
            oehealth.FindingKind_RESIDUE,
        ]
        assert kinds == list(range(8))
        roles = [oehealth.AtomRole_SUBJECT, oehealth.AtomRole_CONTEXT, oehealth.AtomRole_PARTNER]
        assert roles == [0, 1, 2]

    def test_defaults(self):
        finding = oehealth.Finding()
        assert finding.kind == oehealth.FindingKind_ATOM
        assert finding.missing_atom_names == ()
        assert finding.points == ()
        atom = oehealth.AtomRef()
        assert atom.alt_loc == ""
        assert atom.role == oehealth.AtomRole_SUBJECT

    def test_point_is_a_value_type(self):
        point = oehealth.Point()
        point.name = "ideal_cb"
        point.x, point.y, point.z = 1.0, 2.0, 3.0
        assert (point.name, point.x, point.y, point.z) == ("ideal_cb", 1.0, 2.0, 3.0)

    def test_partner_and_kind_survive_collection(self, crambin):
        findings = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin).findings
        gc.collect()
        first = findings[0]
        assert first.kind == oehealth.FindingKind_ATOM
        assert isinstance(first.atoms, tuple)
        assert [atom.role for atom in first.atoms] == [
            oehealth.AtomRole_SUBJECT,
            oehealth.AtomRole_PARTNER,
        ]
        assert (first.atoms[1].residue_name, first.atoms[1].atom_name) == ("CYS", "O")

    def test_missing_atom_names_and_points(self, crambin):
        from openeye import oechem

        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        finding = oehealth.MissingAtomAssessment().Run(crambin).findings[0]
        assert finding.kind == oehealth.FindingKind_RESIDUE
        assert finding.missing_atom_names == ("CZ", "NH1", "NH2")
        assert finding.atoms[0].role == oehealth.AtomRole_CONTEXT

        # Stretch ALA 45 CB 0.3 A along CA-CB, as the C++ test does.
        alpha = oechem.OEFloatArray(3)
        beta = oechem.OEFloatArray(3)
        cb = atom_named(crambin, 45, "CB")
        crambin.GetCoords(atom_named(crambin, 45, "CA"), alpha)
        crambin.GetCoords(cb, beta)
        length = sum((beta[k] - alpha[k]) ** 2 for k in range(3)) ** 0.5
        moved = [beta[k] + 0.3 * (beta[k] - alpha[k]) / length for k in range(3)]
        crambin.SetCoords(cb, oechem.OEFloatArray(moved))
        found = oehealth.CbetaDeviationAssessment().Run(crambin).findings
        assert len(found) == 1
        assert [point.name for point in found[0].points] == ["ideal_cb"]

    def test_json_has_the_new_fields(self, crambin):
        data = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin).to_dict()
        assert oehealth.JSON_SCHEMA_VERSION == 2
        finding = data["findings"][0]
        assert finding["kind"] == "atom"
        assert [atom["role"] for atom in finding["atoms"]] == ["subject", "partner"]
        assert finding["atoms"][1]["alt_loc"] == ""
        assert finding["missing_atom_names"] == []
        assert finding["points"] == []


class TestFindingIndex:
    """FindingIndex looks findings up by atom and residue."""

    def test_located_values_are_owning_copies(self, crambin):
        # LocatedFinding.finding and AtomSeverity.atom are struct members; without the
        # copy typemaps they would be views into a parent that is already collected.
        result = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
        finding = oehealth.FindingIndex(result).Findings()[0].finding
        atom = oehealth.FindingIndex(result).AtomSeverities()[0].atom
        gc.collect()
        assert finding.this.own()
        assert atom.this.own()
        assert len(finding.atoms) == 2
        assert (atom.residue_number, atom.atom_name) == (6, "N")

    def test_lookup_on_crambin(self, crambin):
        index = oehealth.FindingIndex(oehealth.make_protein_health_suite().Run(crambin))
        gc.collect()
        findings = index.Findings()
        assert isinstance(findings, tuple)
        assert len(findings) == 10
        assert findings[0].assessment == "bond_lengths"
        partner = atom_named(crambin, 4, "O").GetIdx()
        assert [located.finding.atoms[0].residue_number for located in index.ForAtom(partner)] == [
            6,
            45,
        ]
        assert len(index.ForResidue("A", 45)) == 2
        assert len(index.ForResidue("A", 45, "")) == 2
        assert all(entry.severity == oehealth.Severity_WARNING for entry in index.AtomSeverities())
        assert [entry.residue_number for entry in index.ResidueSeverities()] == [
            6, 8, 10, 23, 29, 37, 39, 44, 45,
        ]  # fmt: skip


class TestAnnotateMolecule:
    """annotate_molecule writes severity onto the molecule."""

    def test_bfactors(self, crambin):
        from openeye import oechem

        result = oehealth.make_protein_health_suite().Run(crambin)
        annotated = oechem.OEGraphMol(crambin)
        oehealth.annotate_molecule(annotated, result)
        assert oechem.OEAtomGetResidue(atom_named(annotated, 45, "N")).GetBFactor() == 2.0
        assert oechem.OEAtomGetResidue(atom_named(annotated, 4, "O")).GetBFactor() == 0.0
        # The original is untouched.
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "N")).GetBFactor() != 2.0

    def test_by_residue_option(self, crambin):
        from openeye import oechem

        options = oehealth.AnnotationOptions()
        assert (options.by_residue, options.write_bfactor, options.write_data) == (
            False,
            True,
            True,
        )
        options.by_residue = True
        result = oehealth.make_protein_health_suite().Run(crambin)
        oehealth.annotate_molecule(crambin, result, options)
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "C")).GetBFactor() == 2.0

    @pytest.mark.skipif(not SHARED_RUNTIME, reason="needs the shared OpenEye libraries")
    def test_tags(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        oehealth.annotate_molecule(crambin, result)
        atom = atom_named(crambin, 45, "N")
        assert atom.GetIntData("oehealth_severity") == 2
        assert atom.GetStringData("oehealth_codes") == (
            "bond_angle_outlier,buried_highly_unsatisfied"
        )

    def test_mismatch_raises_value_error(self, crambin):
        from openeye import oechem

        result = oehealth.make_protein_health_suite().Run(crambin)
        other = oechem.OEGraphMol()
        oechem.OESmilesToMol(other, "CCO")
        with pytest.raises(ValueError, match="is not in the molecule"):
            oehealth.annotate_molecule(other, result)
