"""Tests for finding locations, the finding index and annotation in the Python bindings."""

import gc
import json

import pytest

from vallis.chem import MolHealth, _build_info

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
            MolHealth.FindingKind_ATOM,
            MolHealth.FindingKind_BOND,
            MolHealth.FindingKind_ANGLE,
            MolHealth.FindingKind_TORSION,
            MolHealth.FindingKind_CONTACT,
            MolHealth.FindingKind_LINK,
            MolHealth.FindingKind_GROUP,
            MolHealth.FindingKind_RESIDUE,
        ]
        assert kinds == list(range(8))
        roles = [MolHealth.AtomRole_SUBJECT, MolHealth.AtomRole_CONTEXT, MolHealth.AtomRole_PARTNER]
        assert roles == [0, 1, 2]

    def test_defaults(self):
        finding = MolHealth.Finding()
        assert finding.kind == MolHealth.FindingKind_ATOM
        assert finding.missing_atom_names == ()
        assert finding.points == ()
        atom = MolHealth.AtomRef()
        assert atom.alt_loc == ""
        assert atom.role == MolHealth.AtomRole_SUBJECT

    def test_point_is_a_value_type(self):
        point = MolHealth.Point()
        point.name = "ideal_cb"
        point.x, point.y, point.z = 1.0, 2.0, 3.0
        assert (point.name, point.x, point.y, point.z) == ("ideal_cb", 1.0, 2.0, 3.0)

    def test_missing_atom_names_and_points(self):
        point = MolHealth.Point()
        point.name = "ideal_cb"
        point.x, point.y, point.z = 1.0, 2.0, 3.0
        finding = MolHealth.Finding()
        finding.missing_atom_names = ("CB", "CG")
        finding.points = (point,)
        assert finding.missing_atom_names == ("CB", "CG")
        assert [(p.name, p.x, p.y, p.z) for p in finding.points] == [("ideal_cb", 1.0, 2.0, 3.0)]

        result = MolHealth.AssessmentResult()
        result.findings = (finding,)
        serialized = json.loads(MolHealth.to_json(result))["findings"][0]
        assert serialized["missing_atom_names"] == ["CB", "CG"]
        assert serialized["points"] == [{"name": "ideal_cb", "x": 1.0, "y": 2.0, "z": 3.0}]

    def test_partner_and_kind_survive_collection(self, crambin_with_hydrogens):
        findings = MolHealth.ClashAssessment().Run(crambin_with_hydrogens).findings
        gc.collect()
        first = findings[0]
        assert first.kind == MolHealth.FindingKind_CONTACT
        assert isinstance(first.atoms, tuple)
        assert [atom.role for atom in first.atoms] == [
            MolHealth.AtomRole_SUBJECT,
            MolHealth.AtomRole_SUBJECT,
        ]
        assert (first.atoms[0].residue_name, first.atoms[0].atom_name) == ("CYS", "O")
        assert (first.atoms[1].residue_name, first.atoms[1].atom_name) == ("CYS", "HA")

    def test_json_has_the_new_fields(self, crambin_with_hydrogens):
        data = MolHealth.ClashAssessment().Run(crambin_with_hydrogens).to_dict()
        assert MolHealth.JSON_SCHEMA_VERSION == 3
        finding = data["findings"][0]
        assert finding["kind"] == "contact"
        assert [atom["role"] for atom in finding["atoms"]] == ["subject", "subject"]
        assert finding["atoms"][1]["alt_loc"] == ""
        assert finding["missing_atom_names"] == []
        assert finding["points"] == []


class TestFindingIndex:
    """FindingIndex looks findings up by atom and residue."""

    def test_located_values_are_owning_copies(self, crambin_with_hydrogens):
        # LocatedFinding.finding and AtomSeverity.atom are struct members; without the
        # copy typemaps they would be views into a parent that is already collected.
        result = MolHealth.ClashAssessment().Run(crambin_with_hydrogens)
        finding = MolHealth.FindingIndex(result).Findings()[0].finding
        atom = MolHealth.FindingIndex(result).AtomSeverities()[0].atom
        gc.collect()
        assert finding.this.own()
        assert atom.this.own()
        assert len(finding.atoms) == 2
        assert (atom.residue_number, atom.atom_name) == (3, "O")

    def test_lookup_on_crambin(self, crambin, crambin_result):
        index = MolHealth.FindingIndex(crambin_result(crambin))
        gc.collect()
        findings = index.Findings()
        assert isinstance(findings, tuple)
        # bond_angles 2, buried_unsatisfied_hbonds 3, depth first.
        assert len(findings) == 5
        assert findings[0].assessment == "bond_angles"
        assert findings[4].assessment == "buried_unsatisfied_hbonds"
        partner = atom_named(crambin, 4, "O").GetIdx()
        assert [located.finding.atoms[0].residue_number for located in index.ForAtom(partner)] == [
            6,
            45,
        ]
        assert len(index.ForResidue("A", 45)) == 2
        assert len(index.ForResidue("A", 45, "")) == 2
        tyr29_n = atom_named(crambin, 29, "N").GetIdx()
        assert [entry.severity for entry in index.AtomSeverities()] == [
            (
                MolHealth.Severity_INFO
                if entry.atom.atom_idx == tyr29_n
                else MolHealth.Severity_WARNING
            )
            for entry in index.AtomSeverities()
        ]
        assert len(index.AtomSeverities()) == 8
        assert [entry.residue_number for entry in index.ResidueSeverities()] == [6, 29, 44, 45]


class TestAnnotateMolecule:
    """annotate_molecule writes severity onto the molecule."""

    def test_bfactors(self, crambin, crambin_result):
        from openeye import oechem

        result = crambin_result(crambin)
        annotated = oechem.OEGraphMol(crambin)
        MolHealth.annotate_molecule(annotated, result)
        assert oechem.OEAtomGetResidue(atom_named(annotated, 45, "N")).GetBFactor() == 2.0
        assert oechem.OEAtomGetResidue(atom_named(annotated, 4, "O")).GetBFactor() == 0.0
        # The original is untouched.
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "N")).GetBFactor() != 2.0

    def test_by_residue_option(self, crambin, crambin_result):
        from openeye import oechem

        options = MolHealth.AnnotationOptions()
        assert (options.by_residue, options.write_bfactor, options.write_data) == (
            False,
            True,
            True,
        )
        options.by_residue = True
        result = crambin_result(crambin)
        MolHealth.annotate_molecule(crambin, result, options)
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "C")).GetBFactor() == 2.0

    @pytest.mark.skipif(not SHARED_RUNTIME, reason="needs the shared OpenEye libraries")
    def test_tags(self, crambin, crambin_result):
        result = crambin_result(crambin)
        MolHealth.annotate_molecule(crambin, result)
        atom = atom_named(crambin, 45, "N")
        assert atom.GetIntData("health_severity") == 2
        assert atom.GetStringData("health_codes") == (
            "bond_angle_outlier,buried_highly_unsatisfied"
        )

    def test_mismatch_raises_value_error(self, crambin, crambin_result):
        from openeye import oechem

        result = crambin_result(crambin)
        other = oechem.OEGraphMol()
        oechem.OESmilesToMol(other, "CCO")
        with pytest.raises(ValueError, match="is not in the molecule"):
            MolHealth.annotate_molecule(other, result)
