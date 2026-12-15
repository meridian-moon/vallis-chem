"""Tests for oehealth.view, which draws findings with cnotebook and OEDepict."""

import importlib
import re
import sys
import warnings
from pathlib import Path

import pytest

pytest.importorskip("cnotebook")

from openeye import oechem, oedepict

import oehealth
from oehealth import view

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
INDEX = re.compile(r"index (\d+)")


def read(file_name, flavor=None):
    """Read a file from tests/data, optionally with a PDB input flavor."""
    stream = oechem.oemolistream(str(DATA_DIR / file_name))
    if flavor is not None:
        stream.SetFlavor(oechem.OEFormat_PDB, flavor)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol


def read_pdb_text(text):
    stream = oechem.oemolistream()
    stream.SetFormat(oechem.OEFormat_PDB)
    assert stream.openstring(text)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol


def atom_named(mol, residue_number, name):
    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


def records(viewer, entry):
    """Map serial to (chain, residue number, residue name, atom name, altloc, x) for an entry."""
    data = next(mol for mol in viewer._molecules if mol.name == entry).data
    table = {}
    for line in data.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            table[int(line[6:11])] = (
                line[21:22].strip(),
                int(line[22:26]),
                line[17:20].strip(),
                line[12:16].strip(),
                line[16:17].strip(),
                float(line[30:38]),
            )
    return table


def operations(viewer, op):
    return [operation for operation in viewer._operations if operation["op"] == op]


def serials(selection):
    return {int(number) for number in INDEX.findall(selection)}


def svg(display):
    image = oedepict.OEImage(display.GetWidth(), display.GetHeight())
    oedepict.OERenderMolecule(image, display)
    return oedepict.OEWriteImageToString("svg", image).decode().lower()


def distorted_imatinib():
    """STI_ideal.sdf with atom 0 moved 0.5 A: bonds 0-1 and 0-5 become ERROR outliers."""
    mol = read("STI_ideal.sdf")
    atom = mol.GetAtom(oechem.OEHasAtomIdx(0))
    x, y, z = mol.GetCoords(atom)
    mol.SetCoords(atom, oechem.OEFloatArray([x + 0.5, y, z]))
    return mol


class TestShow3d:
    """show_3d records selections that name the right atoms."""

    def test_colors_distances_and_zoom_on_crambin(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result)
        table = records(viewer, "CRAMBIN")
        subjects = {
            (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
            for located in oehealth.FindingIndex(result).Findings()
            for atom in located.finding.atoms
            if atom.role == oehealth.AtomRole_SUBJECT
        }
        colors = operations(viewer, "color")
        assert [operation["color"] for operation in colors] == [
            view.SEVERITY_COLORS[oehealth.Severity_WARNING]
        ]
        assert colors[0]["selection"].startswith("entry CRAMBIN and (index ")
        colored = {table[serial][:4] for serial in serials(colors[0]["selection"])}
        assert colored == subjects
        # Four buried atoms have a partner; THR 39 N has none.
        distances = operations(viewer, "distance")
        assert len(distances) == 4
        pairs = {
            (table[serials(op["a"]).pop()][:4], table[serials(op["b"]).pop()][:4])
            for op in distances
        }
        assert (("A", 6, "SER", "N"), ("A", 4, "CYS", "O")) in pairs
        assert viewer._zoom_to.startswith("entry CRAMBIN and (index ")

    def test_residue_findings_are_labelled(self, crambin):
        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        oechem.OEAssignMDLHydrogens(crambin)
        result = oehealth.MissingAtomAssessment().Run(crambin)
        viewer = view.show_3d(crambin, result, name="damaged")
        labels = operations(viewer, "label")
        assert [label["template"] for label in labels] == ["ARG10 missing CZ, NH1, NH2"]
        anchor = serials(labels[0]["selection"]).pop()
        assert records(viewer, "damaged")[anchor][1:4] == (10, "ARG", "N")
        # The only atom is CONTEXT, so nothing is coloured.
        assert operations(viewer, "color") == []

    def test_points_entry(self, crambin):
        # Stretch ALA 45 CB 0.3 A along CA-CB, as the C++ test does.
        alpha = crambin.GetCoords(atom_named(crambin, 45, "CA"))
        cb = atom_named(crambin, 45, "CB")
        beta = crambin.GetCoords(cb)
        length = sum((b - a) ** 2 for a, b in zip(alpha, beta, strict=True)) ** 0.5
        moved = [b + 0.3 * (b - a) / length for a, b in zip(alpha, beta, strict=True)]
        crambin.SetCoords(cb, oechem.OEFloatArray(moved))
        result = oehealth.CbetaDeviationAssessment().Run(crambin)
        viewer = view.show_3d(crambin, result, name="cb")
        assert [mol.name for mol in viewer._molecules] == ["cb", "cb_points"]
        assert viewer._molecules[1].format == "sdf"
        assert viewer._molecules[1].num_atoms == 1

    def test_no_points_entry_without_points(self, crambin):
        viewer = view.show_3d(crambin, oehealth.BondLengthAssessment().Run(crambin))
        assert [mol.name for mol in viewer._molecules] == ["CRAMBIN"]

    def test_alternate_locations(self):
        flavor = (
            oechem.OEIFlavor_Generic_Default
            | oechem.OEIFlavor_PDB_Default
            | oechem.OEIFlavor_PDB_ALTLOC
        )
        mol = read("1A6M.pdb", flavor)
        # GLU 4 has CB in conformers A and B; a finding names both.
        betas = [
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 4
            and atom.GetName().strip() == "CB"
        ]
        finding = oehealth.Finding()
        finding.code = "test"
        finding.kind = oehealth.FindingKind_GROUP
        refs = []
        for atom in betas:
            ref = oehealth.AtomRef()
            ref.atom_idx = atom.GetIdx()
            ref.atom_name = "CB"
            ref.residue_name = "GLU"
            ref.chain_id = "A"
            ref.residue_number = 4
            ref.alt_loc = oechem.OEAtomGetResidue(atom).GetAlternateLocation().strip()
            refs.append(ref)
        finding.atoms = refs
        result = oehealth.AssessmentResult()
        result.findings = [finding]
        # 3Dmol.js loads conformer A only, so the B atom is reported as not drawn.
        with pytest.warns(UserWarning, match="1 atom reference"):
            viewer = view.show_3d(mol, result, name="myoglobin")
        table = records(viewer, "myoglobin")
        colored = serials(operations(viewer, "color")[0]["selection"])
        assert [table[serial][3:5] for serial in colored] == [("CB", "A")]

    def test_alternate_location_mismatch_is_not_drawn(self):
        flavor = (
            oechem.OEIFlavor_Generic_Default
            | oechem.OEIFlavor_PDB_Default
            | oechem.OEIFlavor_PDB_ALTLOC
        )
        mol = read("1A6M.pdb", flavor)
        # GLU 4 CB of conformer A, referenced with a blank alternate location: the
        # index, name and residue number match its record but the conformer does not.
        beta = next(
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 4
            and atom.GetName().strip() == "CB"
            and oechem.OEAtomGetResidue(atom).GetAlternateLocation() == "A"
        )
        ref = oehealth.AtomRef()
        ref.atom_idx = beta.GetIdx()
        ref.atom_name = "CB"
        ref.residue_name = "GLU"
        ref.chain_id = "A"
        ref.residue_number = 4
        ref.alt_loc = ""
        finding = oehealth.Finding()
        finding.code = "test"
        finding.kind = oehealth.FindingKind_ATOM
        finding.atoms = [ref]
        result = oehealth.AssessmentResult()
        result.findings = [finding]
        with pytest.warns(UserWarning, match="1 atom reference"):
            viewer = view.show_3d(mol, result, name="mismatch")
        assert operations(viewer, "color") == []

    def test_duplicate_atom_names_get_their_own_serials(self):
        lines = (DATA_DIR / "1crn.pdb").read_text().splitlines(keepends=True)
        text = []
        for line in lines:
            text.append(line)
            if line.startswith("ATOM  ") and int(line[22:26]) == 10 and line[12:16] == " CA ":
                text.append(f"{line[:30]}{float(line[30:38]) + 1.0:8.3f}{line[38:]}")
        mol = read_pdb_text("".join(text))
        result = oehealth.AtomIntegrityAssessment().Run(mol)
        assert [finding.code for finding in result.findings] == ["duplicate_atom_name"]
        viewer = view.show_3d(mol, result, name="copy")
        table = records(viewer, "copy")
        colored = sorted(serials(operations(viewer, "color")[0]["selection"]))
        assert len(colored) == 2
        for ref, serial in zip(result.findings[0].atoms, colored, strict=True):
            atom = mol.GetAtom(oechem.OEHasAtomIdx(ref.atom_idx))
            assert table[serial][5] == pytest.approx(mol.GetCoords(atom)[0], abs=1e-3)

    def test_extended_chain_ids(self, crambin):
        # A PDB record keeps one character of an extended chain id: cnotebook
        # writes "AA" and "AB" as "A" and "B". Serials must still find every atom.
        for atom in crambin.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetExtChainID("AA" if residue.GetResidueNumber() < 20 else "AB")
            oechem.OEAtomSetResidue(atom, residue)
        result = oehealth.make_protein_health_suite().Run(crambin)
        located = oehealth.FindingIndex(result).Findings()
        subjects = {
            (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
            for item in located
            for atom in item.finding.atoms
            if atom.role == oehealth.AtomRole_SUBJECT
        }
        assert {chain for chain, *_ in subjects} == {"AA", "AB"}
        viewer = view.show_3d(crambin, result, name="chains")
        table = records(viewer, "chains")
        colored = {
            table[serial][1:4]
            for operation in operations(viewer, "color")
            for serial in serials(operation["selection"])
        }
        assert colored == {subject[1:] for subject in subjects}
        partners = sum(
            any(atom.role == oehealth.AtomRole_PARTNER for atom in item.finding.atoms)
            for item in located
        )
        assert len(operations(viewer, "distance")) == partners

    def test_serials_survive_the_writer_reordering_atoms(self, crambin):
        # OEChem's PDB writer reorders atoms (here chain B written after chain A),
        # so serials must follow the original atom order, not the copy's.
        # Chain B is residues 1-20 of crambin, 100 A away: the chains differ, so
        # serials taken from the reordered copy would name the wrong atoms.
        chain_b = oechem.OEGraphMol(crambin)
        for atom in list(chain_b.GetAtoms()):
            residue = oechem.OEAtomGetResidue(atom)
            if residue.GetResidueNumber() > 20:
                chain_b.DeleteAtom(atom)
                continue
            residue.SetChainID("B")
            residue.SetExtChainID("B")
            oechem.OEAtomSetResidue(atom, residue)
            x, y, z = chain_b.GetCoords(atom)
            chain_b.SetCoords(atom, oechem.OEFloatArray([x + 100.0, y, z]))
        assembly = oechem.OEGraphMol(chain_b)
        oechem.OEAddMols(assembly, crambin)
        result = oehealth.make_protein_health_suite().Run(assembly)
        viewer = view.show_3d(assembly, result, name="ba")
        table = records(viewer, "ba")
        # Serial 1 is the first chain B atom, but the text starts with chain A.
        first = next(iter(table))
        assert table[1][0] == "B"
        assert table[first][0] == "A"
        assert first != 1
        subjects = {
            ref.atom_idx
            for located in oehealth.FindingIndex(result).Findings()
            for ref in located.finding.atoms
            if ref.role == oehealth.AtomRole_SUBJECT
        }
        colored = {
            serial
            for operation in operations(viewer, "color")
            for serial in serials(operation["selection"])
        }
        drawn = sorted(table[serial][5] for serial in colored)
        expected = sorted(
            assembly.GetCoords(assembly.GetAtom(oechem.OEHasAtomIdx(index)))[0]
            for index in subjects
        )
        assert drawn == pytest.approx(expected, abs=1e-3)

    @pytest.mark.parametrize("offset", [9990, -1010])
    def test_wide_residue_numbers_are_drawn(self, crambin, offset):
        # OEChem writes a residue number wider than four columns (10036, -1009)
        # into the insertion-code column and the blank column after it.
        for atom in crambin.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetResidueNumber(residue.GetResidueNumber() + offset)
            oechem.OEAtomSetResidue(atom, residue)
        result = oehealth.make_protein_health_suite().Run(crambin)
        subjects = {
            ref.atom_idx
            for located in oehealth.FindingIndex(result).Findings()
            for ref in located.finding.atoms
            if ref.role == oehealth.AtomRole_SUBJECT
        }
        assert subjects
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            viewer = view.show_3d(crambin, result, name="wide")
        drawn = {
            serial
            for operation in operations(viewer, "color")
            for serial in serials(operation["selection"])
        }
        assert len(drawn) == len(subjects)

    def test_small_molecule_uses_sdf_positions(self):
        mol = distorted_imatinib()
        result = oehealth.make_ligand_geometry_suite().Run(mol)
        viewer = view.show_3d(mol, result, name="sti")
        assert viewer._molecules[0].format == "sdf"
        # SDF serials are 0-based positions; atoms 0, 1 and 5 are the subjects.
        assert serials(operations(viewer, "color")[0]["selection"]) == {0, 1, 5}
        assert operations(viewer, "style")[0]["selection"] == "entry sti"

    def test_unnamed_ligand_atoms_are_drawn(self, crambin):
        # OEChem writes an unnamed atom's element symbol as its PDB name, so the
        # finding's empty name cannot be compared; residue and conformer still are.
        ligand = distorted_imatinib()
        complex_mol = oechem.OEGraphMol(crambin)
        oechem.OEAddMols(complex_mol, ligand)
        result = oehealth.make_ligand_geometry_suite().Run(complex_mol)
        subjects = {
            ref.atom_idx
            for located in oehealth.FindingIndex(result).Findings()
            for ref in located.finding.atoms
            if ref.role == oehealth.AtomRole_SUBJECT
        }
        assert subjects
        assert all(
            complex_mol.GetAtom(oechem.OEHasAtomIdx(index)).GetName() == "" for index in subjects
        )
        viewer = view.show_3d(complex_mol, result, name="complex")
        drawn = {
            serial
            for operation in operations(viewer, "color")
            for serial in serials(operation["selection"])
        }
        assert len(drawn) == len(subjects)

    def test_single_amino_acid_atom_is_drawn_as_sticks(self, crambin):
        # cnotebook writes PDB text only when more than one atom belongs to a
        # standard amino acid, so one such atom is sent as SDF and needs sticks.
        for atom in list(crambin.GetAtoms()):
            if atom.GetIdx() != 0:
                crambin.DeleteAtom(atom)
        viewer = view.show_3d(crambin, oehealth.AssessmentResult(), name="one")
        assert viewer._molecules[0].format == "sdf"
        specs = [operation["style"] for operation in operations(viewer, "style")]
        assert specs == [{"stick": {}}]

    def test_structure_over_99999_atoms_raises_before_drawing(self, crambin):
        # OEChem shifts the PDB columns of a record past serial 99,999 instead of
        # filling them, so the text parses without error and names the wrong atoms.
        big = oechem.OEGraphMol()
        while big.NumAtoms() <= 99999:
            oechem.OEAddMols(big, crambin)
        big.SetTitle("big")
        for atom in big.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetChainID(" ")
            residue.SetExtChainID(" ")
            oechem.OEAtomSetResidue(atom, residue)
        viewer = view.C3D()
        with pytest.raises(ValueError, match="99,999 atoms"):
            view.show_3d(big, oehealth.AssessmentResult(), viewer=viewer, name="big")
        assert viewer._molecules == []
        # A failed call does not use up the entry name.
        small = view.show_3d(crambin, oehealth.AssessmentResult(), viewer=viewer, name="big")
        assert small is viewer

    def test_pdb_record_with_overflowing_column_raises(self):
        line = "ATOM  " + "*****" + " " + " CA " + " " + "ALA" + " A" + "   1"
        with pytest.raises(ValueError, match="99,999 atoms"):
            view._pdb_records(line + "\n")

    def test_min_severity(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result, min_severity=oehealth.Severity_ERROR)
        assert operations(viewer, "color") == []
        assert viewer._zoom_to is None


class TestEntryNames:
    """Entry names are safe and never reused within one viewer."""

    def test_title_is_made_safe(self, crambin):
        crambin.SetTitle("my protein (v2)")
        viewer = view.show_3d(crambin, oehealth.AssessmentResult())
        assert viewer._molecules[0].name == "my_protein__v2_"

    def test_two_entries_on_one_viewer(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result, name="first")
        view.show_3d(crambin, result, viewer=viewer, name="second")
        selections = [operation["selection"] for operation in operations(viewer, "color")]
        assert selections[0].startswith("entry first and ")
        assert selections[1].startswith("entry second and ")

    def test_repeated_name_raises(self, crambin):
        viewer = view.show_3d(crambin, oehealth.AssessmentResult(), name="one")
        with pytest.raises(ValueError, match="already added"):
            view.show_3d(crambin, oehealth.AssessmentResult(), viewer=viewer, name="one")

    @pytest.mark.parametrize(("first", "second"), [("a", "a_points"), ("a_points", "a")])
    def test_points_name_collision_raises_before_adding(self, crambin, first, second):
        viewer = view.show_3d(crambin, oehealth.AssessmentResult(), name=first)
        count = len(viewer._molecules)
        with pytest.raises(ValueError, match="already added"):
            view.show_3d(crambin, oehealth.AssessmentResult(), viewer=viewer, name=second)
        assert len(viewer._molecules) == count


class TestDepict2d:
    """depict_2d highlights findings on a small molecule or one residue."""

    def test_stretched_bonds_are_highlighted(self):
        mol = distorted_imatinib()
        result = oehealth.make_ligand_geometry_suite().Run(mol)
        drawing = svg(view.depict_2d(mol, result))
        assert view.SEVERITY_COLORS[oehealth.Severity_ERROR].lower() in drawing
        assert mol.GetDimension() == 3  # the caller's molecule keeps its coordinates
        plain = svg(view.depict_2d(mol, oehealth.AssessmentResult()))
        assert view.SEVERITY_COLORS[oehealth.Severity_ERROR].lower() not in plain

    def test_residue_of_a_complex(self):
        mol = read("1IEP.pdb")
        # Move the first atom of STI A 201, C1, so that two of its bonds are outliers.
        atom = next(
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetName().strip() == "STI"
            and oechem.OEAtomGetResidue(atom).GetChainID() == "A"
        )
        x, y, z = mol.GetCoords(atom)
        mol.SetCoords(atom, oechem.OEFloatArray([x + 0.5, y, z]))
        result = oehealth.make_ligand_geometry_suite().Run(mol)
        error = view.SEVERITY_COLORS[oehealth.Severity_ERROR].lower()
        assert error in svg(view.depict_2d(mol, result, residue=("A", 201)))
        assert error not in svg(view.depict_2d(mol, result, residue=("B", 202, "")))

    def test_protein_needs_a_residue(self, crambin):
        with pytest.raises(ValueError, match="residue="):
            view.depict_2d(crambin, oehealth.AssessmentResult())
        with pytest.raises(ValueError, match="no residue"):
            view.depict_2d(crambin, oehealth.AssessmentResult(), residue=("A", 999))


def test_import_without_cnotebook_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "cnotebook", None)
    monkeypatch.setitem(sys.modules, "cnotebook.core.convert", None)
    monkeypatch.delitem(sys.modules, "oehealth.view")
    with pytest.raises(ImportError, match=r'pip install "oehealth\[view\]"'):
        importlib.import_module("oehealth.view")
