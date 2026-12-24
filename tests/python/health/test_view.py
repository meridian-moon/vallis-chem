"""Tests for vallis.chem.health.view, which draws findings with cnotebook and OEDepict."""

import importlib
import re
import sys
import warnings
from pathlib import Path

import pytest

pytest.importorskip("cnotebook")

from cnotebook import C3D
from openeye import oechem, oedepict

from vallis.chem import health
from vallis.chem.health import view

DATA_DIR = Path(__file__).resolve().parents[2] / "data"
INDEX = re.compile(r"index (\d+)")


def read(file_name, flavor=None):
    """Read a file from tests/data, optionally with a PDB input flavor."""
    stream = oechem.oemolistream(str(DATA_DIR / file_name))
    if flavor is not None:
        stream.SetFlavor(oechem.OEFormat_PDB, flavor)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol


def read_pdb_text(text, flavor=None):
    stream = oechem.oemolistream()
    stream.SetFormat(oechem.OEFormat_PDB)
    if flavor is not None:
        stream.SetFlavor(oechem.OEFormat_PDB, flavor)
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


ALTLOC_FLAVOR = (
    oechem.OEIFlavor_Generic_Default | oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC
)


def glu4_refs(mol, *names_and_locations):
    """Return references to atoms of 1A6M GLU A 4, each given as (name, alt loc)."""
    atoms = {
        (atom.GetName().strip(), oechem.OEAtomGetResidue(atom).GetAlternateLocation()): atom
        for atom in mol.GetAtoms()
        if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 4
    }
    refs = []
    for name, location in names_and_locations:
        ref = health.AtomRef()
        ref.atom_idx = atoms[name, location].GetIdx()
        ref.atom_name = name
        ref.residue_name = "GLU"
        ref.chain_id = "A"
        ref.residue_number = 4
        ref.alt_loc = location
        refs.append(ref)
    return refs


def one_finding(kind, refs):
    finding = health.Finding()
    finding.code = "test"
    finding.kind = kind
    finding.atoms = refs
    result = health.Result()
    result.findings = [finding]
    return result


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

    def test_colors_distances_and_zoom_on_crambin(self, crambin, crambin_result):
        result = crambin_result(crambin)
        viewer = view.show_3d(crambin, result)
        table = records(viewer, "CRAMBIN")
        located = health.FindingIndex(result).findings()
        subjects = {
            severity: {
                (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
                for item in located
                if item.finding.severity == severity
                for atom in item.finding.atoms
                if atom.role == health.AtomRole_SUBJECT
            }
            for severity in (health.Severity_INFO, health.Severity_WARNING)
        }
        # Each severity is coloured in its own operation, worst last so it is on top.
        colors = operations(viewer, "color")
        assert [operation["color"] for operation in colors] == [
            view.SEVERITY_COLORS[health.Severity_INFO],
            view.SEVERITY_COLORS[health.Severity_WARNING],
        ]
        for operation, severity in zip(
            colors, (health.Severity_INFO, health.Severity_WARNING), strict=True
        ):
            assert operation["selection"].startswith("entry CRAMBIN and (index ")
            colored = {table[serial][:4] for serial in serials(operation["selection"])}
            assert colored == subjects[severity]
        # One distance per subject and PARTNER pair: SER 6 N and ALA 45 N to CYS 4 O.
        distances = operations(viewer, "distance")
        pairs = {
            (table[serials(op["a"]).pop()][:4], table[serials(op["b"]).pop()][:4])
            for op in distances
        }
        assert len(distances) == 2
        assert pairs == {
            (("A", 6, "SER", "N"), ("A", 4, "CYS", "O")),
            (("A", 45, "ALA", "N"), ("A", 4, "CYS", "O")),
        }
        assert viewer._zoom_to.startswith("entry CRAMBIN and (index ")

    def test_residue_findings_are_labelled(self, crambin, atom_ref):
        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        oechem.OEAssignMDLHydrogens(crambin)
        # A missing-atoms finding as the bio check reports it: a RESIDUE finding whose
        # only atom is the residue's N, as CONTEXT.
        finding = health.Finding()
        finding.code = "missing_atoms"
        finding.severity = health.Severity_WARNING
        finding.kind = health.FindingKind_RESIDUE
        finding.atoms = [atom_ref(crambin, 10, "N", health.AtomRole_CONTEXT)]
        finding.missing_atom_names = ["CZ", "NH1", "NH2"]
        result = health.Result()
        result.findings = [finding]
        viewer = view.show_3d(crambin, result, name="damaged")
        labels = operations(viewer, "label")
        assert [label["template"] for label in labels] == ["ARG10 missing CZ, NH1, NH2"]
        anchor = serials(labels[0]["selection"]).pop()
        assert records(viewer, "damaged")[anchor][1:4] == (10, "ARG", "N")
        # The only atom is CONTEXT, so nothing is coloured.
        assert operations(viewer, "color") == []

    def test_points_entry(self, crambin, atom_ref):
        # A finding on ALA 45 CB with one named point, its ideal position.
        point = health.Point()
        point.name = "ideal_cb"
        point.x, point.y, point.z = crambin.GetCoords(atom_named(crambin, 45, "CB"))
        finding = health.Finding()
        finding.code = "cbeta_deviation"
        finding.severity = health.Severity_WARNING
        finding.atoms = [atom_ref(crambin, 45, "CB")]
        finding.points = [point]
        result = health.Result()
        result.findings = [finding]
        viewer = view.show_3d(crambin, result, name="cb")
        assert [mol.name for mol in viewer._molecules] == ["cb", "cb_points"]
        assert viewer._molecules[1].format == "sdf"
        assert viewer._molecules[1].num_atoms == 1

    def test_no_points_entry_without_points(self, crambin_with_hydrogens):
        result = health.ClashAssessment().run(crambin_with_hydrogens)
        assert len(result.findings) > 0
        viewer = view.show_3d(crambin_with_hydrogens, result)
        assert [mol.name for mol in viewer._molecules] == ["CRAMBIN"]

    @pytest.mark.parametrize("locations", [("A", "B"), ("1", "2")])
    def test_alternate_locations(self, locations):
        text = (DATA_DIR / "1A6M.pdb").read_text()
        renamed = dict(zip("AB", locations, strict=True))
        # Column 17 of an atom record holds its alternate location.
        text = "".join(
            line[:16] + renamed.get(line[16], line[16]) + line[17:]
            if line.startswith(("ATOM  ", "HETATM"))
            else line
            for line in text.splitlines(keepends=True)
        )
        mol = read_pdb_text(text, ALTLOC_FLAVOR)
        # GLU 4 has CB in two conformers; a finding names both.
        refs = glu4_refs(mol, *(("CB", location) for location in locations))
        result = one_finding(health.FindingKind_GROUP, refs)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            viewer = view.show_3d(mol, result, name="myoglobin")
        # Without this option the viewer loads only blank and "A" records.
        assert viewer._molecules[0].all_alt_locs
        table = records(viewer, "myoglobin")
        colored = serials(operations(viewer, "color")[0]["selection"])
        assert sorted(table[serial][3:5] for serial in colored) == [
            ("CB", location) for location in locations
        ]

    def test_finding_within_conformer_b_is_drawn(self):
        mol = read("1A6M.pdb", ALTLOC_FLAVOR)
        refs = glu4_refs(mol, ("CB", "B"), ("OE1", "B"))
        result = one_finding(health.FindingKind_CONTACT, refs)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            viewer = view.show_3d(mol, result, name="b")
        table = records(viewer, "b")
        colored = serials(operations(viewer, "color")[0]["selection"])
        assert sorted(table[serial][3:5] for serial in colored) == [("CB", "B"), ("OE1", "B")]
        distance = operations(viewer, "distance")[0]
        ends = [table[serials(distance[end]).pop()][3:5] for end in ("a", "b")]
        assert ends == [("CB", "B"), ("OE1", "B")]

    def test_alternate_location_mismatch_is_not_drawn(self):
        mol = read("1A6M.pdb", ALTLOC_FLAVOR)
        # GLU 4 CB of conformer A, referenced with a blank alternate location: the
        # index, name and residue number match its record but the conformer does not.
        beta = next(
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 4
            and atom.GetName().strip() == "CB"
            and oechem.OEAtomGetResidue(atom).GetAlternateLocation() == "A"
        )
        ref = health.AtomRef()
        ref.atom_idx = beta.GetIdx()
        ref.atom_name = "CB"
        ref.residue_name = "GLU"
        ref.chain_id = "A"
        ref.residue_number = 4
        ref.alt_loc = ""
        finding = health.Finding()
        finding.code = "test"
        finding.kind = health.FindingKind_ATOM
        finding.atoms = [ref]
        result = health.Result()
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
        result = health.AtomIntegrityAssessment().run(mol)
        assert [finding.code for finding in result.findings] == ["duplicate_atom_name"]
        viewer = view.show_3d(mol, result, name="copy")
        table = records(viewer, "copy")
        colored = sorted(serials(operations(viewer, "color")[0]["selection"]))
        assert len(colored) == 2
        for ref, serial in zip(result.findings[0].atoms, colored, strict=True):
            atom = mol.GetAtom(oechem.OEHasAtomIdx(ref.atom_idx))
            assert table[serial][5] == pytest.approx(mol.GetCoords(atom)[0], abs=1e-3)

    def test_extended_chain_ids(self, crambin, crambin_result):
        # A PDB record keeps one character of an extended chain id: cnotebook
        # writes "AA" and "AB" as "A" and "B". Serials must still find every atom.
        for atom in crambin.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetExtChainID("AA" if residue.GetResidueNumber() < 20 else "AB")
            oechem.OEAtomSetResidue(atom, residue)
        result = crambin_result(crambin)
        located = health.FindingIndex(result).findings()
        subjects = {
            (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
            for item in located
            for atom in item.finding.atoms
            if atom.role == health.AtomRole_SUBJECT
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
            any(atom.role == health.AtomRole_PARTNER for atom in item.finding.atoms)
            for item in located
        )
        assert len(operations(viewer, "distance")) == partners

    def test_serials_survive_the_writer_reordering_atoms(self, crambin_with_hydrogens):
        # OEChem's PDB writer reorders atoms (here chain B written after chain A),
        # so serials must follow the original atom order, not the copy's.
        # Chain B is residues 1-20 of crambin, 100 A away: the chains differ, so
        # serials taken from the reordered copy would name the wrong atoms. With
        # hydrogens, ClashAssessment finds subject atoms in both chains.
        crambin = crambin_with_hydrogens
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
        result = health.ClashAssessment().run(assembly)
        assert {
            ref.chain_id
            for finding in result.findings
            for ref in finding.atoms
            if ref.role == health.AtomRole_SUBJECT
        } == {"A", "B"}
        viewer = view.show_3d(assembly, result, name="ba")
        table = records(viewer, "ba")
        # Serial 1 is the first chain B atom, but the text starts with chain A.
        first = next(iter(table))
        assert table[1][0] == "B"
        assert table[first][0] == "A"
        assert first != 1
        subjects = {
            ref.atom_idx
            for located in health.FindingIndex(result).findings()
            for ref in located.finding.atoms
            if ref.role == health.AtomRole_SUBJECT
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
    def test_wide_residue_numbers_are_drawn(self, crambin_with_hydrogens, offset):
        # OEChem writes a residue number wider than four columns (10036, -1009)
        # into the insertion-code column and the blank column after it.
        crambin = crambin_with_hydrogens
        for atom in crambin.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetResidueNumber(residue.GetResidueNumber() + offset)
            oechem.OEAtomSetResidue(atom, residue)
        result = health.ClashAssessment().run(crambin)
        subjects = {
            ref.atom_idx
            for located in health.FindingIndex(result).findings()
            for ref in located.finding.atoms
            if ref.role == health.AtomRole_SUBJECT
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
        result = health.ligand_geometry_suite().run(mol)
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
        result = health.ligand_geometry_suite().run(complex_mol)
        subjects = {
            ref.atom_idx
            for located in health.FindingIndex(result).findings()
            for ref in located.finding.atoms
            if ref.role == health.AtomRole_SUBJECT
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
        viewer = view.show_3d(crambin, health.Result(), name="one")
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
            view.show_3d(big, health.Result(), viewer=viewer, name="big")
        assert viewer._molecules == []
        # A failed call does not use up the entry name.
        small = view.show_3d(crambin, health.Result(), viewer=viewer, name="big")
        assert small is viewer

    def test_pdb_record_with_overflowing_column_raises(self):
        line = "ATOM  " + "*****" + " " + " CA " + " " + "ALA" + " A" + "   1"
        with pytest.raises(ValueError, match="99,999 atoms"):
            view._pdb_records(line + "\n")

    def test_min_severity(self, crambin_with_hydrogens):
        crambin = crambin_with_hydrogens
        result = health.ClashAssessment().run(crambin)
        severities = {finding.severity for finding in result.findings}
        assert severities and max(severities) < health.Severity_ERROR
        viewer = view.show_3d(crambin, result, min_severity=health.Severity_ERROR)
        assert operations(viewer, "color") == []
        assert viewer._zoom_to is None


class TestEntryNames:
    """Entry names are safe and never reused within one viewer."""

    def test_title_is_made_safe(self, crambin):
        crambin.SetTitle("my protein (v2)")
        viewer = view.show_3d(crambin, health.Result())
        assert viewer._molecules[0].name == "my_protein__v2_"

    def test_two_entries_on_one_viewer(self, crambin_with_hydrogens):
        crambin = crambin_with_hydrogens
        result = health.ClashAssessment().run(crambin)
        viewer = view.show_3d(crambin, result, name="first")
        view.show_3d(crambin, result, viewer=viewer, name="second")
        selections = [operation["selection"] for operation in operations(viewer, "color")]
        assert selections[0].startswith("entry first and ")
        assert selections[1].startswith("entry second and ")

    def test_repeated_name_raises(self, crambin):
        viewer = view.show_3d(crambin, health.Result(), name="one")
        with pytest.raises(ValueError, match="already added"):
            view.show_3d(crambin, health.Result(), viewer=viewer, name="one")

    def test_failed_add_does_not_reserve_the_name(self, crambin, monkeypatch):
        viewer = C3D()
        add_molecule = viewer.add_molecule
        calls = []

        def flaky(*args, **kwargs):
            calls.append(1)
            if len(calls) == 1:
                raise RuntimeError("boom")
            return add_molecule(*args, **kwargs)

        monkeypatch.setattr(viewer, "add_molecule", flaky)
        with pytest.raises(RuntimeError):
            view.show_3d(crambin, health.Result(), viewer=viewer, name="one")
        again = view.show_3d(crambin, health.Result(), viewer=viewer, name="one")
        assert again is viewer
        assert viewer._molecules[-1].name == "one"

    @pytest.mark.parametrize(("first", "second"), [("a", "a_points"), ("a_points", "a")])
    def test_points_name_collision_raises_before_adding(self, crambin, first, second):
        viewer = view.show_3d(crambin, health.Result(), name=first)
        count = len(viewer._molecules)
        with pytest.raises(ValueError, match="already added"):
            view.show_3d(crambin, health.Result(), viewer=viewer, name=second)
        assert len(viewer._molecules) == count


@pytest.fixture
def highlights(monkeypatch):
    """Record each depict_2d highlight as (hex colour, atom indices, bond index pairs)."""
    recorded = []
    original = view.oedepict.OEAddHighlighting

    def record(display, color, style, atom_bond_set, *args):
        recorded.append(
            (
                f"#{color.GetR():02x}{color.GetG():02x}{color.GetB():02x}",
                {atom.GetIdx() for atom in atom_bond_set.GetAtoms()},
                {frozenset((b.GetBgnIdx(), b.GetEndIdx())) for b in atom_bond_set.GetBonds()},
            )
        )
        return original(display, color, style, atom_bond_set, *args)

    monkeypatch.setattr(view.oedepict, "OEAddHighlighting", record)
    return recorded


class TestDepict2d:
    """depict_2d highlights findings on a small molecule or one residue."""

    def test_stretched_bonds_are_highlighted(self):
        mol = distorted_imatinib()
        result = health.ligand_geometry_suite().run(mol)
        drawing = svg(view.depict_2d(mol, result))
        assert view.SEVERITY_COLORS[health.Severity_ERROR].lower() in drawing
        assert mol.GetDimension() == 3  # the caller's molecule keeps its coordinates
        plain = svg(view.depict_2d(mol, health.Result()))
        assert view.SEVERITY_COLORS[health.Severity_ERROR].lower() not in plain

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
        result = health.ligand_geometry_suite().run(mol)
        error = view.SEVERITY_COLORS[health.Severity_ERROR].lower()
        assert error in svg(view.depict_2d(mol, result, residue=("A", 201)))
        assert error not in svg(view.depict_2d(mol, result, residue=("B", 202, "")))

    def test_stretched_bonds_carry_the_error_colour(self, highlights):
        mol = distorted_imatinib()
        result = health.ligand_geometry_suite().run(mol)
        view.depict_2d(mol, result)
        error = view.SEVERITY_COLORS[health.Severity_ERROR].lower()
        atoms = set().union(*(a for color, a, _ in highlights if color == error))
        bonds = set().union(*(b for color, _, b in highlights if color == error))
        assert bonds == {frozenset({0, 1}), frozenset({0, 5})}
        assert atoms == {0, 1, 5}

    def test_residue_highlights_only_its_own_atoms(self, highlights):
        mol = read("1IEP.pdb")
        moved = next(
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetName().strip() == "STI"
            and oechem.OEAtomGetResidue(atom).GetChainID() == "A"
        )
        x, y, z = mol.GetCoords(moved)
        mol.SetCoords(moved, oechem.OEFloatArray([x + 0.5, y, z]))
        result = health.ligand_geometry_suite().run(mol)
        error = view.SEVERITY_COLORS[health.Severity_ERROR].lower()

        # Deleting atoms from the copy does not renumber the rest, so indices match the input.
        own = {
            atom.GetIdx()
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetChainID() == "A"
            and oechem.OEAtomGetResidue(atom).GetResidueNumber() == 201
            and oechem.OEAtomGetResidue(atom).GetInsertCode().strip() == ""
        }
        view.depict_2d(mol, result, residue=("A", 201))
        assert highlights
        assert set().union(*(a for _, a, _ in highlights)) <= own
        error_bonds = set().union(*(b for color, _, b in highlights if color == error))
        assert any(moved.GetIdx() in bond for bond in error_bonds)

        highlights.clear()
        view.depict_2d(mol, result, residue=("B", 202, ""))
        assert all(color != error for color, _, _ in highlights)

    def test_protein_needs_a_residue(self, crambin):
        with pytest.raises(ValueError, match="residue="):
            view.depict_2d(crambin, health.Result())
        with pytest.raises(ValueError, match="no residue"):
            view.depict_2d(crambin, health.Result(), residue=("A", 999))


def test_import_without_cnotebook_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "cnotebook", None)
    monkeypatch.setitem(sys.modules, "cnotebook.core.convert", None)
    monkeypatch.delitem(sys.modules, "vallis.chem.health.view")
    with pytest.raises(ImportError, match=r'pip install "vallis-chem\[view\]"'):
        importlib.import_module("vallis.chem.health.view")
