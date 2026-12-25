"""Tests for the mol_doctor command line (vallis.chem.health.cli)."""

import csv
import errno
import io
import json
import os
import re
import stat
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
from openeye import oechem

import vallis.chem
from vallis.chem import health
from vallis.chem.health.cli import main, make_cli
from vallis.chem.health.cli.annotate import AnnotationWriter
from vallis.chem.health.cli.running import (
    ASSESSMENTS,
    DEFAULT_SUITES,
    SUITES,
    build_root,
)
from vallis.chem.health.cli.writers import TableWriter, _metric_text, _valid_text, make_record

DATA_DIR = Path(__file__).resolve().parents[2] / "data"
CRAMBIN = str(DATA_DIR / "1crn.pdb")
IMATINIB = str(DATA_DIR / "STI_ideal.sdf")
MYOGLOBIN = str(DATA_DIR / "1A6M.pdb")

# Leaf assessments of the default root, depth first.
DEFAULT_LEAVES = ["ligand_bond_lengths", "ligand_planarity"]


_ANSI = re.compile(r"\x1b\[[0-9;]*m")
_PANEL = re.compile(r"[\u2500\u2502\u256d\u256e\u256f\u2570]")


def plain(text):
    """Return CLI output without colour codes, panel borders or line wrapping.

    rich-click draws usage errors in a coloured panel, wrapped to the panel's
    width, whenever FORCE_COLOR, PY_COLORS or GITHUB_ACTIONS is set (as in CI).
    """
    return " ".join(_PANEL.sub(" ", _ANSI.sub("", text)).split())


@pytest.fixture(autouse=True)
def _no_forced_terminal(monkeypatch):
    """Keep rich from treating captured output as a colour terminal.

    rich reads these when each console is made, so a developer's exported
    FORCE_COLOR would otherwise colour and narrow every table under test.
    A test that needs one sets it itself.
    """
    monkeypatch.delenv("FORCE_COLOR", raising=False)
    monkeypatch.delenv("TTY_COMPATIBLE", raising=False)


def run(*args):
    """Invoke ``mol_doctor`` in-process; stdout and stderr stay separate."""
    return CliRunner().invoke(main, [str(arg) for arg in args])


def read_first(path):
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream(str(path)), mol)
    return mol


def write_molecules(path, molecules):
    stream = oechem.oemolostream(str(path))
    for mol in molecules:
        assert oechem.OEWriteMolecule(stream, mol) == oechem.OEWriteMolReturnCode_Success
    stream.close()
    return str(path)


def shifted_imatinib(shift):
    """STI_ideal.sdf with atom 0 moved ``shift`` A along x, straining bonds 0-1 and 0-5."""
    mol = read_first(IMATINIB)
    atom = mol.GetAtom(oechem.OEHasAtomIdx(0))
    x, y, z = mol.GetCoords(atom)
    mol.SetCoords(atom, oechem.OEFloatArray([x + shift, y, z]))
    return mol


def distorted_imatinib():
    """STI_ideal.sdf with atom 0 moved 0.5 A: bonds 0-1 and 0-5 become ERROR outliers."""
    return shifted_imatinib(0.5)


def strained_imatinib():
    """STI_ideal.sdf with atom 0 moved 0.2 A: bonds 0-1 and 0-5 become WARNING outliers.

    The default root's only findings are these two warnings, one stretched
    bond and one compressed (a negative deviation), so the status is WARN.
    """
    return shifted_imatinib(0.2)


def default_root():
    """Return mol_doctor's default root suite, as ``check`` builds it with no names."""
    return build_root(
        SUITES, ASSESSMENTS, DEFAULT_SUITES, [], [], health.Severity_WARNING, "mol_doctor"
    )


def all_findings(node):
    yield from node["findings"]
    for child in node["children"]:
        yield from all_findings(child)


def copy_of_crambin(tmp_path):
    path = tmp_path / "1crn.pdb"
    path.write_bytes(Path(CRAMBIN).read_bytes())
    return path


def bfactors(path):
    return [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in read_first(path).GetAtoms()]


class TestList:
    def test_names_every_suite_and_assessment(self):
        result = run("list")
        assert result.exit_code == 0, result.output
        for name in [*SUITES, *ASSESSMENTS]:
            assert name in result.stdout
        assert set(SUITES) == {"ligand_geometry"}
        assert len(ASSESSMENTS) == 5

    def test_names_match_the_library(self):
        for name, factory in [*SUITES.items(), *ASSESSMENTS.items()]:
            assert factory(health.Severity_WARNING).get_name() == name


class TestRoot:
    def test_default_root_holds_protein_health_then_ligand_geometry(self):
        # mol_doctor's default root holds ligand_geometry alone; structure_doctor's
        # protein_health half of this test lives in vallis-bio.
        root = default_root()
        assert root.get_name() == "mol_doctor"
        assert [child.get_name() for child in root.get_children()] == ["ligand_geometry"]

    def test_named_suites_then_assessments_each_once(self):
        root = build_root(
            SUITES,
            ASSESSMENTS,
            DEFAULT_SUITES,
            ["ligand_geometry"],
            ["clashes", "clashes"],
            health.Severity_WARNING,
            "mol_doctor",
        )
        assert [child.get_name() for child in root.get_children()] == ["ligand_geometry", "clashes"]

    def test_suite_and_assessment_flags_shape_the_root(self):
        result = run(
            "check",
            CRAMBIN,
            "--format",
            "json",
            "--suite",
            "ligand_geometry",
            "--assessment",
            "clashes",
        )
        assert result.exit_code == 0, result.output
        root = json.loads(result.stdout)["molecules"][0]["result"]
        assert [child["assessment"] for child in root["children"]] == [
            "ligand_geometry",
            "clashes",
        ]


class TestJson:
    def test_document_holds_the_library_result(self):
        result = run("check", CRAMBIN, "--format", "json")
        assert result.exit_code == 0, result.output
        document = json.loads(result.stdout)
        assert document["health_version"] == vallis.chem.__version__
        assert document["schema_version"] == health.JSON_SCHEMA_VERSION
        [record] = document["molecules"]
        assert (record["source"], record["index"], record["title"]) == (CRAMBIN, 0, "CRAMBIN")
        root = default_root()
        expected = json.loads(health.to_json(root.run(read_first(CRAMBIN))))
        assert record["result"] == expected

    def test_json_lines_has_one_record_per_molecule(self, tmp_path):
        mol = read_first(IMATINIB)
        path = write_molecules(tmp_path / "two.sdf", [mol, mol])
        result = run("check", path, "--format", "jsonl")
        assert result.exit_code == 0, result.output
        lines = result.stdout.splitlines()
        assert [json.loads(line)["index"] for line in lines] == [0, 1]

    def test_output_option_writes_a_file(self, tmp_path):
        report = tmp_path / "report.json"
        result = run("check", CRAMBIN, "--format", "json", "-o", report)
        assert result.exit_code == 0, result.output
        assert result.stdout == ""
        assert json.loads(report.read_text(encoding="utf-8"))["molecules"][0]["title"] == "CRAMBIN"


class TestCsv:
    def rows(self, path, *args, exit_code=0):
        result = run("check", path, "--format", "csv", *args)
        assert result.exit_code == exit_code, result.output
        return list(csv.reader(io.StringIO(result.stdout)))

    def test_one_row_per_finding(self, tmp_path):
        path = write_molecules(tmp_path / "distorted.sdf", [distorted_imatinib()])
        header, *rows = self.rows(path, exit_code=1)
        assert header == [
            "source",
            "index",
            "title",
            "assessment",
            "code",
            "severity",
            "kind",
            "chain",
            "residue_name",
            "residue_number",
            "insert_code",
            "subject_atoms",
            "partner_atoms",
            "observed",
            "expected",
            "deviation",
            "message",
        ]
        root = default_root()
        expected = list(all_findings(json.loads(health.to_json(root.run(read_first(path))))))
        assert len(rows) == len(expected) == 2
        first = dict(zip(header, rows[0], strict=True))
        assert first["assessment"] == "ligand_bond_lengths"
        assert (first["code"], first["severity"], first["kind"]) == (
            "ligand_bond_length_outlier",
            "ERROR",
            "bond",
        )
        # SDF has no chain or atom names; the residue is the one OEChem perceives.
        assert (first["chain"], first["residue_name"], first["residue_number"]) == ("", "UNL", "1")
        assert first["subject_atoms"].split("; ") == ["UNL 1 ", "UNL 1 "]
        assert first["partner_atoms"] == ""
        assert float(first["deviation"]) == expected[0]["deviation"]

    def test_formula_prefixes_are_neutralized(self, tmp_path):
        mol = strained_imatinib()
        mol.SetTitle("=1+1")
        path = tmp_path / "formula.oeb"
        ofs = oechem.oemolostream(str(path))
        oechem.OEWriteMolecule(ofs, mol)
        ofs.close()
        result = run("check", path, "--format", "csv")
        assert result.exit_code == 0, result.output
        header, *rows = csv.reader(io.StringIO(result.stdout))
        assert rows
        titles = {dict(zip(header, row, strict=True))["title"] for row in rows}
        assert titles == {"'=1+1"}
        # Numeric columns stay numeric even when negative.
        deviations = [dict(zip(header, row, strict=True))["deviation"] for row in rows]
        negatives = [cell for cell in deviations if cell.startswith("-")]
        assert negatives
        assert all(float(cell) < 0 for cell in negatives)

    def test_null_values_are_empty_cells(self, tmp_path):
        # A carbocation with four bonds has an invalid valence; valence findings
        # have an observed value but no expected value or deviation.
        mol = read_first(IMATINIB)
        mol.GetAtom(oechem.OEHasAtomIdx(0)).SetFormalCharge(1)
        path = write_molecules(tmp_path / "charged.sdf", [mol])
        header, *rows = self.rows(path, "--assessment", "valence", exit_code=1)
        invalid = [dict(zip(header, row, strict=True)) for row in rows if row[3] == "valence"]
        assert invalid and all(row["deviation"] == "" for row in invalid)
        assert all(row["expected"] == "" and row["observed"] == "4.0" for row in invalid)

    def test_min_severity_filters_rows(self, tmp_path):
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        header, *rows = self.rows(path)
        assert rows
        header, *rows = self.rows(path, "--min-severity", "error")
        assert header[0] == "source"
        assert rows == []

    def test_formula_guard_covers_a_leading_space(self, tmp_path):
        titles = [" =HYPERLINK(1)", "  @x", " \t+1", " plain", "-"]
        mols = []
        for title in titles:
            mol = strained_imatinib()
            mol.SetTitle(title)
            mols.append(mol)
        path = write_molecules(tmp_path / "formulas.oeb", mols)
        result = run("check", path, "--format", "csv", "--assessment", "ligand_bond_lengths")
        assert result.exit_code == 0, result.output
        header, *rows = csv.reader(io.StringIO(result.stdout))
        seen = {}
        for row in rows:
            record = dict(zip(header, row, strict=True))
            seen[record["index"]] = record["title"]
        assert [seen[str(i)] for i in range(len(titles))] == [
            "' =HYPERLINK(1)",
            "'  @x",
            "' \t+1",
            " plain",
            "'-",
        ]


class TestTable:
    def test_summary_has_a_row_per_leaf(self):
        result = run("check", CRAMBIN)
        assert result.exit_code == 0, result.output
        lines = result.stdout.splitlines()
        for name in DEFAULT_LEAVES:
            assert sum(1 for line in lines if f" {name} " in line) == 1, name
        assert "Findings" not in result.stdout

    def test_findings_table_respects_min_severity(self, tmp_path):
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        result = run("check", path, "--findings")
        assert "UNL 1 C1-C2" in result.stdout
        result = run("check", path, "--findings", "--min-severity", "error")
        assert result.exit_code == 0, result.output
        assert "UNL 1 C1-C2" not in result.stdout

    def test_rows_differ_by_index_when_titles_repeat(self, tmp_path):
        mol = read_first(IMATINIB)
        path = write_molecules(tmp_path / "two.sdf", [mol, mol])
        result = run("check", path, "--assessment", "ligand_bond_lengths")
        assert "Summary" in result.stdout
        rows = [line for line in result.stdout.splitlines() if "ligand_bond_lengths" in line]
        assert len(rows) == 2
        assert rows[0] != rows[1]

    def test_file_output_has_no_escape_codes(self, tmp_path):
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        report = tmp_path / "report.txt"
        result = run("check", path, "--findings", "-o", report)
        assert result.exit_code == 0, result.output
        text = report.read_text(encoding="utf-8")
        assert "ligand_bond_lengths" in text
        assert "Findings" in text
        assert "\x1b[" not in text

    def test_force_color_does_not_colour_a_named_file(self, tmp_path, monkeypatch):
        monkeypatch.setenv("FORCE_COLOR", "1")
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        report = tmp_path / "report.txt"
        result = run("check", path, "--findings", "-o", report)
        assert result.exit_code == 0, result.output
        lines = report.read_text(encoding="utf-8").splitlines()
        assert not any("\x1b[" in line for line in lines)
        # The plain-text width, not the 80 columns rich assumes for a terminal.
        assert max(len(line) for line in lines) > 80


class TestFormatOptions:
    @pytest.mark.parametrize(
        ("args", "message"),
        [
            (["--findings", "--format", "json"], "--findings applies only"),
            (["--min-severity", "warning", "--format", "json"], "--min-severity applies only"),
            (["--min-severity", "warning", "--format", "jsonl"], "--min-severity applies only"),
            (["--min-severity", "warning"], "--min-severity applies only"),
        ],
    )
    def test_options_that_do_not_apply(self, args, message):
        result = run("check", CRAMBIN, *args)
        assert result.exit_code == 2
        assert message in plain(result.stderr)


class TestAnnotate:
    @pytest.mark.parametrize("suffix", ["pdb", "oeb"])
    def test_bfactors_match_annotate_molecule(self, tmp_path, suffix):
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        out = tmp_path / f"annotated.{suffix}"
        result = run("check", path, "--format", "json", "--annotate", out)
        assert result.exit_code == 0, result.output
        mol = read_first(path)
        health.annotate_molecule(mol, default_root().run(mol))
        expected = [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in mol.GetAtoms()]
        assert bfactors(out) == expected
        # The strained bonds' WARNING findings give their atoms code 2.
        assert max(expected) == 2.0

    @pytest.mark.parametrize("name", ["annotated.cif", "annotated.pdb.gz"])
    def test_cif_and_gzip_outputs_are_written(self, tmp_path, name):
        out = tmp_path / name
        result = run("check", CRAMBIN, "--format", "json", "--annotate", out)
        assert result.exit_code == 0, result.output
        mol = read_first(CRAMBIN)
        health.annotate_molecule(mol, default_root().run(mol))
        expected = [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in mol.GetAtoms()]
        assert bfactors(out) == expected

    def test_by_residue_gives_every_atom_its_residues_worst_code(self, tmp_path):
        # The ligand is one residue, and its findings name only three of its atoms.
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        plain, grouped = tmp_path / "plain.pdb", tmp_path / "grouped.pdb"
        assert run("check", path, "--annotate", plain).exit_code == 0
        assert run("check", path, "--annotate", grouped, "--by-residue").exit_code == 0

        def by_residue(path):
            groups = {}
            for atom in read_first(path).GetAtoms():
                residue = oechem.OEAtomGetResidue(atom)
                key = (
                    residue.GetChainID(),
                    residue.GetResidueNumber(),
                    residue.GetInsertCode(),
                )
                groups.setdefault(key, []).append(residue.GetBFactor())
            return groups

        before, after = by_residue(plain), by_residue(grouped)
        assert before.keys() == after.keys()
        assert before != after
        for key, codes in before.items():
            assert set(after[key]) == {max(codes)}

    def test_input_is_not_changed(self, tmp_path):
        before = Path(CRAMBIN).read_bytes()
        result = run("check", CRAMBIN, "--annotate", tmp_path / "out.pdb")
        assert result.exit_code == 0, result.output
        assert Path(CRAMBIN).read_bytes() == before

    def test_unsupported_extension_is_a_usage_error(self, tmp_path):
        result = run("check", IMATINIB, "--annotate", tmp_path / "out.sdf")
        assert result.exit_code == 2
        assert "--annotate must end in" in plain(result.stderr)
        assert not (tmp_path / "out.sdf").exists()

    def test_by_residue_needs_annotate(self):
        result = run("check", CRAMBIN, "--by-residue")
        assert result.exit_code == 2
        assert "--by-residue applies only with --annotate" in plain(result.stderr)

    def test_missing_directory_fails_before_the_report(self, tmp_path):
        out = tmp_path / "absent" / "out.pdb"
        result = run("check", CRAMBIN, "--format", "jsonl", "--annotate", out)
        assert result.exit_code == 2
        assert result.stdout == ""
        assert f"{out}: cannot be opened for writing" in result.stderr

    def test_unopenable_report_keeps_an_existing_annotation_file(self, tmp_path):
        existing = copy_of_crambin(tmp_path)
        before = existing.read_bytes()
        report = tmp_path / "absent" / "report.json"
        result = run("check", CRAMBIN, "--format", "json", "-o", report, "--annotate", existing)
        assert result.exit_code == 2
        assert str(report) in result.stderr
        assert existing.read_bytes() == before

    def test_unopenable_annotation_keeps_an_existing_report_file(self, tmp_path):
        report = tmp_path / "report.json"
        report.write_text("previous report\n")
        out = tmp_path / "absent" / "out.pdb"
        result = run("check", CRAMBIN, "--format", "json", "-o", report, "--annotate", out)
        assert result.exit_code == 2
        assert f"{out}: cannot be opened for writing" in result.stderr
        assert report.read_text(encoding="utf-8") == "previous report\n"

    def test_unopenable_annotation_leaves_no_new_report_file(self, tmp_path):
        report = tmp_path / "report.json"
        out = tmp_path / "absent" / "out.pdb"
        result = run("check", CRAMBIN, "--format", "json", "-o", report, "--annotate", out)
        assert result.exit_code == 2
        assert not report.exists()

    def test_failed_run_keeps_an_existing_annotation_file(self, tmp_path, monkeypatch):
        existing = copy_of_crambin(tmp_path)
        before = existing.read_bytes()

        def fail(self, mol, result):
            raise OSError(f"{self.path}: could not write molecule")

        monkeypatch.setattr(AnnotationWriter, "write", fail)
        result = run("check", CRAMBIN, "--format", "jsonl", "--annotate", existing)
        assert result.exit_code == 2
        assert existing.read_bytes() == before
        assert sorted(p.name for p in tmp_path.iterdir()) == [existing.name]

    def test_successful_run_leaves_no_temporary_file(self, tmp_path):
        out = tmp_path / "out.pdb.gz"
        result = run("check", CRAMBIN, "--format", "json", "--annotate", out)
        assert result.exit_code in (0, 1), result.output
        assert sorted(p.name for p in tmp_path.iterdir()) == ["out.pdb.gz"]
        assert read_first(out).NumAtoms() > 0

    @pytest.mark.skipif(sys.platform == "win32", reason="symlinks need privileges on Windows")
    def test_annotation_replaces_a_symlink_instead_of_following_it(self, tmp_path):
        target = tmp_path / "target.pdb"
        target.write_text("keep\n")
        link = tmp_path / "link.pdb"
        link.symlink_to(target)
        result = run("check", CRAMBIN, "--format", "json", "--annotate", link)
        assert result.exit_code in (0, 1), result.output
        assert target.read_text() == "keep\n"
        assert not link.is_symlink()
        assert bfactors(link)

    def test_stream_open_failure_leaves_no_temporary_file(self, tmp_path, monkeypatch):
        monkeypatch.setattr(
            "vallis.chem.health.cli.annotate.oechem.oemolostream.open",
            lambda self, *args: False,
        )
        result = run("check", CRAMBIN, "--format", "jsonl", "--annotate", tmp_path / "out.pdb")
        assert result.exit_code == 2
        assert "cannot be opened for writing" in result.stderr
        assert list(tmp_path.iterdir()) == []

    def test_replace_failure_keeps_the_target_and_leaves_no_temporary_file(
        self, tmp_path, monkeypatch
    ):
        existing = copy_of_crambin(tmp_path)
        before = existing.read_bytes()

        def fail(source, destination):
            raise OSError(errno.EACCES, "Permission denied")

        monkeypatch.setattr("vallis.chem.health.cli.annotate.os.replace", fail)
        result = run("check", CRAMBIN, "--format", "jsonl", "--annotate", existing)
        assert result.exit_code == 2
        assert "Permission denied" in result.stderr
        assert existing.read_bytes() == before
        assert sorted(p.name for p in tmp_path.iterdir()) == [existing.name]

    def test_directory_as_annotation_keeps_an_existing_report_file(self, tmp_path):
        report = tmp_path / "report.json"
        report.write_bytes(b"previous report\n")
        out = tmp_path / "out.pdb"
        out.mkdir()
        result = run("check", CRAMBIN, "--format", "json", "-o", report, "--annotate", out)
        assert result.exit_code == 2
        assert f"{out}: cannot be opened for writing" in result.stderr
        assert report.read_bytes() == b"previous report\n"
        assert sorted(p.name for p in tmp_path.iterdir()) == ["out.pdb", "report.json"]
        assert list(out.iterdir()) == []

    # 0o277 removes the owner's write bit, which a direct open would not mind.
    @pytest.mark.skipif(sys.platform == "win32", reason="Windows has no POSIX file modes")
    @pytest.mark.parametrize("umask", [0o022, 0o027, 0o277], ids=oct)
    def test_annotation_file_gets_the_mode_a_direct_open_would(self, tmp_path, umask):
        out = tmp_path / "out.pdb"
        previous = os.umask(umask)
        try:
            result = run("check", CRAMBIN, "--format", "json", "--annotate", out)
        finally:
            os.umask(previous)
        assert result.exit_code in (0, 1), result.output
        assert stat.S_IMODE(out.stat().st_mode) == 0o666 & ~umask
        assert sorted(p.name for p in tmp_path.iterdir()) == ["out.pdb"]

    # Under umask 0o022 a new file would be 0o644, so either mode surviving
    # shows the existing file's bits were kept rather than the umask's.
    @pytest.mark.skipif(sys.platform == "win32", reason="Windows has no POSIX file modes")
    @pytest.mark.parametrize("mode", [0o600, 0o640], ids=oct)
    def test_replacing_a_file_keeps_its_mode(self, tmp_path, mode):
        existing = copy_of_crambin(tmp_path)
        existing.chmod(mode)
        previous = os.umask(0o022)
        try:
            result = run("check", CRAMBIN, "--format", "json", "--annotate", existing)
        finally:
            os.umask(previous)
        assert result.exit_code in (0, 1), result.output
        assert stat.S_IMODE(existing.stat().st_mode) == mode
        assert bfactors(existing)
        assert sorted(p.name for p in tmp_path.iterdir()) == [existing.name]

    # The temporary file holds the new contents for the whole run, so it must
    # not be readable by others even when the umask would allow it.
    @pytest.mark.skipif(sys.platform == "win32", reason="Windows has no POSIX file modes")
    def test_temporary_file_is_private_while_it_is_written(self, tmp_path, monkeypatch):
        existing = copy_of_crambin(tmp_path)
        existing.chmod(0o600)
        modes = []
        original = AnnotationWriter.write

        def recording_write(self, mol, result):
            modes.append(stat.S_IMODE(os.stat(self._temp).st_mode))
            original(self, mol, result)

        monkeypatch.setattr(AnnotationWriter, "write", recording_write)
        previous = os.umask(0o022)
        try:
            result = run("check", CRAMBIN, "--format", "json", "--annotate", existing)
        finally:
            os.umask(previous)
        assert result.exit_code in (0, 1), result.output
        assert modes == [0o600]
        assert stat.S_IMODE(existing.stat().st_mode) == 0o600
        assert sorted(p.name for p in tmp_path.iterdir()) == [existing.name]

    def test_root_construction_failure_leaves_no_annotation_file(self, tmp_path):
        def broken(severity):
            raise RuntimeError("factory failed")

        cli = make_cli("test_doctor", "0", {"broken": broken}, {}, ["broken"])
        result = CliRunner().invoke(
            cli, ["check", CRAMBIN, "--format", "jsonl", "--annotate", str(tmp_path / "out.pdb")]
        )
        assert isinstance(result.exception, RuntimeError)
        assert list(tmp_path.iterdir()) == []


class TestExitStatus:
    def test_warnings_pass_by_default(self, tmp_path):
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        result = run("check", path, "--format", "json")
        assert result.exit_code == 0, result.output
        root = json.loads(result.stdout)["molecules"][0]["result"]
        assert {f["severity"] for f in all_findings(root)} == {"WARNING"}

    def test_fail_on_warn(self, tmp_path):
        path = write_molecules(tmp_path / "strained.sdf", [strained_imatinib()])
        assert run("check", path, "--format", "json", "--fail-on", "warn").exit_code == 1

    def test_error_findings_fail(self, tmp_path):
        path = write_molecules(tmp_path / "distorted.sdf", [distorted_imatinib()])
        assert run("check", path, "--format", "json").exit_code == 1

    def test_missing_file(self, tmp_path):
        result = run("check", tmp_path / "absent.pdb")
        assert result.exit_code == 2
        assert "does not exist" in plain(result.stderr)

    def test_unknown_suite(self):
        result = run("check", CRAMBIN, "--suite", "nonsense")
        assert result.exit_code == 2
        assert "nonsense" in plain(result.stderr)

    def test_completeness_severity_is_not_offered(self):
        # mol_doctor has no missing-atom or chain-break check, so the option
        # would do nothing; structure_doctor offers it.
        result = run("check", CRAMBIN, "--completeness-severity", "info")
        assert result.exit_code == 2
        assert "--completeness-severity" in plain(result.stderr)

    def test_empty_file_beside_a_good_one(self, tmp_path):
        empty = tmp_path / "empty.pdb"
        empty.write_text("")
        result = run("check", CRAMBIN, empty, "--format", "json")
        assert result.exit_code == 2
        assert f"{empty}: holds no molecules" in result.stderr
        assert [m["title"] for m in json.loads(result.stdout)["molecules"]] == ["CRAMBIN"]

    def test_unwritable_report(self, tmp_path):
        report = tmp_path / "absent" / "report.json"
        result = run("check", CRAMBIN, "--format", "json", "-o", report)
        assert result.exit_code == 2
        assert str(report) in result.stderr

    def test_molecule_without_coordinates(self, tmp_path):
        smiles = tmp_path / "ethanol.smi"
        smiles.write_text("CCO ethanol\n")
        result = run("check", CRAMBIN, smiles, "--format", "json")
        assert result.exit_code == 2
        assert f"{smiles}: molecule 0:" in result.stderr
        assert "no 3D coordinates" in result.stderr
        assert "Traceback" not in result.stderr
        assert [m["title"] for m in json.loads(result.stdout)["molecules"]] == ["CRAMBIN"]


class TestOutputPaths:
    def test_report_naming_an_input(self, tmp_path):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        result = run("check", path, "-o", path)
        assert result.exit_code == 2
        assert "is the input file" in plain(result.stderr)
        assert path.read_bytes() == before

    def test_relative_report_naming_an_input(self, tmp_path, monkeypatch):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        monkeypatch.chdir(tmp_path)
        result = run("check", path, "-o", "1crn.pdb")
        assert result.exit_code == 2
        assert "is the input file" in plain(result.stderr)
        assert path.read_bytes() == before

    def test_symlink_to_an_input(self, tmp_path):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        link = tmp_path / "link.txt"
        link.symlink_to(path)
        result = run("check", path, "-o", link)
        assert result.exit_code == 2
        assert "is the input file" in plain(result.stderr)
        assert path.read_bytes() == before


class FailingStream(io.StringIO):
    """A report stream whose every write raises the given error."""

    def __init__(self, error):
        super().__init__()
        self.error = error

    def write(self, text):
        raise self.error


class TestWriteFailures:
    def test_write_error_is_reported(self, monkeypatch):
        error = OSError(28, "No space left on device")
        monkeypatch.setattr(
            "vallis.chem.health.cli._open_report", lambda path: (FailingStream(error), False)
        )
        result = run("check", CRAMBIN, "--format", "jsonl")
        assert result.exit_code == 2
        assert "No space left on device" in result.stderr
        assert "Traceback" not in result.stderr

    def test_closed_pipe_is_quiet(self, monkeypatch):
        monkeypatch.setattr(
            "vallis.chem.health.cli._open_report",
            lambda path: (FailingStream(BrokenPipeError(32, "Broken pipe")), False),
        )
        result = run("check", CRAMBIN, "--format", "jsonl")
        assert result.exit_code == 2
        assert result.stderr == ""

    def test_closed_pipe_is_reported_for_a_named_output(self, monkeypatch, tmp_path):
        target = str(tmp_path / "named.jsonl")
        monkeypatch.setattr(
            "vallis.chem.health.cli._open_report",
            lambda path: (FailingStream(BrokenPipeError(errno.EPIPE, "Broken pipe")), False),
        )
        result = run("check", CRAMBIN, "--format", "jsonl", "-o", target)
        assert result.exit_code == 2
        assert f"mol_doctor: {target}" in result.stderr
        assert "Traceback" not in result.stderr

    def test_closed_pipe_in_table_format_exits_2(self):
        env = dict(os.environ)
        env["PYTHONPATH"] = str(Path(vallis.chem.__file__).resolve().parents[2])
        proc = subprocess.Popen(
            [sys.executable, "-m", "vallis.chem.health.cli", "check", "--format", "table"]
            + [CRAMBIN] * 200,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
            cwd=Path(__file__).resolve().parents[3],
        )
        assert proc.stdout is not None and proc.stderr is not None
        proc.stdout.read(10)
        proc.stdout.close()
        stderr = proc.stderr.read().decode()
        proc.stderr.close()
        assert proc.wait() == 2
        assert stderr == ""

    @pytest.mark.parametrize("windows", [True, False])
    def test_einval_on_standard_output_is_a_closed_pipe_only_on_windows(self, monkeypatch, windows):
        # Windows reports a write to a closed pipe as EINVAL, not EPIPE.
        monkeypatch.setattr("vallis.chem.health.cli._WINDOWS", windows)
        error = OSError(errno.EINVAL, "Invalid argument")
        monkeypatch.setattr(
            "vallis.chem.health.cli._open_report", lambda path: (FailingStream(error), False)
        )
        result = run("check", CRAMBIN, "--format", "jsonl")
        assert result.exit_code == 2
        assert ("Invalid argument" in result.stderr) is not windows
        assert "Traceback" not in result.stderr

    def test_annotation_write_failure_is_reported(self, monkeypatch, tmp_path):
        def fail(self, mol, result):
            raise OSError(f"{self.path}: could not write molecule")

        monkeypatch.setattr(AnnotationWriter, "write", fail)
        result = run("check", CRAMBIN, "--format", "jsonl", "--annotate", tmp_path / "out.pdb")
        assert result.exit_code == 2
        assert "mol_doctor: " in result.stderr
        assert "could not write molecule" in result.stderr
        assert "Traceback" not in result.stderr

    def test_annotation_failure_keeps_buffered_report_lines(self, tmp_path):
        # The json writer leaves its document open until close(), so the first
        # record is held back when the second molecule's annotation fails.
        script = """
import sys
from vallis.chem.health.cli import main
from vallis.chem.health.cli.annotate import AnnotationWriter

original = AnnotationWriter.write
calls = []

def write(self, mol, result):
    calls.append(mol)
    if len(calls) == 2:
        raise OSError(f"{self.path}: could not write molecule")
    original(self, mol, result)

AnnotationWriter.write = write
main(sys.argv[1:], prog_name="mol_doctor")
"""
        env = dict(os.environ)
        env["PYTHONPATH"] = str(Path(vallis.chem.__file__).resolve().parents[2])
        command = ["check", CRAMBIN, MYOGLOBIN, "--format", "json"]
        command += ["--annotate", str(tmp_path / "out.pdb")]
        proc = subprocess.run(
            [sys.executable, "-c", script, *command],
            env=env,
            cwd=Path(__file__).resolve().parents[3],
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 2
        assert "could not write molecule" in proc.stderr
        assert "Traceback" not in proc.stderr
        [record] = json.loads(proc.stdout)["molecules"]
        assert record["source"] == CRAMBIN

    def test_annotation_failure_keeps_the_table_rows_so_far(self, tmp_path, monkeypatch):
        original = AnnotationWriter.write
        calls = []

        def write(self, mol, result):
            calls.append(mol)
            if len(calls) == 2:
                raise OSError(f"{self.path}: could not write molecule")
            original(self, mol, result)

        monkeypatch.setattr(AnnotationWriter, "write", write)
        result = run(
            "check", CRAMBIN, MYOGLOBIN, "--format", "table", "--annotate", tmp_path / "out.pdb"
        )
        assert result.exit_code == 2
        # The table truncates long source paths with an ellipsis, so identify
        # the rows by molecule title instead of by path.
        assert "CRAMBIN" in result.stdout
        assert "MYOGLOBIN" not in result.stdout

    def test_writer_construction_failure_is_reported(self, monkeypatch):
        def fail(*args):
            raise OSError(errno.ENOSPC, "No space left on device")

        monkeypatch.setattr("vallis.chem.health.cli._make_writer", fail)
        result = run("check", CRAMBIN, "--format", "json")
        assert result.exit_code == 2
        assert "mol_doctor: standard output: No space left on device" in result.stderr
        assert "Traceback" not in result.stderr

    def test_writer_close_failure_is_reported(self, monkeypatch):
        class ClosingBadly:
            def write(self, record):
                pass

            def close(self):
                raise OSError(errno.ENOSPC, "No space left on device")

        monkeypatch.setattr("vallis.chem.health.cli._make_writer", lambda *args: ClosingBadly())
        result = run("check", CRAMBIN, "--format", "json")
        assert result.exit_code == 2
        assert "mol_doctor: standard output: No space left on device" in result.stderr
        assert "Traceback" not in result.stderr

    def test_stream_close_failure_is_reported(self, monkeypatch, tmp_path):
        class ClosingBadly(io.StringIO):
            def close(self):
                # Raise only the first time, so the finalizer's own close at
                # garbage collection does not leave an unraisable exception.
                if self.closed:
                    return
                super().close()
                raise OSError(errno.EIO, "Input/output error")

        target = str(tmp_path / "report.json")
        monkeypatch.setattr(
            "vallis.chem.health.cli._open_report", lambda path: (ClosingBadly(), False)
        )
        result = run("check", CRAMBIN, "--format", "json", "-o", target)
        assert result.exit_code == 2
        assert f"mol_doctor: {target}: Input/output error" in result.stderr
        assert "Traceback" not in result.stderr

    def test_report_preparation_failure_is_reported(self, monkeypatch, tmp_path):
        closed = []

        class UnemptiableFile(io.StringIO):
            def seekable(self):
                return True

            def truncate(self, size=None):
                raise OSError(errno.EIO, "Input/output error")

            def close(self):
                closed.append("report")
                super().close()

        def discard_annotation(self):
            closed.append("annotation")

        monkeypatch.setattr(AnnotationWriter, "discard", discard_annotation)
        target = str(tmp_path / "report.json")
        monkeypatch.setattr(
            "vallis.chem.health.cli._open_report", lambda path: (UnemptiableFile(), False)
        )
        result = run(
            "check", CRAMBIN, "--format", "json", "-o", target, "--annotate", tmp_path / "out.pdb"
        )
        assert result.exit_code == 2
        assert f"mol_doctor: {target}: Input/output error" in result.stderr
        assert "Traceback" not in result.stderr
        assert sorted(closed) == ["annotation", "report"]
        assert result.stdout == ""

    @pytest.mark.parametrize("command", [["check", "--format", "jsonl", CRAMBIN], ["list"]])
    def test_full_device_on_standard_output_exits_cleanly(self, command):
        # The failure shows up in the interpreter's exit flush, so it needs a
        # real subprocess. The raw stream models a full device that stops
        # failing once standard output is redirected to the null device.
        script = """
import errno, io, os, stat, sys

class FullDevice(io.RawIOBase):
    fd = 1

    def fileno(self):
        return self.fd

    def writable(self):
        return True

    def write(self, data):
        # Only st_mode is filled in for a pipe or NUL on Windows, so the null
        # device is told from the capture pipe (a FIFO) by being a character device.
        if stat.S_ISCHR(os.fstat(self.fd).st_mode):
            return len(data)
        raise OSError(errno.ENOSPC, "No space left on device")

sys.stdout = io.TextIOWrapper(io.BufferedWriter(FullDevice()), encoding="utf-8")
from vallis.chem.health.cli import main
main(sys.argv[1:], prog_name="mol_doctor")
"""
        env = dict(os.environ)
        package_root = str(Path(vallis.chem.__file__).resolve().parents[2])
        env["PYTHONPATH"] = package_root
        proc = subprocess.run(
            [sys.executable, "-c", script, *command],
            env=env,
            cwd=Path(__file__).resolve().parents[3],
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 2
        assert "mol_doctor: standard output: No space left on device" in proc.stderr
        assert "Traceback" not in proc.stderr
        assert "Exception ignored" not in proc.stderr

    def test_closed_pipe_for_list_exits_2(self):
        env = dict(os.environ)
        env["PYTHONPATH"] = str(Path(vallis.chem.__file__).resolve().parents[2])
        proc = subprocess.Popen(
            [sys.executable, "-m", "vallis.chem.health.cli", "list"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
            cwd=Path(__file__).resolve().parents[3],
        )
        assert proc.stdout is not None and proc.stderr is not None
        # Closing before the first write makes the failure certain, as list's
        # whole output would otherwise fit in the pipe buffer.
        proc.stdout.close()
        stderr = proc.stderr.read().decode()
        proc.stderr.close()
        assert proc.wait() == 2
        assert stderr == ""

    @pytest.mark.parametrize("windows", [True, False])
    def test_einval_on_standard_output_of_list(self, monkeypatch, windows):
        monkeypatch.setattr("vallis.chem.health.cli._WINDOWS", windows)

        class FailingConsole:
            def print(self, *args):
                raise OSError(errno.EINVAL, "Invalid argument")

        monkeypatch.setattr(
            "vallis.chem.health.cli.make_console", lambda stream: FailingConsole()
        )
        result = run("list")
        assert result.exit_code == 2
        assert ("Invalid argument" in result.stderr) is not windows
        assert "Traceback" not in result.stderr


class TestEncoding:
    @staticmethod
    def latin1_sdf(tmp_path):
        """A distorted ligand whose title holds the Latin-1 byte 0xE9, invalid as UTF-8."""
        mol = distorted_imatinib()
        mol.SetTitle("cafX")
        path = Path(write_molecules(tmp_path / "latin1.sdf", [mol]))
        path.write_bytes(path.read_bytes().replace(b"cafX", b"caf\xe9"))
        return path

    @pytest.mark.parametrize("output_format", ["table", "csv", "json", "jsonl"])
    @pytest.mark.parametrize("to_file", [False, True])
    def test_undecodable_title_does_not_crash(self, tmp_path, output_format, to_file):
        path = self.latin1_sdf(tmp_path)
        args = ["check", path, "--assessment", "ligand_bond_lengths", "--format", output_format]
        report = tmp_path / "report.out"
        if to_file:
            args += ["-o", report]
        result = run(*args)
        # The distorted ligand fails, so the status is 1: a molecule failed, not a crash.
        assert result.exit_code == 1, result.output
        assert "Traceback" not in result.stderr
        text = report.read_bytes().decode("utf-8") if to_file else result.stdout
        assert not any("\ud800" <= char <= "\udfff" for char in text)
        if output_format in ("json", "jsonl"):
            # json.dumps escapes the replacement character, so read it back.
            document = json.loads(text.splitlines()[0] if output_format == "jsonl" else text)
            record = document if output_format == "jsonl" else document["molecules"][0]
            assert record["title"] == "caf\ufffd"
            assert "\\udce9" not in text
        else:
            assert "caf\ufffd" in text

    @staticmethod
    def bad_chain_pdb(tmp_path):
        """The distorted ligand as PDB, with the Latin-1 byte 0xE9 as chain id.

        Its bond-length findings name the atoms, so the chain id reaches
        ``to_json``; the undistorted ligand, with no findings, is written fine.
        """
        path = Path(write_molecules(tmp_path / "badchain.pdb", [distorted_imatinib()]))
        lines = path.read_bytes().splitlines(keepends=True)
        path.write_bytes(
            b"".join(
                line[:21] + b"\xe9" + line[22:] if line.startswith((b"ATOM", b"HETATM")) else line
                for line in lines
            )
        )
        return path

    def test_undecodable_result_field_is_an_input_problem(self, tmp_path):
        bad = self.bad_chain_pdb(tmp_path)
        report = tmp_path / "report.jsonl"
        annotated = tmp_path / "out.pdb"
        result = run(
            "check", bad, CRAMBIN, "--format", "jsonl", "-o", report, "--annotate", annotated
        )
        assert result.exit_code == 2, result.output
        assert f"mol_doctor: {bad}: molecule 0: " in result.stderr
        assert "Traceback" not in result.stderr
        assert "not valid UTF-8" in result.stderr
        assert "json.exception" not in plain(result.stderr)
        # The molecule that could not be recorded is not written; the next one is.
        sources = [
            json.loads(line)["source"] for line in report.read_text(encoding="utf-8").splitlines()
        ]
        assert sources == [CRAMBIN]
        assert bfactors(annotated)

    def test_characters_the_stream_lacks_are_escaped(self, tmp_path):
        mol = distorted_imatinib()
        mol.SetTitle("\u03b1-tocopherol")
        path = write_molecules(tmp_path / "alpha.sdf", [mol])
        env = dict(os.environ)
        env["PYTHONPATH"] = str(Path(vallis.chem.__file__).resolve().parents[2])
        env["PYTHONIOENCODING"] = "ascii"
        proc = subprocess.run(
            [sys.executable, "-m", "vallis.chem.health.cli", "check", path, "--format", "csv"],
            env=env,
            cwd=Path(__file__).resolve().parents[3],
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 1, proc.stderr
        assert "Traceback" not in proc.stderr
        assert "\\u03b1-tocopherol" in proc.stdout


class TestMetricText:
    @pytest.mark.parametrize(
        ("value", "text"),
        [
            (1445.0, "1445"),
            (1234567.0, "1234567"),
            (123456789012345.0, "123456789012345"),
            (1e15, "1e+15"),
            (2.5e20, "2.5e+20"),
            (0.0, "0"),
            (1.1100680495936222, "1.11007"),
            (float("nan"), "nan"),
            (float("inf"), "inf"),
        ],
    )
    def test_integers_print_whole(self, value, text):
        assert _metric_text(value) == text

    def test_null_metric_prints_na(self):
        assert _metric_text(None) == "n/a"

    def test_table_prints_na_for_a_null_metric(self):
        record = {
            "source": "s.sdf",
            "index": 0,
            "title": "mol",
            "result": {
                "assessment": "leaf",
                "status": "PASS",
                "message": "",
                "metrics": {"x": None},
                "findings": [],
                "children": [],
            },
        }
        stream = io.StringIO()
        writer = TableWriter(stream, findings=False, min_severity="info")
        writer.write(record)
        writer.close()
        row = next(line for line in stream.getvalue().splitlines() if " leaf " in line)
        assert "x=n/a" in row

    def test_non_finite_metrics_reach_the_table_as_na(self):
        metrics = []
        for name, value in [("a", float("nan")), ("b", float("inf")), ("c", float("-inf"))]:
            metric = health.Metric()
            metric.name = name
            metric.value = value
            metrics.append(metric)
        result = health.Result()
        result.assessment = "leaf"
        result.status = health.Status_PASS
        result.metrics = metrics
        # make_record reads only the title from the molecule.
        record = make_record("s.sdf", 0, oechem.OEGraphMol(), result)
        assert health.to_json(result).count("null") == 3
        assert record["result"]["metrics"] == {"a": None, "b": None, "c": None}
        stream = io.StringIO()
        writer = TableWriter(stream, findings=False, min_severity="info")
        writer.write(record)
        writer.close()
        row = next(line for line in stream.getvalue().splitlines() if " leaf " in line)
        assert "a=n/a" in row
        assert "b=n/a" in row
        assert "c=n/a" in row


class TestValidText:
    @pytest.mark.parametrize("surrogate", ["\ud800", "\udbff", "\udc00", "\udce9", "\udfff"])
    def test_every_lone_surrogate_becomes_the_replacement_character(self, surrogate):
        assert _valid_text(f"a{surrogate}b") == "a\ufffdb"

    def test_valid_text_is_unchanged(self):
        assert (
            _valid_text("caf\u00e9 \u03b1-tocopherol \U0001f600")
            == "caf\u00e9 \u03b1-tocopherol \U0001f600"
        )


class TestAnnotationPaths:
    def test_annotation_naming_an_input(self, tmp_path):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        result = run("check", path, "--annotate", path)
        assert result.exit_code == 2
        assert "is the input file" in plain(result.stderr)
        assert path.read_bytes() == before

    def test_report_and_annotation_naming_one_file(self, tmp_path):
        out = tmp_path / "out.pdb"
        result = run("check", CRAMBIN, "-o", out, "--annotate", out)
        assert result.exit_code == 2
        assert "name the same file" in plain(result.stderr)
        assert not out.exists()


class TestAltloc:
    def test_altloc_changes_the_findings(self):
        def count(*flags):
            result = run("check", MYOGLOBIN, "--format", "json", "--assessment", "clashes", *flags)
            return len(list(all_findings(json.loads(result.stdout)["molecules"][0]["result"])))

        assert count("--altloc") != count()


def test_module_entry_point():
    env = dict(os.environ)
    package_root = str(Path(vallis.chem.__file__).resolve().parents[2])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [package_root, env.get("PYTHONPATH")]))
    completed = subprocess.run(
        [sys.executable, "-m", "vallis.chem.health.cli", "--help"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "list" in completed.stdout
    assert "check" in completed.stdout


def test_make_cli_rejects_an_unknown_default_suite():
    with pytest.raises(ValueError, match=r"default suite 'nope' is not in the suite table"):
        make_cli("x", "0", SUITES, ASSESSMENTS, ["nope"])


def test_make_cli_rejects_a_bare_string_for_default_suites():
    msg = "default_suites must be a sequence of suite names, not a str"
    with pytest.raises(TypeError, match=msg):
        make_cli("x", "0", SUITES, ASSESSMENTS, "nope")


def test_make_cli_reports_the_unknown_suite_after_a_valid_one():
    with pytest.raises(ValueError, match=r"default suite 'nope' is not in the suite table"):
        make_cli("x", "0", SUITES, ASSESSMENTS, ["ligand_geometry", "nope"])
