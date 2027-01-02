"""Tests for the mol_distance command line (vallis.chem.distance.cli).

test_fp_metadata, test_fp_behavior and test_fp_explicitness port oecluster's
tests/cli/oepdist_fp_*.cmake: oepdist's ``fp`` flags are now
``--distance fingerprint`` with ``--distance-option KEY=VALUE`` and
``--metric``, and the refusals are the Python layer's messages.
"""

import csv
import errno
import gzip
import json
import math
import os
import re
import stat
from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner
from openeye import oechem

from vallis.chem import _distance, distance, io
from vallis.chem.distance.cli import build_matrix, main, make_cli
from vallis.chem.distance.cli.options import describe, parse
from vallis.chem.distance.cli.reading import labels_of, read_molecules
from vallis.chem.distance.cli.writing import check_output, write

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "cluster"
MOLECULES = DATA_DIR / "molecules.smi"
# The input and the sidecar oepdist 5.30.0 wrote for it with
# "oepdist fp oepdist_sidecar.smi -o sidecar.npy".
SIDECAR_INPUT = DATA_DIR / "oepdist_sidecar.smi"
SIDECAR = DATA_DIR / "oepdist_sidecar.json"

THREE = "c1ccccc1 benzene\nc1ccc(O)cc1 phenol\nCCCCCCCC octane\n"
# What a file reads back after chmod(0o640); Windows keeps only the read-only bit.
MODE = 0o640 if os.name == "posix" else 0o666

_ANSI = re.compile(r"\x1b\[[0-9;]*m")
_PANEL = re.compile(r"[\u2500\u2502\u256d\u256e\u256f\u2570]")


def plain(text):
    """Return CLI output without colour codes, panel borders or line wrapping."""
    return " ".join(_PANEL.sub(" ", _ANSI.sub("", text)).split())


@pytest.fixture(autouse=True)
def _no_forced_terminal(monkeypatch):
    """Keep rich from colouring and wrapping captured usage errors."""
    monkeypatch.delenv("FORCE_COLOR", raising=False)
    monkeypatch.delenv("PY_COLORS", raising=False)
    monkeypatch.delenv("GITHUB_ACTIONS", raising=False)


def run(*args):
    return CliRunner().invoke(main, [str(arg) for arg in args])


@pytest.fixture
def three(tmp_path):
    path = tmp_path / "mols.smi"
    path.write_text(THREE, newline="\n")
    return path


def fp(input_path, output, *options, metric=None, similarity=False):
    """Run mol_distance --distance fingerprint with KEY=VALUE options."""
    args = [input_path, "-o", output, "--distance", "fingerprint"]
    for option in options:
        args += ["--distance-option", option]
    if metric is not None:
        args += ["--metric", metric]
    if similarity:
        args.append("--similarity")
    return run(*args)


def listing(directory):
    return sorted(os.listdir(directory))


# --- Ported from oepdist_fp_metadata.cmake ---


def test_fp_metadata(three, tmp_path):
    def sidecar(name, *options, **keywords):
        output = tmp_path / f"{name}.npy"
        result = fp(three, output, *options, **keywords)
        assert result.exit_code == 0, f"{name}: {result.output}"
        return json.loads((tmp_path / f"{name}.json").read_text())["params"]

    def expect(params, label, **fields):
        for field, expected in fields.items():
            assert field in params, f"{label}: params has no {field!r}"
            assert params[field] == expected, (
                f"{label}: params.{field} is {params[field]!r}, expected {expected!r}"
            )

    defaults = sidecar("defaults")
    expect(defaults, "defaults", fp_type="morgan", storage="binary", numbits=2048, radius=2,
           min_distance=1, max_distance=30, torsion_atom_count=4, use_chirality=False,
           metric="tanimoto", similarity=False, atom_type="", bond_type="")

    # Every field but similarity off its default, over three runs because the
    # per-family options cannot be named together.
    morgan = sidecar("morgan", "fp_type=morgan", "storage=count", "num_bits=1024", "radius=3",
                     "use_chirality=true", metric="manhattan")
    expect(morgan, "morgan", fp_type="morgan", storage="count", numbits=1024, radius=3,
           use_chirality=True, metric="manhattan", similarity=False)
    atom_pair = sidecar("atom_pair", "fp_type=atom_pair", "storage=count", "min_distance=2",
                        "max_distance=12", metric="manhattan")
    expect(atom_pair, "atom_pair", fp_type="atom_pair", min_distance=2, max_distance=12)
    torsions = sidecar("torsions", "fp_type=topological_torsion", "storage=count",
                       "torsion_atom_count=5", metric="manhattan")
    expect(torsions, "torsions", fp_type="topological_torsion", torsion_atom_count=5)

    # Its own run: count storage refuses tanimoto and similarity refuses manhattan.
    expect(sidecar("sim", similarity=True), "sim", similarity=True)

    # An OpenEye run records the values its fingerprints were built with.
    expect(sidecar("circular", "fp_type=circular"), "circular", fp_type="circular",
           numbits=4096, min_distance=0, max_distance=5,
           atom_type="AtmNum|Arom|Chiral|FCharge|HCount|EqHalo", bond_type="Order")
    expect(sidecar("circular_set", "fp_type=circular", "num_bits=1024", "min_distance=1",
                   "max_distance=3", "atom_type=DefaultTreeAtom", "bond_type=Order|Chiral"),
           "circular_set", numbits=1024, min_distance=1, max_distance=3,
           atom_type="AtmNum|Arom|Chiral|FCharge|HvyDeg|Hyb", bond_type="Order|Chiral")
    expect(sidecar("path", "fp_type=path"), "path", fp_type="path", numbits=4096,
           min_distance=0, max_distance=5,
           atom_type="AtmNum|Arom|Chiral|FCharge|HvyDeg|Hyb|EqHalo", bond_type="Order|Chiral")
    expect(sidecar("maccs", "fp_type=maccs"), "maccs", fp_type="maccs", numbits=166,
           atom_type="", bond_type="")


# --- Ported from oepdist_fp_behavior.cmake ---


def test_fp_behavior(three, tmp_path):
    # Each pair differs in one option and must give a different matrix, so an
    # option that reaches only the sidecar fails here.
    chiral = tmp_path / "chiral.smi"
    chiral.write_text("N[C@@H](C)C(=O)O ala_r\nN[C@H](C)C(=O)O ala_s\nc1ccccc1 benzene\n")

    def matrix(input_path, name, *options, metric=None):
        output = tmp_path / f"{name}.npy"
        result = fp(input_path, output, *options, metric=metric)
        assert result.exit_code == 0, f"{name}: {result.output}"
        return np.load(output)

    def expect_different(option, first, second):
        assert not np.array_equal(first, second), (
            f"{option}: both runs produced the same matrix; the option reaches the "
            "sidecar but not the comparison"
        )

    expect_different(
        "storage",
        matrix(three, "binary", "storage=binary", metric="manhattan"),
        matrix(three, "counted", "storage=count", metric="manhattan"),
    )
    expect_different(
        "torsion_atom_count",
        matrix(three, "torsion_4", "fp_type=topological_torsion", "storage=count",
               "torsion_atom_count=4", metric="manhattan"),
        matrix(three, "torsion_5", "fp_type=topological_torsion", "storage=count",
               "torsion_atom_count=5", metric="manhattan"),
    )
    expect_different(
        "use_chirality",
        matrix(chiral, "achiral"),
        matrix(chiral, "chiral", "use_chirality=true"),
    )
    expect_different(
        "atom_type",
        matrix(three, "circular", "fp_type=circular"),
        matrix(three, "circular_atomic", "fp_type=circular", "atom_type=AtmNum"),
    )
    expect_different(
        "max_distance",
        matrix(three, "path", "fp_type=path"),
        matrix(three, "path_short", "fp_type=path", "max_distance=1"),
    )
    expect_different(
        "fp_type",
        matrix(three, "tree", "fp_type=tree"),
        matrix(three, "maccs", "fp_type=maccs"),
    )


# --- Ported from oepdist_fp_explicitness.cmake ---


def test_fp_explicitness(three, tmp_path):
    def refused(label, expected, *options, metric=None):
        result = fp(three, tmp_path / f"{label}.npy", *options, metric=metric)
        # Both halves: any failure gives a status, and a warning gives a message.
        assert result.exit_code == 2, f"{label}: exit {result.exit_code}: {result.output}"
        assert expected in plain(result.stderr), f"{label}: {result.stderr}"

    def accepted(label, *options, metric=None):
        result = fp(three, tmp_path / f"{label}.npy", *options, metric=metric)
        assert result.exit_code == 0, f"{label}: {result.output}"

    # The per-family options, each refused by a family that ignores it.
    refused("radius_on_atom_pair", "radius does not apply to fp_type='atom_pair'",
            "fp_type=atom_pair", "radius=3")
    accepted("radius_on_morgan", "fp_type=morgan", "radius=3")
    refused("min_distance_on_morgan", "min_distance does not apply to fp_type='morgan'",
            "fp_type=morgan", "min_distance=2")
    accepted("min_distance_on_atom_pair", "fp_type=atom_pair", "min_distance=2")
    refused("max_distance_on_morgan", "max_distance does not apply to fp_type='morgan'",
            "fp_type=morgan", "max_distance=4")
    accepted("max_distance_on_atom_pair", "fp_type=atom_pair", "max_distance=4")
    refused("torsion_atom_count_on_morgan",
            "torsion_atom_count does not apply to fp_type='morgan'",
            "fp_type=morgan", "torsion_atom_count=5")
    accepted("torsion_atom_count_on_torsions", "fp_type=topological_torsion",
             "torsion_atom_count=5")

    # The remedy names families that read the option.
    refused("remedy_names_the_owning_families",
            "it belongs to 'atom_pair', 'circular', 'tree' and 'path'. Use radius instead, "
            "or select one of those families.",
            "fp_type=morgan", "max_distance=4")
    refused("remedy_names_a_single_family",
            "Use min_distance/max_distance instead, or select that family.",
            "fp_type=atom_pair", "radius=3")

    # The default value is not an absent option.
    refused("explicit_default_still_refused", "max_distance does not apply to fp_type='morgan'",
            "fp_type=morgan", "max_distance=30")

    # An alias folds onto its family before the rule fires. topological_atom_pair
    # is no longer an alias, so it is refused by name.
    accepted("max_distance_on_atompair_alias", "fp_type=atompair", "max_distance=4")
    refused("removed_topological_alias", "Unknown fingerprint type: topological_atom_pair",
            "fp_type=topological_atom_pair", "max_distance=4")
    refused("radius_on_atompair_alias", "radius does not apply to fp_type='atompair'",
            "fp_type=atompair", "radius=3")

    # num_bits against a storage with no width to fold to.
    refused("numbits_on_sparse", "num_bits does not apply to storage='sparse'",
            "storage=sparse", "num_bits=1024")
    refused("numbits_on_sparse_count", "num_bits does not apply to storage='sparse_count'",
            "storage=sparse_count", "num_bits=1024", metric="manhattan")
    accepted("numbits_on_binary", "storage=binary", "num_bits=1024")
    accepted("numbits_on_count", "storage=count", "num_bits=1024", metric="manhattan")
    accepted("sparse_without_numbits", "storage=sparse")

    # An unrecognized value gets the library's message, not an advisory one.
    refused("unknown_family_outranks_the_radius_rule", "Unknown fingerprint type",
            "fp_type=morgna", "radius=3")
    refused("unknown_storage_outranks_the_numbits_rule", "Unknown fingerprint storage",
            "storage=sparse_binary", "num_bits=1024")
    refused("unknown_family_outranks_the_numbits_rule", "Unknown fingerprint type",
            "fp_type=bogus", "storage=sparse", "num_bits=2048")
    refused("unknown_metric_outranks_the_numbits_rule", "Unknown metric",
            "storage=sparse", "num_bits=2048", metric="bogus")
    refused("unknown_metric_outranks_the_family_rule", "Unknown metric",
            "fp_type=morgan", "max_distance=4", metric="bogus")

    # A width the family will not read is never judged by the family.
    refused("zero_numbits_on_sparse_names_numbits", "num_bits does not apply to storage='sparse'",
            "storage=sparse", "num_bits=0")

    # A refused run leaves no output behind.
    assert not (tmp_path / "max_distance_on_morgan.npy").exists()
    assert not (tmp_path / "max_distance_on_morgan.json").exists()

    # The OpenEye types.
    accepted("circular_reads_its_options", "fp_type=circular", "num_bits=1024",
             "min_distance=1", "max_distance=3", "atom_type=AtmNum|Arom", "bond_type=Order")
    accepted("tree_reads_max_distance", "fp_type=tree", "max_distance=2")
    accepted("path_reads_atom_type", "fp_type=path", "atom_type=DefaultPathAtom")
    refused("radius_on_circular",
            "radius does not apply to fp_type='circular'; it belongs to 'morgan'. Use "
            "min_distance/max_distance instead, or select that family.",
            "fp_type=circular", "radius=3")
    refused("torsion_atom_count_on_path", "torsion_atom_count does not apply to fp_type='path'",
            "fp_type=path", "torsion_atom_count=5")
    refused("atom_type_on_morgan",
            "atom_type does not apply to fp_type='morgan'; it belongs to 'circular', 'tree' "
            "and 'path'.",
            "fp_type=morgan", "atom_type=AtmNum")
    refused("bond_type_on_atom_pair", "bond_type does not apply to fp_type='atom_pair'",
            "fp_type=atom_pair", "bond_type=Order")
    for option in ("num_bits", "min_distance", "max_distance"):
        refused(f"maccs_refuses_{option}",
                f"{option} does not apply to fp_type='maccs': maccs is a fixed 166-key "
                "fingerprint",
                "fp_type=maccs", f"{option}=3")
    for option in ("atom_type=AtmNum", "bond_type=Order"):
        key = option.partition("=")[0]
        refused(f"maccs_refuses_{key}",
                f"{key} does not apply to fp_type='maccs': maccs is a fixed 166-key fingerprint",
                "fp_type=maccs", option)
    for family in ("circular", "tree", "path", "maccs"):
        refused(f"use_chirality_on_{family}",
                f"use_chirality does not apply to fp_type='{family}': OpenEye fingerprints "
                "take chirality from 'Chiral'",
                f"fp_type={family}", "use_chirality=true")
    accepted("use_chirality_on_atom_pair", "fp_type=atom_pair", "use_chirality=true")

    # Library refusals reach the command line.
    refused("lingo_is_refused", "is not a fixed-width bit vector", "fp_type=lingo")
    refused("openeye_storage_is_binary_only", "supports only storage='binary'",
            "fp_type=circular", "storage=count", metric="manhattan")
    refused("unparseable_atom_type", "atom_type 'AtomicNumber'",
            "fp_type=circular", "atom_type=AtomicNumber")
    refused("replaced_width", "num_bits=4096 instead of the requested 8",
            "fp_type=path", "num_bits=8")

    # What oepdist's fp --help told: the OpenEye types and their options.
    result = run("--describe", "fingerprint")
    assert result.exit_code == 0, result.output
    text = plain(result.output)
    for needle in ("circular", "tree", "path", "maccs", "atom_type", "bond_type",
                   "OpenEye's default"):
        assert needle in text, f"--describe fingerprint does not mention {needle!r}:\n{text}"


# --- Formats ---


@pytest.mark.parametrize("extension", [".npz", ".npy", ".bin", ".csv"])
def test_each_format_holds_the_values_of_pdist(three, tmp_path, extension):
    expected = distance.pdist(read_molecules(str(three)), "fingerprint")
    output = tmp_path / f"d{extension}"
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    labels = ["benzene", "phenol", "octane"]
    if extension == ".npz":
        loaded = distance.load(str(output))
        np.testing.assert_array_equal(loaded.condensed, expected.condensed)
        assert loaded.labels == labels
        assert loaded.params["numbits"] == 2048
        assert loaded.facts == expected.facts
    elif extension == ".npy":
        np.testing.assert_array_equal(np.load(output), expected.condensed)
    elif extension == ".bin":
        np.testing.assert_array_equal(np.fromfile(output, dtype="<f8"), expected.condensed)
    else:
        with open(output, newline="", encoding="utf-8") as handle:
            rows = list(csv.reader(handle))
        assert rows[0] == ["", *labels]
        assert [row[0] for row in rows[1:]] == labels
        square = np.array([[float(value) for value in row[1:]] for row in rows[1:]])
        np.testing.assert_allclose(square, expected.squareform(), rtol=1e-7, atol=0)
    if extension in (".npy", ".bin"):
        sidecar = json.loads((tmp_path / "d.json").read_text())
        assert sidecar["row_labels"] == labels
        assert sidecar["n_rows"] == sidecar["n_cols"] == 3
    else:
        assert not (tmp_path / "d.json").exists()


def test_an_uppercase_extension_picks_its_format(three, tmp_path):
    output = tmp_path / "D.NPZ"
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    assert listing(tmp_path) == ["D.NPZ", "mols.smi"]
    assert distance.load(str(output)).labels == ["benzene", "phenol", "octane"]


@pytest.mark.parametrize("extension", [".npy", ".bin"])
def test_the_sidecar_equals_the_one_oepdist_wrote(tmp_path, extension):
    output = tmp_path / f"sidecar{extension}"
    result = run(SIDECAR_INPUT, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    written = json.loads((tmp_path / "sidecar.json").read_text(encoding="utf-8"))
    assert written == json.loads(SIDECAR.read_text(encoding="utf-8"))


@pytest.mark.parametrize("second", [(), (SIDECAR_INPUT,)], ids=["pdist", "cdist"])
@pytest.mark.parametrize("extension", [".npy", ".bin"])
def test_the_sidecar_records_a_cutoff(three, tmp_path, extension, second):
    # The array alone cannot tell a pair the cutoff zeroed from two identical
    # molecules.
    def sidecar(name, *options):
        result = run(three, *second, "-o", tmp_path / f"{name}{extension}", "--distance",
                     "fingerprint", *options)
        assert result.exit_code == 0, result.output
        return json.loads((tmp_path / f"{name}.json").read_text(encoding="utf-8"))

    plain_run = sidecar("plain")
    assert "cutoff" not in plain_run
    assert sidecar("cut", "--cutoff", "0.5") == {**plain_run, "cutoff": 0.5}
    # These two keep every distance, and JSON has no infinity.
    assert sidecar("zero", "--cutoff", "0") == plain_run
    assert sidecar("infinite", "--cutoff", "inf") == plain_run


def test_a_title_with_a_comma_and_a_quote_reads_back_through_csv(tmp_path):
    output = tmp_path / "d.csv"
    result = run(SIDECAR_INPUT, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    with open(output, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    labels = ["benzene", "mol_1", 'octane, "n-octane"', "ethanol", "ethanol", "acetic\\acid"]
    assert rows[0] == ["", *labels]
    assert [row[0] for row in rows[1:]] == labels
    assert all(len(row) == 7 for row in rows)


def test_two_inputs_give_a_rectangular_matrix(three, tmp_path):
    second = tmp_path / "second.smi"
    second.write_text("CCO ethanol\nCCN\n")
    expected = distance.cdist(read_molecules(str(three)), read_molecules(str(second)),
                              "fingerprint")
    result = run(three, second, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    loaded = distance.load(str(tmp_path / "d.npz"))
    assert isinstance(loaded, distance.CrossMatrix)
    assert loaded.shape == (3, 2)
    assert loaded.labels_a == ["benzene", "phenol", "octane"]
    assert loaded.labels_b == ["ethanol", "mol_1"]
    np.testing.assert_array_equal(loaded.matrix, expected.matrix)

    result = run(three, second, "-o", tmp_path / "d.npy", "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    np.testing.assert_array_equal(np.load(tmp_path / "d.npy"), expected.matrix)
    sidecar = json.loads((tmp_path / "d.json").read_text())
    assert (sidecar["mode"], sidecar["n_rows"], sidecar["n_cols"]) == ("cdist", 3, 2)
    assert sidecar["col_labels"] == ["ethanol", "mol_1"]

    result = run(three, second, "-o", tmp_path / "d.csv", "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    with open(tmp_path / "d.csv", newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    assert rows[0] == ["", "ethanol", "mol_1"]
    assert [len(row) for row in rows] == [3, 3, 3, 3]


def test_untitled_and_repeated_titles_keep_a_row_each(tmp_path):
    path = tmp_path / "titles.smi"
    path.write_text("c1ccccc1 A\nCCO\nCCN A\n")
    assert labels_of(read_molecules(str(path))) == ["A", "mol_1", "A"]
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    loaded = distance.load(str(tmp_path / "d.npz"))
    assert loaded.labels == ["A", "mol_1", "A"]
    assert loaded.num_samples == 3


# --- Input problems ---


def _sdf_with_a_damaged_second_record(path):
    stream = oechem.oemolostream(str(path))
    for smiles, title in (("c1ccccc1", "benzene"), ("CCN", "ethylamine"), ("CCO", "ethanol")):
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mol.SetTitle(title)
        oechem.OEWriteMolecule(stream, mol)
    stream.close()
    lines = path.read_text().splitlines(keepends=True)
    counts = [index for index, line in enumerate(lines) if line.rstrip().endswith("V2000")]
    # The counts line claims more atoms than the record holds.
    lines[counts[1]] = "  9  2  0     0  0  0  0  0  0999 V2000\n"
    path.write_text("".join(lines))


@pytest.mark.parametrize("quiet", [False, True])
@pytest.mark.parametrize("kind", ["sdf", "smi"])
def test_an_unreadable_record_is_skipped_and_named(tmp_path, capfd, kind, quiet):
    if kind == "sdf":
        path = tmp_path / "three.sdf"
        _sdf_with_a_damaged_second_record(path)
        bad, kept = "ethylamine", ["benzene", "ethanol"]
    else:
        path = tmp_path / "three.smi"
        path.write_text("c1ccccc1 benzene\nC1CC(C unclosed\nCCO ethanol\n")
        bad, kept = "unclosed", ["benzene", "ethanol"]
    args = [path, "-o", tmp_path / "d.npz", "--distance", "fingerprint"]
    result = run(*args, *(["--quiet"] if quiet else []))
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == kept
    # OEChem writes its warning to file descriptor 2, past click's capture.
    warning = capfd.readouterr().err + result.stderr
    assert any(f'"{bad}"' in line for line in warning.splitlines()), warning


def _sdf_text(*titled):
    """Return the text of an SDF file with one record per ``(SMILES, title)``."""
    stream = oechem.oemolostream()
    stream.SetFormat(oechem.OEFormat_SDF)
    stream.openstring()
    for smiles, title in titled:
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mol.SetTitle(title)
        oechem.OEWriteMolecule(stream, mol)
    return stream.GetString().decode("utf-8")


def _damage(text, record, counts="garbage"):
    """Replace the counts line of the given record, counted from 0."""
    lines = text.splitlines(keepends=True)
    places = [index for index, line in enumerate(lines) if line.rstrip().endswith("V2000")]
    lines[places[record]] = counts + "\n"
    return "".join(lines)


def _write_sdf(path, text):
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(text.encode("utf-8")))
    else:
        path.write_text(text, encoding="utf-8")


THREE_RECORDS = (("c1ccccc1", "benzene"), ("CCN", "ethylamine"), ("CCO", "ethanol"))
NO_ATOMS = "  0  0  0     0  0  0  0  0  0999 V2000"
LETTERS = "  x  y  0     0  0  0  0  0  0999 V2000"
# OEChem warns about this one and names the title; the others it drops silently.
TOO_MANY = "  9  2  0     0  0  0  0  0  0999 V2000"


# What is said of a skipped record of a binary file.
LEFT_OUT = "was not read and is left out: it is damaged or has no atoms"


def _unread_lines(result):
    return [line for line in result.stderr.splitlines() if "not read" in line]


@pytest.mark.parametrize("quiet", [False, True])
@pytest.mark.parametrize("extension", [".sdf", ".sdf.gz"])
@pytest.mark.parametrize("counts", ["garbage", LETTERS, NO_ATOMS, TOO_MANY])
def test_an_sdf_record_that_is_not_read_is_reported_once(tmp_path, capfd, extension, counts,
                                                         quiet):
    path = tmp_path / f"three{extension}"
    _write_sdf(path, _damage(_sdf_text(*THREE_RECORDS), 1, counts))
    args = [path, "-o", tmp_path / "d.npz", "--distance", "fingerprint"]
    result = run(*args, *(["--quiet"] if quiet else []))
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == ["benzene", "ethanol"]
    assert _unread_lines(result) == [
        f"mol_distance: {path}: record 1, counting from 0 (ethylamine), was not read and is "
        "left out"]
    # Looking for the record does not repeat OEChem's own warning.
    warnings = capfd.readouterr().err
    assert warnings.count("Error reading molecule") == (1 if counts == TOO_MANY else 0)


def test_unread_records_with_repeated_titles_are_told_apart(tmp_path):
    path = tmp_path / "poses.sdf"
    text = _sdf_text(("CCO", "pose"), ("CCO", "pose"), ("CCO", ""), ("CCO", "pose"), ("CCO", ""))
    path.write_text(_damage(_damage(text, 4), 1))
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == ["pose", "mol_1", "pose"]
    assert _unread_lines(result) == [
        f"mol_distance: {path}: record 1, counting from 0 (pose), was not read and is left out",
        f"mol_distance: {path}: record 4, counting from 0 (untitled), was not read and is "
        "left out"]


@pytest.mark.parametrize(("titles", "expected"), [
    (("A", "B", "C"), "record 2, counting from 0 (B), was not read and is left out"),
    (("A", "A", "A"), "1 of its 3 records was not read and is left out; which could not be "
                      "established"),
])
def test_a_sound_record_lost_after_an_empty_one_is_named_or_counted(tmp_path, titles, expected):
    # OEChem takes the "$$$$" of an empty record as a title and skips to the
    # next "$$$$", past the sound record in between.
    first, second, third = (_sdf_text(("CCO", title)) for title in titles)
    path = tmp_path / "empty_record.sdf"
    path.write_text(first + "$$$$\n" + second + third)
    lines = []
    molecules = read_molecules(str(path), lines.append)
    assert [mol.GetTitle() for mol in molecules] == [titles[0], titles[2]]
    assert lines == [f"{path}: {expected}"]


def test_a_file_whose_every_record_is_damaged_names_them_and_exits_2(tmp_path):
    path = tmp_path / "bad.sdf"
    path.write_text(_damage(_sdf_text(("CCO", "ethanol")), 0))
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2
    assert "record 0, counting from 0 (ethanol), was not read" in result.stderr
    assert "holds no molecule" in result.stderr


def test_a_gzip_file_that_ends_early_is_reported(tmp_path):
    path = tmp_path / "short.sdf.gz"
    data = gzip.compress(_sdf_text(*(THREE_RECORDS * 100)).encode("utf-8"))
    path.write_bytes(data[: len(data) // 2])
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    assert f"{path}: its records could not be counted, so some may be missing" in result.stderr


@pytest.mark.parametrize("extension", [".sdf", ".sdf.gz"])
@pytest.mark.parametrize("kind", ["clean", "repeated titles", "no last delimiter",
                                  "blank lines after", "line endings"])
def test_a_valid_sdf_reports_no_unread_record(tmp_path, capfd, extension, kind):
    text = _sdf_text(*THREE_RECORDS)
    if kind == "repeated titles":
        text = _sdf_text(("CCO", "same"), ("CCN", "same"), ("CCC", ""))
    elif kind == "no last delimiter":
        text = text.removesuffix("$$$$\n")
    elif kind == "blank lines after":
        text += "\n  \n"
    elif kind == "line endings":
        text = text.replace("\n", "\r\n")
    path = tmp_path / f"valid{extension}"
    if extension == ".sdf":
        path.write_bytes(text.encode("utf-8"))
    else:
        _write_sdf(path, text)
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint", "--quiet")
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).num_samples == 3
    assert result.stderr == ""
    assert capfd.readouterr().err == ""


def test_a_multi_conformer_sdf_reports_no_unread_record(tmp_path):
    # Consecutive records of one molecule: each is an item of its own.
    path = DATA_DIR / "conformers.sdf"
    lines = []
    molecules = read_molecules(str(path), lines.append)
    assert lines == []
    assert len(molecules) == path.read_text().count("$$$$")
    assert {mol.NumConfs() for mol in molecules} == {1}


def test_a_stale_index_file_does_not_make_up_unread_records(tmp_path):
    # OEMolDatabase trusts an index beside the file, even one of older contents.
    path = tmp_path / "mols.sdf"
    path.write_text(_sdf_text(*THREE_RECORDS))
    assert oechem.OECreateMolDatabaseIdx(str(path))
    path.write_text(_sdf_text(*THREE_RECORDS[:2]))
    lines = []
    assert len(read_molecules(str(path), lines.append)) == 2
    assert lines == []


def _write_binary(path, *mols):
    """Write a binary molecule file, gzipped if its name says so."""
    stream = oechem.oemolostream()
    assert stream.open(str(path))
    for mol in mols:
        oechem.OEWriteConstMolecule(stream, mol)
    stream.close()
    return path


def _conformer_mols(count=4, confs=3):
    """Molecules with several conformers each; their coordinates are made up."""
    mols = []
    for number in range(count):
        mol = oechem.OEMol()
        assert oechem.OESmilesToMol(mol, "C" * (number + 6))
        mol.SetTitle(f"mol {number}")
        coords = np.arange(3.0 * mol.GetMaxAtomIdx()) ** 1.5
        mol.SetDimension(3)
        for conformer in range(confs):
            mol.NewConf(oechem.OEFloatArray(list(coords + conformer)))
        mol.DeleteConf(next(iter(mol.GetConfs())))
        assert mol.NumConfs() == confs
        mols.append(mol)
    return mols


def _cut_in_the_third_record(path, mols):
    """Cut a binary file, or the contents of a gzipped one, in its third record."""
    packed = path.suffix == ".gz"
    whole = path.with_name("whole" + path.name.removesuffix(".gz")[path.name.index("."):])
    content = _write_binary(whole, *mols).read_bytes()
    first = len(_write_binary(whole, *mols[:2]).read_bytes())
    whole.unlink()
    content = content[:(first + len(content)) // 2 - (len(content) - first) // 4]
    path.write_bytes(gzip.compress(content) if packed else content)


@pytest.mark.parametrize("quiet", [False, True])
@pytest.mark.parametrize("extension", [".oeb", ".oeb.gz", ".oez", ".OEB"])
def test_a_binary_file_cut_within_a_record_is_refused(tmp_path, extension, quiet):
    path = tmp_path / f"cut{extension}"
    _cut_in_the_third_record(path, _conformer_mols())
    result = run(path, "-o", tmp_path / "d.npy", "--distance", "fingerprint",
                 *(["--quiet"] if quiet else []))
    assert result.exit_code == 2, result.output
    assert ("its last record, record 2, counting from 0 (untitled), is damaged or has no atoms, so "
            "the file may be cut short") in result.stderr
    assert f"mol_distance: {path}: " in result.stderr
    assert listing(tmp_path) == [path.name]


def test_a_damaged_second_input_is_refused(three, tmp_path):
    path = tmp_path / "cut.oeb"
    _cut_in_the_third_record(path, _conformer_mols())
    result = run(three, path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2, result.output
    assert f"{path}: its last record, record 2" in result.stderr
    assert not (tmp_path / "d.npz").exists()


def _overwrite_in_the_fourth_record(path, offset):
    """Write eight molecules and overwrite 64 bytes, ``offset`` after the title of the fourth."""
    content = _write_binary(path, *_conformer_mols(8)).read_bytes()
    start = content.index(b"mol 3") + offset
    path.write_bytes(content[:start] + b"\xff" * 64 + content[start + 64:])


def test_a_binary_file_whose_reading_stops_at_a_damaged_record_is_refused(tmp_path):
    path = tmp_path / "hit.oeb"
    _overwrite_in_the_fourth_record(path, 40)
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2, result.output
    assert (f"{path} is damaged: 3 molecules were read of its 8 records, because reading stopped "
            "at a damaged record") in result.stderr
    assert not (tmp_path / "d.npz").exists()


@pytest.mark.parametrize("quiet", [False, True])
def test_a_damaged_binary_record_that_reading_passes_over_is_reported(tmp_path, capfd, quiet):
    path = tmp_path / "hit.oeb"
    _overwrite_in_the_fourth_record(path, 0)
    list(io.read(str(path)))
    one_read = capfd.readouterr().err
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint",
                 *(["--quiet"] if quiet else []))
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == [
        f"mol {number}" for number in (0, 1, 2, 4, 5, 6, 7)]
    assert _unread_lines(result) == [
        f"mol_distance: {path}: record 3, counting from 0 (untitled), {LEFT_OUT}"]
    # Looking for the record does not repeat OEChem's own warnings.
    assert capfd.readouterr().err == one_read


@pytest.mark.parametrize("extension", [".oeb.gz", ".oez.gz"])
def test_a_binary_gzip_file_that_ends_early_is_refused(tmp_path, extension):
    path = _write_binary(tmp_path / f"short{extension}", *_conformer_mols(40))
    data = path.read_bytes()
    path.write_bytes(data[:-6])
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2, result.output
    assert f"{path}: its records could not be counted, so some may be missing" in result.stderr
    assert not (tmp_path / "d.npz").exists()


@pytest.mark.parametrize("extension", [".oeb", ".oeb.gz", ".oez", ".oez.gz"])
def test_a_sound_multi_conformer_file_is_read_whole(tmp_path, capfd, extension):
    mols = _conformer_mols()
    path = _write_binary(tmp_path / f"sound{extension}", *mols)
    assert [mol.NumConfs() for mol in read_molecules(str(path))] == [3] * 4
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint", "--quiet")
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == [mol.GetTitle() for mol in mols]
    assert (result.stderr, capfd.readouterr().err) == ("", "")


def _without_atoms(kind, mol_type):
    """A molecule without atoms: bare, titled, with SD data, or with its atoms deleted."""
    mol = mol_type()
    if kind == "atoms deleted":
        assert oechem.OESmilesToMol(mol, "CCO")
        mol.SetDimension(3)
        for atom in list(mol.GetAtoms()):
            mol.DeleteAtom(atom)
    if kind != "bare":
        mol.SetTitle("CMPD-2")
    if kind == "data":
        oechem.OESetSDData(mol, "IC50", "5")
    assert mol.NumAtoms() == 0
    return mol


@pytest.mark.parametrize("places", [(0,), (1,), (1, 2)], ids=["first", "middle", "two in a row"])
@pytest.mark.parametrize("kind", ["bare", "titled", "data", "atoms deleted"])
@pytest.mark.parametrize("mol_type", [oechem.OEGraphMol, oechem.OEMol])
@pytest.mark.parametrize("extension", [".oeb", ".oeb.gz", ".oez"])
def test_molecules_without_atoms_are_left_out_of_a_binary_file_and_reported(
        tmp_path, extension, mol_type, kind, places):
    # All are of one type, because OEChem reads a file that mixes the two without end.
    mols = [mol_type(mol) for mol in _conformer_mols(3)]
    for place in places:
        mols.insert(place, _without_atoms(kind, mol_type))
    path = _write_binary(tmp_path / f"empties{extension}", *mols)
    lines = []
    molecules = read_molecules(str(path), lines.append)
    assert [mol.GetTitle() for mol in molecules] == ["mol 0", "mol 1", "mol 2"]
    title = "untitled" if kind == "bare" else "CMPD-2"
    assert lines == [
        f"{path}: record {place}, counting from 0 ({title}), {LEFT_OUT}" for place in places]


@pytest.mark.parametrize("extension", [".oeb", ".oez"])
@pytest.mark.parametrize("kind", ["bare", "titled"])
def test_a_last_molecule_with_no_more_than_a_title_is_left_out_and_reported(tmp_path, extension,
                                                                           kind):
    # Its bytes are those OEChem writes for it, so it is no damaged record.
    path = _write_binary(tmp_path / f"last{extension}", *_conformer_mols(2),
                         _without_atoms(kind, oechem.OEMol))
    lines = []
    assert len(read_molecules(str(path), lines.append)) == 2
    title = "untitled" if kind == "bare" else "CMPD-2"
    assert lines == [f"{path}: record 2, counting from 0 ({title}), {LEFT_OUT}"]


@pytest.mark.parametrize("extension", [".oeb", ".oez"])
@pytest.mark.parametrize("kind", ["data", "atoms deleted"])
def test_a_last_molecule_without_atoms_that_may_be_a_cut_record_is_refused(tmp_path, extension,
                                                                          kind):
    path = _write_binary(tmp_path / f"last{extension}", *_conformer_mols(2),
                         _without_atoms(kind, oechem.OEMol))
    with pytest.raises(ValueError, match=re.escape(
            f"{path}: its last record, record 2, counting from 0 (CMPD-2), is damaged or has no "
            "atoms, so the file may be cut short")):
        read_molecules(str(path))


def test_a_binary_file_of_molecules_without_atoms_names_them_and_exits_2(tmp_path):
    path = _write_binary(tmp_path / "empty.oeb", _without_atoms("titled", oechem.OEMol))
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2
    assert f"record 0, counting from 0 (CMPD-2), {LEFT_OUT}" in result.stderr
    assert "holds no molecule" in result.stderr


@pytest.mark.parametrize("quiet", [False, True])
def test_excluded_molecules_are_reported(tmp_path, quiet):
    path = tmp_path / "ions.smi"
    path.write_text("CCO a\nCCN b\n[Na+] na\n[U]\nCCCC\nO=C(O)C d\n")
    args = [path, "-o", tmp_path / "d.npz", "--distance", "descriptor"]
    result = run(*args, *(["--quiet"] if quiet else []))
    assert result.exit_code == 0, result.output
    # An untitled molecule keeps the label of its place in the file, so the
    # excluded mol_3 cannot be taken for a row of the matrix.
    assert distance.load(str(tmp_path / "d.npz")).labels == ["a", "b", "mol_4", "d"]
    excluded = [line for line in result.stderr.splitlines() if "is excluded" in line]
    assert excluded == [
        f"mol_distance: {path}: molecule {index}, counting from 0 ({label}), is excluded from "
        "the matrix: missing-descriptor"
        for index, label in ((2, "na"), (3, "mol_3"))]


@pytest.mark.parametrize("quiet", [False, True])
def test_excluded_molecules_of_two_inputs_are_reported_with_their_file(tmp_path, quiet):
    first = tmp_path / "first.smi"
    first.write_text("CCO a\n[Na+] na\nCCN b\n")
    second = tmp_path / "second.smi"
    second.write_text("[U] u\nCCCC c\nO=C(O)C d\n")
    args = [first, second, "-o", tmp_path / "d.npz", "--distance", "descriptor"]
    result = run(*args, *(["--quiet"] if quiet else []))
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).shape == (2, 2)
    excluded = [line for line in result.stderr.splitlines() if "is excluded" in line]
    assert excluded == [
        f"mol_distance: {first}: molecule 1, counting from 0 (na), is excluded from the matrix: "
        "missing-descriptor",
        f"mol_distance: {second}: molecule 0, counting from 0 (u), is excluded from the matrix: "
        "missing-descriptor"]


@pytest.mark.parametrize("extension", [".npz", ".npy", ".bin", ".csv"])
def test_a_title_that_is_not_utf8_is_escaped(tmp_path, extension):
    path = tmp_path / "latin1.smi"
    path.write_bytes(b"c1ccccc1 benzene\nCCO \xb5-ethanol\nCCN \xc2\xb5-amine\n")
    output = tmp_path / f"d{extension}"
    result = run(path, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    if extension == ".npz":
        labels = distance.load(str(output)).labels
    elif extension == ".csv":
        with open(output, newline="", encoding="utf-8") as handle:
            labels = next(csv.reader(handle))[1:]
    else:
        labels = json.loads((tmp_path / "d.json").read_text(encoding="utf-8"))["row_labels"]
    # The escape health's reports write for the same title; valid UTF-8 stays.
    assert labels == ["benzene", "\\udcb5-ethanol", "\u00b5-amine"]


def test_an_empty_file_exits_2(tmp_path):
    path = tmp_path / "empty.smi"
    path.write_text("")
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2
    assert "holds no molecule" in plain(result.stderr)
    assert listing(tmp_path) == ["empty.smi"]


@pytest.mark.parametrize("alias", ["same", "relative", "sidecar"])
def test_an_output_that_names_an_input_exits_2(tmp_path, monkeypatch, alias):
    monkeypatch.chdir(tmp_path)
    if alias == "sidecar":
        # A molecule file that the .npy output's sidecar would replace.
        source = tmp_path / "d.json"
        output = "d.npy"
    else:
        source = tmp_path / "d.csv"
        output = str(source) if alias == "same" else "./d.csv"
    source.write_text(THREE)
    before = source.read_bytes()
    result = run(source, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 2
    assert "is the input file" in plain(result.stderr)
    assert source.read_bytes() == before
    assert listing(tmp_path) == [source.name]


@pytest.mark.skipif(os.name != "posix" or os.geteuid() == 0,
                    reason="needs POSIX permissions that bind the user")
def test_an_unwritable_directory_exits_2_before_computing(three, tmp_path, monkeypatch):
    calls = []
    real_pdist = distance.pdist
    monkeypatch.setattr(distance, "pdist", lambda *a, **k: calls.append(1) or real_pdist(*a, **k))
    locked = tmp_path / "locked"
    locked.mkdir()
    locked.chmod(stat.S_IRUSR | stat.S_IXUSR)
    try:
        result = run(three, "-o", locked / "d.npz", "--distance", "fingerprint")
    finally:
        locked.chmod(stat.S_IRWXU)
    assert result.exit_code == 2
    assert "not writable" in plain(result.stderr)
    assert calls == []
    assert listing(locked) == []


@pytest.mark.parametrize("extension", [".txt", ""])
def test_an_unknown_extension_exits_2(three, tmp_path, extension):
    result = run(three, "-o", tmp_path / f"d{extension}", "--distance", "fingerprint")
    assert result.exit_code == 2
    assert ".npz, .npy, .bin or .csv" in plain(result.stderr)


def test_a_missing_directory_exits_2(three, tmp_path):
    result = run(three, "-o", tmp_path / "missing" / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 2
    assert "does not exist" in plain(result.stderr)


# Links as {name: what it names}. Names in neither place are regular files.
_ONE_FILE_LINKS = {
    "array_to_sidecar": {"{array}": "d.json"},
    "sidecar_to_array": {"d.json": "{array}"},
    "both_to_a_third": {"{array}": "kept", "d.json": "kept"},
}


@pytest.mark.parametrize("dangling", [False, True], ids=["existing", "dangling"])
@pytest.mark.parametrize("links_to", _ONE_FILE_LINKS)
@pytest.mark.parametrize("extension", [".npy", ".bin"])
def test_an_output_that_is_its_own_sidecar_exits_2(three, tmp_path, monkeypatch, extension,
                                                    links_to, dangling):
    array = _link_into_one_file(tmp_path, extension, links_to, dangling)
    _expect_one_file(three, tmp_path, monkeypatch, array)


@pytest.mark.parametrize("given", [False, True], ids=["path", "destinations"])
@pytest.mark.parametrize("dangling", [False, True], ids=["existing", "dangling"])
@pytest.mark.parametrize("links_to", _ONE_FILE_LINKS)
@pytest.mark.parametrize("extension", [".npy", ".bin"])
def test_write_refuses_an_output_that_is_its_own_sidecar(tmp_path, extension, links_to, dangling,
                                                         given):
    matrix = distance.pdist(read_molecules(str(SIDECAR_INPUT)), "fingerprint")
    output = tmp_path / _link_into_one_file(tmp_path, extension, links_to, dangling)
    sidecar = tmp_path / "d.json"
    destinations = [os.path.realpath(output), os.path.realpath(sidecar)] if given else None
    before = _contents(tmp_path)
    with pytest.raises(ValueError) as refusal:
        write(matrix, str(output), destinations=destinations)
    assert str(refusal.value) == f"{output} and its sidecar {sidecar} are the same file"
    assert _contents(tmp_path) == before


def _link_into_one_file(directory, extension, links_to, dangling):
    """Make the links of ``_ONE_FILE_LINKS[links_to]`` and return the output's name."""
    array = f"d{extension}"
    links = {name.format(array=array): target.format(array=array)
             for name, target in _ONE_FILE_LINKS[links_to].items()}
    for name, target in links.items():
        (directory / name).symlink_to(target)
    if not dangling:
        (directory / next(iter(links.values()))).write_bytes(b"previous")
    return array


def _contents(directory):
    """Return each name in ``directory`` with its bytes, what a link names, or "a FIFO"."""
    # A FIFO is told by its type alone: opening one waits for a writer.
    return {name: (os.readlink(path) if path.is_symlink()
                   else "a FIFO" if path.is_fifo() else path.read_bytes())
            for name in listing(directory) for path in [directory / name]}


def _expect_one_file(three, tmp_path, monkeypatch, array):
    calls = []
    monkeypatch.setattr(_distance, "_pdist", lambda *a, **k: calls.append(1))
    before = _contents(tmp_path)
    result = run(three, "-o", tmp_path / array, "--distance", "fingerprint")
    assert result.exit_code == 2, result.output
    assert "are the same file" in plain(result.stderr)
    assert calls == []
    assert _contents(tmp_path) == before
    with pytest.raises(ValueError) as refusal:
        check_output(str(tmp_path / array), [str(three)])
    assert str(refusal.value) == (
        f"{tmp_path / array} and its sidecar {tmp_path / 'd.json'} are the same file")


def _ignores_case(directory):
    probe = directory / "probe"
    probe.write_bytes(b"")
    found = (directory / "PROBE").exists()
    probe.unlink()
    return found


@pytest.mark.parametrize("dangling", [False, True], ids=["existing", "dangling"])
@pytest.mark.parametrize("linked", ["array", "sidecar"])
@pytest.mark.parametrize("extension", [".npy", ".bin"])
def test_a_link_in_another_case_to_the_other_output_exits_2(three, tmp_path, monkeypatch,
                                                             extension, linked, dangling):
    array = f"d{extension}"
    name, other = (array, "d.json") if linked == "array" else ("d.json", array)
    if not dangling:
        # Where case counts, the link names a second file and nothing is lost.
        if not _ignores_case(tmp_path):
            pytest.skip("needs a file system that ignores case")
        (tmp_path / other).write_bytes(b"previous")
    (tmp_path / name).symlink_to(other.upper())
    _expect_one_file(three, tmp_path, monkeypatch, array)


@pytest.mark.parametrize("extension", [".npy", ".bin"])
def test_an_output_hard_linked_to_its_sidecar_is_written(three, tmp_path, extension):
    output = tmp_path / f"d{extension}"
    output.write_bytes(b"previous")
    (tmp_path / "d.json").hardlink_to(output)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    assert not output.samefile(tmp_path / "d.json")
    assert json.loads((tmp_path / "d.json").read_text())["n_rows"] == 3
    assert output.read_bytes() not in (b"", b"previous")


# --- Failures keep an existing output ---


def _existing_outputs(tmp_path, extension):
    output = tmp_path / f"d{extension}"
    output.write_bytes(b"previous matrix")
    files = {output: b"previous matrix"}
    if extension in (".npy", ".bin"):
        sidecar = tmp_path / "d.json"
        sidecar.write_bytes(b"previous sidecar")
        files[sidecar] = b"previous sidecar"
    return output, files


@pytest.mark.parametrize("extension", [".npz", ".npy", ".bin", ".csv"])
def test_a_failure_while_computing_keeps_the_output(three, tmp_path, monkeypatch, extension):
    output, files = _existing_outputs(tmp_path, extension)
    before = listing(tmp_path)

    def fail(*args, **kwargs):
        raise RuntimeError("injected failure")

    monkeypatch.setattr(_distance, "_pdist", fail)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert "injected failure" in plain(result.stderr)
    assert {path: path.read_bytes() for path in files} == files
    assert listing(tmp_path) == before


@pytest.mark.parametrize("error", [distance.ComparisonError, ValueError, TypeError])
@pytest.mark.parametrize("function", ["_pdist", "_cdist_into_address"])
def test_a_failure_while_scoring_exits_1_whatever_its_type(three, tmp_path, monkeypatch, function,
                                                          error):
    def fail(*args, **kwargs):
        raise error("injected failure")

    monkeypatch.setattr(_distance, function, fail)
    inputs = [three] if function == "_pdist" else [three, three]
    result = run(*inputs, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert "computing the matrix failed: injected failure" in plain(result.stderr)
    assert listing(tmp_path) == ["mols.smi"]


def test_a_comparison_that_refuses_the_molecules_exits_2(tmp_path):
    # Raised as a ComparisonError too, but while the comparison is built.
    path = tmp_path / "two.sdf"
    stream = oechem.oemolistream(str(DATA_DIR / "conformers.sdf"))
    records = [oechem.OEMol(mol) for mol in stream.GetOEMols()]
    stream.close()
    other = next(mol for mol in records if mol.NumAtoms() != records[0].NumAtoms())
    out = oechem.oemolostream(str(path))
    oechem.OEWriteMolecule(out, records[0])
    oechem.OEWriteMolecule(out, other)
    out.close()
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "rmsd")
    assert result.exit_code == 2, result.output
    assert "share one topology" in plain(result.stderr)


@pytest.mark.parametrize(("extension", "failing_call"),
                         [(".npz", 1), (".npy", 1), (".npy", 2), (".bin", 2), (".csv", 1)])
def test_a_failure_while_writing_keeps_the_output(three, tmp_path, monkeypatch, extension,
                                                  failing_call):
    output, files = _existing_outputs(tmp_path, extension)
    before = listing(tmp_path)
    real_fsync = os.fsync
    calls = []

    # Fails once a temporary file is written in full, the last step before the
    # rename; the second call is the sidecar's, after the array's succeeded.
    def fsync(descriptor):
        calls.append(descriptor)
        if len(calls) == failing_call:
            raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC))
        real_fsync(descriptor)

    monkeypatch.setattr(os, "fsync", fsync)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert os.strerror(errno.ENOSPC) in plain(result.stderr)
    assert {path: path.read_bytes() for path in files} == files
    assert listing(tmp_path) == before


def test_an_existing_output_is_replaced_and_keeps_its_mode(three, tmp_path):
    output = tmp_path / "d.npy"
    output.write_bytes(b"previous matrix")
    output.chmod(0o640)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    assert np.load(output).shape == (3,)
    assert stat.S_IMODE(output.stat().st_mode) == MODE
    assert listing(tmp_path) == ["d.json", "d.npy", "mols.smi"]


# --- Every file of an output is replaced, or none is ---

PAIRS = {
    "both": ("d.json", "d"),
    "neither": (),
    "array only": ("d",),
    "sidecar only": ("d.json",),
}


@pytest.fixture(params=[None, errno.EPERM, errno.ENOTSUP],
                ids=["hard links", "EPERM", "ENOTSUP"])
def links(request, monkeypatch):
    """Run with hard links, and as on a file system that refuses them."""
    if request.param is not None:
        def refuse(*args, **kwargs):
            raise OSError(request.param, os.strerror(request.param))

        monkeypatch.setattr(os, "link", refuse)
    return request.param


def _outputs_in(directory, extension, pair):
    """Create the named files of an output and return its path and their bytes."""
    output = directory / f"d{extension}"
    files = {}
    for name in PAIRS[pair]:
        path = output if name == "d" else directory / name
        path.write_bytes(f"previous {path.name}".encode())
        files[path] = path.read_bytes()
    return output, files


def _fail_replace(monkeypatch, errors, *, done=False):
    """Raise ``errors[n]`` in the nth os.replace, after renaming with ``done``."""
    real_replace = os.replace
    calls = []

    def replace(source, destination):
        calls.append((source, destination))
        error = errors.get(len(calls))
        if error is None or done:
            real_replace(source, destination)
        if error is not None:
            raise error

    monkeypatch.setattr(os, "replace", replace)
    return calls


@pytest.mark.parametrize("extension", [".npy", ".bin"])
@pytest.mark.parametrize("pair", PAIRS)
@pytest.mark.parametrize("done", [False, True], ids=["before", "after"])
@pytest.mark.parametrize("error", [OSError(errno.EIO, os.strerror(errno.EIO)),
                                   KeyboardInterrupt()], ids=["error", "interrupt"])
@pytest.mark.parametrize("call", [1, 2])
def test_a_failed_replacement_puts_both_files_back(three, tmp_path, monkeypatch, links, extension,
                                                   pair, done, error, call):
    output, files = _outputs_in(tmp_path, extension, pair)
    before = listing(tmp_path)
    calls = _fail_replace(monkeypatch, {call: error}, done=done)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert len(calls) >= call
    assert result.exit_code == 1, result.output
    assert {path: path.read_bytes() for path in files} == files
    assert listing(tmp_path) == before


@pytest.mark.parametrize("extension", [".npz", ".csv"])
@pytest.mark.parametrize("existing", [True, False], ids=["existing", "new"])
@pytest.mark.parametrize("done", [False, True], ids=["before", "after"])
@pytest.mark.parametrize("error", [OSError(errno.EIO, os.strerror(errno.EIO)),
                                   KeyboardInterrupt()], ids=["error", "interrupt"])
def test_a_failed_replacement_puts_a_single_file_back(three, tmp_path, monkeypatch, links,
                                                      extension, existing, done, error):
    output, files = _outputs_in(tmp_path, extension, "array only" if existing else "neither")
    for path in files:
        path.chmod(0o640)
    before = _contents(tmp_path)
    calls = _fail_replace(monkeypatch, {1: error}, done=done)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert calls
    assert result.exit_code == 1, result.output
    assert _contents(tmp_path) == before
    assert all(stat.S_IMODE(path.stat().st_mode) == MODE for path in files)


@pytest.mark.parametrize("failing", [{}, {2: OSError(errno.EIO, "injected")}],
                         ids=["success", "failure"])
def test_an_existing_file_is_never_missing(three, tmp_path, monkeypatch, links, failing):
    output, files = _outputs_in(tmp_path, ".npy", "both")
    missing = []
    _fail_replace(monkeypatch, failing)

    def watch(function):
        def watched(*args, **kwargs):
            try:
                return function(*args, **kwargs)
            finally:
                missing.extend(path for path in files if not path.exists())
        return watched

    for name in ("replace", "remove", "link", "open", "fsync"):
        monkeypatch.setattr(os, name, watch(getattr(os, name)))
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == (1 if failing else 0), result.output
    assert missing == []
    assert listing(tmp_path) == ["d.json", "d.npy", "mols.smi"]


def test_a_backup_that_cannot_be_copied_leaves_both_files(three, tmp_path, monkeypatch):
    output, files = _outputs_in(tmp_path, ".npy", "both")
    before = listing(tmp_path)
    real_fsync = os.fsync
    calls = []

    def refuse(*args, **kwargs):
        raise OSError(errno.EPERM, os.strerror(errno.EPERM))

    # The two new files, then the array's copy, then the sidecar's.
    def fsync(descriptor):
        calls.append(descriptor)
        if len(calls) == 4:
            raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC))
        real_fsync(descriptor)

    monkeypatch.setattr(os, "link", refuse)
    monkeypatch.setattr(os, "fsync", fsync)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert os.strerror(errno.ENOSPC) in plain(result.stderr)
    assert {path: path.read_bytes() for path in files} == files
    assert listing(tmp_path) == before


@pytest.mark.parametrize("extension", [".npz", ".npy", ".bin", ".csv"])
def test_an_interrupt_after_a_backup_is_made_leaves_the_old_files(three, tmp_path, monkeypatch,
                                                                  extension):
    output, _files = _existing_outputs(tmp_path, extension)
    before = _contents(tmp_path)
    real_link = os.link
    calls = []

    def interrupted(*args, **kwargs):
        real_link(*args, **kwargs)
        calls.append(args)
        raise KeyboardInterrupt

    monkeypatch.setattr(os, "link", interrupted)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert len(calls) == 1
    assert result.exit_code == 1, result.output
    assert _contents(tmp_path) == before


@pytest.mark.parametrize("done", [False, True], ids=["before", "after"])
@pytest.mark.parametrize("extension", [".npz", ".npy", ".bin", ".csv"])
def test_an_interrupt_while_backups_are_removed_keeps_the_new_files(three, tmp_path, monkeypatch,
                                                                    links, extension, done):
    # Every destination is new by then, and a backup may be gone already.
    output, files = _existing_outputs(tmp_path, extension)
    reference = tmp_path / "reference"
    reference.mkdir()
    assert run(three, "-o", reference / output.name, "--distance", "fingerprint").exit_code == 0
    real_remove = os.remove
    calls = []

    def interrupted(name):
        first = name.endswith(".bak") and not calls
        if first:
            calls.append(name)
        if done or not first:
            real_remove(name)
        if first:
            raise KeyboardInterrupt

    monkeypatch.setattr(os, "remove", interrupted)
    with pytest.warns(RuntimeWarning, match="the new contents are kept") as caught:
        result = run(three, "-o", output, "--distance", "fingerprint")
    assert calls
    assert result.exit_code == 1, result.output
    assert all(str(path.resolve()) in str(caught[0].message) for path in files)
    assert {path.name: path.read_bytes() for path in files} == _contents(reference)
    assert listing(tmp_path) == sorted(["mols.smi", "reference", *(path.name for path in files)])


@pytest.mark.parametrize("error", [OSError(errno.EIO, "first failure"), KeyboardInterrupt()],
                         ids=["error", "interrupt"])
def test_a_rollback_that_fails_names_the_backup(three, tmp_path, monkeypatch, links, error):
    output, files = _outputs_in(tmp_path, ".npy", "both")
    _fail_replace(monkeypatch, {2: error, 3: OSError(errno.EACCES, "second failure")})
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    (backup,) = tmp_path.glob(".*")
    assert re.fullmatch(r"\.d\.npy\.[0-9a-f]{16}\.bak", backup.name)
    assert backup.read_bytes() == files[output]
    message = plain(result.stderr)
    assert str(error) in message
    assert "second failure" in message
    assert f"the previous {output.resolve()} is kept as {backup.resolve()}" in message
    assert (tmp_path / "d.json").read_bytes() == files[tmp_path / "d.json"]


def test_a_new_file_that_cannot_be_removed_is_named(three, tmp_path, monkeypatch):
    output = tmp_path / "d.npy"
    real_remove = os.remove

    def remove(path):
        if os.path.basename(path) == "d.npy":
            raise OSError(errno.EACCES, "second failure")
        real_remove(path)

    _fail_replace(monkeypatch, {2: OSError(errno.EIO, "first failure")})
    monkeypatch.setattr(os, "remove", remove)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    message = plain(result.stderr)
    assert "first failure" in message
    assert f"the new {output.resolve()} could not be removed" in message
    assert listing(tmp_path) == ["d.npy", "mols.smi"]


def test_a_backup_that_cannot_be_removed_is_named_and_the_run_succeeds(three, tmp_path,
                                                                       monkeypatch):
    output, files = _outputs_in(tmp_path, ".npy", "both")
    real_remove = os.remove

    def remove(path):
        if os.path.basename(path).startswith(".d.npy") and str(path).endswith(".bak"):
            raise OSError(errno.EACCES, "injected failure")
        real_remove(path)

    monkeypatch.setattr(os, "remove", remove)
    with pytest.warns(RuntimeWarning, match=r"\.d\.npy\.[0-9a-f]{16}\.bak could not be removed"):
        result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    assert np.load(output).shape == (3,)
    (backup,) = tmp_path.glob(".*")
    assert backup.read_bytes() == files[output]


@pytest.mark.skipif(os.name != "posix", reason="needs a sticky directory")
def test_no_hard_link_is_made_in_a_sticky_directory(three, tmp_path, monkeypatch):
    # A second name of another user's file could not be removed there.
    directory = tmp_path / "shared"
    directory.mkdir()
    directory.chmod(0o1777)
    output, files = _outputs_in(directory, ".npy", "both")
    linked = []
    monkeypatch.setattr(os, "link", lambda *args, **kwargs: linked.append(args))
    _fail_replace(monkeypatch, {2: OSError(errno.EIO, "injected")})
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert linked == []
    assert {path: path.read_bytes() for path in files} == files
    assert listing(directory) == ["d.json", "d.npy"]


@pytest.mark.skipif(os.name != "posix", reason="needs POSIX permission bits")
@pytest.mark.parametrize("failing", [{}, {2: OSError(errno.EIO, "injected")}],
                         ids=["success", "rollback"])
def test_permission_bits_are_kept(three, tmp_path, monkeypatch, links, failing):
    output, files = _outputs_in(tmp_path, ".npy", "both")
    modes = {output: 0o600, tmp_path / "d.json": 0o640}
    for path, mode in modes.items():
        path.chmod(mode)
    backup_modes = []
    real_fsync = os.fsync

    def fsync(descriptor):
        backup_modes.extend(stat.S_IMODE(path.stat().st_mode) for path in tmp_path.glob("*.bak"))
        real_fsync(descriptor)

    monkeypatch.setattr(os, "fsync", fsync)
    _fail_replace(monkeypatch, failing)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == (1 if failing else 0), result.output
    assert {path: stat.S_IMODE(path.stat().st_mode) for path in files} == modes
    # A copy of a private file is never readable by others, unfinished either.
    assert all(mode & 0o077 == 0 for mode in backup_modes)
    assert bool(backup_modes) == (links is not None)


# --- The destinations checked before computing are the ones written ---


def _swap_while_computing(monkeypatch, swap):
    real_pdist = _distance._pdist

    def pdist(*args, **kwargs):
        swap()
        return real_pdist(*args, **kwargs)

    monkeypatch.setattr(_distance, "_pdist", pdist)


@pytest.mark.parametrize("existing", [True, False], ids=["existing", "new"])
@pytest.mark.parametrize(("extension", "swapped"), [
    (".npz", "d.npz"), (".csv", "d.csv"),
    (".npy", "d.npy"), (".npy", "d.json"), (".bin", "d.bin"), (".bin", "d.json"),
])
def test_an_output_swapped_for_a_link_does_not_reach_the_input(three, tmp_path, monkeypatch, links,
                                                               extension, swapped, existing):
    output = tmp_path / f"d{extension}"
    if existing:
        output, _files = _existing_outputs(tmp_path, extension)
    link = tmp_path / swapped

    def swap():
        link.unlink(missing_ok=True)
        link.symlink_to(three)

    _swap_while_computing(monkeypatch, swap)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert three.read_bytes() == THREE.encode()
    assert result.exit_code == 0, result.output
    assert not link.is_symlink()
    assert output.stat().st_size > 0
    names = {output.name, "mols.smi", *(["d.json"] if extension in (".npy", ".bin") else [])}
    assert listing(tmp_path) == sorted(names)


@pytest.mark.parametrize("swapped", ["d.npy", "d.json"])
def test_a_rollback_puts_a_swapped_link_back_as_a_link(three, tmp_path, monkeypatch, links,
                                                       swapped):
    output, files = _outputs_in(tmp_path, ".npy", "both")
    link = tmp_path / swapped

    def swap():
        link.unlink()
        link.symlink_to(three)

    _swap_while_computing(monkeypatch, swap)
    _fail_replace(monkeypatch, {2: OSError(errno.EIO, "injected")})
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert three.read_bytes() == THREE.encode()
    # Windows reports an absolute target with the extended-length prefix.
    assert os.readlink(link).removeprefix("\\\\?\\") == str(three)
    assert all(path.read_bytes() == old for path, old in files.items() if path != link)
    assert listing(tmp_path) == ["d.json", "d.npy", "mols.smi"]


@pytest.mark.parametrize("existing", [True, False], ids=["existing", "dangling"])
@pytest.mark.parametrize("extension", [".npz", ".npy", ".bin", ".csv"])
def test_a_link_present_before_the_run_is_written_through(three, tmp_path, links, extension,
                                                          existing):
    store = tmp_path / "store"
    store.mkdir()
    names = [f"d{extension}", *(["d.json"] if extension in (".npy", ".bin") else [])]
    for name in names:
        if existing:
            (store / f"kept-{name}").write_bytes(b"previous")
        (tmp_path / name).symlink_to(store / f"kept-{name}")
    result = run(three, "-o", tmp_path / names[0], "--distance", "fingerprint")
    assert result.exit_code == 0, result.output
    for name in names:
        assert (tmp_path / name).is_symlink()
        assert (store / f"kept-{name}").read_bytes() not in (b"", b"previous")
    assert listing(store) == sorted(f"kept-{name}" for name in names)
    assert listing(tmp_path) == sorted(["mols.smi", "store", *names])


def test_write_resolves_the_path_when_given_no_destinations(tmp_path):
    matrix = distance.pdist(read_molecules(str(SIDECAR_INPUT)), "fingerprint")
    store = tmp_path / "store"
    store.mkdir()
    (tmp_path / "d.npy").symlink_to(store / "kept.npy")
    write(matrix, str(tmp_path / "d.npy"))
    assert (tmp_path / "d.npy").is_symlink()
    np.testing.assert_array_equal(np.load(store / "kept.npy"), matrix.condensed)
    assert listing(tmp_path) == ["d.json", "d.npy", "store"]
    with pytest.raises(ValueError, match="2 destinations"):
        write(matrix, str(tmp_path / "e.npy"), destinations=[str(tmp_path / "e.npy")])
    assert listing(tmp_path) == ["d.json", "d.npy", "store"]


# --- A destination that is not a regular file is never replaced ---

needs_fifo = pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs named pipes")
each_destination = pytest.mark.parametrize(("extension", "special"), [
    (".npz", "d.npz"), (".csv", "d.csv"),
    (".npy", "d.npy"), (".npy", "d.json"), (".bin", "d.bin"), (".bin", "d.json"),
])


def _fifo_among_outputs(directory, extension, special, linked):
    """Put a FIFO, or a link to one, at one destination and a previous file at the other."""
    output, _files = _existing_outputs(directory, extension)
    path = directory / special
    path.unlink()
    if linked:
        path.symlink_to("pipe")
        path = directory / "pipe"
    os.mkfifo(path)
    return output


@needs_fifo
@pytest.mark.parametrize("linked", [False, True], ids=["fifo", "link"])
@each_destination
def test_an_output_that_is_a_fifo_exits_2(three, tmp_path, monkeypatch, extension, special,
                                          linked):
    output = _fifo_among_outputs(tmp_path, extension, special, linked)
    before = _contents(tmp_path)
    assert "a FIFO" in before.values()
    calls = []
    _swap_while_computing(monkeypatch, lambda: calls.append(1))
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 2, result.output
    assert "is not a regular file" in plain(result.stderr)
    assert calls == []
    assert _contents(tmp_path) == before
    with pytest.raises(ValueError) as refusal:
        check_output(str(output), [str(three)])
    assert str(refusal.value) == f"{tmp_path / special} is not a regular file"


@pytest.mark.skipif(os.name != "posix", reason="needs /dev/null")
@pytest.mark.parametrize(("output", "special"), [("d.csv", "d.csv"), ("d.npy", "d.json")])
def test_an_output_linked_to_a_device_is_refused(three, tmp_path, output, special):
    # Only checked, never run: a run as root could replace the device.
    (tmp_path / special).symlink_to(os.devnull)
    with pytest.raises(ValueError) as refusal:
        check_output(str(tmp_path / output), [str(three)])
    assert str(refusal.value) == f"{tmp_path / special} is not a regular file"


@needs_fifo
@pytest.mark.parametrize("existing", [True, False], ids=["existing", "new"])
@each_destination
def test_a_fifo_put_at_an_output_while_computing_is_kept(three, tmp_path, monkeypatch, links,
                                                         extension, special, existing):
    output = tmp_path / f"d{extension}"
    if existing:
        _existing_outputs(tmp_path, extension)
    before = {}

    def swap():
        (tmp_path / special).unlink(missing_ok=True)
        os.mkfifo(tmp_path / special)
        before.update(_contents(tmp_path))

    _swap_while_computing(monkeypatch, swap)
    result = run(three, "-o", output, "--distance", "fingerprint")
    assert result.exit_code == 1, result.output
    assert "is not a regular file" in plain(result.stderr)
    assert before[special] == "a FIFO"
    assert _contents(tmp_path) == before


@needs_fifo
@pytest.mark.parametrize("linked", [False, True], ids=["fifo", "link"])
@each_destination
def test_write_refuses_a_fifo(tmp_path, links, extension, special, linked):
    matrix = distance.pdist(read_molecules(str(SIDECAR_INPUT)), "fingerprint")
    output = _fifo_among_outputs(tmp_path, extension, special, linked)
    before = _contents(tmp_path)
    with pytest.raises(OSError, match="is not a regular file"):
        write(matrix, str(output))
    assert _contents(tmp_path) == before


# --- Options ---


def test_describe_lists_num_bits_with_its_type_and_default():
    result = run("--describe", "fingerprint")
    assert result.exit_code == 0, result.output
    lines = [line.split() for line in result.output.splitlines()]
    assert any(line[:3] == ["num_bits", "int", "2048"] for line in lines), result.output
    info = {option.name: option for option in describe("fingerprint")}
    assert (info["num_bits"].type, info["num_bits"].default) == ("int", 2048)
    assert "metric" not in info
    assert "similarity" not in info


def test_an_unknown_option_key_exits_2(three, tmp_path):
    result = fp(three, tmp_path / "d.npz", "bogus=1")
    assert result.exit_code == 2
    message = plain(result.stderr)
    assert "unknown option 'bogus' for --distance fingerprint" in message
    assert "num_bits" in message
    assert listing(tmp_path) == ["mols.smi"]


@pytest.mark.parametrize(("option", "needle"), [
    ("num_bits=many", "'many' is not a valid int"),
    ("use_chirality=maybe", "'maybe' is not a valid bool"),
    ("num_bits", "takes KEY=VALUE"),
    ("metric=dice", "use --metric"),
])
def test_a_bad_assignment_exits_2(three, tmp_path, option, needle):
    result = fp(three, tmp_path / "d.npz", option)
    assert result.exit_code == 2
    assert needle in plain(result.stderr)


def test_a_key_given_twice_exits_2(three, tmp_path):
    result = fp(three, tmp_path / "d.npz", "radius=2", "radius=3")
    assert result.exit_code == 2
    assert "given twice" in plain(result.stderr)


def test_metric_for_a_distance_without_metrics_is_a_usage_error(three, tmp_path):
    result = run(three, "-o", tmp_path / "d.npz", "--distance", "mcs", "--metric", "dice")
    assert result.exit_code == 2
    assert "--metric does not apply to --distance mcs" in plain(result.stderr)


def test_cutoff_with_similarity_is_refused_as_in_python(three, tmp_path):
    result = run(three, "-o", tmp_path / "d.npz", "--distance", "fingerprint", "--similarity",
                 "--cutoff", "0.5")
    assert result.exit_code == 2
    assert distance._SIMILARITY_CUTOFF_REFUSAL in plain(result.stderr)


def test_options_are_converted_by_their_types():
    spec = parse("Fingerprint", "dice", ["num_bits=1024", "use_chirality=yes", "fp_type=path"],
                 False)
    assert spec.name == "fingerprint"
    assert spec.metric == "dice"
    assert spec.options == {"num_bits": 1024, "use_chirality": True, "fp_type": "path"}
    columns = "columns=MolecularWeight, HeavyAtomCount"
    spec = parse("descriptor", None, ["sources=openeye", columns, "variances=1,2.5"], False)
    assert spec.options == {
        "sources": ["openeye"],
        "columns": ["MolecularWeight", "HeavyAtomCount"],
        "variances": [1.0, 2.5],
    }


def test_a_distance_is_required(three, tmp_path):
    result = run(three, "-o", tmp_path / "d.npz")
    assert result.exit_code == 2
    assert "--distance" in plain(result.stderr)


def test_quiet_hides_the_summary(three, tmp_path):
    result = run(three, "-o", tmp_path / "d.npz", "--distance", "fingerprint")
    assert result.exit_code == 0
    assert "3 x 3" in plain(result.stderr)
    result = run(three, "-o", tmp_path / "d.npz", "--distance", "fingerprint", "--quiet")
    assert result.exit_code == 0
    assert result.stderr == ""
    assert result.stdout == ""


# --- Conformers and 3D coordinates ---


def _conformers(path):
    """Write, as OEB, a molecule with two conformers and a third pose of it alone.

    RMSD compares poses of one topology, so all three are of one molecule.
    """
    stream = oechem.oemolistream(str(DATA_DIR / "conformers.sdf"))
    records = [oechem.OEMol(mol) for mol in stream.GetOEMols()]
    stream.close()
    first, second, third = records[:3]
    assert first.GetTitle() == second.GetTitle() == third.GetTitle()
    both = oechem.OEMol(first)
    both.NewConf(second.GetActive())
    assert both.NumConfs() == 2
    third.SetTitle("alone")
    out = oechem.oemolostream(str(path))
    oechem.OEWriteMolecule(out, both)
    oechem.OEWriteMolecule(out, third)
    out.close()
    return first.GetTitle()


def test_rmsd_reads_every_conformer(tmp_path):
    path = tmp_path / "confs.oeb"
    title = _conformers(path)
    result = run(path, "-o", tmp_path / "d.npz", "--distance", "rmsd")
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == [
        f"{title}:conf0", f"{title}:conf1", "alone"]


@pytest.mark.parametrize("name", ["rocs", "rmsd"])
def test_a_molecule_without_3d_coordinates_is_refused_by_name(three, tmp_path, name):
    result = run(three, "-o", tmp_path / "d.npz", "--distance", name)
    assert result.exit_code == 2
    assert "molecule 0 (benzene)" in plain(result.stderr)
    assert "3D coordinates" in plain(result.stderr)
    assert listing(tmp_path) == ["mols.smi"]


def _benzene_poses(path, coordinates):
    """Write one benzene ring per ``(title, coordinate rule)``, each with a 3D header."""
    out = oechem.oemolostream(str(path))
    for title, place in coordinates:
        mol = oechem.OEMol()
        assert oechem.OESmilesToMol(mol, "c1ccccc1")
        ring = [(1.4 * math.cos(k * math.pi / 3), 1.4 * math.sin(k * math.pi / 3))
                for k in range(6)]
        mol.SetCoords(oechem.OEFloatArray([value for x, y in ring for value in place(x, y)]))
        mol.SetDimension(3)
        mol.SetTitle(title)
        oechem.OEWriteMolecule(out, mol)
    out.close()


@pytest.mark.parametrize("name", ["rocs", "rmsd"])
@pytest.mark.parametrize(("place", "has"), [
    (lambda x, y: (x, y, 0.0), "only flat ones, of dimension 2"),
    (lambda x, y: (0.0, 0.0, 0.0), "none"),
])
def test_flat_coordinates_under_a_3d_header_are_refused_by_name(tmp_path, name, place, has):
    path = tmp_path / "poses.sdf"
    _benzene_poses(path, [("tilted", lambda x, y: (x, 0.6 * y, 0.8 * y)), ("flat", place)])
    assert [mol.GetDimension() for mol in read_molecules(str(path))] == [3, 3]
    result = run(path, "-o", tmp_path / "d.npz", "--distance", name)
    assert result.exit_code == 2, result.output
    assert f"molecule 1 (flat) of INPUT has {has}" in plain(result.stderr)
    assert listing(tmp_path) == ["poses.sdf"]


@pytest.mark.parametrize("name", ["rocs", "rmsd"])
def test_a_planar_molecule_with_3d_coordinates_is_accepted(tmp_path, name):
    # ROCSComparison takes a planar molecule unless every z is 0.
    path = tmp_path / "poses.sdf"
    _benzene_poses(path, [("tilted", lambda x, y: (x, 0.6 * y, 0.8 * y)),
                          ("raised", lambda x, y: (x, y, 5.0))])
    result = run(path, "-o", tmp_path / "d.npz", "--distance", name)
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).labels == ["tilted", "raised"]


def test_the_similarity_csv_has_a_zero_diagonal_and_help_says_so(three, tmp_path):
    result = run(three, "-o", tmp_path / "d.csv", "--distance", "fingerprint", "--similarity")
    assert result.exit_code == 0, result.output
    with open(tmp_path / "d.csv", newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))[1:]
    assert [row[index + 1] for index, row in enumerate(rows)] == ["0", "0", "0"]
    assert "has 0 on its diagonal, with --similarity too" in plain(run("--help").output)


def test_another_command_can_word_its_own_help():
    command = make_cli("other", "1.0", ["rmsd"], read_molecules, build_matrix, helps={
        "command": "Compare structures.",
        "metric": "Refused here.",
    })
    text = plain(CliRunner().invoke(command, ["--help"]).output)
    assert "Compare structures." in text
    assert "Refused here." in text
    assert "SDF" not in text
    # What is not given keeps the text of mol_distance.
    assert "Write similarities instead of distances." in text


def test_the_installed_molecules_give_a_500_item_matrix(tmp_path):
    result = run(MOLECULES, "-o", tmp_path / "d.npz", "--distance", "fingerprint", "--quiet")
    assert result.exit_code == 0, result.output
    assert distance.load(str(tmp_path / "d.npz")).num_samples == 500
