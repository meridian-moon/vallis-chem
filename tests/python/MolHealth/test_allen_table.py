"""Tests of the curated Allen (1987) table and of scripts/check_allen_1987.py."""

from __future__ import annotations

import csv
import importlib.util
import os
import re
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[3]
TABLE = ROOT / "src" / "MolHealth" / "data" / "allen_1987_organic_bonds.csv"
CHECKER = ROOT / "scripts" / "check_allen_1987.py"

EXTRACTED_FIELDS = ["Bond", "Substructure", "d", "m", "sigma", "q_l", "q_u", "n", "Note"]
CURATION_FIELDS = [
    "row", "smarts", "example_smiles", "negative_smiles", "use", "reason", "check",
    "image_note", "reviewed",
]  # fmt: skip
VALUE_FIELDS = ("d", "m", "sigma", "q_l", "q_u", "n")
NO_VALUES_REASON = "no mean value: the paper lists CSD reference codes only"
HYDROGEN_REASON = "bonds to hydrogen are out of scope"
PENDING_REASON = "awaiting curation"
DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")

# Original row numbers whose rows have been written (CURATED_ROWS) and reviewed
# (REVIEWED_ROWS). Each curation task appends its range.
CURATED_ROWS: list[range] = [
    range(1, 72),
    range(72, 129),
    range(129, 184),
    range(184, 242),
    range(242, 294),
    range(294, 348),
    range(348, 387),
    range(387, 447),
    range(447, 506),
    range(506, 569),
    range(569, 641),
    range(641, 704),
    range(704, 743),
]
REVIEWED_ROWS: list[range] = [
    range(1, 72),
    range(72, 129),
    range(129, 184),
    range(184, 242),
    range(242, 294),
    range(294, 348),
    range(348, 387),
    range(387, 447),
    range(447, 506),
    range(506, 569),
    range(569, 641),
    range(641, 704),
    range(704, 743),
]

# Rows rewritten for decision 14 (the working copy is drawn with QuacPac's
# hypervalent normalization), re-reviewed after the rewrite.
DECISION_14_ROWS = {
    "41",
    "42",
    "49",
    "51",
    "162",
    "360",
    "368",
    "371",
    "515",
    "548",
    "620",
    "621",
    "625",
    "626",
    "627",
    "634",
    "652",
    "711",
    "738",
}
DECISION_14_REVIEW = "2026-11-25"


def load_rows() -> list[dict[str, str]]:
    """Read the curated table."""
    with TABLE.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def in_ranges(row: dict[str, str], ranges: list[range]) -> bool:
    """Return whether a row's original number lies in any of the ranges."""
    number = int(row["row"])
    return any(number in span for span in ranges)


def load_checker() -> ModuleType:
    """Import scripts/check_allen_1987.py as a module."""
    spec = importlib.util.spec_from_file_location("check_allen_1987", CHECKER)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # dataclasses look up their module by name while the class is created.
    sys.modules["check_allen_1987"] = module
    spec.loader.exec_module(module)
    return module


def is_hydrogen_bond(label: str) -> bool:
    """Return whether a bond label such as "Csp3-H" or "H-N(4)" has a hydrogen atom."""
    atoms = re.split(r"[-=≡≃]", re.sub(r"\([0-9n]\)|\+", "", label))
    return "H" in atoms


def test_header_keeps_the_extracted_columns_first() -> None:
    with TABLE.open(encoding="utf-8", newline="") as handle:
        header = next(csv.reader(handle))
    assert header == EXTRACTED_FIELDS + CURATION_FIELDS


def test_file_is_utf8_without_bom_with_lf_endings() -> None:
    raw = TABLE.read_bytes()
    assert not raw.startswith(b"\xef\xbb\xbf")
    assert b"\r\n" not in raw
    raw.decode("utf-8")


def test_row_numbers_are_the_extracted_positions() -> None:
    assert sorted(int(row["row"]) for row in load_rows()) == list(range(1, 743))


def test_rows_move_only_within_their_bond_type() -> None:
    rows = load_rows()
    labels = [row["Bond"] for row in rows]
    groups = [label for i, label in enumerate(labels) if i == 0 or labels[i - 1] != label]
    assert len(groups) == len(set(groups)), "a bond type's rows are not contiguous"
    numbers: dict[str, list[int]] = {}
    for row in rows:
        numbers.setdefault(row["Bond"], []).append(int(row["row"]))
    assert groups == sorted(groups, key=lambda label: min(numbers[label]))
    for label, found in numbers.items():
        ordered = sorted(found)
        assert ordered == list(range(ordered[0], ordered[-1] + 1)), label


def test_use_and_reason_agree() -> None:
    for row in load_rows():
        assert row["use"] in ("yes", "no"), row["row"]
        if row["use"] == "no":
            assert row["reason"].strip(), row["row"]
            filled = row["smarts"] or row["example_smiles"] or row["negative_smiles"]
            assert not filled, row["row"]
        else:
            assert row["reason"] == "", row["row"]
            assert row["smarts"] and row["example_smiles"], row["row"]


def test_rows_without_values_are_not_used() -> None:
    for row in load_rows():
        if not row["d"]:
            assert all(not row[name] for name in VALUE_FIELDS), row["row"]
            assert (row["use"], row["reason"]) == ("no", NO_VALUES_REASON), row["row"]


def test_bonds_to_hydrogen_are_not_used() -> None:
    hydrogen_rows = [row for row in load_rows() if is_hydrogen_bond(row["Bond"])]
    assert len(hydrogen_rows) == 15
    for row in hydrogen_rows:
        assert row["use"] == "no", row["row"]
        assert row["reason"] in (HYDROGEN_REASON, NO_VALUES_REASON), row["row"]


def test_rows_with_values_record_how_they_were_checked() -> None:
    for row in load_rows():
        if not row["d"]:
            assert (row["check"], row["image_note"]) == ("", ""), row["row"]
        elif row["check"] == "image":
            assert row["image_note"].strip(), row["row"]
        else:
            assert (row["check"], row["image_note"]) == ("text", ""), row["row"]


def test_text_layer_and_image_counts() -> None:
    checks = [row["check"] for row in load_rows() if row["d"]]
    assert (checks.count("text"), checks.count("image")) == (672, 13)


def test_curated_rows_are_decided() -> None:
    for row in load_rows():
        if in_ranges(row, CURATED_ROWS):
            assert row["reason"] != PENDING_REASON, row["row"]


def test_reviewed_rows_carry_a_review_date() -> None:
    for row in load_rows():
        if in_ranges(row, REVIEWED_ROWS):
            assert in_ranges(row, CURATED_ROWS), row["row"]
            if row["use"] == "yes":
                assert DATE.match(row["reviewed"]), row["row"]
        else:
            assert row["reviewed"] == "", row["row"]


def test_decision_14_rows_were_reviewed_after_the_rewrite() -> None:
    rows = {row["row"]: row for row in load_rows()}
    for number in sorted(DECISION_14_ROWS, key=int):
        assert rows[number]["reviewed"] >= DECISION_14_REVIEW, number


SAMPLE_LINE = "   Csp3-Cl   C-CH2-CI       1.790   1.790   0.0 07   1.783   1.795      13     4"


def sample_row(**changes: str) -> dict[str, str]:
    """Return row 247 as the checker sees it, with some fields replaced."""
    row = {
        "row": "247", "Bond": "Csp3-Cl", "Substructure": "C-CH2-Cl", "d": "1.790",
        "m": "1.790", "sigma": "0.007", "q_l": "1.783", "q_u": "1.795", "n": "13",
        "check": "text", "image_note": "",
    }  # fmt: skip
    row.update(changes)
    return row


def test_checker_joins_numbers_split_by_a_space() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row()], checker.tokenize_lines(SAMPLE_LINE))
    assert (report.matched, report.attested, report.failures) == (1, 0, [])


def test_checker_reports_a_text_row_it_cannot_find() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row(sigma="0.008")], checker.tokenize_lines(SAMPLE_LINE))
    assert report.matched == 0
    assert len(report.failures) == 1
    assert "row 247" in report.failures[0]


def test_checker_accepts_an_image_row_with_a_matching_note() -> None:
    checker = load_checker()
    row = sample_row(
        sigma="0.008", check="image", image_note="S9: 1.790 1.790 0.008 1.783 1.795 13"
    )
    report = checker.check_rows([row], checker.tokenize_lines(SAMPLE_LINE))
    assert (report.matched, report.attested, report.failures) == (0, 1, [])


def test_checker_rejects_an_image_row_without_a_note() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row(check="image")], checker.tokenize_lines(SAMPLE_LINE))
    assert len(report.failures) == 1
    assert "image_note" in report.failures[0]


def test_checker_rejects_an_image_note_with_other_numbers() -> None:
    checker = load_checker()
    row = sample_row(check="image", image_note="S9: 1.790 1.790 0.009 1.783 1.795 13")
    report = checker.check_rows([row], checker.tokenize_lines(SAMPLE_LINE))
    assert len(report.failures) == 1
    assert "differ" in report.failures[0]


def test_checker_rejects_an_unknown_check_value() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row(check="")], checker.tokenize_lines(SAMPLE_LINE))
    assert len(report.failures) == 1


def test_checker_skips_rows_without_values() -> None:
    checker = load_checker()
    empty = {name: "" for name in VALUE_FIELDS}
    report = checker.check_rows([sample_row(check="", **empty)], checker.tokenize_lines(""))
    assert (report.matched, report.attested, report.failures) == (0, 0, [])


# A made-up second row and its text-layer line, for the ordering tests.
NEXT_LINE = "   Csp3-Cl   (test row)     1.767   1.768   0.020   1.755   1.778      25"
NEXT_VALUES = {"d": "1.767", "m": "1.768", "sigma": "0.020", "q_l": "1.755", "q_u": "1.778",
               "n": "25"}  # fmt: skip


def test_checker_takes_rows_in_original_order() -> None:
    checker = load_checker()
    lines = checker.tokenize_lines(SAMPLE_LINE + "\n" + NEXT_LINE)
    rows = [sample_row(row="248", **NEXT_VALUES), sample_row()]  # file order differs
    report = checker.check_rows(rows, lines)
    assert (report.matched, report.failures) == (2, [])


def test_checker_rejects_a_row_carrying_another_rows_values() -> None:
    checker = load_checker()
    lines = checker.tokenize_lines(SAMPLE_LINE + "\n" + NEXT_LINE)
    rows = [sample_row(**NEXT_VALUES), sample_row(row="248", **NEXT_VALUES)]
    report = checker.check_rows(rows, lines)
    assert report.matched == 1
    assert len(report.failures) == 1
    assert "row 248" in report.failures[0]


IMAGE_NOTE = "S9: 1.790 1.790 0.007 1.783 1.795 13"


def test_checker_rejects_a_text_row_matching_the_image_rows_line() -> None:
    checker = load_checker()
    image_row = sample_row(check="image", image_note=IMAGE_NOTE)
    report = checker.check_rows(
        [image_row, sample_row(row="248")], checker.tokenize_lines(SAMPLE_LINE)
    )
    assert report.attested == 1
    assert report.matched == 0
    assert len(report.failures) == 1
    assert "row 248" in report.failures[0]


def test_checker_rejects_an_image_row_with_no_line_in_the_text_layer() -> None:
    checker = load_checker()
    row = sample_row(check="image", image_note=IMAGE_NOTE)
    report = checker.check_rows([row], checker.tokenize_lines(NEXT_LINE))
    assert report.attested == 0
    assert len(report.failures) == 1
    assert "row 247" in report.failures[0]


def test_checker_anchors_a_garbled_image_row_line() -> None:
    checker = load_checker()
    garbled = "   Csp3-Cl   C-CH2-CI       1SO5   1.790   0,004   1.783   1.795      13"
    lines = checker.tokenize_lines(garbled + "\n" + NEXT_LINE)
    rows = [sample_row(check="image", image_note=IMAGE_NOTE), sample_row(row="248", **NEXT_VALUES)]
    report = checker.check_rows(rows, lines)
    assert (report.matched, report.attested, report.failures) == (1, 1, [])


def find_pdf() -> Path | None:
    """Return the paper's PDF named by VALLIS_MOLHEALTH_ALLEN_PDF, or None when it is unset."""
    override = os.environ.get("VALLIS_MOLHEALTH_ALLEN_PDF")
    if not override:
        return None
    path = Path(override)
    # An explicit setting that is wrong is a configuration error, not a reason to skip.
    if not path.is_file():
        pytest.fail(f"VALLIS_MOLHEALTH_ALLEN_PDF names a missing file: {path}")
    return path


def test_unset_pdf_variable_means_no_check(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("VALLIS_MOLHEALTH_ALLEN_PDF", raising=False)
    assert find_pdf() is None


def test_missing_pdf_is_an_error(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("VALLIS_MOLHEALTH_ALLEN_PDF", str(tmp_path / "missing.pdf"))
    with pytest.raises(pytest.fail.Exception):
        find_pdf()


def test_committed_table_matches_the_pdf() -> None:
    pdf = find_pdf()
    if pdf is None:
        pytest.skip(
            "set VALLIS_MOLHEALTH_ALLEN_PDF to the paper's PDF to check the table against it"
        )
    checker = load_checker()
    report = checker.check_rows(load_rows(), checker.text_layer_lines(pdf))
    assert report.failures == []
    assert (report.matched, report.attested) == (672, 13)


FORBIDDEN = ((re.compile(r"\[[^\]]*D"), "the D primitive"),)

# Explicit-hydrogen forms a query atom could match. A row's match must not depend on whether
# hydrogens are explicit, so no atom may be able to match any of these.
HYDROGEN_PROBES = ("[H]C", "[H][H]", "[2H]C", "[H+]", "[H-]")


def recursive_parts(smarts: str) -> tuple[str, list[tuple[int, str]]]:
    """Replace each top-level $(...) with '*'.

    Returns the rewritten pattern and, for each recursive part, its position in
    the rewritten pattern and its text.
    """
    out: list[str] = []
    parts: list[tuple[int, str]] = []
    i = 0
    while i < len(smarts):
        if smarts.startswith("$(", i):
            depth = 0
            j = i + 1
            while True:
                if smarts[j] == "(":
                    depth += 1
                elif smarts[j] == ")":
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            parts.append((len("".join(out)), smarts[i + 2 : j]))
            out.append("*")
            i = j + 1
        else:
            out.append(smarts[i])
            i += 1
    return "".join(out), parts


def parse_query(smarts: str) -> Any:
    """Parse SMARTS into an OEQMol, failing the test when it does not parse."""
    from openeye import oechem

    query = oechem.OEQMol()
    assert oechem.OEParseSmarts(query, smarts), smarts
    return query


UNREACHED = 99


def can_match_hydrogen(smarts: str) -> bool:
    """Whether any query atom of a SMARTS can match an explicit hydrogen atom.

    OEChem's own reading of each atom decides this, not the SMARTS text: forms such as
    ``[H&X1]``, ``[H0]``, ``[#1X1]`` and ``*`` all hide a hydrogen from a regular expression.
    Each atom is isolated (so its bonds cannot hide it) and searched in the probe molecules.
    """
    from openeye import oechem

    probes = []
    for text in HYDROGEN_PROBES:
        probe = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(probe, text), text
        probes.append(probe)
    query = parse_query(smarts)
    for idx in range(query.NumAtoms()):
        single = oechem.OEQMol(query)
        for atom in list(single.GetAtoms()):
            if atom.GetIdx() != idx:
                single.DeleteAtom(atom)
        search = oechem.OESubSearch()
        search.Init(single)
        if any(
            pair.target.GetAtomicNum() == 1
            for probe in probes
            for match in search.Match(probe, False)
            for pair in match.GetAtoms()
        ):
            return True
    return False


def distances_from_bond(query: Any) -> dict[int, int]:
    """Bond distance of every query atom from the nearer of the atoms mapped 1 and 2."""
    start = [atom.GetIdx() for atom in query.GetAtoms() if atom.GetMapIdx() in (1, 2)]
    return distances_from(query, start)


def distances_from(query: Any, start: list[int]) -> dict[int, int]:
    """Bond distance from the nearest start atom; atoms that cannot be reached are absent."""
    atoms = {atom.GetIdx(): atom for atom in query.GetAtoms()}
    distance = {idx: 0 for idx in start}
    frontier = list(start)
    while frontier:
        following = []
        for idx in frontier:
            for nbr in atoms[idx].GetAtoms():
                if nbr.GetIdx() not in distance:
                    distance[nbr.GetIdx()] = distance[idx] + 1
                    following.append(nbr.GetIdx())
        frontier = following
    return distance


def is_single_ring(query: Any) -> bool:
    """Whether every atom of a query lies on one cycle and nothing else."""
    atoms = list(query.GetAtoms())
    # Degree and edge counts alone also accept two separate rings, so connectivity is checked.
    return (
        len(atoms) >= 3
        and query.NumBonds() == len(atoms)
        and all(sum(1 for _ in atom.GetAtoms()) == 2 for atom in atoms)
        and len(distances_from(query, [atoms[0].GetIdx()])) == len(atoms)
    )


def anchor_distance(rewritten: str, position: int) -> int:
    """Distance from the bond of the bracket atom holding a recursive part at ``position``."""
    close = rewritten.index("]", position)
    bracket = rewritten[rewritten.rindex("[", 0, position) : close + 1]
    mapped = re.search(r":(\d+)\]$", bracket)
    if mapped is not None and mapped.group(1) in ("1", "2"):
        return 0
    marked = rewritten[:close] + ":9" + rewritten[close:]
    query = parse_query(marked)
    distance = distances_from_bond(query)
    # A disconnected anchor is unreachable from the bond, so it counts as too far.
    anchor = next(atom for atom in query.GetAtoms() if atom.GetMapIdx() == 9)
    return distance.get(anchor.GetIdx(), UNREACHED)


def pattern_problems(smarts: str) -> list[str]:
    """Return every pattern rule a SMARTS breaks (see "Curating Allen rows" in Plan 1)."""
    from openeye import oechem

    problems = [what for pattern, what in FORBIDDEN if pattern.search(smarts)]
    if not oechem.OESubSearch(smarts).IsValid():
        return [*problems, "does not parse"]
    if can_match_hydrogen(smarts):
        problems.append("a hydrogen atom")
    rewritten, parts = recursive_parts(smarts)
    query = parse_query(rewritten)
    maps = [atom.GetMapIdx() for atom in query.GetAtoms() if atom.GetMapIdx()]
    if sorted(maps) != [1, 2]:
        return [*problems, f"map numbers are {sorted(maps)}, expected exactly 1 and 2"]
    first, second = (
        next(atom for atom in query.GetAtoms() if atom.GetMapIdx() == n) for n in (1, 2)
    )
    if first.GetBond(second) is None:
        problems.append("atoms 1 and 2 are not bonded")
    distance = distances_from_bond(query)
    # An atom missing from the search is in a component the bond cannot reach.
    if len(distance) < query.NumAtoms() or max(distance.values()) > 2:
        problems.append("an atom lies more than two bonds from the bond")
    for position, text in parts:
        if "$(" in text:
            problems.append("nested recursive SMARTS")
            continue
        if can_match_hydrogen(text):
            problems.append(f"a hydrogen atom in recursive part $({text})")
        part = parse_query(text)
        first_atom = next(iter(part.GetAtoms()))
        reach = distances_from(part, [first_atom.GetIdx()])
        anchor = anchor_distance(rewritten, position)
        # A part on a bond atom may reach two bonds, so that a row whose X may be hydrogen
        # can still check a neighbouring carbon; elsewhere one bond keeps the overall reach.
        radius = 2 if anchor == 0 else 1
        within = len(reach) == part.NumAtoms() and max(reach.values()) <= radius
        if not (within or is_single_ring(part)):
            limit = "two bonds" if radius == 2 else "one bond"
            problems.append(f"recursive part $({text}) is neither within {limit} nor one ring")
        if anchor > 1:
            problems.append(f"recursive part $({text}) sits more than one bond from the bond")
    return problems


def mapped_bond_problem(smiles: str) -> str | None:
    """Return why a SMILES lacks a bond between atoms mapped 1 and 2, or None."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    if not oechem.OESmilesToMol(mol, smiles):
        return "does not parse"
    mapped = [atom for atom in mol.GetAtoms() if atom.GetMapIdx()]
    if sorted(atom.GetMapIdx() for atom in mapped) != [1, 2]:
        return "map numbers are not exactly 1 and 2"
    if mapped[0].GetBond(mapped[1]) is None:
        return "atoms 1 and 2 are not bonded"
    return None


@pytest.mark.parametrize(
    "smarts",
    [
        "[c:1]:[c:2]",
        "[CX4;!$(C(~[!#6;!#1])~[!#6;!#1]):1]-[OX2H1:2]",
        "[c;$(c1aaaaa1):1]-[NX3:2]",
        "[CH2X4:1](-[#6])-[Cl:2]",
        "[#6X4:1]-[#6X3:2](=O)-[OX2]-[#6]",
        "[CX4:1]-[CX4:2]-[CX4]-[!#1]",
        "[CX4;!$(C-[#6]-F):1]-[F:2]",
        "[F:1]-[CX4;!$(C-[#6]-F);!$(C(-F)-[#7,#8]):2]",
    ],
)
def test_pattern_rules_accept(smarts: str) -> None:
    assert pattern_problems(smarts) == []


@pytest.mark.parametrize(
    ("smarts", "problem"),
    [
        ("[C:1]-[H:2]", "a hydrogen atom"),
        ("[#1:1]-[C:2]", "a hydrogen atom"),
        ("[H:1]-[C:2]", "a hydrogen atom"),
        ("[2H:1]-[C:2]", "a hydrogen atom"),
        ("[#1X1:1]-[C:2]", "a hydrogen atom"),
        ("[H&X1:1]-[C:2]", "a hydrogen atom"),
        ("[#1&X1:1]-[C:2]", "a hydrogen atom"),
        ("[H0:1]-[C:2]", "a hydrogen atom"),
        ("[C:1]-[C:2]-*", "a hydrogen atom"),
        ("[C;$(C[#1]):1]-[C:2]", "a hydrogen atom in recursive part"),
        ("[C:1]-[C:2].C", "more than two bonds"),
        ("[C:1]-[C:2].C-C-C-C", "more than two bonds"),
        ("[CD3:1]-[C:2]", "the D primitive"),
        ("[C:1]-[C:3]", "map numbers"),
        ("[C:1].[C:2]", "not bonded"),
        ("[C:1]-[C:2]-C-C-C", "more than two bonds"),
        ("[C:1]-[C:2]-[C;$(CCC)]", "neither within one bond nor one ring"),
        ("[C:1]-[C:2]-C-[C;$(C=O)]", "more than one bond from the bond"),
        ("[C;$(C[C;$(C=O)]):1]-[C:2]", "nested"),
        ("[CX4:1](-[#6;!$([#6]-[#6]-F)])-[F:2]", "neither within one bond nor one ring"),
        ("[CX4;!$(C-C-C-F):1]-[F:2]", "neither within two bonds nor one ring"),
        ("[F:1]-[CX4;!$(C-C-C-F):2]", "neither within two bonds nor one ring"),
        ("[C;$(C1CC1.C1CC1):1]-[C:2]", "neither within two bonds nor one ring"),
    ],
)
def test_pattern_rules_reject(smarts: str, problem: str) -> None:
    assert any(problem in found for found in pattern_problems(smarts))


@pytest.mark.parametrize(
    ("smiles", "problem"),
    [
        ("C[CH2:1][Cl:2]", None),
        ("C[CH2:1]C[Cl:2]", "not bonded"),
        ("C[CH2:1][Cl:3]", "map numbers"),
    ],
)
def test_mapped_bond_problem(smiles: str, problem: str | None) -> None:
    found = mapped_bond_problem(smiles)
    if problem is None:
        assert found is None
    else:
        assert found is not None and problem in found


def test_usable_rows_follow_the_pattern_rules() -> None:
    problems = {
        row["row"]: found
        for row in load_rows()
        if row["use"] == "yes" and (found := pattern_problems(row["smarts"]))
    }
    assert problems == {}


def test_examples_map_one_bond() -> None:
    problems = {}
    for row in load_rows():
        if row["use"] != "yes":
            continue
        for name in ("example_smiles", "negative_smiles"):
            if row[name] and (problem := mapped_bond_problem(row[name])):
                problems[f"{row['row']} {name}"] = problem
    assert problems == {}


def test_every_row_is_curated_and_reviewed() -> None:
    numbers = set(range(1, 743))
    assert {n for span in CURATED_ROWS for n in span} == numbers
    assert {n for span in REVIEWED_ROWS for n in span} == numbers
    assert all(row["reason"] != PENDING_REASON for row in load_rows())
