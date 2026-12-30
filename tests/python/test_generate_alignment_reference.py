"""Tests for scripts/generate_alignment_reference.py. The generator itself is never run."""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_alignment_reference.py"
REFERENCE = ROOT / "tests" / "data" / "sequence" / "alignment_reference.tsv"
COMMAND = (
    "uv run --isolated --no-project --with biopython python "
    "scripts/generate_alignment_reference.py tests/data/sequence/alignment_reference.tsv"
)
COLUMNS = (
    "case_id mode matrix match mismatch open extend end_gaps wildcard a b "
    "score n_optimal alignments"
).split()


def test_module_imports_without_biopython() -> None:
    # None in sys.modules makes `import Bio` fail even where Biopython is installed.
    code = (
        "import runpy, sys\n"
        "sys.modules['Bio'] = None\n"
        "runpy.run_path(sys.argv[1], run_name='generate_alignment_reference')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code, str(SCRIPT)], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, result.stderr


def test_tsv_header_names_biopython_version_and_command() -> None:
    data = REFERENCE.read_bytes()
    assert b"\r" not in data
    header = [line for line in data.decode("ascii").splitlines() if line.startswith("#")]
    assert any(re.search(r"\bBiopython \d+\.\d+", line) for line in header)
    assert f"#   {COMMAND}" in header
    # Only the repository-relative command may name a path.
    assert not any(re.search(r"(^|\s)(/|[A-Za-z]:\\)", line) for line in header)


def test_tsv_rows_cover_every_setting() -> None:
    lines = REFERENCE.read_text(encoding="ascii").splitlines()
    rows = [line.split("\t") for line in lines if not line.startswith("#")]
    assert rows[0] == COLUMNS
    records = [dict(zip(COLUMNS, row, strict=True)) for row in rows[1:]]
    assert len({record["case_id"] for record in records}) == len(records)
    settings = {(r["mode"], r["matrix"], r["end_gaps"] == "none") for r in records}
    matrices = ("BLOSUM62", "BLOSUM80", "PAM30", "PAM70", "MATCH_MISMATCH")
    assert settings == {
        (mode, matrix, internal)
        for mode in ("GLOBAL", "LOCAL")
        for matrix in matrices
        for internal in (True, False)
    }
    assert any(record["wildcard"] == "X" for record in records)
    for record in records:
        listed = [x for x in record["alignments"].split("|") if x != "none"]
        assert len(listed) == min(int(record["n_optimal"]), 50), record["case_id"]
