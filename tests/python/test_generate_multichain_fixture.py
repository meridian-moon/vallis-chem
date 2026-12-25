"""Tests for scripts/generate_multichain_fixture.py."""

from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_multichain_fixture.py"
MMCIF = ROOT / "tests" / "data" / "mmcif"


def run_generator(source: Path, output: Path) -> subprocess.CompletedProcess[str]:
    """Run the script as a separate process, as a developer would."""
    return subprocess.run(
        [sys.executable, str(SCRIPT), str(source), str(output)],
        capture_output=True,
        text=True,
        check=False,
    )


def test_regeneration_is_byte_identical(tmp_path: Path) -> None:
    # The input is copied so that the output cannot depend on where it lives.
    source = tmp_path / "source.cif.gz"
    source.write_bytes((MMCIF / "1crn.cif.gz").read_bytes())
    output = tmp_path / "fixture.cif"
    result = run_generator(source, output)
    assert result.returncode == 0, result.stderr
    assert output.read_bytes() == (MMCIF / "1crn_multichain.cif").read_bytes()


def test_only_the_chain_ids_of_the_atom_rows_change() -> None:
    with gzip.open(MMCIF / "1crn.cif.gz", "rt", encoding="ascii") as stream:
        before = stream.read().splitlines()
    after = (MMCIF / "1crn_multichain.cif").read_text(encoding="ascii").splitlines()
    header = after[: len(after) - len(before)]
    assert all(line.startswith("# ") for line in header)
    changed = [
        (old, new) for old, new in zip(before, after[len(header) :], strict=True) if old != new
    ]
    assert len(changed) == 327
    for old, new in changed:
        chain = "AA" if int(old.split()[16]) <= 20 else "AB"
        assert new.split() == [chain if v == "A" else v for v in old.split()]


def test_another_entry_is_an_error(tmp_path: Path) -> None:
    output = tmp_path / "fixture.cif"
    result = run_generator(MMCIF / "1bna.cif.gz", output)
    assert result.returncode == 1
    assert "not PDB entry 1CRN" in result.stderr
    assert not output.exists()
