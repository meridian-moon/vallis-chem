"""Tests for scripts/check_wheel.py, run on synthetic wheels."""

from __future__ import annotations

import importlib.util
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("check_wheel", ROOT / "scripts" / "check_wheel.py")
assert SPEC is not None and SPEC.loader is not None
check = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(check)

COMPLETE = [
    "vallis/chem/__init__.py", "vallis/chem/_openeye_runtime.py", "vallis/chem/py.typed",
    "vallis/chem/MolIO/__init__.py", "vallis/chem/MolHealth/__init__.py",
    "vallis/chem/MolHealth/cli/__init__.py",
    "vallis/chem/_MolIO.py", "vallis/chem/_MolHealth.py", "vallis/chem/_build_info.py",
    "vallis/chem/_MolIO_ext.abi3.so", "vallis/chem/_MolHealth_ext.abi3.so",
    "vallis/chem/libvallis_chem.dylib",
    "vallis/chem/_sdk/cmake/VallisChemConfig.cmake",
    "vallis/chem/_sdk/cmake/VallisChemConfigVersion.cmake",
    "vallis/chem/_sdk/swig/openeye_typemaps.i",
    "vallis/chem/_sdk/swig/MolIO.i", "vallis/chem/_sdk/swig/MolHealth.i",
    *(f"vallis/chem/{header}" for header in check.sdk_headers()),
]  # fmt: skip
MAC = "vallis_chem-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
WIN = "vallis_chem-0.1.0-cp311-abi3-win_amd64.whl"
ENTRY_POINTS = "[console_scripts]\nmol_doctor = vallis.chem.MolHealth.cli:main\n"


def make(tmp_path: Path, name: str, files: list[str], entry_points: str = ENTRY_POINTS) -> Path:
    """Write a synthetic wheel holding ``files`` and return its path."""
    wheel = tmp_path / name
    with zipfile.ZipFile(wheel, "w") as archive:
        for file in files:
            archive.writestr(file, "")
        archive.writestr("vallis_chem-0.1.0.dist-info/entry_points.txt", entry_points)
    return wheel


def test_complete_wheel_passes(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE)) == []


@pytest.mark.parametrize(
    "missing",
    ["_sdk/include/vallis/chem/MolIO/read.h", "_sdk/swig/openeye_typemaps.i"],
)
def test_missing_sdk_file_is_reported(tmp_path, missing):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{missing}"]


def test_sdk_headers_cover_the_include_tree():
    headers = check.sdk_headers()
    assert len(headers) == sum(1 for p in (ROOT / "include").rglob("*") if p.is_file())
    assert "_sdk/include/vallis/chem/MolIO/read.h" in headers


def test_missing_source_include_is_a_problem(tmp_path):
    problems = check.check_manifest(make(tmp_path, MAC, COMPLETE), source_root=tmp_path / "none")
    assert len(problems) == 1 and problems[0].startswith("source: source include directory")


def test_missing_library_is_reported(tmp_path):
    files = [f for f in COMPLETE if not f.endswith(".dylib")]
    assert check.check_manifest(make(tmp_path, MAC, files)) == [
        "missing: vallis/chem/libvallis_chem.dylib"
    ]


def test_windows_needs_import_library(tmp_path):
    files = [
        f.replace(".abi3.so", ".pyd").replace("libvallis_chem.dylib", "vallis_chem.dll")
        for f in COMPLETE
    ]
    assert check.check_manifest(make(tmp_path, WIN, files)) == [
        "missing: vallis/chem/_sdk/lib/vallis_chem.lib"
    ]


@pytest.mark.parametrize(
    "extra",
    [
        "vallis/__init__.py", "vallis/chem/liboechem-4.3.0.so", "vallis/chem/oechem-4.3.0.dll",
        "vallis/chem/liboechem.so", "vallis/chem/oechem.dll", "vallis/chem/liboesystem.dylib",
        "openeye/libs/x/liboesystem.dylib", "vallis/chem/openeye/libs/libgeneric.dylib",
        "openeye/libs/x/runtime.dll", "vallis_chem.libs/libz-123.so.1",
        "vallis/chem/.dylibs/libfoo.dylib",
    ],
)  # fmt: skip
def test_forbidden_files_are_reported(tmp_path, extra):
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == [f"forbidden: {extra}"]


def test_openeye_rule_matches_whole_directory_components_only(tmp_path):
    extra = "vallis/chem/openeye_notes.py"
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == []


def test_missing_entry_point_is_reported(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE, entry_points="")) == [
        "entry-point: mol_doctor = vallis.chem.MolHealth.cli:main not declared"
    ]


def test_rpath_problems():
    entries = ["$ORIGIN", "$ORIGIN/../../openeye/libs/x", "/home/runner/oe"]
    assert check.rpath_problems(entries, "$ORIGIN") == ["/home/runner/oe"]


def test_main_exit_codes(tmp_path, capsys):
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE))]) == 0
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE[1:]))]) == 1
    assert check.main([]) == 2


def test_linking_on_the_installed_package():
    # Runs against whatever vallis.chem this interpreter imports (editable or wheel).
    assert check.check_linking("vallis.chem") == []
