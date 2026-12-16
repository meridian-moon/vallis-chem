"""Tests for the wheel post-processing steps of ``scripts/build_python.py``."""

import importlib.util
import subprocess
import zipfile
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "build_python.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("build_python_under_test", SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


bp = _load_script()


@pytest.fixture
def wheel(tmp_path):
    path = tmp_path / "vallis_chem-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("vallis/chem/a.abi3.so", b"so")
        zf.writestr("vallis/chem/libb.dylib", b"dylib")
        zf.writestr("vallis/chem/c.py", "x = 1\n")
    return path


@pytest.fixture
def calls(monkeypatch):
    """Record each subprocess command; a codesign of ``libb.dylib`` fails."""
    recorded: list[list[str]] = []

    def fake_run(cmd, *args, **kwargs):
        recorded.append(list(cmd))
        failed = str(cmd[-1]).endswith("libb.dylib")
        return subprocess.CompletedProcess(
            cmd, 1 if failed else 0, stdout="", stderr=""
        )

    monkeypatch.setattr(bp.subprocess, "run", fake_run)
    return recorded


def test_reports_only_failing_binaries(wheel, calls):
    assert bp.verify_macos_signatures(wheel) == ["vallis/chem/libb.dylib"]
    assert all(cmd[:3] == ["codesign", "--verify", "--strict"] for cmd in calls)
    assert len(calls) == 2  # c.py is not checked


def test_none_strategy_leaves_the_wheel_alone(wheel):
    before = wheel.read_bytes()
    config = {"package-name": "vallis_chem", "rpath-strategy": "none"}
    assert bp.fix_rpath_and_sign(wheel, {"PLATFORM": "x"}, config) == wheel
    assert wheel.read_bytes() == before


def test_delocate_excludes_configured_libraries(tmp_path, wheel, monkeypatch):
    (tmp_path / "dist").mkdir()
    recorded: list[list[str]] = []

    def fake_run(cmd, *args, **kwargs):
        recorded.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(bp.subprocess, "run", fake_run)
    bp.run_delocate(
        tmp_path,
        "python",
        wheel,
        {"PLATFORM": "x"},
        {"package-name": "vallis_bio", "delocate-exclude": ["libvallis_chem"]},
    )
    cmd = next(c for c in recorded if "delocate.cmd.delocate_wheel" in c)
    assert cmd[cmd.index("--exclude") + 1] == "libvallis_chem"
    # The bare @loader_path rpath is not "sanitary" to delocate and would be
    # deleted from the extensions without this flag.
    assert "--no-sanitize-rpaths" in cmd


def test_vallis_chem_requirement_resolves_to_its_namespace_package(
    tmp_path, monkeypatch
):
    (tmp_path / "pyproject.toml").write_text(
        "[build-system]\n"
        'requires = ["scikit-build-core", "vallis-chem==0.1.0"]\n'
        'build-backend = "scikit_build_core.build"\n'
    )
    scripts: list[str] = []

    def fake_run(cmd, *args, **kwargs):
        scripts.append(cmd[-1])
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(bp.subprocess, "run", fake_run)
    assert bp.check_build_backend_available(tmp_path, "python")
    # There is no top-level ``vallis_chem`` module: the package is the PEP 420
    # namespace ``vallis.chem``.
    assert "'vallis.chem'" in scripts[0]
    assert "'vallis_chem'" not in scripts[0]
