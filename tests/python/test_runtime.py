"""Tests for the shared OpenEye runtime layer in ``vallis.chem``."""

import subprocess
import sys
from pathlib import Path

import pytest
from _openeye_modules import OPENEYE_MODULES


def test_prepare_is_idempotent(monkeypatch):
    """A second ``prepare`` for the same package does no work."""
    import vallis.chem
    from vallis.chem import _openeye_runtime, io

    assert io.formats()
    package_dir = Path(vallis.chem.__file__).parent

    calls = []
    original = _openeye_runtime._load_build_info

    def counting(package):
        calls.append(package)
        return original(package)

    monkeypatch.setattr(_openeye_runtime, "_load_build_info", counting)
    monkeypatch.setattr(_openeye_runtime, "_PREPARED", set(_openeye_runtime._PREPARED))

    _openeye_runtime.prepare("vallis.chem.test_idempotent", package_dir, [])
    _openeye_runtime.prepare("vallis.chem.test_idempotent", package_dir, [])

    assert calls == ["vallis.chem.test_idempotent"]


def _fake_package(tmp_path, source):
    pkg_dir = tmp_path / "pkg"
    pkg_dir.mkdir()
    (pkg_dir / "fake_ext.py").write_text(source)
    (pkg_dir / "libvallis_chem.dylib").write_bytes(b"dummy")
    return pkg_dir


def test_load_cached_extension_loads_from_the_cache(tmp_path, monkeypatch):
    """The module is executed from the cache copy, with the sidecar beside it."""
    from vallis.chem import _openeye_runtime

    pkg_dir = _fake_package(tmp_path, "VALUE = 42\n")
    cache = tmp_path / "cache"
    # Registers the key so that teardown removes whatever the loader adds.
    monkeypatch.setitem(sys.modules, "vallis_fakepkg.fake_ext", None)
    monkeypatch.delitem(sys.modules, "vallis_fakepkg.fake_ext")

    _openeye_runtime._load_cached_extension(
        "vallis_fakepkg", pkg_dir, "fake_ext", pkg_dir / "fake_ext.py", cache
    )

    module = sys.modules["vallis_fakepkg.fake_ext"]
    assert module.VALUE == 42
    assert Path(module.__file__).parent == cache
    assert (cache / "libvallis_chem.dylib").read_bytes() == b"dummy"


def test_load_cached_extension_sets_the_parent_attribute(tmp_path, monkeypatch):
    """The loaded module is reachable as an attribute of its parent package."""
    import types

    from vallis.chem import _openeye_runtime

    pkg_dir = _fake_package(tmp_path, "VALUE = 42\n")
    monkeypatch.setitem(sys.modules, "vallis_fakepkg", types.ModuleType("vallis_fakepkg"))
    monkeypatch.setitem(sys.modules, "vallis_fakepkg.fake_ext", None)
    monkeypatch.delitem(sys.modules, "vallis_fakepkg.fake_ext")

    loaded = _openeye_runtime._load_cached_extension(
        "vallis_fakepkg", pkg_dir, "fake_ext", pkg_dir / "fake_ext.py", tmp_path / "cache"
    )

    assert loaded is sys.modules["vallis_fakepkg.fake_ext"]
    parent = sys.modules["vallis_fakepkg"]
    assert parent.fake_ext is sys.modules["vallis_fakepkg.fake_ext"]


def test_load_cached_extension_reuses_a_module_already_imported(tmp_path, monkeypatch):
    """A module already in ``sys.modules`` is returned and bound to its parent."""
    import types

    from vallis.chem import _openeye_runtime

    pkg_dir = _fake_package(tmp_path, "VALUE = 42\n")
    cache = tmp_path / "cache"
    sentinel = types.ModuleType("vallis_fakepkg.fake_ext")
    parent = types.ModuleType("vallis_fakepkg")
    monkeypatch.setitem(sys.modules, "vallis_fakepkg", parent)
    monkeypatch.setitem(sys.modules, "vallis_fakepkg.fake_ext", sentinel)

    loaded = _openeye_runtime._load_cached_extension(
        "vallis_fakepkg", pkg_dir, "fake_ext", pkg_dir / "fake_ext.py", cache
    )

    assert loaded is sentinel
    assert sys.modules["vallis_fakepkg.fake_ext"] is sentinel
    assert parent.fake_ext is sentinel
    assert not cache.exists() or not any(cache.iterdir())


def test_load_cached_extension_unregisters_a_failed_module(tmp_path, monkeypatch):
    """A module whose import fails does not stay in ``sys.modules``."""
    from vallis.chem import _openeye_runtime

    pkg_dir = _fake_package(tmp_path, 'raise ImportError("boom")\n')
    monkeypatch.setitem(sys.modules, "vallis_fakepkg.fake_ext", None)
    monkeypatch.delitem(sys.modules, "vallis_fakepkg.fake_ext")

    with pytest.raises(ImportError, match="boom"):
        _openeye_runtime._load_cached_extension(
            "vallis_fakepkg", pkg_dir, "fake_ext", pkg_dir / "fake_ext.py", tmp_path / "cache"
        )

    assert "vallis_fakepkg.fake_ext" not in sys.modules


def test_cache_root_uses_xdg(monkeypatch, tmp_path):
    """The alias cache lives in ``$XDG_CACHE_HOME/vallis`` when it is set."""
    from vallis.chem import _openeye_runtime

    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))

    assert _openeye_runtime._user_cache_root() == tmp_path / "vallis"


def test_vallis_is_a_namespace_package():
    """``vallis`` has no ``__init__.py``, so other repositories can extend it."""
    import vallis

    assert vallis.__file__ is None
    assert len(list(vallis.__path__)) >= 1


def test_version():
    """The package version is the one vrzn manages."""
    import vallis.chem

    assert vallis.chem.__version__ == "0.11.0"
    assert vallis.chem.__version_info__ == (0, 11, 0)


def test_vallis_proxies_raise_no_swigpy_deprecation():
    """Only OpenEye's SWIG modules warn about SwigPy types, never vallis-chem's own."""
    import os
    import subprocess

    import vallis.chem

    code = "\n".join(
        [
            "import warnings",
            "with warnings.catch_warnings():",
            "    warnings.filterwarnings(",
            "        'ignore',",
            "        message=r'builtin type (SwigPyPacked|SwigPyObject|swigvarlink) '",
            "        r'has no __module__ attribute',",
            "        category=DeprecationWarning,",
            "    )",
            f"    from openeye import {', '.join(OPENEYE_MODULES)}",
            "import vallis.chem.io, vallis.chem.health",
        ]
    )
    env = dict(os.environ)
    package_root = str(Path(vallis.chem.__file__).resolve().parents[2])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [package_root, env.get("PYTHONPATH")]))
    completed = subprocess.run(
        [sys.executable, "-W", "error::DeprecationWarning", "-c", code],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "has no __module__ attribute" not in completed.stderr


_READ_WITH_GEMMI = """
import sys
import vallis.chem
import gemmi

for path in sys.argv[1:]:
    structure = gemmi.read_structure(path)
    assert structure.cell.a > 1.0
    assert structure.find_spacegroup() is not None
"""


def test_gemmi_reads_structures_after_vallis_chem_is_imported():
    """The gemmi inside OpenEye's libraries does not replace the package's own."""
    pytest.importorskip("gemmi")
    data = Path(__file__).parents[1] / "data"
    # A process of its own: an abort would take the test run with it.
    finished = subprocess.run(
        [sys.executable, "-c", _READ_WITH_GEMMI, str(data / "1A6M.pdb"), str(data / "1CBN.pdb")],
        capture_output=True, text=True, timeout=120, check=False)
    assert finished.returncode == 0, finished.stderr


def test_openeye_libraries_are_not_loaded_globally(monkeypatch, tmp_path):
    """Their symbols must not be found by the other extensions of the process."""
    import ctypes

    from vallis.chem import _openeye_runtime

    library = tmp_path / "liboechem.so"
    library.touch()
    modes = []
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(ctypes, "CDLL",
                        lambda path, mode=ctypes.DEFAULT_MODE: modes.append(mode))
    monkeypatch.setattr(_openeye_runtime, "_is_shared", lambda build_info: True)
    monkeypatch.setattr(_openeye_runtime, "_build_expected_libs", lambda build_info: [library.name])
    monkeypatch.setattr(_openeye_runtime, "_find_openeye_runtime_lib_dir",
                        lambda expected: str(tmp_path))

    _openeye_runtime._preload_shared_libs(None, [])

    assert modes == [ctypes.RTLD_LOCAL]
