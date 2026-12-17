"""Tests for the shared OpenEye runtime layer in ``vallis.chem``."""

import sys
from pathlib import Path

import pytest


def test_prepare_is_idempotent(monkeypatch):
    """A second ``prepare`` for the same package does no work."""
    import vallis.chem
    from vallis.chem import MolIO, _openeye_runtime

    assert MolIO.formats()
    package_dir = Path(vallis.chem.__file__).parent
    extension = sys.modules["vallis.chem._MolIO_ext"]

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
    assert sys.modules["vallis.chem._MolIO_ext"] is extension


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
    """The package version starts at 0.1.0."""
    import vallis.chem

    assert vallis.chem.__version__ == "0.1.0"
    assert vallis.chem.__version_info__ == (0, 1, 0)
