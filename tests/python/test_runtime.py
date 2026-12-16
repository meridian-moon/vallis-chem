"""Tests for the shared OpenEye runtime layer in ``vallis.chem``."""

import sys
from pathlib import Path


def test_prepare_is_idempotent():
    """A second ``prepare`` for the same package changes nothing."""
    import vallis.chem
    from vallis.chem import MolIO, _openeye_runtime

    assert MolIO.formats()
    package_dir = Path(vallis.chem.__file__).parent
    extension = sys.modules["vallis.chem._MolIO_ext"]

    _openeye_runtime.prepare("vallis.chem", package_dir, ["_MolIO_ext"])
    _openeye_runtime.prepare("vallis.chem", package_dir, ["_MolIO_ext"])

    assert sys.modules["vallis.chem._MolIO_ext"] is extension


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
