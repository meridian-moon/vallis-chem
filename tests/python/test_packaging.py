"""Packaging metadata covers every Python subpackage."""

import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_setuptools_packages_list_every_subpackage():
    """``python/pyproject.toml`` names each package directory under vallis/chem.

    setuptools leaves out of a wheel any package missing from the list.
    """
    pyproject = tomllib.loads((ROOT / "python" / "pyproject.toml").read_text())
    listed = set(pyproject["tool"]["setuptools"]["packages"])
    package_root = ROOT / "python"
    found = {
        ".".join(init.parent.relative_to(package_root).parts)
        for init in (package_root / "vallis" / "chem").rglob("__init__.py")
        if "_sdk" not in init.parts
    }
    assert listed == found
