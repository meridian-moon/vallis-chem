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


def test_license_expression_includes_rdkit_bsd():
    """Both ``pyproject.toml`` files declare RDKit's BSD-3-Clause beside MIT.

    ``src/mmpa/ring_perception.cpp`` is derived from RDKit and stays under
    BSD-3-Clause, so the wheel's license expression and license files have to
    carry it.
    """
    root = tomllib.loads((ROOT / "pyproject.toml").read_text())
    python = tomllib.loads((ROOT / "python" / "pyproject.toml").read_text())
    assert root["project"]["license"] == "MIT AND BSD-3-Clause"
    assert python["project"]["license"] == "MIT AND BSD-3-Clause"
    rdkit = Path("LICENSES/RDKit-BSD-3-Clause.txt")
    assert (ROOT / rdkit).is_file()
    assert any(rdkit.match(pattern) for pattern in root["project"]["license-files"])
