"""Packaging metadata covers every Python subpackage."""

import re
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


def test_expected_libraries_agree():
    """The libraries OEShape brings in are in both of the wheel's library lists.

    ``libvallis_chem`` links OEShape for the distance module's ROCS comparison,
    and OEShape loads OEHermite, OEMedChem, OESheffield and OEZap. The Python
    loader learns what to preload from ``VALLIS_CHEM_EXPECTED_LIB_VARS``, and
    the wheel check accepts as missing only ``expected-missing-libs``, so a
    library left out of either fails at import or at the wheel check.
    """
    swig_lists = (ROOT / "swig" / "CMakeLists.txt").read_text()
    match = re.search(r"set\(VALLIS_CHEM_EXPECTED_LIB_VARS\s+([^)]*)\)", swig_lists)
    assert match is not None
    lib_vars = set(match.group(1).split())
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text())
    expected_missing = set(pyproject["tool"]["oe-build"]["expected-missing-libs"])
    for name in ("OESHAPE", "OEHERMITE", "OEMEDCHEM", "OESHEFFIELD", "OEZAP"):
        assert f"{name}_LIBRARY" in lib_vars
        assert f"lib{name.lower()}" in expected_missing
