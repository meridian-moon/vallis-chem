"""Packaging metadata covers every Python subpackage, the wheel's library
lists agree, and the mmpa headers link as DLLs.
"""

import re
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]

# Headers that the store library and the _mmpa extension compile into DLLs of
# their own, which link libvallis_chem.
_DLL_BOUNDARY_HEADER_DIRS = ("include/vallis/chem/mmpa",)

_COMMENT_OR_LITERAL = re.compile(
    r"//[^\n]*|/\*.*?\*/|\"(?:\\.|[^\"\\\n])*\"|'(?:\\.|[^'\\\n])*'", re.DOTALL
)
_EXTERN = re.compile(r"\bextern\b\s*(\"C(?:\+\+)?\")?\s*([^;{]*)([;{])")
# A function declarator: a name, then one parameter list at the end.
_FUNCTION_DECLARATOR = re.compile(r"\b\w+\s*\([^()]*\)\s*(?:const\s*)?(?:noexcept\s*)?$")


def _code_only(source: str) -> str:
    """Drop comments and empty every literal but a linkage name (``"C"``)."""

    def blank(match: re.Match[str]) -> str:
        text = match[0]
        if text.startswith("/"):
            return " "
        if text in ('"C"', '"C++"'):
            return text
        return text[0] * 2

    return _COMMENT_OR_LITERAL.sub(blank, source)


def _extern_variables(source: str) -> list[str]:
    """Return the ``extern`` variable declarations of a C++ source text.

    Linkage blocks (``extern "C" {``), extern templates and extern functions
    are left out.
    """
    found = []
    for match in _EXTERN.finditer(_code_only(source)):
        declaration = " ".join(match[2].split())
        if match[3] == "{" or declaration.startswith("template"):
            continue
        if _FUNCTION_DECLARATOR.search(declaration):
            continue
        found.append(declaration)
    return found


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
    """The wheel's manifest declares RDKit's BSD-3-Clause beside MIT.

    ``src/mmpa/ring_perception.cpp`` is derived from RDKit and stays under
    BSD-3-Clause, so the wheel's license expression and license files have to
    carry it. The license is a root-only field
    (``tests/python/distance/test_dependency_pins.py``), so the editable
    install's ``python/pyproject.toml`` declares none.
    """
    root = tomllib.loads((ROOT / "pyproject.toml").read_text())
    python = tomllib.loads((ROOT / "python" / "pyproject.toml").read_text())
    assert root["project"]["license"] == "MIT AND BSD-3-Clause"
    assert "license" not in python["project"]
    rdkit = Path("LICENSES/RDKit-BSD-3-Clause.txt")
    assert (ROOT / rdkit).is_file()
    assert any(rdkit.match(pattern) for pattern in root["project"]["license-files"])


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("extern const char* const NAME;", ["const char* const NAME"]),
        ("extern const double TABLE[7][86];", ["const double TABLE[7][86]"]),
        ('extern "C" int counter;', ["int counter"]),
        ("extern void (*callback)(int);", ["void (*callback)(int)"]),
        ('extern "C" {\nvoid probe(int value);\n}', []),
        ("extern int compute(int value) noexcept;", []),
        ("extern template class std::vector<int>;", []),
        ("// extern const char* const NAME;\n/* extern int x; */", []),
        ('const char* text = "extern int x;";', []),
        ('inline constexpr char NAME[] = "[*:1][H]";', []),
    ],
)
def test_extern_variables_reads_declarations_not_comments_or_blocks(source, expected):
    assert _extern_variables(source) == expected


def test_mmpa_headers_declare_no_extern_variables():
    """No header of the mmpa DLLs declares a variable it defines elsewhere.

    The store library and the _mmpa extension are DLLs of their own that link
    libvallis_chem. Windows imports data from a DLL only through
    ``__declspec(dllimport)``, which WINDOWS_EXPORT_ALL_SYMBOLS does not
    supply, so an ``extern`` variable defined in libvallis_chem leaves them
    with an unresolved symbol on Windows only. A constant is defined in its
    header instead (``inline constexpr``), giving each DLL its own copy.
    """
    offenders = []
    for directory in _DLL_BOUNDARY_HEADER_DIRS:
        for header in sorted((ROOT / directory).rglob("*.h")):
            for declaration in _extern_variables(header.read_text()):
                offenders.append(f"{header.relative_to(ROOT)}: extern {declaration}")
    assert (ROOT / _DLL_BOUNDARY_HEADER_DIRS[0]).is_dir()
    assert offenders == []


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
