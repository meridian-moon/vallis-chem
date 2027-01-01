"""Layout of the health extension beside the other ``vallis.chem`` extensions."""

import sys
from pathlib import Path

import vallis.chem
from vallis.chem import health

# The shared library: vallis_chem.dll on Windows, libvallis_chem.so or .dylib
# elsewhere. The pattern stops at the dot so that the mmpa store library
# beside it, libvallis_chem_mmpa_store, is not counted as a copy.
LIBRARY_GLOB = "vallis_chem.dll" if sys.platform == "win32" else "libvallis_chem.*"
STORE_GLOB = (
    "vallis_chem_mmpa_store.dll" if sys.platform == "win32" else "libvallis_chem_mmpa_store.*"
)


def test_one_library_copy():
    """Every extension shares the single shared library in ``vallis/chem/``.

    ``_mmpa_ext`` also links the store library, which sits beside it, once.

    A second copy would give a second set of C++ globals, such as io's
    format registry, to whichever extension loaded it.
    """
    package_dir = Path(vallis.chem.__file__).parent

    assert len(list(package_dir.glob(LIBRARY_GLOB))) == 1
    assert len(list(package_dir.glob(STORE_GLOB))) == 1
    for subpackage in (
        "io",
        "health",
        "select",
        "annotation",
        "fingerprint",
        "descriptor",
        "similarity",
        "grid",
        "desalt",
        "geometry",
        "hierarchy",
        "distance",
        "cluster",
        "mmpa",
    ):
        assert list((package_dir / subpackage).glob(LIBRARY_GLOB)) == []
        assert list((package_dir / subpackage).glob(STORE_GLOB)) == []


def test_suite_holds_assessment_from_same_module(crambin):
    """A suite accepts an assessment wrapped by the same extension module."""
    suite = health.Suite("s", "", [health.ClashAssessment()])

    result = suite.run(crambin)

    assert [child.assessment for child in result.children] == ["clashes"]
