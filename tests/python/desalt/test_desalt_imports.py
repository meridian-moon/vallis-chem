"""Import behavior, public names and exception classes of ``vallis.chem.desalt``."""

import importlib
import subprocess
import sys

import pytest

EXCEPTION_NAMES = ["DesaltError", "PatternFileError", "InvalidPatternError"]


def test_import_does_not_load_openeye_runtime_modules():
    """Importing vallis.chem.desalt imports no openeye module."""
    # A fresh interpreter, because this one has imported openeye already.
    code = (
        "import sys, vallis.chem.desalt; "
        'print(sorted(m for m in sys.modules if m.startswith("openeye")))'
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "[]"


def test_all_is_exact():
    """__all__ lists exactly the public names, in order."""
    from vallis.chem import desalt

    assert desalt.__all__ == [
        "Desalter",
        "DesaltResult",
        "DesaltError",
        "PatternFileError",
        "InvalidPatternError",
    ]


def test_exception_hierarchy():
    from vallis.chem import desalt

    assert desalt.DesaltError.__base__ is Exception
    assert desalt.PatternFileError.__base__ is desalt.DesaltError
    assert desalt.InvalidPatternError.__base__ is desalt.DesaltError


@pytest.mark.parametrize("name", [*EXCEPTION_NAMES, "DesaltResult"])
def test_module_is_the_public_package(name):
    """Tracebacks and pickles name the package, not the private proxy."""
    from vallis.chem import desalt

    assert getattr(desalt, name).__module__ == "vallis.chem.desalt"


@pytest.mark.parametrize("name", EXCEPTION_NAMES)
def test_all_three_layers_expose_the_same_class(name):
    """Pinning the extension catches an alias that names the wrong class."""
    from vallis.chem import _desalt as proxy
    from vallis.chem import desalt

    extension = getattr(importlib.import_module("vallis.chem._desalt_ext"), name)
    assert getattr(proxy, name) is extension
    assert getattr(desalt, name) is extension


# Run in a child interpreter: re-importing in this process would leave the
# pytest session holding a stale vallis.chem.desalt and corrupt later tests.
_REIMPORT_SCRIPT = """
import sys

import vallis.chem
from vallis.chem import desalt

names = ("DesaltError", "PatternFileError", "InvalidPatternError")
held = {name: getattr(desalt, name) for name in names}

for name in ("vallis.chem.desalt", "vallis.chem._desalt", "vallis.chem._desalt_ext"):
    del sys.modules[name]
    # "from . import _desalt_ext" in the proxy skips the import while the parent
    # package still holds the attribute, so drop those too.
    delattr(vallis.chem, name.rsplit(".", 1)[1])

from vallis.chem import desalt as reimported

assert reimported is not desalt, "vallis.chem.desalt was not re-imported"
for name in names:
    assert getattr(reimported, name) is held[name], f"{name} was replaced by the re-import"

try:
    reimported.Desalter("/no/such/file")
except held["PatternFileError"] as exc:
    assert type(exc) is held["PatternFileError"], f"raised {type(exc)!r}"
else:
    raise AssertionError("Desalter did not raise")
"""


def test_exception_classes_survive_a_re_import():
    """A second run of the %init block must reuse the cached classes."""
    result = subprocess.run(
        [sys.executable, "-c", _REIMPORT_SCRIPT],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, f"re-import child exited {result.returncode}:\n{result.stderr}"
