"""Assert the typed exception hierarchy survives SWIG regeneration.

Each name has to traverse five layers: a C global, a %init binding on the
extension module, a %pythoncode alias onto the SWIG proxy, the %exception
raise site, and the package re-export. A break in any one of them shows up
here.
"""

from __future__ import annotations

import importlib
import subprocess
import sys

import pytest

from vallis.chem import grid

EXCEPTION_NAMES = ["GridError", "CellError", "SymOpError"]
ALL_EXCEPTION_NAMES = [*EXCEPTION_NAMES, "Error"]


def test_base_exception_is_exported() -> None:
    assert issubclass(grid.Error, Exception)


@pytest.mark.parametrize("name", EXCEPTION_NAMES)
def test_exception_is_exported_and_parented(name: str) -> None:
    cls = getattr(grid, name)
    assert issubclass(cls, grid.Error)
    assert issubclass(cls, Exception)
    assert cls.__base__ is grid.Error


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_exception_is_in_dunder_all(name: str) -> None:
    assert name in grid.__all__


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_exception_is_not_a_value_error(name: str) -> None:
    """These do not collapse into ValueError.

    Pinning this stops anyone reintroducing the old behavior as a
    backwards-compatibility shim, which the project has ruled out.
    """
    assert not issubclass(getattr(grid, name), ValueError)


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_all_three_layers_expose_the_same_class(name: str) -> None:
    """The class is created on the extension module and must survive two hops.

    %pythoncode aliases it onto the SWIG proxy and __init__.py re-exports from
    the proxy. Comparing only the package against the proxy is tautological --
    the package imports from the proxy. Pinning the extension too is what
    catches an alias typo such as ``CellError = _grid_ext.GridError``.
    """
    from vallis.chem import _grid as proxy

    extension_module = importlib.import_module("vallis.chem._grid_ext")

    extension = getattr(extension_module, name)
    assert getattr(proxy, name) is extension
    assert getattr(grid, name) is extension


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_exception_module_is_the_public_package(name: str) -> None:
    """The dotted name given to PyErr_NewException is what tracebacks show."""
    assert getattr(grid, name).__module__ == "vallis.chem.grid"


def test_concrete_exceptions_are_distinct_classes() -> None:
    """Two names bound to one class would silently restore the ambiguity."""
    classes = {getattr(grid, name) for name in EXCEPTION_NAMES}
    assert len(classes) == len(EXCEPTION_NAMES)


def test_grid_error_is_raised_with_its_own_type(tmp_path) -> None:
    """A map file that does not exist is a GridError, not a bare RuntimeError."""
    with pytest.raises(grid.GridError) as excinfo:
        grid.read_map(str(tmp_path / "missing.ccp4"))
    assert type(excinfo.value) is grid.GridError


def test_symop_error_is_raised_with_its_own_type() -> None:
    """Each typed arm of %exception needs its own live raise.

    Without this, transposing two arms so the wrong global reaches
    PyErr_SetString would leave the whole file green.
    """
    with pytest.raises(grid.SymOpError) as excinfo:
        grid.parse_symop("not a symop")
    assert type(excinfo.value) is grid.SymOpError
    assert "exactly 3 components" in str(excinfo.value)


# Run in a child interpreter: re-importing in this process would leave the
# pytest session holding a stale vallis.chem.grid and corrupt every later test.
_REIMPORT_SCRIPT = """
import sys

import vallis.chem
from vallis.chem import grid

held = grid.SymOpError
held_base = grid.Error

for name in ("vallis.chem.grid", "vallis.chem._grid", "vallis.chem._grid_ext"):
    del sys.modules[name]
    # "from . import _grid_ext" in the proxy skips the import while the parent
    # package still holds the attribute, so drop those too.
    delattr(vallis.chem, name.rsplit(".", 1)[1])

from vallis.chem import grid as reimported

assert reimported is not grid, "vallis.chem.grid was not re-imported"
assert reimported.SymOpError is held, "SymOpError was replaced by the re-import"
assert reimported.Error is held_base, "Error base was replaced"

try:
    reimported.SymOp.parse("not a symop")
except held as exc:
    assert type(exc) is held, "raised %r, expected %r" % (type(exc), held)
else:
    raise AssertionError("SymOp.parse did not raise")
"""


def test_exception_classes_survive_a_re_import() -> None:
    """A second run of the %init block must reuse the cached classes.

    SWIG emits %init into a Py_mod_exec slot, and the generated PyModuleDef
    sets ``m_size`` to 0, so CPython may run that slot more than once per
    process -- dropping the grid keys from ``sys.modules`` and importing
    again is enough to do it. While %init minted a fresh class on every run it
    left already-imported code holding superseded objects, so an
    ``except SymOpError`` bound before the re-import stopped catching what
    %exception raised. Identity is checked first, then a live raise, because
    the caught-or-not behavior is the part that actually broke.
    """
    result = subprocess.run(
        [sys.executable, "-c", _REIMPORT_SCRIPT],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, f"re-import child exited {result.returncode}:\n{result.stderr}"
