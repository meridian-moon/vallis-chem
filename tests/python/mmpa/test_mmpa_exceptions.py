"""Exception classes of ``vallis.chem.mmpa`` and the C++ error mapping."""

import importlib
import subprocess
import sys

import pytest

# Each class and its bases, following the C++ hierarchy in error.h.
# InvalidQueryError is also a ValueError, which oemmpa raised for an invalid
# SMARTS or query.
HIERARCHY = {
    "MMPAError": ("Exception",),
    "InvalidMoleculeError": ("MMPAError",),
    "DuplicateIdError": ("MMPAError",),
    "MissingPropertyError": ("MMPAError",),
    "FragmentationError": ("MMPAError",),
    "RingPerceptionError": ("FragmentationError",),
    "EnvironmentFingerprintError": ("MMPAError",),
    "InvalidQueryError": ("MMPAError", "ValueError"),
    "AnalysisStateError": ("MMPAError",),
    "StorageError": ("MMPAError",),
}


_BUILTIN_BASES = {"Exception": Exception, "ValueError": ValueError}


def _resolve(name):
    from vallis.chem import mmpa

    return _BUILTIN_BASES[name] if name in _BUILTIN_BASES else getattr(mmpa, name)


@pytest.mark.parametrize("name", sorted(HIERARCHY))
def test_exception_hierarchy(name):
    from vallis.chem import mmpa

    cls = getattr(mmpa, name)
    assert cls.__bases__ == tuple(_resolve(base) for base in HIERARCHY[name])
    assert issubclass(cls, Exception)


def test_invalid_query_error_is_a_value_error():
    from vallis.chem import mmpa

    assert issubclass(mmpa.InvalidQueryError, mmpa.MMPAError)
    assert issubclass(mmpa.InvalidQueryError, ValueError)


@pytest.mark.parametrize("name", sorted(HIERARCHY))
def test_exceptions_report_the_module(name):
    """Tracebacks and pickles name the package, not the private proxy."""
    from vallis.chem import mmpa

    assert getattr(mmpa, name).__module__ == "vallis.chem.mmpa"


@pytest.mark.parametrize("name", sorted(HIERARCHY))
def test_all_three_layers_expose_the_same_class(name):
    """Pinning the extension catches an alias that names the wrong class."""
    from vallis.chem import _mmpa as proxy
    from vallis.chem import mmpa

    extension = getattr(importlib.import_module("vallis.chem._mmpa_ext"), name)
    assert getattr(proxy, name) is extension
    assert getattr(mmpa, name) is extension


# Run in a child interpreter: re-importing in this process would leave the
# pytest session holding a stale vallis.chem.mmpa and corrupt later tests.
_REIMPORT_SCRIPT = """
import sys

import vallis.chem
from vallis.chem import mmpa

names = {names!r}
held = {{name: getattr(mmpa, name) for name in names}}

for name in ("vallis.chem.mmpa", "vallis.chem._mmpa", "vallis.chem._mmpa_ext"):
    del sys.modules[name]
    # "from . import _mmpa_ext" in the proxy skips the import while the parent
    # package still holds the attribute, so drop those too.
    delattr(vallis.chem, name.rsplit(".", 1)[1])

from vallis.chem import mmpa as reimported

assert reimported is not mmpa, "vallis.chem.mmpa was not re-imported"
for name in names:
    assert getattr(reimported, name) is held[name], f"{{name}} was replaced by the re-import"

analyzer = reimported.Analyzer()
analyzer.analyze()
try:
    analyzer.query_pairs().where_from_matches("[")
except held["InvalidQueryError"] as exc:
    assert type(exc) is held["InvalidQueryError"], f"raised {{type(exc)!r}}"
else:
    raise AssertionError("an invalid SMARTS did not raise")
"""


def test_exception_classes_survive_reimport():
    """A second run of the %init block must reuse the cached classes."""
    script = _REIMPORT_SCRIPT.format(names=tuple(sorted(HIERARCHY)))
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, f"re-import child exited {result.returncode}:\n{result.stderr}"


def test_invalid_argument_is_value_error():
    from vallis.chem import mmpa

    with pytest.raises(ValueError):
        mmpa.Analyzer("no-such-method")
    # The unknown method is an InvalidQueryError, itself a ValueError, so check a
    # plain std::invalid_argument too: it must arrive as ValueError itself.
    config = mmpa.KramerConfig()
    config.confidence = 2.0
    with pytest.raises(ValueError, match="confidence must be in") as caught:
        config.validate()
    assert type(caught.value) is ValueError


def test_out_of_range_is_key_error():
    from vallis.chem import mmpa

    with pytest.raises(KeyError, match="no-such-id"):
        mmpa.Analyzer().get_stripped_names("no-such-id")


def test_invalid_query_error_is_catchable():
    from vallis.chem import mmpa

    analyzer = mmpa.Analyzer()
    analyzer.analyze()
    query = analyzer.query_pairs()
    with pytest.raises(mmpa.InvalidQueryError, match="invalid SMARTS"):
        query.where_from_matches("[")

