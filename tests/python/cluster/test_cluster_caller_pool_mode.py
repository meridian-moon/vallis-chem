"""A cluster entry point that raises while the caller's pool mode keeps the GIL.

``tests/python/distance/test_caller_pool_mode.py`` tests how the extensions
read the memory-pool mode from the caller's ``openeye.oechem``. The test here
raises from a cluster entry point under VALLIS_POOL_SCOPED_CALL while a stub
module reports an unsafe mode, so the wrapper keeps the GIL and its catch
clause must not restore a thread state it never saved. The stub changes only
what the extensions read; OpenEye's own pool keeps its default mode, so the
call is safe in this process.
"""

import sys
import types

import pytest

from vallis.chem import _cluster as native
from vallis.chem import _distance

_KEY = "openeye.oechem"


def _returning(value):
    module = types.ModuleType(_KEY)
    module.OEGetMemPoolMode = lambda: value  # pyright: ignore[reportAttributeAccessIssue]
    return module


def _keep_the_gil(monkeypatch):
    """Make the GIL macros read mode 8, UnboundedCache, and keep the GIL."""
    monkeypatch.setitem(sys.modules, _KEY, _returning(8))
    assert _distance._caller_pool_mode() == 8


def test_butina_raises_and_recovers_under_an_unsafe_mode(monkeypatch):
    """VALLIS_POOL_SCOPED_CALL's std::invalid_argument clause, reached with the
    GIL kept, raises ValueError and leaves the interpreter usable."""
    storage = _distance.DenseStorage(4)
    for (i, j), distance in {(0, 1): 0.1, (0, 2): 0.9, (0, 3): 0.9,
                             (1, 2): 0.9, (1, 3): 0.9, (2, 3): 0.1}.items():
        storage.set(i, j, distance)

    _keep_the_gil(monkeypatch)
    refused = native.ButinaOptions()
    refused.distance_threshold = -1.0
    with pytest.raises(ValueError, match="Butina distance threshold must be non-negative"):
        native.butina(storage, refused)

    options = native.ButinaOptions()
    options.distance_threshold = 0.5
    assert list(native.butina(storage, options).labels) == [1, 1, 0, 0]
