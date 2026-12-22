"""Lifetime guards for ``Calculator.calculate_batch`` over Python inputs.

``calculate_batch`` releases the GIL and computes descriptors on worker
threads. Lazy sequences whose ``__getitem__`` mints a fresh molecule proxy per
call keep no reference to it, so the binding must not hold borrowed pointers
to those proxies. The iterable producer copies each molecule while it holds the
GIL, so the worker threads never touch a Python-owned molecule; these tests
guard that contract.

The use-after-free RED signal is inherently unreliable -- freed memory is not
always reused before the read, so a broken build may still pass intermittently.
These tests are therefore a permanent guard and a documented reproduction of the
lazy-sequence lifetime contract rather than a deterministic crash detector.
"""

import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _build_calculator():
    """Build an OpenEye-property calculator.

    The OpenEye property source is used because it is fast and exposes a stable
    ``MolecularWeight`` column for value assertions.
    """
    from vallis.chem import descriptor

    return descriptor.Calculator([descriptor.PropertySource()])


def _mol(smiles):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


class LazyMolSequence:
    """Sequence that constructs a fresh molecule per ``__getitem__`` call.

    No reference to the produced molecule is retained, so the reference the
    typemap obtains from ``PySequence_GetItem`` is the only strong reference to
    the proxy. This is the case the borrowed-pointer lifetime fix must handle.
    """

    def __init__(self, smiles_list):
        self._smiles = list(smiles_list)

    def __len__(self):
        return len(self._smiles)

    def __getitem__(self, index):
        if index >= len(self._smiles):
            raise IndexError(index)
        return _mol(self._smiles[index])


# Ethanol and benzene exact molecular weights from the OpenEye property source.
_EXPECTED_MW = pytest.approx([46.04186481399999, 78.046950192])


def test_calculate_batch_over_lazy_sequence():
    """A lazy sequence whose items are freed unless the typemap holds them."""
    calc = _build_calculator()

    batch = calc.calculate_batch(LazyMolSequence(["CCO", "c1ccccc1"]))

    assert batch.size == 2
    assert "MolecularWeight" in batch.schema
    assert batch.float_column("MolecularWeight").tolist() == _EXPECTED_MW


def test_calculate_batch_over_list_control():
    """Control: a plain list holds its own references and must also work."""
    calc = _build_calculator()

    batch = calc.calculate_batch([_mol("CCO"), _mol("c1ccccc1")])

    assert batch.size == 2
    assert "MolecularWeight" in batch.schema
    assert batch.float_column("MolecularWeight").tolist() == _EXPECTED_MW


def test_calculate_batch_bad_element_still_raises():
    """A non-molecule element must raise TypeError without leaking references."""
    calc = _build_calculator()

    with pytest.raises(TypeError, match="OEMolBase"):
        calc.calculate_batch([_mol("CCO"), object()])


# Child program driving calculate_batch with a sequence that reports a length no
# allocation can satisfy. Kept in a subprocess because an earlier binding reserved
# that length, so std::vector::reserve threw std::length_error out of the SWIG
# wrapper, which aborts the interpreter (SIGABRT / exit 134) and would otherwise
# kill the whole pytest run instead of surfacing as a distinguishable failure.
_OVERSIZED_CHILD = """
import sys

from vallis.chem import descriptor


class OversizedSequence:
    \"\"\"Sequence whose __len__ overflows any allocation the typemap attempts.\"\"\"

    def __len__(self):
        return sys.maxsize

    def __getitem__(self, index):
        raise IndexError(index)


calc = descriptor.Calculator([descriptor.PropertySource()])

try:
    batch = calc.calculate_batch(OversizedSequence())
except (TypeError, ValueError, MemoryError, RuntimeError, OverflowError) as exc:
    print("CAUGHT", type(exc).__name__)
    sys.exit(0)
except BaseException as exc:  # noqa: BLE001 - report any other Python-level error
    print("OTHER", type(exc).__name__)
    sys.exit(0)
print("EMPTY" if batch.size == 0 else "ROWS")
sys.exit(0 if batch.size == 0 else 1)
"""


def test_calculate_batch_oversized_sequence_does_not_abort():
    """An oversized __len__ must never abort the process.

    A bad length once reached ``std::vector::reserve`` and threw
    ``std::length_error`` straight out of the SWIG wrapper, aborting the
    interpreter (``libc++abi: terminating due to uncaught exception``, exit 134).
    ``calculate_batch`` now iterates its input and never reads ``__len__``, so
    this sequence, whose first ``__getitem__`` raises ``IndexError``, gives an
    empty batch. A catchable Python exception is also acceptable; an abort is not.
    """
    import vallis.chem

    # The child imports the package this test imported, which is the installed
    # wheel in CI; the checkout's python/ directory has no built extensions there.
    package_root = str(Path(vallis.chem.__file__).resolve().parents[2])
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [package_root, env.get("PYTHONPATH")]))

    result = subprocess.run(
        [sys.executable, "-c", _OVERSIZED_CHILD],
        capture_output=True,
        text=True,
        env=env,
    )

    combined = result.stdout + result.stderr

    # Core property: the child did not abort via SIGABRT (exit 134 / -6) and did
    # not terminate through an uncaught C++ exception.
    assert result.returncode != -signal.SIGABRT, combined
    assert result.returncode != 134, combined
    assert "libc++abi" not in combined, combined
    assert "terminating due to uncaught exception" not in combined, combined

    # The child either built an empty batch or raised a catchable Python
    # exception; it never trusted the nonsense length.
    assert result.returncode == 0, combined
    assert ("EMPTY" in combined) or ("CAUGHT" in combined) or ("OTHER" in combined), combined
