"""SWIG accepts None as a null ``self``. Every wrapped accessor, method and
destructor refuses it with TypeError: getters and methods would otherwise
read through a null pointer, and setters and destructors would return
silently. Run in a child process, since the failure this guards against is a
crash."""

import subprocess
import sys

import pytest

_CALLS = {
    "getter": "n.PDistOptions.num_threads.fget(None)",
    "setter": "n.PDistOptions.num_threads.fset(None, 3)",
    "method": "n.DenseStorage.finalize(None)",
    "const method": "n.DenseStorage.get(None, 0, 1)",
    # The module wraps no overloaded method, so the overload dispatcher is
    # reached through the one overloaded function, whose comparison is a
    # reference. The dispatcher refuses None before any overload runs.
    "overloaded method": "n._pdist(None, n.DenseStorage(3))",
    "destructor": "n._distance_ext.delete_DenseStorage(None)",
}


@pytest.mark.parametrize("label", sorted(_CALLS))
def test_a_none_self_is_refused(label):
    script = (
        "from vallis.chem import _distance as n\n"
        "try:\n"
        f"    {_CALLS[label]}\n"
        "except Exception as e:\n"
        "    print('raised', type(e).__name__, e)\n"
        "else:\n"
        "    print('returned')\n")
    result = subprocess.run([sys.executable, "-X", "faulthandler", "-c", script],
                            capture_output=True, text=True, timeout=120,
                            check=False)
    report = (result.returncode, result.stdout, result.stderr[-2000:])
    assert result.returncode == 0, report
    assert result.stdout.startswith("raised TypeError"), report
    expected = ("Wrong number or type of arguments for overloaded function"
                if label == "overloaded method" else "invalid null reference")
    assert expected in result.stdout, report
