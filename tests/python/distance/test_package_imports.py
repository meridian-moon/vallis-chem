"""Package import behavior tests."""

import subprocess
import sys


def test_import_does_not_load_openeye_runtime_modules():
    """Importing vallis.chem.distance does not import openeye.libs or openeye.oechem.

    A fresh interpreter, because this test session imported OpenEye long ago.
    vallis.chem prepares the OpenEye runtime from its own build record, so
    no fake ``openeye`` package is needed to show that nothing imports it.
    """
    code = (
        "import sys\n"
        "import vallis.chem.distance\n"
        "loaded = sorted(m for m in sys.modules if m == 'openeye' "
        "or m.startswith('openeye.'))\n"
        "assert not loaded, loaded\n"
    )
    result = subprocess.run([sys.executable, "-c", code],
                            capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
