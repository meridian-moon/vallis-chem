"""maeparser and Boost must stay private to ``libvallis_chem``."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

import vallis.chem

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = ROOT / "scripts" / "check_exported_symbols.py"
SPEC = importlib.util.spec_from_file_location("check_exported_symbols", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
check = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(check)


def test_maestro_and_boost_symbols_are_flagged():
    assert check.is_offender("schrodinger::mae::Reader::next(std::string const&)")
    assert check.is_offender("boost::dynamic_bitset<unsigned long>::resize(unsigned long, bool)")
    assert not check.is_offender("vallis::chem::io::MaestroReader::Read(OEChem::OEMol&)")


@pytest.mark.skipif(sys.platform == "win32", reason="a Windows toolchain does not provide nm")
def test_libvallis_chem_exports_no_maeparser_or_boost_symbol():
    package_dir = Path(vallis.chem.__file__).parent
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    library = package_dir / f"libvallis_chem{suffix}"
    assert library.is_file(), f"libvallis_chem is not built at {library}"

    result = subprocess.run(
        [sys.executable, str(SCRIPT), str(library)], capture_output=True, text=True, check=False
    )

    assert result.returncode == 0, result.stdout + result.stderr
