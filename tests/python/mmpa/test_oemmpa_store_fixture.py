"""A store built by oemmpa 6.0.0 opens and reads with the results oemmpa gave.

The fixture was built by oemmpa 6.0.0's ``oemmpa build`` from
``mmpa_smiles.smi`` and ``mmpa_properties.csv`` (property ``pIC50``), and its
expected JSON is what oemmpa 6.0.0 read from it, written by
``scripts/migration/check_store_compat.py --snapshot <store> --package oemmpa
--pair-limit 20``. This test reads the store through the same function with
vallis-chem, so the two sides cannot be computed differently.
"""

import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = REPO_ROOT / "tests" / "data" / "mmpa"
STORE = DATA_DIR / "oemmpa-6.0.0-store.duckdb"
EXPECTED = DATA_DIR / "oemmpa-6.0.0-store.expected.json"
PAIR_LIMIT = 20

sys.path.insert(0, str(REPO_ROOT / "scripts" / "migration"))
check_store_compat = importlib.import_module("check_store_compat")

# Opens the store read-only, says so, and prints its pair count only once the
# parent answers, which it does after both readers have opened the store: the
# two read-only handles are then open at the same time.
_READER = """
import sys
from vallis.chem import mmpa

store = mmpa.open_store(sys.argv[1], read_only=True)
print("opened", flush=True)
sys.stdin.readline()
print(len(store.get_pairs()), flush=True)
"""


def _expected():
    return json.loads(EXPECTED.read_text(encoding="utf-8"))


def test_reads_an_oemmpa_store():
    snapshot = check_store_compat.read_snapshot("vallis", STORE, pair_limit=PAIR_LIMIT)

    assert check_store_compat.differences(_expected(), snapshot) == []


def test_two_readers_at_once():
    readers = [
        subprocess.Popen(
            [sys.executable, "-c", _READER, str(STORE)],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        for _ in range(2)
    ]
    try:
        # Both must have the store open before either is let go.
        opened = [reader.stdout.readline().strip() for reader in readers]
        outputs = [reader.communicate("go\n", timeout=120) for reader in readers]
    finally:
        for reader in readers:
            if reader.poll() is None:
                reader.kill()

    assert opened == ["opened", "opened"], [stderr for _, stderr in outputs]
    assert [reader.returncode for reader in readers] == [0, 0]
    expected_pairs = _expected()["summary"]["pairs"]
    assert [stdout.strip() for stdout, _ in outputs] == [str(expected_pairs)] * 2
