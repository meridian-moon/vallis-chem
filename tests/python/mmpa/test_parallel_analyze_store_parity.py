import pathlib
import sys

import pytest

from vallis.chem import mmpa

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "tests" / "python" / "mmpa"))

FIXTURE = REPO_ROOT / "tests" / "data" / "mmpa" / "surechembl_mmp_fixture.smi"


def test_saved_store_identical_across_thread_counts(tmp_path):
    # Skip cleanly without the duckdb package. This guard MUST run before
    # importing _duckdb_dump, which imports the `duckdb` module at import time
    # -- otherwise a DuckDB-less environment errors instead of skipping.
    duckdb = pytest.importorskip("duckdb")
    import _duckdb_dump as dump  # type: ignore[import-not-found]

    dumps = {}
    for threads in (1, 8):
        db = tmp_path / f"store-{threads}.duckdb"
        dump.build_store_from_fixture(str(FIXTURE), str(db), with_properties=True, threads=threads)
        con = duckdb.connect(str(db), read_only=True)
        dumps[threads] = dump.dump_all(con)
        con.close()
    for table in dump.TABLES:
        assert dumps[1][table] == dumps[8][table], f"table {table} differs across threads"


def _pair_key(pair):
    return (
        pair.get_source_molecule_id(),
        pair.get_target_molecule_id(),
        pair.get_constant_smiles(),
        pair.get_source_variable_smiles(),
        pair.get_target_variable_smiles(),
    )


def test_up_enumeration_cap_survives_worker_fanout():
    """The cap must propagate to every parallel worker's Fragmenter copy."""
    # Use two stereo-rich molecules to ensure molecule_count > 1, forcing the
    # parallel path. Each molecule creates stereocentres when fragmented.
    molecules = [
        ("OCC(CO)N", "mol1"),
        ("OC(CC(CO)CO)CC(CO)CO", "mol2"),
    ]

    def analyzer(max_up_enumerations):
        result = mmpa.Analyzer()
        result.configure_fragmentation(max_cuts=1, max_up_enumerations=max_up_enumerations)
        for smiles, mol_id in molecules:
            result.add_molecule(smiles, mol_id)
        return result

    # Verify identical pair sets at threads=1 and threads=4 with a permissive
    # cap.
    pair_sets = {}
    for threads in (1, 4):
        permissive = analyzer(100).analyze(threads)

        # Verify we actually used the expected number of workers.
        expected_workers = 1 if threads == 1 else min(threads, len(molecules))
        assert permissive.last_analyze_worker_count() == expected_workers, (
            f"threads={threads}: expected {expected_workers} workers, "
            f"got {permissive.last_analyze_worker_count()}"
        )
        pair_sets[threads] = {_pair_key(pair) for pair in permissive.get_pairs()}

    # Assert the sets are identical and non-empty.
    assert pair_sets[1] == pair_sets[4], (
        "Pair sets differ across threads: cap likely not propagated to workers"
    )
    assert len(pair_sets[1]) > 0, "No pairs produced"

    # Verify that a restrictive cap throws under both thread counts. If the cap
    # weren't propagated to workers, threads=4 would silently use the default (1000)
    # and pass where threads=1 throws.
    for threads in (1, 4):
        restrictive = analyzer(1)
        with pytest.raises(
            mmpa.FragmentationError, match=r"up-enumeration exceeded max_up_enumerations"
        ):
            restrictive.analyze(threads)
