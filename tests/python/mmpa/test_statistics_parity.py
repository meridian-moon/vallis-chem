"""Golden tests pinning the store's statistics to the transform statistics.

The DuckDB store's rule-environment statistics and
:func:`vallis.chem.mmpa.compute_transform_statistics` both come from the one
C++ ``summarize_deltas``. These tests reconstruct the exact per-rule-environment
property deltas the store aggregated, summarize the same pairs through
``compute_transform_statistics``, and assert the two agree, so the store's
delta selection and the shared arithmetic cannot drift apart.

Agreement between two callers of one function proves the wiring, not the
numerics. ``test_python_p_value_matches_scipy_oracle`` supplies the other half
by checking the shared p-value against ``scipy.stats`` directly; it skips when
SciPy is missing, which is allowed because SciPy is only a test dependency.
"""

import csv
from pathlib import Path

import pytest

from vallis.chem import mmpa

MMPDB_DIR = Path(__file__).resolve().parents[2] / "data" / "mmpa" / "mmpdb"


def _build_reference_store():
    analyzer = mmpa.Analyzer()
    analyzer.add_molecules_from_smiles_file(MMPDB_DIR / "test_data.smi")
    with (MMPDB_DIR / "test_data.csv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for property_name in ("MW", "MP"):
                value = row.get(property_name)
                if value in (None, "", "*"):
                    continue
                try:
                    analyzer.add_property(row["ID"], property_name, float(value))
                except ValueError:
                    pass
    analyzer.analyze()

    store = mmpa.DuckDBStore()
    store.save_analyzer(analyzer)
    return store


def _supporting_statistics(store, row):
    """Return the stored pairs' deltas and their transform statistics for one row.

    The store aggregates only the pairs whose source and target both carry the
    property, so pairs missing it are skipped here; compute_transform_statistics
    skips the same pairs on its own.
    """
    transform = mmpa.Transform(row.get_transform_smiles())
    deltas = []
    for pair in store.get_pairs_for_rule_environment(row.get_rule_environment_id()):
        transform.add_pair(pair)
        try:
            deltas.append(pair.property_delta(row.get_property_name()))
        except mmpa.MissingPropertyError:
            continue
    statistics = mmpa.compute_transform_statistics([transform], row.get_property_name())
    assert len(statistics) == 1
    return deltas, statistics[0]


def _optional(row, name):
    """Read an optional statistic through its has_/get_ pair, None when unset."""
    return getattr(row, "get_" + name)() if getattr(row, "has_" + name)() else None


def _assert_optional_match(actual, expected):
    if expected is None:
        assert actual is None
    else:
        assert actual is not None
        assert actual == pytest.approx(expected)


def test_cpp_and_python_statistics_match_on_reference_dataset():
    store = _build_reference_store()
    rows = store.get_rule_environment_statistics()
    assert rows, "expected persisted rule-environment statistics"

    compared = 0
    saw_multi_pair = False
    saw_nonzero_variance = False
    saw_p_value = False
    for row in rows:
        deltas, expected = _supporting_statistics(store, row)
        assert len(deltas) == row.get_count()

        if row.get_count() > 1:
            saw_multi_pair = True
        if row.has_std() and row.get_std() > 0.0:
            saw_nonzero_variance = True

        assert row.get_count() == expected.count
        assert row.get_avg() == pytest.approx(expected.avg)
        assert row.get_min() == pytest.approx(expected.min)
        assert row.get_q1() == pytest.approx(expected.q1)
        assert row.get_median() == pytest.approx(expected.median)
        assert row.get_q3() == pytest.approx(expected.q3)
        assert row.get_max() == pytest.approx(expected.max)
        _assert_optional_match(_optional(row, "std"), expected.std)
        _assert_optional_match(_optional(row, "kurtosis"), expected.kurtosis)
        _assert_optional_match(_optional(row, "skewness"), expected.skewness)
        _assert_optional_match(_optional(row, "paired_t"), expected.paired_t)
        # Both sides reach the same C++ function; the SciPy oracle below is
        # what pins that function's numerics.
        _assert_optional_match(_optional(row, "p_value"), expected.p_value)
        if row.has_p_value():
            saw_p_value = True
        compared += 1

    assert compared == len(rows)
    # Guard that the comparison actually exercised the higher moments, not just
    # trivial single-pair environments.
    assert saw_multi_pair
    assert saw_nonzero_variance
    assert saw_p_value


def test_python_p_value_matches_scipy_oracle():
    """Pin the shared C++ p-value against SciPy on the reference dataset.

    The test above compares two callers of one C++ function, so it cannot see
    a drift inside that function. SciPy is the external oracle for it, and is
    required only here: the package never imports SciPy.
    """
    scipy_stats = pytest.importorskip("scipy.stats")

    store = _build_reference_store()
    rows = store.get_rule_environment_statistics()
    assert rows, "expected persisted rule-environment statistics"

    compared = 0
    for row in rows:
        if not row.has_p_value():
            continue
        _, statistics = _supporting_statistics(store, row)
        oracle = float(scipy_stats.t.sf(abs(row.get_paired_t()), row.get_count() - 1) * 2)
        # The worst deviation observed on this dataset is ~1.5e-15 relative;
        # 1e-12 absorbs libm differences across platforms without hiding drift.
        assert statistics.p_value == pytest.approx(oracle, rel=1e-12)
        # The persisted value is that same number, so one oracle pins both.
        assert row.get_p_value() == pytest.approx(oracle, rel=1e-12)
        compared += 1

    assert compared, "expected at least one row with a defined p-value"
