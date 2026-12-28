"""Tests for the optional kramer field and byte-for-byte gating.

Without an uncertainty the statistics are exactly oemmpa's historical columns;
with one, each covered row carries a :class:`KramerResult` in ``kramer``,
which replaces oemmpa's uncertainty wrapper types. The overlay is C++, so
none of these tests needs SciPy.
"""

import sys

import pytest

from vallis.chem import mmpa

BASE_COLUMNS = (
    "transform",
    "property",
    "count",
    "avg",
    "std",
    "kurtosis",
    "skewness",
    "min",
    "q1",
    "median",
    "q3",
    "max",
    "paired_t",
    "p_value",
)


def _analyzer():
    analyzer = mmpa.Analyzer()
    rows = [
        ("Cc1ccccc1", "tol", 6.0),
        ("Oc1ccccc1", "phenol", 7.0),
        ("Cc1ccccn1", "methyl_pyridine", 5.0),
        ("Oc1ccccn1", "hydroxy_pyridine", 8.0),
    ]
    for smiles, mid, val in rows:
        analyzer.add_molecule(smiles, id=mid)
        analyzer.add_property(mid, "pIC50", val)
    analyzer.analyze()
    return analyzer


def _row(transform, property_name, values):
    """A statistics row with the count, mean and sample std of ``values``.

    oemmpa built these with ``TransformStatisticsResult.from_values``; the
    overlay reads only these three statistics.
    """
    count = len(values)
    avg = sum(values) / count
    std = (sum((value - avg) ** 2 for value in values) / (count - 1)) ** 0.5
    return mmpa.TransformStatistics(
        transform=transform, property_name=property_name, count=count, avg=avg, std=std
    )


def test_wrapper_to_dict_merges_base_and_kramer_columns():
    base = _row("[*:1]C>>[*:1]O", "pIC50", [1.0, 3.0])
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    stats = mmpa.annotate_kramer_statistics([base], unc)
    row = stats[0].to_dict()
    assert "avg" in row and "count" in row and "transform" in row
    for field in mmpa.KRAMER_FIELDS:
        assert field in row
    assert stats[0].avg == pytest.approx(base.avg)


def test_wrapper_exposes_kramer_fields_as_attributes():
    base = _row("[*:1]C>>[*:1]O", "pIC50", [1.0, 3.0])
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    stats = mmpa.annotate_kramer_statistics([base], unc)
    row = stats.get("[*:1]C>>[*:1]O")
    assert isinstance(row.kramer, mmpa.KramerResult)
    assert isinstance(row.kramer.significant, bool)
    assert row.kramer.minimum_significant_difference == pytest.approx(
        row.to_dict()["minimum_significant_difference"]
    )
    assert row.count == base.count


def test_annotate_passthrough_keeps_stable_columns():
    covered = _row("[*:1]C>>[*:1]O", "pIC50", [1.0, 3.0])
    uncovered = _row("[*:1]C>>[*:1]N", "logD", [0.5, 0.7])
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})

    result = mmpa.annotate_kramer_statistics([covered, uncovered], unc)
    dicts = result.to_dicts()
    # both rows expose the same column set
    assert set(dicts[0]) == set(dicts[1])
    # uncovered row has None kramer fields
    assert result[1].kramer is None
    for field in mmpa.KRAMER_FIELDS:
        assert dicts[1][field] is None
    assert dicts[0]["sigma_exp"] == pytest.approx(0.4)


def test_empty_rule_environment_input_keeps_rule_env_collection():
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    result = mmpa.annotate_kramer_statistics(mmpa.RuleEnvironmentStatisticsList(), unc)
    assert isinstance(result, mmpa.RuleEnvironmentStatisticsList)
    assert hasattr(result, "filter")
    assert len(result.filter(mmpa.RuleSelection(min_pairs=1))) == 0


def test_no_uncertainty_is_byte_for_byte_unchanged():
    # Golden: no sigma -> identical type, exact key set, exact values; no scipy.
    baseline = mmpa.compute_transform_statistics(_analyzer().get_transforms(), "pIC50")
    assert type(baseline) is mmpa.TransformStatisticsList
    row = baseline.get("[*:1]C>>[*:1]O").to_dict()
    # exactly the historical columns, in their order, no Kramer keys
    assert tuple(row) == BASE_COLUMNS
    # exact golden values (match test_analytics.py)
    assert row["count"] == 2
    assert row["avg"] == pytest.approx(2.0)
    assert row["std"] == pytest.approx(2**0.5)
    assert row["paired_t"] == pytest.approx(2.0)
    # passing uncertainty=None must return the identical serialized dict
    explicit_none = mmpa.compute_transform_statistics(
        _analyzer().get_transforms(), "pIC50", uncertainty=None
    )
    assert explicit_none.get("[*:1]C>>[*:1]O").to_dict() == row


def test_no_uncertainty_without_scipy_still_works(monkeypatch):
    # The statistics never import SciPy: blocking it leaves the p-value, which
    # comes from the C++ two_sided_t_p_value, fully computed.
    monkeypatch.setitem(sys.modules, "scipy", None)
    monkeypatch.setitem(sys.modules, "scipy.stats", None)
    stats = mmpa.compute_transform_statistics(_analyzer().get_transforms(), "pIC50")
    assert type(stats) is mmpa.TransformStatisticsList
    row = stats.get("[*:1]C>>[*:1]O")
    assert row.count == 2
    assert row.avg == pytest.approx(2.0)
    # The reference is scipy.stats.t.sf(2.0, 1) * 2 for the t = 2.0, df = 1 row above.
    assert row.p_value is not None
    assert row.p_value == pytest.approx(0.2951672353008665, abs=1e-12)


def test_kramer_is_none_without_uncertainty():
    stats = mmpa.compute_transform_statistics(_analyzer().get_transforms(), "pIC50")

    assert len(stats) > 0
    assert all(row.kramer is None for row in stats)


def test_kramer_config_rejects_unknown_keyword():
    with pytest.raises(TypeError, match="confidnce"):
        mmpa.KramerConfig(confidnce=0.9)


def test_kramer_config_takes_oemmpa_keywords():
    config = mmpa.KramerConfig(confidence=0.9, alternative="greater", fdr="bh", fdr_scope="global")

    assert config.confidence == pytest.approx(0.9)
    assert config.alternative == mmpa.KramerConfig(alternative="greater").alternative
    assert (config.fdr, config.fdr_scope) == ("bh", "global")
    with pytest.raises(ValueError, match=r"confidence must be in \(0, 1\)"):
        mmpa.KramerConfig(confidence=1.0)
    with pytest.raises(ValueError, match="unsupported alternative: 'sideways'"):
        mmpa.KramerConfig(alternative="sideways")
    with pytest.raises(ValueError, match="unsupported fdr: 'by'"):
        mmpa.KramerConfig(fdr="by")


def test_kramer_settings_are_config_or_oemmpa_keywords():
    rows = [
        _row("[*:1]C>>[*:1]O", "pIC50", [1.0, 3.0]),
        _row("[*:1]C>>[*:1]N", "pIC50", [0.1, 0.3]),
    ]
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})

    by_config = mmpa.annotate_kramer_statistics(rows, unc, config=mmpa.KramerConfig(fdr="bh"))
    by_keyword = mmpa.annotate_kramer_statistics(rows, unc, fdr="bh")

    assert by_config.to_dicts() == by_keyword.to_dicts()
    assert by_config[0].kramer.q_value is not None
    with pytest.raises(TypeError, match="model"):
        mmpa.annotate_kramer_statistics(rows, unc, model=object())
    with pytest.raises(TypeError, match="config"):
        mmpa.annotate_kramer_statistics(rows, unc, config=mmpa.KramerConfig(), fdr="bh")


def test_missing_property_raises_value_error():
    unc = mmpa.ExperimentalUncertainty.from_sigma({"logD": 0.3})
    with pytest.raises(
        ValueError, match="no experimental uncertainty supplied for property 'pIC50'"
    ):
        mmpa.compute_transform_statistics(_analyzer().get_transforms(), "pIC50", uncertainty=unc)


def test_prediction_without_uncertainty_is_byte_for_byte():
    # Golden: no-sigma prediction dict is exactly the historical shape.
    stats = mmpa.compute_transform_statistics(_analyzer().get_transforms(), "pIC50")
    row = mmpa.predict_transform_delta(stats, "[*:1]C>>[*:1]O").to_dict()
    assert tuple(row) == (
        "transform",
        "property",
        "aggregation",
        "predicted_delta",
        "count",
        "std",
        "p_value",
    )


def test_prediction_carries_kramer_when_uncertainty_aware():
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    stats = mmpa.compute_transform_statistics(
        _analyzer().get_transforms(), "pIC50", uncertainty=unc
    )

    prediction = mmpa.predict_transform_delta(stats, "[*:1]C>>[*:1]O")

    assert isinstance(prediction.kramer, mmpa.KramerResult)
    assert tuple(prediction.to_dict())[-len(mmpa.KRAMER_FIELDS) :] == mmpa.KRAMER_FIELDS
    assert prediction.predicted_delta == pytest.approx(stats.get("[*:1]C>>[*:1]O").avg)


def _build_store(tmp_path):
    analyzer = _analyzer()
    store = mmpa.DuckDBStore(str(tmp_path / "kramer.duckdb"))
    store.save_analyzer(analyzer)
    store.refresh_rule_environment_statistics()
    return store


def test_readback_without_uncertainty_unchanged(tmp_path):
    # Golden: no sigma -> identical collection type, no Kramer keys.
    store = _build_store(tmp_path)
    stats = store.get_rule_environment_statistics("pIC50")
    assert type(stats) is mmpa.RuleEnvironmentStatisticsList
    baseline = stats[0].to_dict()
    assert "sigma_exp" not in baseline
    # explicit uncertainty=None yields the identical serialized dict
    again = store.get_rule_environment_statistics("pIC50", uncertainty=None)
    assert again[0].to_dict() == baseline


def test_readback_with_uncertainty_is_annotated(tmp_path):
    store = _build_store(tmp_path)
    unc = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    stats = store.get_rule_environment_statistics("pIC50", uncertainty=unc)
    assert isinstance(stats, mmpa.RuleEnvironmentStatisticsList)
    assert stats[0].to_dict()["sigma_exp"] == pytest.approx(0.4)
    # the Kramer statistics survive filtering
    filtered = stats.filter(mmpa.RuleSelection(min_pairs=1))
    assert len(filtered) >= 1
    assert "sigma_exp" in filtered.to_dicts()[0]
