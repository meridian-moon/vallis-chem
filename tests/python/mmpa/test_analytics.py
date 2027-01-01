"""Tests for transform statistics, predictions and products with statistics."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from vallis.chem import mmpa

REPO_ROOT = Path(__file__).resolve().parents[3]

# oemmpa's TransformStatisticsResult.to_dict() for "[*:1]C>>[*:1]O" over
# _analyzed_transform_set(), as oemmpa 6.0.0 printed it.
TOLUENE_TO_PHENOL = {
    "transform": "[*:1]C>>[*:1]O",
    "property": "pIC50",
    "count": 2,
    "avg": 2.0,
    "std": 2**0.5,
    "kurtosis": None,
    "skewness": None,
    "min": 1.0,
    "q1": 1.0,
    "median": 2.0,
    "q3": 3.0,
    "max": 3.0,
    "paired_t": 2.0,
    "p_value": 0.29516723530086664,
}


def _analyzed_transform_set():
    analyzer = mmpa.Analyzer()
    rows = [
        ("Cc1ccccc1", "tol", 6.0),
        ("Oc1ccccc1", "phenol", 7.0),
        ("Cc1ccccn1", "methyl_pyridine", 5.0),
        ("Oc1ccccn1", "hydroxy_pyridine", 8.0),
        ("Nc1ccccc1", "aniline", 6.5),
    ]
    for smiles, molecule_id, pIC50 in rows:
        analyzer.add_molecule(smiles, id=molecule_id)
        analyzer.add_property(molecule_id, "pIC50", pIC50)
    analyzer.analyze()
    return analyzer


def _statistics():
    return mmpa.compute_transform_statistics(_analyzed_transform_set().get_transforms(), "pIC50")


def _assert_dict_approx(actual, expected):
    assert list(actual) == list(expected)
    for key, value in expected.items():
        if value is None or isinstance(value, (bool, str)):
            assert actual[key] == value, key
        else:
            assert actual[key] == pytest.approx(value, rel=1e-12), key


def test_transform_statistics_to_dict():
    row = _statistics()["[*:1]C>>[*:1]O"]

    _assert_dict_approx(row.to_dict(), TOLUENE_TO_PHENOL)


def test_transform_statistics_to_dict_adds_kramer_columns_when_set():
    uncertainty = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    statistics = mmpa.compute_transform_statistics(
        _analyzed_transform_set().get_transforms(), "pIC50", uncertainty=uncertainty
    )

    row = statistics.get("[*:1]C>>[*:1]O").to_dict()

    # oemmpa's UncertaintyTransformStatisticsResult.to_dict() for the same row.
    _assert_dict_approx(
        row,
        {
            **TOLUENE_TO_PHENOL,
            "sigma_exp": 0.4,
            "experimental_se": 0.4,
            "minimum_significant_difference": 0.7839855938160216,
            "significant": True,
            "noise_p_value": 5.733031437583869e-07,
            "sigma_true": 1.2961481396815722,
            "variance_clamped": False,
            "experimental_variance_fraction": 0.16,
            "mean_ci_low": -10.706204736174694,
            "mean_ci_high": 14.706204736174694,
            "q_value": None,
        },
    )
    assert tuple(row)[len(TOLUENE_TO_PHENOL) :] == mmpa.KRAMER_FIELDS
    assert statistics.to_dicts() == [item.to_dict() for item in statistics]


def test_empty_analyzer_statistics_are_empty():
    statistics = mmpa.compute_transform_statistics([], "p")

    assert list(statistics) == []
    assert statistics.to_dicts() == []


def test_transform_statistics_list_get_looks_up_by_transform():
    statistics = _statistics()

    assert statistics.get("[*:1]C>>[*:1]O").count == 2
    assert statistics.get("[*:1]C>>[*:1]Br") is None
    assert statistics.get("[*:1]C>>[*:1]Br", "missing") == "missing"


def test_transform_statistics_string_index_missing_raises_key_error():
    statistics = _statistics()

    with pytest.raises(KeyError, match=r"\[\*:1\]C>>\[\*:1\]Br"):
        statistics["[*:1]C>>[*:1]Br"]
    # Integer and slice indexing keep the sequence behaviour.
    assert statistics[0].transform == statistics.get(statistics[0].transform).transform
    assert [row.transform for row in statistics[:2]] == [
        statistics[0].transform,
        statistics[1].transform,
    ]


def test_transform_statistics_to_dataframe_can_return_query_molecules():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem

    statistics = _statistics()

    frame = statistics.to_dataframe(molecules=True)

    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)


def test_predict_transform_delta_uses_requested_aggregation():
    statistics = _statistics()

    prediction = mmpa.predict_transform_delta(
        statistics,
        "[*:1]C>>[*:1]O",
        aggregation="median",
    )

    assert prediction.transform == "[*:1]C>>[*:1]O"
    assert prediction.property_name == "pIC50"
    assert prediction.predicted_delta == pytest.approx(2.0)
    assert prediction.count == 2
    assert prediction.to_dict()["aggregation"] == "median"
    assert prediction.to_dict()["std"] == pytest.approx(2**0.5)


def test_predict_transform_delta_reads_mean_as_avg():
    prediction = mmpa.predict_transform_delta(_statistics(), "[*:1]C>>[*:1]O", aggregation="mean")

    assert prediction.to_dict() == pytest.approx(
        {
            "transform": "[*:1]C>>[*:1]O",
            "property": "pIC50",
            "aggregation": "avg",
            "predicted_delta": 2.0,
            "count": 2,
            "std": 2**0.5,
            "p_value": TOLUENE_TO_PHENOL["p_value"],
        }
    )


def test_predict_unknown_transform_raises_key_error():
    # The fixture's aniline gives "[*:1]C>>[*:1]N" a row, so the absent
    # transform here is a bromide.
    with pytest.raises(KeyError, match=r"\[\*:1\]C>>\[\*:1\]Br"):
        mmpa.predict_transform_delta(_statistics(), "[*:1]C>>[*:1]Br")


def test_generate_products_with_statistics_attaches_prediction_metadata():
    analyzer = _analyzed_transform_set()
    statistics = mmpa.compute_transform_statistics(analyzer.get_transforms(), "pIC50")

    products = mmpa.generate_products(
        "Cc1ccccc1",
        analyzer.get_transforms(),
        min_evidence=2,
        statistics=statistics,
    )

    assert len(products) == 2
    assert products[0].get_smiles() == "c1ccc(cc1)O"
    assert products[0].get_transform_smiles() == "[*:1]C>>[*:1]O"
    assert products[0].get_statistics().avg == pytest.approx(2.0)
    assert products[0].predicted_delta() == pytest.approx(2.0)
    assert products.to_dicts()[0]["predicted_delta"] == pytest.approx(2.0)
    assert products[1].get_smiles() == "Cc1ccccn1"
    assert products[1].get_transform_smiles() == "[*:1]c1ccccc1>>[*:1]c1ccccn1"
    assert products[1].get_statistics().avg == pytest.approx(0.0)
    assert products[1].predicted_delta() == pytest.approx(0.0)
    assert products.to_dicts()[1]["predicted_delta"] == pytest.approx(0.0)


def test_predict_transform_delta_rejects_unknown_aggregation():
    statistics = _statistics()

    with pytest.raises(ValueError, match="unsupported aggregation"):
        mmpa.predict_transform_delta(
            statistics,
            "[*:1]C>>[*:1]O",
            aggregation="mode",
        )


def test_transform_statistics_predicted_delta_accepts_oemmpa_spellings():
    row = _statistics().get("[*:1]C>>[*:1]O")

    assert row.predicted_delta() == pytest.approx(2.0)
    assert row.predicted_delta("median") == pytest.approx(2.0)
    with pytest.raises(ValueError, match="unsupported aggregation: mode"):
        row.predicted_delta("mode")


def test_compute_transform_statistics_rejects_a_count_below_one():
    for min_count in (0, -1):
        with pytest.raises(ValueError, match="min_count must be greater than or equal to one"):
            mmpa.compute_transform_statistics([], "p", min_count)


def test_transform_statistics_keyword_constructor_sets_inherited_fields():
    row = mmpa.TransformStatistics(transform="[*:1]C>>[*:1]O", property_name="p", count=2, avg=1.5)

    assert (row.transform, row.property_name, row.count, row.avg) == ("[*:1]C>>[*:1]O", "p", 2, 1.5)
    assert row.std is None
    assert row.kramer is None
    with pytest.raises(TypeError, match="avgg"):
        mmpa.TransformStatistics(avgg=1.0)


# The p-value path must not import SciPy at module scope. Poisoning
# sys.modules before the package is imported is the only way to show that, and
# it has to happen in a fresh interpreter because pytest has already imported
# the package by the time any test body runs. The package directory is passed
# in argv so the child imports the same package tree as the parent.
_SCIPY_FREE_P_VALUE_SCRIPT = """
import json
import sys

sys.modules["scipy"] = None
sys.modules["scipy.stats"] = None
sys.path.insert(0, sys.argv[1])

from vallis.chem import _mmpa, mmpa

print(json.dumps({
    "package": mmpa.__file__,
    "defined": _mmpa.two_sided_t_p_value(2.228138851986273, 10.0),
    "undefined": [
        _mmpa.summarize_deltas([2.5]).p_value,
        _mmpa.summarize_deltas([1.0, 1.0, 1.0]).p_value,
        mmpa.TransformStatistics().p_value,
    ],
}))
"""


def test_p_value_does_not_require_scipy():
    """The p-value comes from the C++ extension, not SciPy.

    Runs in a subprocess that blocks SciPy before the package is imported, so a
    module-level ``import scipy`` anywhere on the p-value path fails the test
    instead of riding on an interpreter that already imported SciPy.
    """
    # The directory the imported package came from: the checkout's python/
    # for a development install, site-packages for the wheel test step.
    package_root = str(Path(mmpa.__file__).parents[3])
    result = subprocess.run(
        [sys.executable, "-c", _SCIPY_FREE_P_VALUE_SCRIPT, package_root],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    reported = json.loads(result.stdout.strip().splitlines()[-1])

    assert reported["package"].startswith(package_root), reported["package"]
    assert reported["defined"] == pytest.approx(0.05, abs=1e-9)
    # The undefined cases stay None: one delta, zero variance, no statistics.
    assert reported["undefined"] == [None, None, None]
