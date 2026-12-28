"""Tests for ExperimentalUncertainty's Python constructors.

The estimator itself is C++ (tests/cpp/mmpa/test_kramer.cpp); these cover
the oemmpa argument forms the Python factories accept and convert.
"""

import math

import pytest

from vallis.chem import mmpa


def test_within_source_stratification_requires_source_key():
    with pytest.raises(ValueError, match="source_key"):
        mmpa.ExperimentalUncertainty.from_measurements(
            [{"compound_id": "A", "property": "p", "value": 1.0}],
            stratify="within_source",
        )


def test_from_sigma_scalar_requires_property_name():
    with pytest.raises(ValueError, match="property_name"):
        mmpa.ExperimentalUncertainty.from_sigma(0.5)


def test_uncertainty_sigma_unknown_property_raises_key_error():
    with pytest.raises(KeyError, match="q"):
        mmpa.ExperimentalUncertainty.from_sigma({"p": 0.3}).sigma("q")


def test_uncertainty_properties_is_a_set():
    uncertainty = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.55, "logD": 0.3})

    assert uncertainty.properties() == {"pIC50", "logD"}


def test_from_sigma_accepts_a_mapping_or_a_scalar():
    mapping = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.55, "logD": 0.3}, scale="log10")
    scalar = mmpa.ExperimentalUncertainty.from_sigma(0.55, "pIC50")

    assert mapping.sigma("pIC50") == pytest.approx(0.55)
    assert mapping.get_scale() == "log10"
    assert scalar.sigma("pIC50") == pytest.approx(0.55)
    assert scalar.get_scale() is None
    assert scalar.get_method() == "direct"


def test_from_replicate_groups_accepts_a_mapping_or_a_bare_list():
    groups = [[1.0, 2.0, 3.0], [5.0, 6.0]]
    expected = math.sqrt((2.0 + 0.5) / 3)

    by_mapping = mmpa.ExperimentalUncertainty.from_replicate_groups(
        {"pIC50": groups}, min_groups=2, min_df=3
    )
    by_list = mmpa.ExperimentalUncertainty.from_replicate_groups(groups, "pIC50", scale="log10")

    assert by_mapping.sigma("pIC50") == pytest.approx(expected)
    assert by_list.sigma("pIC50") == pytest.approx(expected)
    assert by_list.n_groups("pIC50") == 2
    assert by_list.degrees_of_freedom("pIC50") == 3
    assert by_list.get_scale() == "log10"
    with pytest.raises(ValueError, match="property_name is required when groups is a bare list"):
        mmpa.ExperimentalUncertainty.from_replicate_groups(groups)
    with pytest.raises(ValueError, match="insufficient replicate signal"):
        mmpa.ExperimentalUncertainty.from_replicate_groups(groups, "pIC50", min_df=4)


def test_from_measurements_reads_oemmpa_rows():
    rows = [
        {"cid": "A", "endpoint": "pIC50", "v": 7.0, "lab": "x"},
        {"cid": "A", "endpoint": "pIC50", "v": 7.4, "lab": "x"},
        {"cid": "A", "endpoint": "pIC50", "v": 9.0, "lab": "y"},
        {"cid": "B", "endpoint": "pIC50", "v": 5.0, "lab": "x"},
        {"cid": "B", "endpoint": "pIC50", "v": 5.2, "lab": "x"},
    ]
    keys = {"compound_key": "cid", "property_key": "endpoint", "value_key": "v"}

    within = mmpa.ExperimentalUncertainty.from_measurements(
        rows, **keys, source_key="lab", stratify="within_source", min_groups=2, min_df=2
    )
    pooled = mmpa.ExperimentalUncertainty.from_measurements(rows, **keys, min_groups=2, min_df=2)

    # Within source, lab y's single A measurement is its own group and ignored.
    assert within.sigma("pIC50") == pytest.approx(math.sqrt((0.08 + 0.02) / 2))
    assert within.n_groups("pIC50") == 2
    assert pooled.degrees_of_freedom("pIC50") == 3
    with pytest.raises(ValueError, match="unsupported stratify: 'by_lab'"):
        mmpa.ExperimentalUncertainty.from_measurements(rows, stratify="by_lab")


def test_uncertainty_to_dict_has_oemmpa_keys():
    known = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.4})
    estimated = mmpa.ExperimentalUncertainty.from_replicate_groups(
        {"p": [[1.0, 2.0, 3.0], [5.0, 6.0]]}, min_groups=1, min_df=1
    )

    # oemmpa 6.0.0's ExperimentalUncertainty.to_dict() for the same inputs.
    assert known.to_dict() == {
        "pIC50": {"sigma_exp": 0.4, "df_exp": None, "n_groups": None, "is_estimated": False}
    }
    assert estimated.to_dict() == {
        "p": {
            "sigma_exp": pytest.approx(0.9128709291752769),
            "df_exp": 3,
            "n_groups": 2,
            "is_estimated": True,
        }
    }
    assert estimated.with_sigma({"p": 0.5}).to_dict() == {
        "p": {"sigma_exp": 0.5, "df_exp": None, "n_groups": None, "is_estimated": False}
    }
