"""Functions returning a vector of a ``*List`` element type return the ``*List`` proxy."""

import gc

import pytest

from vallis.chem import mmpa

# (SMILES, ID, pIC50). Single-atom swaps on benzene, so every ordered pair of
# the three is one matched pair with one single-cut transform.
MOLECULES = (
    ("Cc1ccccc1", "toluene", 6.0),
    ("Oc1ccccc1", "phenol", 7.0),
    ("Nc1ccccc1", "aniline", 6.5),
)
SUBSTITUENT = {"toluene": "C", "phenol": "O", "aniline": "N"}
PIC50 = {name: value for _, name, value in MOLECULES}
ORDERED_PAIRS = sorted(
    (source, target) for source in SUBSTITUENT for target in SUBSTITUENT if source != target
)


@pytest.fixture
def analyzer():
    """Return an analyzed Analyzer over toluene, phenol and aniline."""
    result = mmpa.Analyzer()
    for smiles, name, value in MOLECULES:
        result.add_molecule(smiles, name)
        result.add_property(name, "pIC50", value)
    result.analyze()
    return result


def _transform_smiles(source, target):
    return f"[*:1]{SUBSTITUENT[source]}>>[*:1]{SUBSTITUENT[target]}"


def test_get_pairs_returns_a_matched_pair_list(analyzer):
    pairs = analyzer.get_pairs()

    assert type(pairs) is mmpa.MatchedPairList
    assert len(pairs) == len(ORDERED_PAIRS)
    assert (
        sorted((pair.get_source_external_id(), pair.get_target_external_id()) for pair in pairs)
        == ORDERED_PAIRS
    )
    for pair in pairs:
        expected = PIC50[pair.get_target_external_id()] - PIC50[pair.get_source_external_id()]
        assert pair.get_property_delta("pIC50") == pytest.approx(expected)


def test_list_items_outlive_the_list(analyzer):
    # The proxy owns the moved vector; an item read from it must stay valid
    # after Python collects the list.
    first = analyzer.get_pairs()[0]
    gc.collect()

    assert (first.get_source_external_id(), first.get_target_external_id()) in ORDERED_PAIRS


def test_get_transforms_returns_a_transform_list(analyzer):
    transforms = analyzer.get_transforms()

    assert type(transforms) is mmpa.TransformList
    assert len(transforms) == len(ORDERED_PAIRS)
    assert sorted(transform.get_transform_smiles() for transform in transforms) == sorted(
        _transform_smiles(source, target) for source, target in ORDERED_PAIRS
    )
    assert all(len(transform.get_pairs()) == 1 for transform in transforms)


def test_compute_transform_statistics_returns_a_transform_statistics_list(analyzer):
    rows = mmpa.compute_transform_statistics(analyzer.get_transforms(), "pIC50")

    assert type(rows) is mmpa.TransformStatisticsList
    assert len(rows) == len(ORDERED_PAIRS)
    expected = {
        _transform_smiles(source, target): PIC50[target] - PIC50[source]
        for source, target in ORDERED_PAIRS
    }
    assert {row.transform: row.avg for row in rows} == pytest.approx(expected)
    assert all(row.count == 1 and row.property_name == "pIC50" for row in rows)


def test_an_empty_result_is_an_empty_list():
    rows = mmpa.compute_transform_statistics([], "pIC50")

    assert type(rows) is mmpa.TransformStatisticsList
    assert len(rows) == 0
