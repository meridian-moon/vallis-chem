"""Functions returning a vector of a ``*List`` element type return the ``*List`` proxy."""

import gc
import re
from pathlib import Path

import pytest

from vallis.chem import mmpa

REPO_ROOT = Path(__file__).resolve().parents[3]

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


# A second analysis whose molecules, transforms, products, series and
# environments all differ from the first, so its rows refill a cleared list
# with values a retained element never held.
PYRIDINES = (
    ("Fc1ccncc1", "fluoropyridine", 5.0),
    ("Clc1ccncc1", "chloropyridine", 5.5),
    ("Brc1ccncc1", "bromopyridine", 6.0),
)


def _analyze(molecules):
    result = mmpa.Analyzer()
    for smiles, name, value in molecules:
        result.add_molecule(smiles, name)
        result.add_property(name, "pIC50", value)
    result.analyze()
    return result


def _rule_environment_rows(analyzer, directory):
    store = mmpa.DuckDBStore(str(directory / "store.duckdb"))
    store.save_analyzer(analyzer)
    return store.get_rule_environment_statistics()


# (list class, producer, string field). A producer takes the analysis, a SMILES
# to feed the analysis-free functions, a source to generate from, and a scratch
# directory.
LIST_CASES = (
    (
        "MatchedPairList",
        lambda analyzer, smiles, source, directory: analyzer.get_pairs(),
        lambda pair: pair.get_source_external_id(),
    ),
    (
        "TransformList",
        lambda analyzer, smiles, source, directory: analyzer.get_transforms(),
        lambda transform: transform.get_transform_smiles(),
    ),
    (
        "TransformStatisticsList",
        lambda analyzer, smiles, source, directory: mmpa.compute_transform_statistics(
            analyzer.get_transforms(), "pIC50"
        ),
        lambda row: row.transform,
    ),
    (
        "GeneratedProductList",
        lambda analyzer, smiles, source, directory: analyzer.generate(source),
        lambda product: product.get_smiles(),
    ),
    (
        "RuleEnvironmentStatisticsList",
        lambda analyzer, smiles, source, directory: _rule_environment_rows(analyzer, directory),
        lambda row: row.get_from_smiles(),
    ),
    (
        "SeriesList",
        lambda analyzer, smiles, source, directory: analyzer.get_series(),
        lambda series: series.get_constant_smiles(),
    ),
    (
        "QueryEnvironmentList",
        lambda analyzer, smiles, source, directory: mmpa.compute_query_environments(smiles),
        lambda environment: environment.get_variable_smiles(),
    ),
)

# Every way SWIG's vector proxy hands out one element.
ACCESSORS = (
    ("getitem", lambda items: items[0]),
    ("negative_getitem", lambda items: items[-1]),
    ("front", lambda items: items.front()),
    ("back", lambda items: items.back()),
    ("iteration", lambda items: next(iter(items))),
)


@pytest.mark.parametrize(
    ("accessor_name", "accessor"), ACCESSORS, ids=[name for name, _ in ACCESSORS]
)
@pytest.mark.parametrize(
    ("list_name", "produce", "field"), LIST_CASES, ids=[name for name, _, _ in LIST_CASES]
)
def test_retained_element_survives_refilling_its_list(
    list_name, produce, field, accessor_name, accessor, tmp_path
):
    # An element read from a *List is an owning copy
    # (decisions/2026-11-18-python-reads-result-fields-and-options-by-value.md).
    # A view into the vector would read whatever the refill wrote into its slot.
    # Refilling to the original length keeps the vector's storage, so a view
    # would see the filler's value deterministically rather than freed memory.
    benzene_dir = tmp_path / "benzenes"
    pyridine_dir = tmp_path / "pyridines"
    benzene_dir.mkdir()
    pyridine_dir.mkdir()
    items = produce(_analyze(MOLECULES), "CC", "Cc1ccncc1", benzene_dir)
    filler_rows = produce(_analyze(PYRIDINES), "Oc1ccccc1", "Fc1ccccc1", pyridine_dir)
    assert type(items) is getattr(mmpa, list_name)
    assert len(items) > 0
    assert len(filler_rows) > 0

    retained = accessor(items)
    before = field(retained)
    filler = filler_rows[0]
    assert field(filler) != before, "the filler must differ from the retained element"

    size = len(items)
    items.clear()
    for _ in range(size):
        items.append(filler)
    del filler_rows
    gc.collect()

    assert field(retained) == before


def _generated_wrapper():
    """Return the most recently generated mmpa wrapper source, or None."""
    candidates = sorted(
        REPO_ROOT.glob("build/*/swig/mmpaPYTHON_wrap.cxx"), key=lambda path: path.stat().st_mtime
    )
    return candidates[-1] if candidates else None


WRAP = _generated_wrapper()


@pytest.mark.skipif(WRAP is None, reason="generated SWIG wrapper not built")
def test_every_struct_vector_accessor_returns_an_owning_copy():
    # The runtime test above covers the seven *List classes; this covers the
    # other struct vectors, which no producer fills cheaply. For the
    # `const value_type&` that __getitem__, front and back return, SWIG's
    # default is a non-owning pointer into the vector.
    assert WRAP is not None
    text = WRAP.read_text()
    templates = re.findall(
        r"^%template\((\w+)\) std::vector<vallis::chem::mmpa::(\w+)>;",
        (REPO_ROOT / "swig" / "mmpa.i").read_text(),
        re.MULTILINE,
    )
    assert len(templates) == 22

    views = []
    for vector, element in templates:
        for accessor in ("__getitem____SWIG_1", "front", "back"):
            start = text.index(f"SWIGINTERN PyObject *_wrap_{vector}_{accessor}(")
            source = text[start : text.index("\nSWIGINTERN ", start + 1)]
            if f"new vallis::chem::mmpa::{element}(*result)" not in source:
                views.append(f"{vector}.{accessor}")
    assert views == []
