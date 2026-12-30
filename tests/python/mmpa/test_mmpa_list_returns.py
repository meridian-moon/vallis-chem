"""Functions returning a vector of a ``*List`` element type return the ``*List`` proxy."""

import gc
import re
from pathlib import Path

import pytest

from vallis.chem import _mmpa, mmpa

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


# Every vector class _mmpa instantiates: the *List names the API map gives
# oemmpa's collections and the *Vector names it keeps. StringVector is _io's,
# which _mmpa imports rather than wraps again.
MMPA_VECTORS = sorted(
    name
    for name, cls in vars(_mmpa).items()
    if name.endswith(("List", "Vector")) and isinstance(cls, type) and hasattr(cls, "push_back")
)
ITERATOR_METHODS = ["begin", "end", "rbegin", "rend", "iterator", "insert", "erase"]


def test_every_mmpa_vector_is_collected():
    assert len(MMPA_VECTORS) == 25
    assert {"MatchedPairList", "SeriesMemberVector", "UnsignedIntVectorVector"} <= set(
        MMPA_VECTORS
    )


@pytest.mark.parametrize("name", MMPA_VECTORS)
def test_mmpa_vectors_iterate_without_swig_iterators(name):
    # Main's container rule (SWIG_NO_EXPORT_ITERATOR_METHODS): a SWIG iterator
    # points into the vector's buffer, which an append or resize frees. The
    # class's own __iter__ replaces SWIG's; without it Python would fall back
    # to one __getitem__ call per element, at twice the cost.
    cls = getattr(_mmpa, name)
    assert [method for method in ITERATOR_METHODS if hasattr(cls, method)] == []
    assert "__iter__" in vars(cls)


PRIMITIVE_VECTORS = (
    ("UnsignedIntVector", [3, 1, 2]),
    ("DoubleVector", [0.5, -1.5, 2.25]),
    ("UnsignedIntVectorVector", [[1, 2], [], [3]]),
)


@pytest.mark.parametrize(
    ("list_name", "values"), PRIMITIVE_VECTORS, ids=[name for name, _ in PRIMITIVE_VECTORS]
)
def test_primitive_iteration_matches_indexing(list_name, values):
    items = getattr(_mmpa, list_name)(values)

    assert list(items) == [items[index] for index in range(len(items))]
    assert len(list(items)) == len(values)


@pytest.mark.parametrize(
    ("list_name", "produce", "field"), LIST_CASES, ids=[name for name, _, _ in LIST_CASES]
)
def test_iteration_matches_indexing(list_name, produce, field, tmp_path):
    items = produce(_analyze(MOLECULES), "CC", "Cc1ccncc1", tmp_path)
    assert type(items) is getattr(mmpa, list_name)
    assert len(items) > 0

    iterated = list(items)
    assert [type(item) for item in iterated] == [type(items[0])] * len(items)
    assert [field(item) for item in iterated] == [
        field(items[index]) for index in range(len(items))
    ]


# Lists whose sizes sit on the edges of the blocks __iter__ copies: empty, one
# element, exactly the first block, one past it, several doubled blocks, and
# one past two blocks at the 4096-element cap (16 + 32 + ... + 2048 + 2 * 4096).
BLOCK_EDGE_SIZES = (0, 1, 16, 17, 5000, 12273)


@pytest.mark.parametrize("size", BLOCK_EDGE_SIZES)
def test_primitive_iteration_matches_indexing_across_blocks(size):
    items = _mmpa.UnsignedIntVector(range(size))

    assert list(items) == [items[index] for index in range(len(items))]
    assert list(items) == list(range(size))


@pytest.mark.parametrize("size", BLOCK_EDGE_SIZES)
def test_iteration_matches_indexing_across_blocks(size):
    pairs = _analyze(MOLECULES).get_pairs()
    items = mmpa.MatchedPairList()
    for index in range(size):
        items.append(pairs[index % len(pairs)])

    def field(pair):
        return (pair.get_source_external_id(), pair.get_target_external_id())

    iterated = list(items)
    assert len(iterated) == size
    assert [field(item) for item in iterated] == [
        field(items[index]) for index in range(len(items))
    ]


@pytest.mark.parametrize(
    ("list_name", "produce", "field"), LIST_CASES, ids=[name for name, _, _ in LIST_CASES]
)
def test_appending_during_iteration_leaves_the_iteration_intact(
    list_name, produce, field, tmp_path
):
    # Enough appends to reallocate the vector free the buffer a SWIG iterator
    # would still point into. The elements yielded before and after the appends
    # must be the original ones, and the appended ones follow, as with a
    # Python list.
    benzene_dir = tmp_path / "benzenes"
    pyridine_dir = tmp_path / "pyridines"
    benzene_dir.mkdir()
    pyridine_dir.mkdir()
    items = produce(_analyze(MOLECULES), "CC", "Cc1ccncc1", benzene_dir)
    filler = produce(_analyze(PYRIDINES), "Oc1ccccc1", "Fc1ccccc1", pyridine_dir)[0]
    before = [field(items[index]) for index in range(len(items))]

    iterator = iter(items)
    first = next(iterator)
    for _ in range(64):
        items.append(filler)
    gc.collect()
    yielded = [first, *iterator]

    assert [field(item) for item in yielded[: len(before)]] == before
    assert [field(item) for item in yielded[len(before) :]] == [field(filler)] * 64
    assert len(items) == len(before) + 64


@pytest.mark.parametrize(
    ("list_name", "produce", "field"), LIST_CASES, ids=[name for name, _, _ in LIST_CASES]
)
def test_clearing_during_iteration_ends_the_iteration(list_name, produce, field, tmp_path):
    # Padded past the first block, so that iteration still has elements to
    # copy when the list is cleared. It must stop there rather than read the
    # freed elements, and what it yielded must be a prefix of the original.
    benzene_dir = tmp_path / "benzenes"
    pyridine_dir = tmp_path / "pyridines"
    benzene_dir.mkdir()
    pyridine_dir.mkdir()
    items = produce(_analyze(MOLECULES), "CC", "Cc1ccncc1", benzene_dir)
    filler = produce(_analyze(PYRIDINES), "Oc1ccccc1", "Fc1ccccc1", pyridine_dir)[0]
    while len(items) < 40:
        items.append(filler)
    before = [field(items[index]) for index in range(len(items))]

    iterator = iter(items)
    first = next(iterator)
    items.clear()
    gc.collect()
    yielded = [first, *iterator]

    assert len(yielded) < len(before)
    assert [field(item) for item in yielded] == before[: len(yielded)]
