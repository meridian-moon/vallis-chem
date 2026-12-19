import numpy as np
import pytest

from vallis.chem import descriptor


def test_batch_columns_and_subset():
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float", group="mordred:constitutional"),
            descriptor.Definition("nAtom", "int", group="mordred:atom_count"),
        ]
    )
    batch = descriptor.Batch.from_descriptors(
        [
            descriptor.Row(schema, {"MW": 46.069, "nAtom": 9}),
            descriptor.Row(schema, {"MW": 78.114, "nAtom": 12}),
        ]
    )

    np.testing.assert_allclose(batch.float_column("MW"), np.array([46.069, 78.114]))
    np.testing.assert_array_equal(batch.int_column("nAtom"), np.array([9, 12]))
    assert batch.subset(["nAtom"]).schema.names == ("nAtom",)


def test_batch_missing_values_and_validity():
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
            descriptor.Definition("Lipinski", "bool"),
            descriptor.Definition("Source", "string"),
        ]
    )
    batch = descriptor.Batch.from_descriptors(
        [
            descriptor.Row(
                schema,
                {"MW": 46.069, "nAtom": 9, "Lipinski": True, "Source": "mordred"},
            ),
            descriptor.Row(
                schema,
                {"MW": None, "nAtom": None, "Lipinski": None, "Source": None},
            ),
        ]
    )

    np.testing.assert_allclose(batch.float_column("MW"), np.array([46.069, np.nan]))
    np.testing.assert_array_equal(batch.int_column("nAtom"), np.array([9, None], dtype=object))
    np.testing.assert_array_equal(
        batch.bool_column("Lipinski"), np.array([True, None], dtype=object)
    )
    assert batch.string_column("Source") == ("mordred", None)
    np.testing.assert_array_equal(batch.column_validity("MW"), np.array([True, False]))
    np.testing.assert_array_equal(batch.column_validity("nAtom"), np.array([True, False]))
    np.testing.assert_array_equal(batch.column_validity("Lipinski"), np.array([True, False]))
    np.testing.assert_array_equal(batch.column_validity("Source"), np.array([True, False]))


def test_batch_preserves_and_validates_row_ids():
    schema = descriptor.Schema([descriptor.Definition("MW", "float")])
    batch = descriptor.Batch.from_descriptors(
        [
            descriptor.Row(schema, {"MW": 46.069}, row_id="ethanol"),
            descriptor.Row(schema, {"MW": 78.114}, row_id="benzene"),
        ]
    )

    assert batch.row_ids == ("ethanol", "benzene")
    with pytest.raises(ValueError, match="row_ids length"):
        descriptor.Batch(schema=schema, rows=[{"MW": 46.069}], row_ids=[])


def test_batch_constructor_validates_row_values():
    schema = descriptor.Schema(
        [
            descriptor.Definition("Count", "int"),
            descriptor.Definition("Flag", "bool"),
            descriptor.Definition("Source", "string"),
        ]
    )

    with pytest.raises(TypeError, match="must be an integer"):
        descriptor.Batch(
            schema=schema,
            rows=[{"Count": True, "Flag": True, "Source": "mordred"}],
        )
    with pytest.raises(TypeError, match="must be a bool"):
        descriptor.Batch(
            schema=schema,
            rows=[{"Count": 1, "Flag": "False", "Source": "mordred"}],
        )
    with pytest.raises(TypeError, match="must be a string"):
        descriptor.Batch(
            schema=schema,
            rows=[{"Count": 1, "Flag": False, "Source": 5}],
        )


def test_batch_rejects_same_names_with_different_definitions():
    left = descriptor.Schema(
        [descriptor.Definition("MW", "float", group="mordred:constitutional")]
    )
    right = descriptor.Schema(
        [descriptor.Definition("MW", "float", group="mordred:atom_count")]
    )

    with pytest.raises(ValueError, match="schema does not match"):
        descriptor.Batch.from_descriptors(
            [
                descriptor.Row(left, {"MW": 46.069}),
                descriptor.Row(right, {"MW": 78.114}),
            ]
        )


def test_batch_wrong_mode_access_and_compare_raise_clear_type_error():
    legacy = descriptor.Batch.from_descriptors([descriptor.Row.from_strings(["alpha"])])
    schema = descriptor.Schema([descriptor.Definition("MW", "float")])
    row = descriptor.Row(schema, {"MW": 46.069})
    batch = descriptor.Batch.from_descriptors([row])

    with pytest.raises(TypeError, match="Legacy descriptor batches"):
        _ = legacy.schema
    with pytest.raises(TypeError, match="Schema-backed descriptor batches"):
        _ = batch.value_type

    similarity = pytest.importorskip("vallis.chem.similarity")
    with pytest.raises(TypeError, match="schema-backed descriptors"):
        similarity.compare(row, row, similarity.Metric.tanimoto())
    with pytest.raises(TypeError, match="schema-backed descriptors"):
        similarity.compare(row, batch, similarity.Metric.tanimoto())
    with pytest.raises(TypeError, match="schema-backed descriptors"):
        similarity.cdist(batch, batch, similarity.Metric.tanimoto())
    with pytest.raises(TypeError, match="schema-backed descriptors"):
        similarity.pdist(batch, similarity.Metric.tanimoto())


def test_batch_from_molecules_matches_from_descriptors(panel_mols):
    mols = panel_mols
    direct = descriptor.Batch.from_molecules(mols, descriptor.morgan, radius=2)
    manual = descriptor.Batch.from_descriptors(
        [descriptor.morgan(m, radius=2) for m in mols]
    )

    assert direct.size == manual.size
    assert direct.value_type == manual.value_type
    assert direct.integer_keys == manual.integer_keys
    np.testing.assert_array_equal(direct.counts, manual.counts)
    np.testing.assert_array_equal(direct.offsets, manual.offsets)


def test_batch_from_molecules_forwards_options(panel_mols):
    mols = panel_mols
    r2 = descriptor.Batch.from_molecules(mols, descriptor.morgan, radius=2)
    r3 = descriptor.Batch.from_molecules(mols, descriptor.morgan, radius=3)

    # A larger radius produces more environment keys for this panel.
    assert r3.entry_count != r2.entry_count


def test_batch_from_molecules_empty_returns_empty_batch():
    batch = descriptor.Batch.from_molecules([], descriptor.morgan)
    assert batch.size == 0


def test_batch_from_molecules_rejects_wrong_element_type(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    with pytest.raises(TypeError, match="must return Row"):
        descriptor.Batch.from_molecules(mols, fingerprint.morgan)


def test_computed_batch_matches_renormalized_batch(panel_mols):
    calc = descriptor.Calculator([descriptor.MordredSource()])
    fast = calc.calculate_batch(panel_mols)                      # new path
    schema = calc.schema
    slow_rows = [dict(r) for r in fast]                          # same values, re-normalized
    slow = descriptor.Batch(schema=schema, rows=slow_rows)        # legacy constructor
    assert list(fast) == list(slow)                              # bit-identical dict rows
    assert fast.row_ids == slow.row_ids


def test_from_computed_rejects_mismatched_row_ids():
    schema = descriptor.Calculator([descriptor.MordredSource()]).schema
    row = {name: None for name in schema.names}
    with pytest.raises(ValueError):
        descriptor.Batch(schema=schema, rows=[row], row_ids=[])


def test_batch_column_values_types_and_values(panel_mols):
    calc = descriptor.Calculator([descriptor.MordredSource()])
    b = calc.calculate_batch(panel_mols)
    row = next(iter(b))
    # a known float, int, and bool descriptor keep exact types
    assert isinstance(row["ABC"], float)
    assert isinstance(row["nAcid"], int) and not isinstance(row["nAcid"], bool)
    assert isinstance(row["Lipinski"], bool)


def _typed_batch():
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
            descriptor.Definition("Lipinski", "bool"),
            descriptor.Definition("Source", "string"),
        ]
    )
    return descriptor.Batch(
        schema=schema,
        rows=[
            {"MW": 46.069, "nAtom": 9, "Lipinski": True, "Source": "mordred"},
            {"MW": None, "nAtom": None, "Lipinski": None, "Source": None},
            {"MW": 78.114, "nAtom": 12, "Lipinski": False, "Source": "rdkit"},
        ],
    )


def test_batch_column_and_validity_values_and_errors():
    batch = _typed_batch()

    # validity() is authoritative: a float column's missing entry holds an
    # unspecified placeholder, while int and bool copies carry NaN there.
    mw = batch.column("MW")
    assert mw.dtype == np.float64
    np.testing.assert_allclose(mw[[0, 2]], [46.069, 78.114])
    np.testing.assert_array_equal(batch.column("nAtom"), [9.0, np.nan, 12.0])
    np.testing.assert_array_equal(batch.column("Lipinski"), [1.0, np.nan, 0.0])
    for name in ("MW", "nAtom", "Lipinski", "Source"):
        validity = batch.validity(name)
        assert validity.dtype == np.bool_
        np.testing.assert_array_equal(validity, [True, False, True])

    with pytest.raises(TypeError, match="not a numeric scalar"):
        batch.column("Source")
    with pytest.raises(KeyError):
        batch.column("missing")
    with pytest.raises(KeyError):
        batch.validity("missing")
    legacy = descriptor.Batch.from_descriptors([descriptor.Row.from_strings(["alpha"])])
    with pytest.raises(TypeError, match="Legacy descriptor batches"):
        legacy.column("MW")
    with pytest.raises(TypeError, match="Legacy descriptor batches"):
        legacy.validity("MW")


def test_batch_integer_index_matches_full_materialization():
    batch = _typed_batch()
    rows = list(batch)
    assert rows[1] == {"MW": None, "nAtom": None, "Lipinski": None, "Source": None}
    for index in (0, 1, 2, -1, -3):
        assert batch[index] == rows[index]
    assert batch[np.int64(2)] == rows[2]
    assert type(batch[0]["nAtom"]) is int
    assert type(batch[0]["Lipinski"]) is bool
    for index in (3, -4):
        with pytest.raises(IndexError):
            batch[index]
    with pytest.raises(TypeError):
        batch["MW"]
    legacy = descriptor.Batch.from_descriptors([descriptor.Row.from_strings(["alpha"])])
    with pytest.raises(TypeError, match="Legacy descriptor batches"):
        legacy[0]
    empty = descriptor.Batch(schema=descriptor.Schema([]), rows=[{}, {}])
    assert empty[-1] == {}


def test_batch_integer_index_reads_one_row(monkeypatch):
    # A cheap complexity guard: indexing must not build every row or copy
    # whole columns, which made batch[i] cost O(rows x columns).
    batch = _typed_batch()
    expected = list(batch)

    def refuse(*args, **kwargs):
        raise AssertionError("indexing one row read the whole batch")

    monkeypatch.setattr(descriptor, "_batch_rows", refuse)
    monkeypatch.setattr(descriptor.Batch, "_column_values", refuse)
    assert batch[0] == expected[0]
    assert batch[-1] == expected[-1]
