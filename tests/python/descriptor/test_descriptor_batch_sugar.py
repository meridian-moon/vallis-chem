"""Tests for Pythonic ``Batch`` sugar."""

import pytest

from vallis.chem import descriptor


def _batch(panel_mols):
    calc = descriptor.Calculator([descriptor.PropertySource()])
    return calc, calc.calculate_batch(panel_mols)


def test_iter_and_index_are_row_dicts(panel_mols):
    _, batch = _batch(panel_mols)
    rows = list(batch)
    assert len(batch) == len(panel_mols)   # __len__ already returns row count
    assert len(rows) == len(panel_mols)
    assert isinstance(rows[0], dict)
    assert set(rows[0]) == set(batch.schema.names)
    assert batch[0] == rows[0]
    assert batch[-1] == rows[-1]


def test_to_records_equals_list(panel_mols):
    _, batch = _batch(panel_mols)
    assert batch.to_records() == list(batch)


def test_to_list_equals_list(panel_mols):
    _, batch = _batch(panel_mols)
    assert batch.to_list() == list(batch)


def test_to_dict_is_column_oriented(panel_mols):
    _, batch = _batch(panel_mols)
    columns = batch.to_dict()
    assert set(columns) == set(batch.schema.names)
    assert len(columns["HBA"]) == len(panel_mols)


def test_add_is_vertical_concat(panel_mols):
    _, batch = _batch(panel_mols)
    combined = batch + batch
    assert combined.size == 2 * batch.size


def test_add_rejects_schema_mismatch(panel_mols):
    _, batch = _batch(panel_mols)
    other = descriptor.Calculator([descriptor.MordredSource()]).calculate_batch(panel_mols)
    with pytest.raises(ValueError):
        _ = batch + other


def test_slice_returns_batch(panel_mols):
    _, batch = _batch(panel_mols)
    head = batch[:2]
    assert isinstance(head, descriptor.Batch)
    assert head.size == 2


def test_dict_batch_raises_regardless_of_column_count(panel_mols):
    # Two columns previously slipped through dict() as a bogus {key: key} map
    # because each row dict is a two-element iterable; assert it now raises.
    two_col = descriptor.Calculator(
        [(descriptor.PropertySource(), ["XLogP", "HBA"])]
    ).calculate_batch(panel_mols)
    assert len(two_col.schema) == 2
    with pytest.raises(TypeError):
        dict(two_col)

    # Zero columns and three-or-more columns must raise too (column-independent).
    zero_col = descriptor.Calculator([]).calculate_batch(panel_mols)
    assert len(zero_col.schema) == 0
    with pytest.raises(TypeError):
        dict(zero_col)

    three_col = descriptor.Calculator(
        [(descriptor.PropertySource(), ["XLogP", "HBA", "HeavyAtomCount"])]
    ).calculate_batch(panel_mols)
    assert len(three_col.schema) == 3
    with pytest.raises(TypeError):
        dict(three_col)

    # keys() refusing the mapping protocol must not break column form.
    columns = two_col.to_dict()
    assert set(columns) == {"XLogP", "HBA"}
    assert len(columns["HBA"]) == len(panel_mols)


def test_integer_indexing_reuses_the_column_names(monkeypatch, aspirin_mol):
    # Building the names copies the schema, an O(columns) cost (1,826 Mordred
    # columns) that must be paid once per batch, not once per row.
    batch = descriptor.Batch.from_descriptor_sets([descriptor.mordred(aspirin_mol)] * 50)
    schema_ptr = descriptor.Batch._schema_ptr
    calls = 0

    def counting_schema_ptr(self):
        nonlocal calls
        calls += 1
        return schema_ptr(self)

    monkeypatch.setattr(descriptor.Batch, "_schema_ptr", counting_schema_ptr)
    rows = [batch[i] for i in range(50)]
    assert calls == 1
    assert list(rows[0]) == list(batch.schema.names)


def test_names_cache_follows_a_schema_set_by_the_first_append(aspirin_mol):
    batch = descriptor.Batch.from_descriptor_sets([])
    assert batch.column_names == ()
    row = descriptor.mordred(aspirin_mol)
    batch.append(row)
    assert batch.column_names == row.schema.names
    assert list(batch[0]) == list(row.schema.names)
