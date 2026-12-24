"""Tests for the concise ``__repr__`` and ``__len__`` dunders on the Python classes."""

from __future__ import annotations

import pytest


def test_repr_reports_num_bits_popcount_and_source_type():
    from vallis.chem import fingerprint

    fp = fingerprint.Fingerprint.from_on_bits(8, [0, 1, 5], algorithm="unit-test")

    assert repr(fp) == "Fingerprint(num_bits=8, popcount=3, source_type='unit-test')"
    # str() inherits __repr__.
    assert str(fp) == repr(fp)


def test_single_fingerprint_reprs(aspirin_mol):
    from vallis.chem import fingerprint

    dense = fingerprint.morgan(aspirin_mol)
    sparse = fingerprint.morgan_sparse(aspirin_mol)
    count = fingerprint.morgan_count(aspirin_mol)

    dense_repr = repr(dense)
    assert dense_repr.startswith("Fingerprint(num_bits=2048, popcount=")
    assert "source_type='Morgan'" in dense_repr

    # Sparse and count fingerprints intentionally omit num_bits: it is the
    # unfolded identifier domain (often the full uint64 space), not a fold size.
    sparse_repr = repr(sparse)
    assert sparse_repr.startswith("SparseFingerprint(popcount=")
    assert "source_type='Morgan'" in sparse_repr
    assert "num_bits" not in sparse_repr

    count_repr = repr(count)
    assert count_repr.startswith("CountFingerprint(nonzero_count=")
    assert "total_count=" in count_repr
    assert "num_bits" not in count_repr


def test_count_fingerprint64_repr(aspirin_mol):
    from vallis.chem import fingerprint

    count64 = fingerprint.topological_torsion_sparse_count(aspirin_mol)

    count64_repr = repr(count64)
    assert count64_repr.startswith("CountFingerprint64(nonzero_count=")
    assert "total_count=" in count64_repr
    assert "source_type='TopologicalTorsions'" in count64_repr
    assert "num_bits" not in count64_repr


def test_batch_reprs_and_len(panel_mols):
    from vallis.chem import fingerprint

    dense = fingerprint.Batch.from_molecules(panel_mols, fingerprint.MorganGenerator())
    count = fingerprint.CountBatch.from_molecules(panel_mols, fingerprint.MorganGenerator())
    count64 = fingerprint.CountBatch64.from_molecules(
        panel_mols, fingerprint.TopologicalTorsionGenerator()
    )
    sparse = fingerprint.SparseBatch.from_molecules(panel_mols, fingerprint.MorganGenerator())

    assert repr(dense) == "Batch(size=4, num_bits=2048, source_type='Morgan')"
    assert len(dense) == dense.size == 4

    count_repr = repr(count)
    assert count_repr.startswith("CountBatch(size=4, entry_count=")
    assert "source_type='Morgan'" in count_repr
    assert "num_bits" not in count_repr
    assert len(count) == count.size == 4

    count64_repr = repr(count64)
    assert count64_repr.startswith("CountBatch64(size=4, entry_count=")
    assert "source_type='TopologicalTorsions'" in count64_repr
    assert "num_bits" not in count64_repr
    assert len(count64) == count64.size == 4

    sparse_repr = repr(sparse)
    assert sparse_repr.startswith("SparseBatch(size=4, entry_count=")
    assert "source_type='Morgan'" in sparse_repr
    assert "num_bits" not in sparse_repr
    assert len(sparse) == sparse.size == 4


def test_empty_batch_repr_and_len_do_not_raise():
    from vallis.chem import fingerprint

    empty = fingerprint.Batch.from_fingerprints([])

    assert repr(empty) == "Batch(size=0, num_bits=0, source_type='')"
    assert len(empty) == 0


def test_schema_repr_and_len():
    descriptor = pytest.importorskip("vallis.chem.descriptor")

    schema = descriptor.Schema(
        [
            descriptor.Definition("mw", "float"),
            descriptor.Definition("hba", "int"),
        ]
    )

    assert repr(schema) == "Schema(columns=2)"
    assert len(schema) == 2


def test_schema_backed_row_repr():
    descriptor = pytest.importorskip("vallis.chem.descriptor")

    schema = descriptor.Schema(
        [
            descriptor.Definition("mw", "float"),
            descriptor.Definition("hba", "int"),
        ]
    )

    with_id = descriptor.Row(schema, {"mw": 180.16, "hba": 4}, row_id="aspirin")
    without_id = descriptor.Row(schema, {"mw": 46.07, "hba": 1})

    assert repr(with_id) == "Row(columns=2, row_id='aspirin')"
    # row_id is omitted when empty.
    assert repr(without_id) == "Row(columns=2)"


def test_legacy_row_repr():
    descriptor = pytest.importorskip("vallis.chem.descriptor")

    legacy = descriptor.Row.from_integers([2, 7, 11], counts=[4, 1, 3])

    assert repr(legacy) == "Row(value_type='integer', size=3, total_count=8)"


def test_descriptor_batch_reprs_and_len():
    descriptor = pytest.importorskip("vallis.chem.descriptor")

    schema = descriptor.Schema([descriptor.Definition("mw", "float")])
    schema_batch = descriptor.Batch.from_descriptors(
        [
            descriptor.Row(schema, {"mw": 180.16}),
            descriptor.Row(schema, {"mw": 46.07}),
        ]
    )

    assert repr(schema_batch) == "Batch(size=2, columns=1)"
    assert len(schema_batch) == 2

    legacy_batch = descriptor.Batch.from_descriptors(
        [descriptor.Row.from_integers([1, 2, 3], counts=[4, 5, 6])]
    )

    assert repr(legacy_batch) == "Batch(size=1, value_type='integer')"
    assert len(legacy_batch) == 1


def test_metric_repr_non_parametric_and_tversky():
    from vallis.chem import similarity

    assert repr(similarity.Metric.tanimoto()) == "Metric(name='tanimoto', type='similarity')"

    tversky_repr = repr(similarity.Metric.tversky(0.3, 0.7))
    assert tversky_repr.startswith("Metric(name='tversky', type='similarity'")
    assert "alpha=0.3" in tversky_repr
    assert "beta=0.7" in tversky_repr


def test_generator_reprs_use_correct_class_name():
    from vallis.chem import fingerprint

    assert repr(fingerprint.MorganGenerator(radius=3, num_bits=1024)) == (
        "MorganGenerator(radius=3, num_bits=1024)"
    )
    assert repr(fingerprint.TopologicalTorsionGenerator()) == (
        "TopologicalTorsionGenerator(torsion_atom_count=4, num_bits=2048)"
    )
    assert repr(fingerprint.AtomPairGenerator()) == (
        "AtomPairGenerator(min_distance=1, max_distance=30, num_bits=2048)"
    )
