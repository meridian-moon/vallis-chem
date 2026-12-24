"""``CountBatch64`` holds unfolded topological-torsion counts, whose indices are uint64.

The rows must equal :func:`topological_torsion_sparse_count`, molecule by molecule, and
indices past ``2**32`` must survive every way in and out of the batch. The view, storage
and build-pipeline behaviour every batch type shares is covered with the other types in
``test_native_view_guard.py``, ``test_vector_lifetime.py`` and ``test_from_reader.py``.
"""

import gc

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

from vallis.chem import fingerprint, io  # noqa: E402

SMILES = ("CC(=O)Nc1ccc(O)cc1", "CCO", "c1ccc2ccccc2c1", "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O")

# What a 32-bit column would truncate to 5.
WIDE_INDEX = 2**32 + 5


@pytest.fixture
def smiles_path(tmp_path):
    path = tmp_path / "molecules.smi"
    path.write_text("".join(f"{smiles} mol{i}\n" for i, smiles in enumerate(SMILES)))
    return str(path)


def _wide_batch():
    spec = fingerprint.Spec()
    spec.size_bits = 2**64 - 1
    spec.value_type = fingerprint.ValueType_COUNTED
    spec.source_type = "wide"
    batch = fingerprint.CountBatch64(spec)
    batch.append(
        fingerprint.CountFingerprint64(spec, [5, WIDE_INDEX, 2**64 - 2], [1, 2, 3]), "wide", 7
    )
    batch.append(fingerprint.CountFingerprint64(spec, [], []), "", 9)
    batch.append(fingerprint.CountFingerprint64(spec, [WIDE_INDEX], [4]))
    return batch


@pytest.mark.parametrize("method", ["from_reader", "from_molecules"])
@pytest.mark.parametrize(
    ("row_options", "generator_options"),
    [
        ({}, {}),
        ({}, {"count_simulation": False, "num_bits": 512}),
        ({"torsion_atom_count": 3, "use_chirality": True}, {}),
    ],
    ids=["defaults", "ignored-options", "chiral"],
)
def test_count_batch64_from_reader_matches_the_free_function(
    smiles_path, method, row_options, generator_options
):
    generator = fingerprint.TopologicalTorsionGenerator(**row_options, **generator_options)
    rows = [
        fingerprint.topological_torsion_sparse_count(mol, **row_options)
        for mol in io.read(smiles_path)
    ]
    expected = fingerprint.CountBatch64.from_fingerprints(rows)

    batch = getattr(fingerprint.CountBatch64, method)(io.read(smiles_path), generator)

    assert batch.spec == rows[0].spec
    assert batch.num_bits == rows[0].num_bits
    assert batch.indices.dtype == np.uint64
    assert batch.counts.dtype == np.uint32
    np.testing.assert_array_equal(batch.indices, np.concatenate([row.indices for row in rows]))
    np.testing.assert_array_equal(batch.counts, np.concatenate([row.counts for row in rows]))
    np.testing.assert_array_equal(batch.row_offsets, expected.row_offsets)
    assert batch.entry_count == sum(row.nonzero_count for row in rows)
    assert batch.titles() == [f"mol{i}" for i in range(len(SMILES))]
    assert batch.record_indices() == list(range(len(SMILES)))


def test_default_torsion_identifiers_need_64_bits(smiles_path):
    batch = fingerprint.CountBatch64.from_reader(
        io.read(smiles_path), fingerprint.TopologicalTorsionGenerator()
    )
    assert int(batch.indices.max()) > 2**32


def test_count_batch64_round_trips_through_pyarrow():
    pa = pytest.importorskip("pyarrow")
    batch = _wide_batch()

    table = pa.table(batch)
    back = fingerprint.CountBatch64.from_arrow(table)

    assert table.column("indices").to_pylist() == [[5, WIDE_INDEX, 2**64 - 2], [], [WIDE_INDEX]]
    assert table.column("counts").to_pylist() == [[1, 2, 3], [], [4]]
    assert back == batch
    assert back.indices.tolist() == [5, WIDE_INDEX, 2**64 - 2, WIDE_INDEX]
    assert back.titles() == ["wide", "", ""]
    assert back.record_indices() == [7, 9, 2]


@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_count_batch64_round_trips_through_a_file(tmp_path, suffix):
    batch = _wide_batch()
    path = tmp_path / f"counts{suffix}"
    io.write_table(path, batch)
    assert fingerprint.CountBatch64.from_arrow(io.read_table(path)) == batch


def test_count_batch64_views_outlive_the_batch():
    batch = _wide_batch()
    views = (batch.indices, batch.counts, batch.row_offsets)

    batch.append(fingerprint.CountFingerprint64(batch.spec, [1], [1]))
    del batch
    gc.collect()

    indices, counts, row_offsets = views
    assert indices.tolist() == [5, WIDE_INDEX, 2**64 - 2, WIDE_INDEX]
    assert counts.tolist() == [1, 2, 3, 4]
    assert row_offsets.tolist() == [0, 3, 3, 4]


class _RecordedUse:
    """An iterable that counts every ``iter`` and ``next`` call on it."""

    def __init__(self):
        self.calls = 0

    def __iter__(self):
        self.calls += 1
        return self

    def __next__(self):
        self.calls += 1
        raise StopIteration


@pytest.mark.parametrize(
    ("generator", "message"),
    [
        (fingerprint.MorganGenerator(), "Morgan has no 64-bit unfolded count form"),
        (
            fingerprint.MorganGenerator(count_simulation=True),
            "Morgan has no 64-bit unfolded count form",
        ),
        (
            fingerprint.AtomPairGenerator(),
            "TopologicalAtomPair has no 64-bit unfolded count form",
        ),
    ],
    ids=["morgan", "morgan-count-simulation", "atom-pair"],
)
@pytest.mark.parametrize("method", ["from_reader", "from_molecules"])
def test_generator_without_the_form_raises_type_error(smiles_path, method, generator, message):
    build = getattr(fingerprint.CountBatch64, method)
    mols = _RecordedUse()
    with pytest.raises(TypeError, match=message):
        build(mols, generator)
    assert mols.calls == 0

    reader = io.read(smiles_path)
    with pytest.raises(TypeError, match=message):
        build(reader, generator)
    assert reader.records_reported == 0
    assert len(list(reader)) == len(SMILES)


def test_other_logic_errors_of_a_build_are_not_type_errors(benzene):
    # No vector holds 2**62 records, so the build itself throws a std::length_error, a
    # std::logic_error like the one for a missing form.
    with pytest.raises(RuntimeError):
        fingerprint.CountBatch64.from_molecules(
            [benzene], fingerprint.TopologicalTorsionGenerator(), chunk_size=2**62
        )


def test_the_two_count_batch_types_take_only_their_own_fingerprints(benzene):
    folded = fingerprint.topological_torsion_count(benzene)
    unfolded = fingerprint.topological_torsion_sparse_count(benzene)
    with pytest.raises(TypeError, match="item 0"):
        fingerprint.CountBatch64.from_fingerprints([folded])
    with pytest.raises(TypeError, match="item 0"):
        fingerprint.CountBatch.from_fingerprints([unfolded])
    with pytest.raises(TypeError):
        fingerprint.CountBatch64(unfolded.spec).append(folded)


def test_count_batch64_is_not_equal_to_a_count_batch(benzene):
    # Both types can hold this spec and no rows; the type still tells them apart.
    spec = fingerprint.topological_torsion_count(benzene).spec
    assert fingerprint.CountBatch64(spec) != fingerprint.CountBatch(spec)
    assert fingerprint.CountBatch64(spec) == fingerprint.CountBatch64(spec)
