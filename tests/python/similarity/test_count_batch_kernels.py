"""Tests for the counted fingerprint batch kernels."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _openeye_mol(smiles: str):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def _count_fingerprints():
    from vallis.chem import fingerprint

    return [
        fingerprint.morgan_count(_openeye_mol("CCO"), num_bits=128),
        fingerprint.morgan_count(_openeye_mol("CCN"), num_bits=128),
        fingerprint.morgan_count(_openeye_mol("CCCO"), num_bits=128),
    ]


def test_count_batch_views_and_pdist_shape():
    from vallis.chem import fingerprint, similarity

    fps = _count_fingerprints()
    batch = fingerprint.CountBatch.from_fingerprints(fps)

    assert batch.size == 3
    assert batch.num_bits == 128
    assert batch.row_offsets.shape == (4,)
    assert batch.indices.shape == batch.counts.shape
    assert batch.entry_count == len(batch.indices)
    assert batch.row_offsets[0] == 0
    assert batch.row_offsets[-1] == batch.entry_count
    assert batch.indices.flags.writeable is False
    assert batch.counts.flags.writeable is False
    assert batch.row_offsets.flags.writeable is False

    values = similarity.pdist(batch, similarity.Metric.tanimoto())
    expected = np.array(
        [
            similarity.compare(fps[0], fps[1], similarity.Metric.tanimoto()),
            similarity.compare(fps[0], fps[2], similarity.Metric.tanimoto()),
            similarity.compare(fps[1], fps[2], similarity.Metric.tanimoto()),
        ]
    )
    np.testing.assert_allclose(values, expected)


def test_count_query_to_batch_matches_scalar_compare():
    from vallis.chem import fingerprint, similarity

    fps = _count_fingerprints()
    batch = fingerprint.CountBatch.from_fingerprints(fps)

    values = similarity.compare(fps[0], batch, similarity.Metric.dice())
    expected = np.array([similarity.compare(fps[0], fp, similarity.Metric.dice()) for fp in fps])

    assert values.shape == (batch.size,)
    np.testing.assert_allclose(values, expected)


def test_count_cdist_matches_scalar_compare():
    from vallis.chem import fingerprint, similarity

    fps = _count_fingerprints()
    a = fingerprint.CountBatch.from_fingerprints(fps[:2])
    b = fingerprint.CountBatch.from_fingerprints(fps[1:])

    values = similarity.cdist(a, b, similarity.Metric.jaccard())
    expected = np.array(
        [
            [similarity.compare(left, right, similarity.Metric.jaccard()) for right in fps[1:]]
            for left in fps[:2]
        ]
    )

    assert values.shape == (2, 2)
    np.testing.assert_allclose(values, expected)


def test_count_batch_from_molecules_matches_from_fingerprints(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    direct = fingerprint.CountBatch.from_molecules(mols, fingerprint.MorganGenerator(radius=2))
    manual = fingerprint.CountBatch.from_fingerprints(
        [fingerprint.morgan_count(m, radius=2) for m in mols]
    )

    assert direct.size == manual.size
    np.testing.assert_array_equal(direct.indices, manual.indices)
    np.testing.assert_array_equal(direct.counts, manual.counts)
    np.testing.assert_array_equal(direct.row_offsets, manual.row_offsets)


def test_count_batch_from_molecules_forwards_options(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    ecfp = fingerprint.CountBatch.from_molecules(mols, fingerprint.MorganGenerator(radius=2))
    fcfp = fingerprint.CountBatch.from_molecules(
        mols, fingerprint.MorganGenerator(radius=2, use_features=True)
    )

    assert not (
        np.array_equal(ecfp.indices, fcfp.indices) and np.array_equal(ecfp.counts, fcfp.counts)
    )


def test_count_batch_from_molecules_empty_returns_empty_batch():
    from vallis.chem import fingerprint

    batch = fingerprint.CountBatch.from_molecules([], fingerprint.MorganGenerator())
    assert batch.size == 0


def test_count_batch_from_molecules_rejects_wrong_element_type(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    with pytest.raises(TypeError, match="generator must be a MorganGenerator"):
        fingerprint.CountBatch.from_molecules(mols, fingerprint.morgan_count)


# ============================================================================
# CountBatch64
# ============================================================================

NUM_BITS = 8
ROWS = [([0, 1, 5], [2, 1, 4]), ([1, 5, 7], [3, 4, 1]), ([], []), ([6], [5])]
WEIGHTS = [0.5 + index for index in range(NUM_BITS)]

# Every metric the count kernels accept, with the parameters it needs.
COUNT_METRICS: dict[str, tuple[Any, ...]] = {
    "euclidean": (),
    "manhattan": (),
    "chebyshev": (),
    "minkowski": (3.0, WEIGHTS),
    "standardized_euclidean": (WEIGHTS,),
    "mahalanobis": (np.diag(WEIGHTS).ravel().tolist(),),
    "haversine": (),
    "hamming": (),
    "canberra": (),
    "bray_curtis": (),
    "jaccard": (),
    "matching": (),
    "dice": (),
    "kulsinski": (),
    "rogers_tanimoto": (),
    "russell_rao": (),
    "sokal_michener": (),
    "sokal_sneath": (),
    "tanimoto": (),
    "tversky": (0.5, 0.5),
}


def _count_spec(num_bits: int) -> Any:
    from vallis.chem import fingerprint

    spec = fingerprint.Spec()
    spec.size_bits = num_bits
    spec.value_type = fingerprint.ValueType_COUNTED
    return spec


def _both_widths(num_bits: int, rows: list[tuple[list[int], list[int]]]) -> tuple[Any, ...]:
    """Return the rows as 32-bit fingerprints and batch, then as 64-bit ones."""
    from vallis.chem import fingerprint

    spec = _count_spec(num_bits)
    narrow = [fingerprint.CountFingerprint(spec, *row) for row in rows]
    wide = [fingerprint.CountFingerprint64(spec, *row) for row in rows]
    return (
        narrow,
        fingerprint.CountBatch.from_fingerprints(narrow),
        wide,
        fingerprint.CountBatch64.from_fingerprints(wide),
    )


def test_count_metrics_cover_every_metric():
    from vallis.chem import similarity

    factories = {
        name
        for name, member in vars(similarity.Metric).items()
        if isinstance(member, staticmethod) and not name.startswith("_")
    }

    # seuclidean is another name for standardized_euclidean.
    assert set(COUNT_METRICS) == factories - {"seuclidean"}


@pytest.mark.parametrize("name", COUNT_METRICS)
def test_count_batch64_kernels_match_count_batch(name):
    from vallis.chem import similarity

    metric = getattr(similarity.Metric, name)(*COUNT_METRICS[name])
    if name == "haversine":
        fps, batch, fps64, batch64 = _both_widths(2, [([0, 1], [1, 2]), ([1], [1]), ([0], [3])])
    else:
        fps, batch, fps64, batch64 = _both_widths(NUM_BITS, ROWS)

    np.testing.assert_array_equal(
        similarity.pdist(batch64, metric), similarity.pdist(batch, metric)
    )
    np.testing.assert_array_equal(
        similarity.cdist(batch64, batch64, metric), similarity.cdist(batch, batch, metric)
    )
    np.testing.assert_array_equal(
        similarity.compare(fps64[0], batch64, metric), similarity.compare(fps[0], batch, metric)
    )
    assert similarity.compare(fps64[0], fps64[1], metric) == similarity.compare(
        fps[0], fps[1], metric
    )


def test_count_batch64_kernels_reject_what_count_batch_kernels_reject():
    from vallis.chem import similarity

    _, batch, _, batch64 = _both_widths(NUM_BITS, ROWS)
    for metric in (
        similarity.Metric.haversine(),
        similarity.Metric.tversky(0.25, 0.75),
        similarity.Metric.minkowski(3.0, [1.0]),
        similarity.Metric.standardized_euclidean([1.0]),
        similarity.Metric.mahalanobis([1.0]),
    ):
        with pytest.raises(ValueError) as narrow:
            similarity.pdist(batch, metric)
        with pytest.raises(ValueError) as wide:
            similarity.pdist(batch64, metric)
        assert str(wide.value) == str(narrow.value)


@pytest.mark.parametrize(
    ("name", "args", "expected"),
    [("tanimoto", (), 0.0), ("manhattan", (), 7.0), ("minkowski", (3.0,), 133 ** (1 / 3))],
)
def test_indices_with_equal_low_bits_stay_distinct(name, args, expected):
    from vallis.chem import fingerprint, similarity

    spec = _count_spec(2**64 - 1)
    a = fingerprint.CountFingerprint64(spec, [2**32 + 5], [2])
    b = fingerprint.CountFingerprint64(spec, [2**33 + 5], [5])
    batch = fingerprint.CountBatch64.from_fingerprints([a, b])
    metric = getattr(similarity.Metric, name)(*args)

    assert similarity.compare(a, b, metric) == pytest.approx(expected)
    assert similarity.compare(a, batch, metric)[1] == pytest.approx(expected)
    assert similarity.cdist(batch, batch, metric)[0, 1] == pytest.approx(expected)
    assert similarity.pdist(batch, metric)[0] == pytest.approx(expected)


def test_mixing_count_batch64_with_count_batch_raises():
    from vallis.chem import similarity

    fps, batch, fps64, batch64 = _both_widths(NUM_BITS, ROWS)
    metric = similarity.Metric.tanimoto()

    with pytest.raises(TypeError, match=r"cdist expects .*CountBatch64/CountBatch64"):
        similarity.cdist(batch64, batch, metric)
    with pytest.raises(TypeError, match="cdist expects"):
        similarity.cdist(batch, batch64, metric)
    with pytest.raises(TypeError, match=r"compare expects .*CountFingerprint64/CountBatch64"):
        similarity.compare(fps[0], batch64, metric)
    with pytest.raises(TypeError, match="compare expects"):
        similarity.compare(fps64[0], batch, metric)
    with pytest.raises(TypeError, match="compare expects"):
        similarity.compare(fps64[0], fps[0], metric)


def test_count_batch64_with_mismatched_specs_raises():
    from vallis.chem import similarity

    _, _, fps64, batch64 = _both_widths(NUM_BITS, ROWS)
    _, _, other_fps64, other_batch64 = _both_widths(2 * NUM_BITS, ROWS)
    metric = similarity.Metric.tanimoto()

    with pytest.raises(ValueError, match="specifications must match"):
        similarity.cdist(batch64, other_batch64, metric)
    with pytest.raises(ValueError, match="specification must match"):
        similarity.compare(other_fps64[0], batch64, metric)
    with pytest.raises(ValueError, match="specifications must match"):
        similarity.compare(fps64[0], other_fps64[0], metric)
