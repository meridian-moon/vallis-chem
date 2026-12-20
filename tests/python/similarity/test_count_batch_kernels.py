"""Tests for the counted fingerprint batch kernels."""

from __future__ import annotations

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
