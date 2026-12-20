"""Tests for the dense fingerprint batch kernels."""

import numpy as np
import pytest


def test_batch_views_and_pdist_shape():
    from vallis.chem import fingerprint, similarity

    fps = [
        fingerprint.Fingerprint.from_on_bits(64, [0, 1], algorithm="unit-test"),
        fingerprint.Fingerprint.from_on_bits(64, [0], algorithm="unit-test"),
        fingerprint.Fingerprint.from_on_bits(64, [2], algorithm="unit-test"),
    ]
    batch = fingerprint.Batch.from_fingerprints(fps)

    assert batch.words.shape == (3, 1)
    assert batch.popcounts.tolist() == [2, 1, 1]
    assert batch.words.flags.writeable is False
    assert batch.popcounts.flags.writeable is False

    values = similarity.pdist(batch, similarity.Metric.tanimoto())
    np.testing.assert_allclose(values, np.array([0.5, 0.0, 0.0]))


def test_cdist_shape_and_values():
    from vallis.chem import fingerprint, similarity

    a = fingerprint.Batch.from_fingerprints(
        [
            fingerprint.Fingerprint.from_on_bits(64, [0, 1], algorithm="unit-test"),
            fingerprint.Fingerprint.from_on_bits(64, [2, 3], algorithm="unit-test"),
        ]
    )
    b = fingerprint.Batch.from_fingerprints(
        [
            fingerprint.Fingerprint.from_on_bits(64, [0, 1], algorithm="unit-test"),
            fingerprint.Fingerprint.from_on_bits(64, [3], algorithm="unit-test"),
        ]
    )

    values = similarity.cdist(a, b, similarity.Metric.tanimoto())
    assert values.shape == (2, 2)
    assert values[0, 0] == pytest.approx(1.0)
    assert values[0, 1] == pytest.approx(0.0)
    assert values[1, 0] == pytest.approx(0.0)
    assert values[1, 1] == pytest.approx(0.5)


def test_batch_from_molecules_matches_from_fingerprints(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    direct = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator(radius=2))
    manual = fingerprint.Batch.from_fingerprints([fingerprint.morgan(m, radius=2) for m in mols])

    assert direct.size == manual.size
    np.testing.assert_array_equal(direct.words, manual.words)
    np.testing.assert_array_equal(direct.popcounts, manual.popcounts)


def test_batch_from_molecules_forwards_options(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    ecfp = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator(radius=2))
    fcfp = fingerprint.Batch.from_molecules(
        mols, fingerprint.MorganGenerator(radius=2, use_features=True)
    )

    assert not np.array_equal(ecfp.words, fcfp.words)


def test_batch_from_molecules_empty_returns_empty_batch(panel_mols):
    from vallis.chem import fingerprint

    generator = fingerprint.MorganGenerator()
    batch = fingerprint.Batch.from_molecules([], generator)
    assert batch.size == 0
    assert batch.spec == generator.fingerprint(panel_mols[0]).spec


def test_batch_from_molecules_rejects_wrong_element_type(panel_mols):
    from vallis.chem import fingerprint

    mols = panel_mols
    with pytest.raises(TypeError, match="generator must be a MorganGenerator"):
        fingerprint.Batch.from_molecules(mols, fingerprint.morgan)
