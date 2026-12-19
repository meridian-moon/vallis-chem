"""Tests for sparse binary fingerprint scalar comparisons."""

from __future__ import annotations

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _openeye_mol(smiles: str):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def _sparse_bits(fp) -> set[int]:
    return {int(index) for index in fp.indices}


def _binary_stats(a: set[int], b: set[int]) -> tuple[int, int, int, int]:
    intersection = len(a & b)
    only_a = len(a - b)
    only_b = len(b - a)
    xor_count = only_a + only_b
    return intersection, only_a, only_b, xor_count


def test_sparse_binary_compare_matches_set_math():
    from vallis.chem import fingerprint, similarity

    left = fingerprint.morgan_sparse(_openeye_mol("CCO"), radius=2)
    right = fingerprint.morgan_sparse(_openeye_mol("CCN"), radius=2)
    intersection, only_left, only_right, xor_count = _binary_stats(
        _sparse_bits(left),
        _sparse_bits(right),
    )

    tanimoto = intersection / (intersection + only_left + only_right)
    dice_distance = xor_count / (intersection + len(left.indices) + only_right)
    tversky = intersection / (intersection + 0.25 * only_left + 0.75 * only_right)

    assert similarity.compare(left, right, similarity.Metric.tanimoto()) == pytest.approx(tanimoto)
    assert similarity.compare(left, right, similarity.Metric.jaccard()) == pytest.approx(
        1.0 - tanimoto,
    )
    assert similarity.compare(left, right, similarity.Metric.dice()) == pytest.approx(dice_distance)
    assert similarity.compare(left, right, similarity.Metric.tversky(0.25, 0.75)) == pytest.approx(
        tversky,
    )
    assert similarity.compare(left, right, similarity.Metric.manhattan()) == pytest.approx(
        xor_count
    )


def test_sparse_binary_compare_rejects_different_specs():
    from vallis.chem import fingerprint, similarity

    left = fingerprint.morgan_sparse(_openeye_mol("CCO"), radius=2)
    right = fingerprint.morgan_sparse(_openeye_mol("CCO"), radius=1)

    with pytest.raises(ValueError, match="specification"):
        similarity.compare(left, right, similarity.Metric.tanimoto())
