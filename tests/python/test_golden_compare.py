"""Tests for the rule that compares results with the golden ones of oecluster 5.30.0.

The arrays are made up, under the names of real cases, so that a failure here is one of the rule
and not of a port.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from cluster import golden_cases

EXACT_FLOATS = "distance.fingerprint.morgan.binary.tanimoto"
EXACT_COUNTS = "labels.butina.matrix.1"
RELATIVE = "distance.descriptor.euclidean"
ABSOLUTE = "distance.rocs.combo"

# Longer than SAMPLE_SIZE, so an exact float case of this size is stored as a digest.
LONG = 5 * golden_cases.SAMPLE_SIZE

Golden = np.ndarray | golden_cases.Digest


def values(size: int) -> np.ndarray:
    """Return ``size`` different values between 0.25 and 0.75."""
    return np.random.default_rng(0).uniform(0.25, 0.75, size)


def stored(tmp_path: Path, name: str, array: np.ndarray) -> Golden:
    """Write ``array`` as the golden result of ``name`` and read it back."""
    path = tmp_path / "golden.npz"
    golden_cases.save_golden(path, {name: array})
    return golden_cases.load_golden(path)[name]


def flip_last_bit(array: np.ndarray, position: int) -> np.ndarray:
    """Return a copy of ``array`` with the lowest bit of one value changed."""
    changed = array.copy()
    changed.view(np.int64)[position] ^= 1
    return changed


def unsampled_position() -> int:
    """Return a position whose value a digest of ``LONG`` values does not keep."""
    sampled = set(golden_cases.sample_positions(LONG).tolist())
    return next(position for position in range(LONG) if position not in sampled)


@pytest.mark.parametrize(
    ("name", "array"),
    [
        (EXACT_FLOATS, values(200)),
        (EXACT_FLOATS, values(LONG)),
        (EXACT_COUNTS, np.arange(-1, 199)),
        (RELATIVE, values(200)),
        (RELATIVE, np.array([0.0, np.nan, np.inf, -np.inf, 0.5])),
        (ABSOLUTE, values(200)),
    ],
    ids=["exact", "digest", "counts", "relative", "not-finite", "absolute"],
)
def test_unchanged_data_passes(tmp_path: Path, name: str, array: np.ndarray) -> None:
    golden = stored(tmp_path, name, array)
    golden_cases.compare(name, array.copy(), golden, recorded_here=True)


def test_one_bit_fails_an_exact_case(tmp_path: Path) -> None:
    array = values(200)
    golden = stored(tmp_path, EXACT_FLOATS, array)
    assert isinstance(golden, np.ndarray)
    with pytest.raises(AssertionError, match=r"1 of 200 values differ; the worst is at \(7,\)"):
        golden_cases.compare(EXACT_FLOATS, flip_last_bit(array, 7), golden, recorded_here=True)


def test_one_count_fails_an_exact_case(tmp_path: Path) -> None:
    array = np.arange(200)
    golden = stored(tmp_path, EXACT_COUNTS, array)
    changed = array.copy()
    changed[7] += 1
    with pytest.raises(AssertionError, match=r"1 of 200 values differ; the worst is at \(7,\)"):
        golden_cases.compare(EXACT_COUNTS, changed, golden, recorded_here=True)


def test_unsampled_value_fails_a_digest_case(tmp_path: Path) -> None:
    array = values(LONG)
    golden = stored(tmp_path, EXACT_FLOATS, array)
    assert isinstance(golden, golden_cases.Digest)
    changed = flip_last_bit(array, unsampled_position())
    with pytest.raises(AssertionError, match="none of the 1000 sampled values does"):
        golden_cases.compare(EXACT_FLOATS, changed, golden, recorded_here=True)


@pytest.mark.parametrize(
    ("name", "accepted", "refused"),
    [(RELATIVE, 5e-13, 1e-9), (ABSOLUTE, 8e-7, 2e-6)],
    ids=["relative", "absolute"],
)
def test_tolerance(tmp_path: Path, name: str, accepted: float, refused: float) -> None:
    array = values(200)
    # At 0.5 a relative difference and an absolute one are not the same number.
    array[7] = 0.5
    golden = stored(tmp_path, name, array)
    scale = 1.0 if name == ABSOLUTE else array[7]

    changed = array.copy()
    changed[7] += accepted * scale
    golden_cases.compare(name, changed, golden, recorded_here=True)

    changed[7] = array[7] + refused * scale
    with pytest.raises(AssertionError, match=r"1 of 200 values differ by more than"):
        golden_cases.compare(name, changed, golden, recorded_here=True)


@pytest.mark.parametrize(
    ("name", "size"),
    [(EXACT_FLOATS, 200), (EXACT_FLOATS, LONG), (RELATIVE, 200), (ABSOLUTE, 200)],
    ids=["exact", "digest", "relative", "absolute"],
)
def test_nan_in_place_of_a_number_fails(tmp_path: Path, name: str, size: int) -> None:
    array = values(size)
    golden = stored(tmp_path, name, array)
    changed = array.copy()
    changed[0] = np.nan
    with pytest.raises(AssertionError, match="got nan"):
        golden_cases.compare(name, changed, golden, recorded_here=True)


def test_number_in_place_of_nan_fails(tmp_path: Path) -> None:
    array = values(200)
    array[7] = np.nan
    golden = stored(tmp_path, RELATIVE, array)
    with pytest.raises(AssertionError, match="expected nan"):
        golden_cases.compare(RELATIVE, values(200), golden, recorded_here=True)


@pytest.mark.parametrize(
    ("name", "size"),
    [(EXACT_FLOATS, 200), (EXACT_FLOATS, LONG), (RELATIVE, 200)],
    ids=["exact", "digest", "relative"],
)
def test_wrong_shape_fails(tmp_path: Path, name: str, size: int) -> None:
    array = values(size)
    golden = stored(tmp_path, name, array)
    with pytest.raises(AssertionError, match="got shape"):
        golden_cases.compare(name, array[:-1], golden, recorded_here=True)
    # The same values in another shape have the same digest.
    with pytest.raises(AssertionError, match="got shape"):
        golden_cases.compare(name, array.reshape(-1, 10), golden, recorded_here=True)


@pytest.mark.parametrize("size", [200, LONG], ids=["array", "digest"])
def test_another_platform_may_round_an_exact_float(tmp_path: Path, size: int) -> None:
    array = values(size)
    golden = stored(tmp_path, EXACT_FLOATS, array)
    changed = array * (1 + 5e-13)
    golden_cases.compare(EXACT_FLOATS, changed, golden, recorded_here=False)
    changed[0] = array[0] * (1 + 1e-9)
    with pytest.raises(AssertionError, match="differ by more than 1e-12 relative"):
        golden_cases.compare(EXACT_FLOATS, changed, golden, recorded_here=False)


def test_another_platform_may_miss_zero_by_rounding(tmp_path: Path) -> None:
    golden = stored(tmp_path, RELATIVE, np.array([0.0, 4e-15, 0.5]))
    golden_cases.compare(RELATIVE, np.array([3e-15, 9e-15, 0.5]), golden, recorded_here=False)
    with pytest.raises(AssertionError, match="1 of 3 values"):
        golden_cases.compare(RELATIVE, np.array([1e-9, 4e-15, 0.5]), golden, recorded_here=False)


def test_another_platform_needs_the_same_counts(tmp_path: Path) -> None:
    array = np.arange(200)
    golden = stored(tmp_path, EXACT_COUNTS, array)
    changed = array.copy()
    changed[7] += 1
    with pytest.raises(AssertionError, match="1 of 200 values differ"):
        golden_cases.compare(EXACT_COUNTS, changed, golden, recorded_here=False)


def test_another_platform_may_end_an_overlay_elsewhere(tmp_path: Path) -> None:
    array = values(200)
    golden = stored(tmp_path, ABSOLUTE, array)
    changed = array.copy()
    changed[7] += 6e-3
    golden_cases.compare(ABSOLUTE, changed, golden, recorded_here=False)
    changed[7] += 6e-3
    with pytest.raises(AssertionError, match=r"differ by more than 0\.01 absolute"):
        golden_cases.compare(ABSOLUTE, changed, golden, recorded_here=False)
