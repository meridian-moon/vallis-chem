"""The similarity kernels keep their input batches' storage in place for the whole call.

The batch kernels release the GIL while they read batch storage in place, so
without a guard another thread could append to a batch and free that storage
under them. Each call holds an export token of every input, so ``append`` (and
``delete_*``) raises BufferError until the kernel returns, as it does while a
numpy view is alive.

A real second thread would race the kernel; these tests instead replace the
native kernel with one that tries the append itself, which is exactly the state
a second thread would see while the kernel runs.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from vallis.chem import _similarity, descriptor, fingerprint, similarity


def _fingerprint_kind(
    make: Callable[[Any], Any], batch_type: Any
) -> Callable[[list[Any]], tuple[Any, Any]]:
    def build(mols: list[Any]) -> tuple[Any, Any]:
        fps = [make(mol) for mol in mols]
        return fps[0], batch_type.from_fingerprints(fps)

    return build


def _descriptor_kind(mols: list[Any]) -> tuple[Any, Any]:
    rows = [descriptor.Row.from_strings(["C"] * (index + 1)) for index in range(len(mols))]
    return rows[0], descriptor.Batch.from_descriptors(rows)


KINDS = {
    "Batch": _fingerprint_kind(fingerprint.morgan, fingerprint.Batch),
    "CountBatch": _fingerprint_kind(fingerprint.morgan_count, fingerprint.CountBatch),
    "SparseBatch": _fingerprint_kind(fingerprint.morgan_sparse, fingerprint.SparseBatch),
    "descriptor Batch": _descriptor_kind,
}


def _try_append_during(
    monkeypatch: pytest.MonkeyPatch, kernel_name: str, batch: Any, item: Any
) -> list[str]:
    """Make the named native kernel try ``batch.append(item)`` before it runs."""
    original = getattr(_similarity, kernel_name)
    outcomes: list[str] = []

    def kernel(*args: Any) -> Any:
        try:
            batch.append(item)
        except BufferError:
            outcomes.append("refused")
        else:
            outcomes.append("appended")
        return original(*args)

    monkeypatch.setattr(_similarity, kernel_name, kernel)
    return outcomes


@pytest.mark.parametrize("kind", KINDS)
def test_append_is_refused_while_pdist_reads_the_batch(monkeypatch, panel_mols, kind):
    item, batch = KINDS[kind](panel_mols)
    outcomes = _try_append_during(monkeypatch, "_pdist_into_address", batch, item)

    values = similarity.pdist(batch, similarity.Metric.tanimoto())

    assert outcomes == ["refused"]
    assert values.shape == (len(panel_mols) * (len(panel_mols) - 1) // 2,)
    # The token is released when the call returns.
    batch.append(item)
    assert len(batch) == len(panel_mols) + 1


@pytest.mark.parametrize("side", ["a", "b"])
@pytest.mark.parametrize("kind", KINDS)
def test_append_is_refused_while_cdist_reads_either_batch(monkeypatch, panel_mols, kind, side):
    item, a = KINDS[kind](panel_mols)
    _, b = KINDS[kind](panel_mols)
    target = a if side == "a" else b
    outcomes = _try_append_during(monkeypatch, "_cdist_into_address", target, item)

    values = similarity.cdist(a, b, similarity.Metric.tanimoto())

    assert outcomes == ["refused"]
    assert values.shape == (len(panel_mols), len(panel_mols))
    target.append(item)


@pytest.mark.parametrize("kind", KINDS)
def test_append_is_refused_while_compare_reads_the_library(monkeypatch, panel_mols, kind):
    query, library = KINDS[kind](panel_mols)
    outcomes = _try_append_during(monkeypatch, "_compare_into_address", library, query)

    values = similarity.compare(query, library, similarity.Metric.tanimoto())

    assert outcomes == ["refused"]
    assert values.shape == (len(panel_mols),)
    library.append(query)


def test_tokens_are_released_when_the_kernel_raises(monkeypatch, panel_mols):
    item, batch = KINDS["Batch"](panel_mols)

    def failing_kernel(*args: Any) -> None:
        raise RuntimeError("kernel failed")

    monkeypatch.setattr(_similarity, "_pdist_into_address", failing_kernel)
    with pytest.raises(RuntimeError, match="kernel failed"):
        similarity.pdist(batch, similarity.Metric.tanimoto())

    batch.append(item)
    assert len(batch) == len(panel_mols) + 1


def _numeric_batch() -> Any:
    schema = descriptor.Schema(
        [descriptor.Definition("A", "float"), descriptor.Definition("B", "float")]
    )
    rows = [descriptor.Row(schema, {"A": float(i), "B": float(i * i)}) for i in range(4)]
    return descriptor.Batch.from_descriptors(rows), rows[0]


def test_numeric_kernels_read_copies_so_an_append_cannot_disturb_them(monkeypatch):
    # The columns= forms copy the selected columns into numpy arrays before the
    # kernel runs, and the kernel reads only those, so they hold no token: an
    # append during the kernel is allowed and the result describes the batch
    # as it was when the call started.
    batch, row = _numeric_batch()
    expected = similarity.pdist(batch, similarity.Metric.euclidean(), columns=["A", "B"])
    outcomes = _try_append_during(monkeypatch, "_pdist_numeric_into_address", batch, row)

    values = similarity.pdist(batch, similarity.Metric.euclidean(), columns=["A", "B"])

    assert outcomes == ["appended"]
    np.testing.assert_array_equal(values, expected)
