"""The similarity kernels read their input batches as they were when the call started.

The batch kernels release the GIL while they read batch storage, so another
thread may append to a batch, or delete it, while they run. Fingerprint and
descriptor batches have copy-on-write storage: the package takes a snapshot of
each input batch (a shared-storage copy) before it sizes the output, and the
native wrapper copies the batch it receives while it still holds the GIL. An
append during the kernel then copies the batch's storage instead of moving it
under the kernel, so it succeeds and the result describes the batch as it was.

Most tests replace the native kernel with one that tries the append itself,
which is exactly the state a second thread would see while the kernel runs;
one test uses a real second thread.
"""

from __future__ import annotations

import threading
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from vallis.chem import _descriptor, _similarity, descriptor, fingerprint, similarity


def _fingerprint_kind(
    make: Callable[[Any], Any], batch_type: Any
) -> Callable[[list[Any]], tuple[Any, Any]]:
    def build(mols: list[Any]) -> tuple[Any, Any]:
        fps = [make(mol) for mol in mols]
        return fps[0], batch_type.from_fingerprints(fps)

    return build


def _wide_count(mol: Any) -> Any:
    # The panel molecules are too small to have torsions in common, or any at all, so
    # these rows are Morgan counts stored with 64-bit indices.
    count = fingerprint.morgan_count(mol)
    return fingerprint.CountFingerprint64(count.spec, count.indices.tolist(), count.counts.tolist())


def _descriptor_kind(mols: list[Any]) -> tuple[Any, Any]:
    rows = [descriptor.Row.from_strings(["C"] * (index + 1)) for index in range(len(mols))]
    return rows[0], descriptor.Batch.from_descriptors(rows)


FINGERPRINT_KINDS = {
    "Batch": _fingerprint_kind(fingerprint.morgan, fingerprint.Batch),
    "CountBatch": _fingerprint_kind(fingerprint.morgan_count, fingerprint.CountBatch),
    "CountBatch64": _fingerprint_kind(_wide_count, fingerprint.CountBatch64),
    "SparseBatch": _fingerprint_kind(fingerprint.morgan_sparse, fingerprint.SparseBatch),
}
KINDS = {**FINGERPRINT_KINDS, "descriptor Batch": _descriptor_kind}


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
def test_append_while_pdist_reads_the_batch(monkeypatch, panel_mols, kind):
    item, batch = KINDS[kind](panel_mols)
    expected = similarity.pdist(batch, similarity.Metric.tanimoto())
    outcomes = _try_append_during(monkeypatch, "_pdist_into_address", batch, item)

    values = similarity.pdist(batch, similarity.Metric.tanimoto())

    assert outcomes == ["appended"]
    np.testing.assert_array_equal(values, expected)
    batch.append(item)
    assert len(batch) == len(panel_mols) + 2


@pytest.mark.parametrize("side", ["a", "b"])
@pytest.mark.parametrize("kind", KINDS)
def test_append_while_cdist_reads_either_batch(monkeypatch, panel_mols, kind, side):
    item, a = KINDS[kind](panel_mols)
    _, b = KINDS[kind](panel_mols)
    target = a if side == "a" else b
    expected = similarity.cdist(a, b, similarity.Metric.tanimoto())
    outcomes = _try_append_during(monkeypatch, "_cdist_into_address", target, item)

    values = similarity.cdist(a, b, similarity.Metric.tanimoto())

    assert outcomes == ["appended"]
    np.testing.assert_array_equal(values, expected)
    target.append(item)


@pytest.mark.parametrize("kind", KINDS)
def test_append_while_compare_reads_the_library(monkeypatch, panel_mols, kind):
    query, library = KINDS[kind](panel_mols)
    expected = similarity.compare(query, library, similarity.Metric.tanimoto())
    outcomes = _try_append_during(monkeypatch, "_compare_into_address", library, query)

    values = similarity.compare(query, library, similarity.Metric.tanimoto())

    assert outcomes == ["appended"]
    np.testing.assert_array_equal(values, expected)
    library.append(query)


def test_a_batch_stays_usable_when_the_kernel_raises(monkeypatch, panel_mols):
    item, batch = KINDS["descriptor Batch"](panel_mols)

    def failing_kernel(*args: Any) -> None:
        raise RuntimeError("kernel failed")

    monkeypatch.setattr(_similarity, "_pdist_into_address", failing_kernel)
    with pytest.raises(RuntimeError, match="kernel failed"):
        similarity.pdist(batch, similarity.Metric.tanimoto())

    batch.append(item)
    assert len(batch) == len(panel_mols) + 1


ROWS = 20_000
CALLS = 20


def test_the_package_holds_no_export_token():
    # Snapshots replaced the tokens, so nothing in the package can refuse an
    # append on their account.
    assert not hasattr(similarity, "_storage_held")
    assert not hasattr(_descriptor, "_export_token")
    assert not hasattr(_descriptor, "_export_count")


@pytest.mark.parametrize(
    "kernel",
    ["_compare_into_address", "_cdist_into_address", "_pdist_into_address"],
)
def test_descriptor_kernels_receive_snapshots(monkeypatch, panel_mols, kernel):
    # The kernel must be handed a copy that shares the batch's storage, never
    # the batch itself, so nothing the caller does to the batch reaches it.
    query, batch = _descriptor_kind(panel_mols)
    original = getattr(_similarity, kernel)
    received: list[Any] = []

    def spy(*args: Any) -> Any:
        received.extend(arg for arg in args if isinstance(arg, descriptor.Batch))
        return original(*args)

    monkeypatch.setattr(_similarity, kernel, spy)
    metric = similarity.Metric.tanimoto()
    if kernel == "_compare_into_address":
        similarity.compare(query, batch, metric)
    elif kernel == "_cdist_into_address":
        similarity.cdist(batch, batch, metric)
    else:
        similarity.pdist(batch, metric)

    assert received
    assert all(arg is not batch for arg in received)
    assert all(arg == batch for arg in received)


def test_appends_on_another_thread_cannot_reach_the_kernel() -> None:
    num_bits = 2048
    row = fingerprint.Fingerprint.from_on_bits(num_bits, range(num_bits))
    other = fingerprint.Fingerprint.from_on_bits(num_bits, [0])
    library = fingerprint.Batch.from_fingerprints([row] * ROWS)
    query = fingerprint.Fingerprint.from_on_bits(num_bits, range(num_bits))
    metric = similarity.Metric.tanimoto()

    stop = threading.Event()
    started = threading.Event()
    failures: list[BaseException] = []

    def append_rows() -> None:
        started.set()
        try:
            while not stop.is_set():
                library.append(other)
        except BaseException as error:  # noqa: BLE001 - reported by the main thread
            failures.append(error)

    worker = threading.Thread(target=append_rows, daemon=True)
    worker.start()
    try:
        assert started.wait(timeout=10)
        results = [similarity.compare(query, library, metric, num_threads=1) for _ in range(CALLS)]
    finally:
        stop.set()
        worker.join(timeout=30)

    assert not worker.is_alive()
    assert failures == []
    # Every row each call saw was either a full row (1.0) or an appended one
    # (1 / 2048); a kernel reading storage freed under it would see neither.
    for values in results:
        assert len(values) >= ROWS
        np.testing.assert_array_equal(values[:ROWS], 1.0)
        assert set(np.unique(values[ROWS:]).tolist()) <= {1 / num_bits}


DESCRIPTOR_ROWS = 2_000


def test_descriptor_appends_on_another_thread_cannot_reach_the_kernel() -> None:
    full = descriptor.Row.from_strings(["a", "b", "c", "d"])
    other = descriptor.Row.from_strings(["z"])
    library = descriptor.Batch.from_descriptors([full] * DESCRIPTOR_ROWS)
    metric = similarity.Metric.tanimoto()

    stop = threading.Event()
    started = threading.Event()
    failures: list[BaseException] = []

    def append_rows() -> None:
        started.set()
        try:
            while not stop.is_set():
                library.append(other)
        except BaseException as error:  # noqa: BLE001 - reported by the main thread
            failures.append(error)

    worker = threading.Thread(target=append_rows, daemon=True)
    worker.start()
    try:
        assert started.wait(timeout=10)
        results = [similarity.compare(full, library, metric, num_threads=1) for _ in range(CALLS)]
    finally:
        stop.set()
        worker.join(timeout=30)

    assert not worker.is_alive()
    assert failures == []
    for values in results:
        assert len(values) >= DESCRIPTOR_ROWS
        np.testing.assert_array_equal(values[:DESCRIPTOR_ROWS], 1.0)
        np.testing.assert_array_equal(values[DESCRIPTOR_ROWS:], 0.0)


def _numeric_batch() -> Any:
    schema = descriptor.Schema(
        [descriptor.Definition("A", "float"), descriptor.Definition("B", "float")]
    )
    rows = [descriptor.Row(schema, {"A": float(i), "B": float(i * i)}) for i in range(4)]
    return descriptor.Batch.from_descriptors(rows), rows[0]


def test_numeric_kernels_read_copies_so_an_append_cannot_disturb_them(monkeypatch):
    # The columns= forms copy the selected columns into numpy arrays before the
    # kernel runs, and the kernel reads only those: an append during the kernel
    # is allowed and the result describes the batch as it was when the call
    # started.
    batch, row = _numeric_batch()
    expected = similarity.pdist(batch, similarity.Metric.euclidean(), columns=["A", "B"])
    outcomes = _try_append_during(monkeypatch, "_pdist_numeric_into_address", batch, row)

    values = similarity.pdist(batch, similarity.Metric.euclidean(), columns=["A", "B"])

    assert outcomes == ["appended"]
    np.testing.assert_array_equal(values, expected)
