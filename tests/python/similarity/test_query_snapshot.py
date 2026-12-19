"""compare(query, batch) reads a copy of the query, so mutating the query cannot race the kernel.

The batch kernels run without the GIL. A dense Fingerprint stays mutable from
Python through ``set_bit``, ``clear_bit`` and ``set_word``, and the export token
that ``compare`` holds does not block those calls. So the native wrapper copies
the query while it still holds the GIL, and the kernel reads only that copy.

These tests use a real second thread. Every library row is the same
fingerprint, so a kernel that reads one query state writes the same value to
every row. A kernel that reads the live query while the thread changes it
writes a mix of values.
"""

from __future__ import annotations

import threading
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from vallis.chem import fingerprint, similarity

NUM_BITS = 2048
WORDS = NUM_BITS // 64
ALL_ONES = (1 << 64) - 1
ROWS = 50_000
CALLS = 40


def _flip_words(query: Any, stop: threading.Event, started: threading.Event) -> None:
    value = ALL_ONES
    started.set()
    while not stop.is_set():
        for word in range(WORDS):
            query.set_word(word, value)
        value ^= ALL_ONES


def _flip_bits(query: Any, stop: threading.Event, started: threading.Event) -> None:
    started.set()
    while not stop.is_set():
        for bit in range(NUM_BITS):
            query.set_bit(bit)
        for bit in range(NUM_BITS):
            query.clear_bit(bit)


@pytest.mark.parametrize("mutate", [_flip_words, _flip_bits], ids=["set_word", "set_bit-clear_bit"])
def test_query_mutation_during_compare_cannot_reach_the_kernel(
    mutate: Callable[[Any, threading.Event, threading.Event], None],
) -> None:
    row = fingerprint.Fingerprint.from_on_bits(NUM_BITS, range(NUM_BITS))
    library = fingerprint.Batch.from_fingerprints([row] * ROWS)
    query = fingerprint.Fingerprint.from_on_bits(NUM_BITS, [])
    metric = similarity.Metric.tanimoto()

    stop = threading.Event()
    started = threading.Event()
    worker = threading.Thread(target=mutate, args=(query, stop, started), daemon=True)
    worker.start()
    try:
        assert started.wait(timeout=10)
        results = [similarity.compare(query, library, metric, num_threads=1) for _ in range(CALLS)]
    finally:
        stop.set()
        worker.join(timeout=10)

    assert not worker.is_alive()
    mixed = [index for index, values in enumerate(results) if np.unique(values).size != 1]
    assert mixed == [], f"{len(mixed)} of {CALLS} calls read more than one query state"


def test_each_compare_reads_the_query_as_it_is_at_the_call() -> None:
    row = fingerprint.Fingerprint.from_on_bits(64, [1, 2, 3])
    library = fingerprint.Batch.from_fingerprints([row] * 3)
    query = fingerprint.Fingerprint.from_on_bits(64, [1, 2])
    metric = similarity.Metric.tanimoto()

    np.testing.assert_allclose(similarity.compare(query, library, metric), [2 / 3] * 3)
    query.set_bit(3)
    np.testing.assert_allclose(similarity.compare(query, library, metric), [1.0] * 3)
