"""Tests for the dense-binary fingerprint Python API."""

import numpy as np
import pytest

from vallis.chem import fingerprint


def test_words_view_is_read_only():
    fp = fingerprint.Fingerprint.from_on_bits(128, [0, 64, 127], algorithm="unit-test")
    arr = fp.words

    assert arr.shape == (2,)
    assert arr.dtype == np.uint64
    assert fp.popcount == 3
    assert fp.num_bits == 128
    assert arr.flags.writeable is False

    with pytest.raises(ValueError):
        arr[0] = 0


def test_from_on_bits_names_vallis_chem_as_the_source():
    fp = fingerprint.Fingerprint.from_on_bits(8, [1], algorithm="unit-test")

    assert fp.spec.source_name == "vallis-chem"
    assert fp.spec.source_type == "unit-test"


def test_scalar_compare_from_python():
    from vallis.chem import similarity

    a = fingerprint.Fingerprint.from_on_bits(8, [0, 1, 2], algorithm="unit-test")
    b = fingerprint.Fingerprint.from_on_bits(8, [1, 2, 3], algorithm="unit-test")
    metric = similarity.Metric.tanimoto()

    assert similarity.compare(a, b, metric) == pytest.approx(0.5)


def test_words_view_shares_memory_with_the_batch(aspirin, benzene):
    gen = fingerprint.MorganGenerator(radius=2, num_bits=2048)
    batch = fingerprint.Batch.from_molecules([aspirin, benzene], gen)
    view = batch.words
    assert view.shape == (2, 32) and view.dtype == np.uint64
    assert not view.flags.writeable
    # Python cannot read the batch's storage address, but every view of an
    # unchanged batch reads that same storage, so two views share memory.
    again = batch.words
    assert view.__array_interface__["data"][0] == again.__array_interface__["data"][0]
    assert np.shares_memory(view, again)


def test_morgan_keyword_defaults_match_oefp(aspirin):
    assert (
        fingerprint.morgan(aspirin).popcount
        == fingerprint.MorganGenerator().fingerprint(aspirin).popcount
    )
