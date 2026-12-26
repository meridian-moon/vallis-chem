"""No wrapped object may refer into a std::vector that Python can reallocate.

SWIG's std::vector proxies hand out element references and iterators that point
into the vector's buffer. A later append, insert, resize or reserve frees that
buffer while the Python object still points at it, and reading it is undefined
behavior. The fingerprint vectors are therefore not wrapped at all (Python
sequences convert to a temporary vector at the call), and the numeric vectors
keep only their index-based methods, whose results are copies.
"""

import gc

import numpy as np
import pytest

from vallis.chem import _fingerprint, _fingerprint_ext, fingerprint

FINGERPRINT_VECTORS = [
    "FingerprintVector",
    "CountFingerprintVector",
    "CountFingerprint64Vector",
    "SparseFingerprintVector",
]
NUMERIC_VECTORS = ["UInt32Vector", "Int64Vector", "UInt64Vector", "DoubleVector", "UInt8Vector"]
ITERATOR_METHODS = ["begin", "end", "rbegin", "rend", "iterator", "__iter__", "insert", "erase"]

# (batch class, fingerprint function, the batch's exported arrays)
BATCH_CASES = [
    pytest.param(fingerprint.Batch, fingerprint.morgan, ["words", "popcounts"], id="Batch"),
    pytest.param(
        fingerprint.CountBatch,
        fingerprint.morgan_count,
        ["indices", "counts", "row_offsets"],
        id="CountBatch",
    ),
    pytest.param(
        fingerprint.CountBatch64,
        fingerprint.topological_torsion_sparse_count,
        ["indices", "counts", "row_offsets"],
        id="CountBatch64",
    ),
    pytest.param(
        fingerprint.SparseBatch,
        fingerprint.morgan_sparse,
        ["indices", "row_offsets"],
        id="SparseBatch",
    ),
]


def _contents(batch, arrays):
    """Return copies of a batch's arrays, so no view outlives the comparison."""
    return {name: np.array(getattr(batch, name)) for name in arrays}


@pytest.mark.parametrize("name", FINGERPRINT_VECTORS)
def test_fingerprint_vector_class_is_not_wrapped(name):
    assert not hasattr(_fingerprint, name)
    assert [attr for attr in dir(_fingerprint_ext) if name in attr] == []


def test_no_wrapped_function_creates_a_swig_iterator():
    # SWIG always emits the abstract SwigPyIterator base class, so the guard is
    # that nothing can produce an instance: no constructor and no method that
    # returns an iterator over a vector.
    with pytest.raises(AttributeError, match="No constructor defined"):
        _fingerprint.SwigPyIterator()
    makers = [
        attr
        for attr in dir(_fingerprint_ext)
        if "SwigPyIterator" not in attr
        and any(word in attr.lower() for word in ("iterator", "begin", "rbegin", "_end", "rend"))
    ]
    assert makers == []


@pytest.mark.parametrize("name", NUMERIC_VECTORS)
def test_numeric_vector_has_no_iterator_methods(name):
    cls = getattr(_fingerprint, name)
    assert [method for method in ITERATOR_METHODS if hasattr(cls, method)] == []


@pytest.mark.parametrize("name", NUMERIC_VECTORS)
def test_numeric_vector_iteration_survives_reallocation(name):
    # Python's sequence protocol indexes the vector afresh on each step, so a
    # live iterator keeps reading valid elements after the buffer moves.
    vector = getattr(_fingerprint, name)()
    for value in (1, 2, 3):
        vector.append(value)
    iterator = iter(vector)
    assert next(iterator) == 1
    for _ in range(4096):
        vector.append(9)
    assert next(iterator) == 2
    assert next(iterator) == 3
    assert next(iterator) == 9


@pytest.mark.parametrize("name", NUMERIC_VECTORS)
def test_numeric_vector_elements_are_python_values(name):
    vector = getattr(_fingerprint, name)()
    vector.append(5)
    element = vector[0]
    front, back = vector.front(), vector.back()
    for _ in range(4096):
        vector.append(9)
    vector.reserve(1 << 16)
    assert (element, front, back) == (5, 5, 5)
    assert type(element) in (int, float)


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
@pytest.mark.parametrize("container", [list, tuple, iter], ids=["list", "tuple", "iterator"])
def test_from_fingerprints_accepts_python_sequences(
    batch_class, make, arrays, container, aspirin, benzene
):
    fingerprints = [make(aspirin), make(benzene)]
    reference = batch_class.from_fingerprints(fingerprints)
    batch = batch_class.from_fingerprints(container(fingerprints))
    assert len(batch) == 2
    expected, actual = _contents(reference, arrays), _contents(batch, arrays)
    for name in arrays:
        np.testing.assert_array_equal(actual[name], expected[name])


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_from_fingerprints_copies_its_inputs(batch_class, make, arrays, aspirin, benzene):
    fingerprints = [make(aspirin), make(benzene)]
    batch = batch_class.from_fingerprints(fingerprints)
    expected = _contents(batch, arrays)
    # Dropping and replacing the inputs must not reach the batch's storage.
    fingerprints.extend(make(aspirin) for _ in range(64))
    del fingerprints
    gc.collect()
    actual = _contents(batch, arrays)
    for name in arrays:
        np.testing.assert_array_equal(actual[name], expected[name])


def test_from_fingerprints_is_unaffected_by_later_fingerprint_edits():
    fp = fingerprint.Fingerprint.from_on_bits(128, [1, 5])
    batch = fingerprint.Batch.from_fingerprints([fp])
    fp.set_bit(70)
    assert batch.pop_count(0) == 2
    assert fp.popcount == 3


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
@pytest.mark.parametrize("bad", ["not a fingerprint", None, 7])
def test_from_fingerprints_rejects_other_elements(batch_class, make, arrays, bad, aspirin):
    with pytest.raises(TypeError, match="item 1"):
        batch_class.from_fingerprints([make(aspirin), bad])


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_from_fingerprints_rejects_a_non_iterable(batch_class, make, arrays):
    with pytest.raises(TypeError):
        batch_class.from_fingerprints(42)


def test_from_fingerprints_rejects_another_fingerprint_type(aspirin):
    with pytest.raises(TypeError, match="item 0"):
        fingerprint.Batch.from_fingerprints([fingerprint.morgan_sparse(aspirin)])
