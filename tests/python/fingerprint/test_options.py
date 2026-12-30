"""Tests for the shared private module that builds the fingerprint options."""

from __future__ import annotations

import inspect

import numpy as np
import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def test_option_builders_are_not_imported_from_the_fingerprint_package():
    from vallis.chem import descriptor, fingerprint

    assert "_morgan_options" not in vars(fingerprint)
    assert "from vallis.chem.fingerprint import _" not in inspect.getsource(descriptor)


def test_morgan_keyword_functions_match_the_generator(aspirin_mol):
    from vallis.chem import fingerprint

    keywords = {"radius": 3, "num_bits": 1024, "use_chirality": True}
    from_function = fingerprint.morgan(aspirin_mol, **keywords)
    from_generator = fingerprint.MorganGenerator(**keywords).fingerprint(aspirin_mol)

    assert np.array_equal(
        np.asarray(from_function.words, dtype=np.uint64),
        np.asarray(from_generator.words, dtype=np.uint64),
    )
