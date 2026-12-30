"""Tests for the reusable Python Morgan generator."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _openeye_mol(smiles: str) -> Any:
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def _on_bits(fp: Any) -> set[int]:
    words = np.asarray(fp.words, dtype=np.uint64)
    bits: set[int] = set()
    for word_index, word in enumerate(words):
        value = int(word)
        while value:
            low_bit = value & -value
            bits.add(word_index * 64 + (low_bit.bit_length() - 1))
            value ^= low_bit
    return bits


def test_morgan_generator_matches_functional_api_default_options():
    from vallis.chem import fingerprint

    mol = _openeye_mol("CC(=O)Oc1ccccc1C(=O)O")
    generator = fingerprint.MorganGenerator()

    generated = generator.fingerprint(mol)
    functional = fingerprint.morgan(mol)

    assert generated.num_bits == functional.num_bits
    assert generated.popcount == functional.popcount
    assert generated.words.tolist() == functional.words.tolist()
    assert _on_bits(generated) == _on_bits(functional)


def test_morgan_generator_matches_functional_api_nondefault_options():
    from vallis.chem import fingerprint

    mol = _openeye_mol("c1ccc(O)cc1")
    generator = fingerprint.MorganGenerator(
        radius=1,
        num_bits=512,
        use_bond_types=False,
        only_nonzero_invariants=True,
        include_ring_membership=False,
        include_redundant_environments=True,
    )

    generated = generator.fingerprint(mol)
    functional = fingerprint.morgan(
        mol,
        radius=1,
        num_bits=512,
        use_bond_types=False,
        only_nonzero_invariants=True,
        include_ring_membership=False,
        include_redundant_environments=True,
    )

    assert generated.num_bits == 512
    assert generated.words.tolist() == functional.words.tolist()


def test_morgan_generator_count_simulation_matches_functional_api():
    from vallis.chem import fingerprint

    mol = _openeye_mol("CCC(CC)CO")
    generator = fingerprint.MorganGenerator(
        num_bits=256,
        count_simulation=True,
        count_bounds=[1, 2, 4],
    )

    generated = generator.fingerprint(mol)
    functional = fingerprint.morgan(
        mol,
        num_bits=256,
        count_simulation=True,
        count_bounds=[1, 2, 4],
    )

    assert generated.words.tolist() == functional.words.tolist()


def test_morgan_generator_rejects_invalid_options():
    from vallis.chem import fingerprint

    with pytest.raises(ValueError, match="num_bits must be greater than zero"):
        fingerprint.MorganGenerator(num_bits=0)

    with pytest.raises(ValueError, match="count_bounds cannot be empty"):
        fingerprint.MorganGenerator(count_simulation=True, count_bounds=[])


def test_morgan_generator_accepts_chirality_option():
    from vallis.chem import fingerprint

    mol = _openeye_mol("F[C@](Cl)(Br)I")
    generator = fingerprint.MorganGenerator(use_chirality=True)

    generated = generator.fingerprint(mol)
    functional = fingerprint.morgan(mol, use_chirality=True)

    assert generated.num_bits == functional.num_bits
    assert generated.words.tolist() == functional.words.tolist()


def _clear_morgan_generator_cache(api_module: Any) -> None:
    cached_generator = getattr(api_module, "_cached_morgan_generator", None)
    if cached_generator is not None:
        cached_generator.cache_clear()


def test_morgan_reuses_cached_generator_for_same_options(monkeypatch: Any):
    from vallis.chem import fingerprint as api

    _clear_morgan_generator_cache(api)
    constructed: list[dict[str, Any]] = []

    class FakeMorganGenerator:
        def __init__(self, **kwargs: Any) -> None:
            constructed.append(kwargs)

        def fingerprint(self, mol: Any) -> tuple[int, Any]:
            return (len(constructed), mol)

    monkeypatch.setattr(api, "MorganGenerator", FakeMorganGenerator)

    first = api.morgan("mol", radius=1, count_bounds=[1, 2])
    second = api.morgan("mol", radius=1, count_bounds=[1, 2])

    assert len(constructed) == 1
    assert first == second
    _clear_morgan_generator_cache(api)


def test_morgan_cache_distinguishes_options(monkeypatch: Any):
    from vallis.chem import fingerprint as api

    _clear_morgan_generator_cache(api)
    constructed: list[dict[str, Any]] = []

    class FakeMorganGenerator:
        def __init__(self, **kwargs: Any) -> None:
            constructed.append(kwargs)

        def fingerprint(self, mol: Any) -> tuple[int, Any]:
            return (len(constructed), mol)

    monkeypatch.setattr(api, "MorganGenerator", FakeMorganGenerator)

    api.morgan("mol", radius=1)
    api.morgan("mol", radius=2)

    assert len(constructed) == 2
    _clear_morgan_generator_cache(api)


def test_count_simulation_fails_the_sparse_build_once(tmp_path):
    from vallis.chem import fingerprint, io

    path = tmp_path / "three.smi"
    path.write_text("CCO a\nCCN b\nCCC c\n")
    message = "Morgan count simulation is only supported for binary fingerprints."
    generator = fingerprint.MorganGenerator(count_simulation=True)
    reader = io.read(str(path))
    with pytest.raises(ValueError, match=message):
        fingerprint.SparseBatch.from_reader(reader, generator)
    # The failure comes from the batch set-up, before the build reads a record.
    assert reader.records_reported == 0
