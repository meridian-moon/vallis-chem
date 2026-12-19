"""RDKit conformance tests for vallis-chem Topological Torsions fingerprints."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pytest

Chem = pytest.importorskip(
    "rdkit.Chem", reason="RDKit is required for Topological Torsions conformance tests"
)
rdFingerprintGenerator = pytest.importorskip(
    "rdkit.Chem.rdFingerprintGenerator",
    reason="RDKit is required for Topological Torsions conformance tests",
)
pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _openeye_mol(smiles: str):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def _rdkit_mol(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


def _rdkit_mol_preserving_hydrogens(smiles: str):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(smiles, params)
    assert mol is not None
    return mol


def _vallis_on_bits(fp) -> set[int]:
    words = np.asarray(fp.words, dtype=np.uint64)
    bits: set[int] = set()
    for word_index, word in enumerate(words):
        value = int(word)
        while value:
            low_bit = value & -value
            bits.add(word_index * 64 + (low_bit.bit_length() - 1))
            value ^= low_bit
    padding_bits = {bit for bit in bits if bit >= fp.num_bits}
    assert not padding_bits
    return bits


def _vallis_counts(fp) -> dict[int, int]:
    indices = np.asarray(fp.indices, dtype=np.uint32)
    counts = np.asarray(fp.counts, dtype=np.uint32)
    assert indices.tolist() == sorted(indices.tolist())
    assert len(indices) == len(counts)
    return {int(index): int(count) for index, count in zip(indices, counts, strict=True)}


def _vallis_counts64(fp) -> dict[int, int]:
    assert fp.indices.dtype == np.uint64
    assert fp.counts.dtype == np.uint32
    indices = np.asarray(fp.indices, dtype=np.uint64)
    counts = np.asarray(fp.counts, dtype=np.uint32)
    assert indices.tolist() == sorted(indices.tolist())
    assert len(indices) == len(counts)
    return {int(index): int(count) for index, count in zip(indices, counts, strict=True)}


def _vallis_sparse_bits(fp) -> set[int]:
    indices = np.asarray(fp.indices, dtype=np.uint32)
    assert indices.tolist() == sorted(indices.tolist())
    padding_bits = {int(bit) for bit in indices if int(bit) >= fp.num_bits}
    assert not padding_bits
    return {int(bit) for bit in indices}


def _rdkit_generator(
    *,
    torsion_atom_count: int = 4,
    num_bits: int = 2048,
    use_chirality: bool = False,
    count_simulation: bool = True,
    count_bounds: Sequence[int] | None = None,
):
    return rdFingerprintGenerator.GetTopologicalTorsionGenerator(
        includeChirality=use_chirality,
        torsionAtomCount=torsion_atom_count,
        countSimulation=count_simulation,
        countBounds=tuple(count_bounds) if count_bounds is not None else None,
        fpSize=num_bits,
    )


def _rdkit_topological_torsions_on_bits(smiles: str, **kwargs) -> set[int]:
    generator = _rdkit_generator(**kwargs)
    return set(generator.GetFingerprint(_rdkit_mol(smiles)).GetOnBits())


def _rdkit_topological_torsions_counts(smiles: str, **kwargs) -> dict[int, int]:
    generator = _rdkit_generator(**kwargs)
    return {
        int(index): int(count)
        for index, count in generator.GetCountFingerprint(_rdkit_mol(smiles))
        .GetNonzeroElements()
        .items()
    }


def _rdkit_topological_torsions_sparse_on_bits(smiles: str, **kwargs) -> tuple[int, set[int]]:
    generator = _rdkit_generator(**kwargs)
    fp = generator.GetSparseFingerprint(_rdkit_mol(smiles))
    return int(fp.GetNumBits()), set(fp.GetOnBits())


def _rdkit_topological_torsions_sparse_counts(smiles: str, **kwargs) -> dict[int, int]:
    generator = _rdkit_generator(**kwargs)
    return {
        int(index): int(count)
        for index, count in generator.GetSparseCountFingerprint(_rdkit_mol(smiles))
        .GetNonzeroElements()
        .items()
    }


@pytest.mark.parametrize(
    "smiles",
    [
        "CCC",
        "CCCC",
        "CCCCC",
        "CC(C)CCO",
        "c1ccccc1",
        "c1ccc(O)cc1",
        "C1CC1",
        "C1CCCCC1",
        "CC(=O)O",
        "C[NH+](C)CC",
    ],
)
@pytest.mark.parametrize("num_bits", [128, 2048])
def test_topological_torsion_binary_matches_rdkit_default_options(smiles: str, num_bits: int):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion(_openeye_mol(smiles), num_bits=num_bits)

    assert fp.num_bits == num_bits
    assert _vallis_on_bits(fp) == _rdkit_topological_torsions_on_bits(smiles, num_bits=num_bits)


@pytest.mark.parametrize(
    ("smiles", "torsion_atom_count"),
    [
        ("CCO", 2),
        ("CCCC", 3),
        ("CCCCC", 4),
        ("CCCCCC", 5),
        ("c1ccccc1", 4),
    ],
)
def test_topological_torsion_torsion_atom_count_matches_rdkit(
    smiles: str,
    torsion_atom_count: int,
):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion(
        _openeye_mol(smiles),
        torsion_atom_count=torsion_atom_count,
        num_bits=512,
    )

    assert _vallis_on_bits(fp) == _rdkit_topological_torsions_on_bits(
        smiles,
        torsion_atom_count=torsion_atom_count,
        num_bits=512,
    )


@pytest.mark.parametrize("smiles", ["CCCC", "CC(C)CCO", "c1ccccc1", "C1CCCCC1"])
def test_topological_torsion_binary_without_count_simulation_matches_rdkit(smiles: str):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion(
        _openeye_mol(smiles),
        num_bits=512,
        count_simulation=False,
    )

    assert _vallis_on_bits(fp) == _rdkit_topological_torsions_on_bits(
        smiles,
        num_bits=512,
        count_simulation=False,
    )


@pytest.mark.parametrize("smiles", ["CCCC", "CCCCC", "CC(C)CCO", "c1ccccc1", "C1CC1"])
def test_topological_torsion_count_matches_rdkit(smiles: str):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion_count(_openeye_mol(smiles), num_bits=512)

    assert fp.num_bits == 512
    assert _vallis_counts(fp) == _rdkit_topological_torsions_counts(smiles, num_bits=512)


@pytest.mark.parametrize("smiles", ["CCCC", "CCCCC", "CC(C)CCO", "c1ccccc1", "C1CC1"])
@pytest.mark.parametrize("count_simulation", [True, False])
def test_topological_torsion_sparse_matches_rdkit(
    smiles: str,
    count_simulation: bool,
):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion_sparse(
        _openeye_mol(smiles),
        count_simulation=count_simulation,
    )
    expected_size, expected_bits = _rdkit_topological_torsions_sparse_on_bits(
        smiles,
        count_simulation=count_simulation,
    )

    assert fp.num_bits == expected_size
    assert _vallis_sparse_bits(fp) == expected_bits


@pytest.mark.parametrize("smiles", ["CCCC", "CCCCC", "CC(C)CCO", "c1ccccc1", "C1CC1"])
def test_topological_torsion_sparse_count_matches_rdkit(smiles: str):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion_sparse_count(_openeye_mol(smiles))

    assert fp.num_bits == 1 << 36
    assert max(fp.indices.tolist(), default=0) > np.iinfo(np.uint32).max or not fp.indices.size
    assert _vallis_counts64(fp) == _rdkit_topological_torsions_sparse_counts(smiles)


def test_topological_torsion_explicit_hydrogens_match_rdkit_when_preserved():
    from vallis.chem import fingerprint

    smiles = "[H]C([H])([H])C([H])([H])C([H])([H])C([H])([H])[H]"
    oe_mol = _openeye_mol(smiles)
    rd_mol = _rdkit_mol_preserving_hydrogens(smiles)
    generator = _rdkit_generator(num_bits=512)

    assert _vallis_on_bits(fingerprint.topological_torsion(oe_mol, num_bits=512)) == set(
        generator.GetFingerprint(rd_mol).GetOnBits()
    )
    assert _vallis_counts(fingerprint.topological_torsion_count(oe_mol, num_bits=512)) == {
        int(index): int(count)
        for index, count in generator.GetCountFingerprint(rd_mol).GetNonzeroElements().items()
    }
    assert _vallis_sparse_bits(fingerprint.topological_torsion_sparse(oe_mol)) == set(
        generator.GetSparseFingerprint(rd_mol).GetOnBits()
    )
    assert _vallis_counts64(fingerprint.topological_torsion_sparse_count(oe_mol)) == {
        int(index): int(count)
        for index, count in generator.GetSparseCountFingerprint(rd_mol).GetNonzeroElements().items()
    }


# ---------------------------------------------------------------------------
# Chirality conformance.
#
# RDKit's new rdFingerprintGenerator Topological Torsions path does not encode
# CIP chirality into the atom code (its includeChirality=True output fails to
# distinguish enantiomers on rdkit 2026.03.2). Its legacy
# rdkit.Chem.AtomPairs.Torsions API does encode chirality the same way vallis-chem and
# RDKit's Atom Pair generator do (R=1, S=2 in the atom-code high bits), so the
# chirality conformance reference is the legacy API. The achiral tests above
# continue to use the new generator, with which both APIs and vallis-chem agree.
# ---------------------------------------------------------------------------

# Single-stereocenter molecules with paths long enough to form torsions. Their
# achiral output matches RDKit, so chiral assertions isolate the chirality code.
_CHIRAL_SMILES = [
    "C[C@](F)(Cl)CC",
    "C[C@@](F)(Cl)CC",
]


def _legacy_rdkit_chiral_raw_counts(smiles: str) -> dict[int, int]:
    from rdkit.Chem.AtomPairs import Torsions

    mol = _rdkit_mol(smiles)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {
        int(code): int(count)
        for code, count in Torsions.GetTopologicalTorsionFingerprint(mol, includeChirality=True)
        .GetNonzeroElements()
        .items()
    }


def _legacy_rdkit_chiral_hashed_counts(smiles: str, *, num_bits: int) -> dict[int, int]:
    from rdkit.Chem import rdMolDescriptors

    mol = _rdkit_mol(smiles)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {
        int(index): int(count)
        for index, count in rdMolDescriptors.GetHashedTopologicalTorsionFingerprint(
            mol, nBits=num_bits, includeChirality=True
        )
        .GetNonzeroElements()
        .items()
    }


def _legacy_rdkit_chiral_hashed_on_bits(smiles: str, *, num_bits: int) -> set[int]:
    from rdkit.Chem import rdMolDescriptors

    mol = _rdkit_mol(smiles)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return set(
        rdMolDescriptors.GetHashedTopologicalTorsionFingerprintAsBitVect(
            mol, nBits=num_bits, includeChirality=True
        ).GetOnBits()
    )


def _legacy_rdkit_chiral_descriptor_counts(smiles: str) -> dict[str, int]:
    # The descriptor key is the underscore-joined canonical path codes; decode
    # the legacy raw torsion code into its four 11-bit (chirality-widened)
    # per-atom path codes to build the expected keys.
    raw_counts = _legacy_rdkit_chiral_raw_counts(smiles)
    code_size = 9 + 2
    expected: dict[str, int] = {}
    for code, count in raw_counts.items():
        parts = [str((code >> (code_size * i)) & ((1 << code_size) - 1)) for i in range(4)]
        expected["_".join(parts)] = count
    return expected


@pytest.mark.parametrize("smiles", _CHIRAL_SMILES)
@pytest.mark.parametrize("num_bits", [256, 2048])
def test_topological_torsion_binary_matches_rdkit_with_chirality(
    smiles: str,
    num_bits: int,
):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion(
        _openeye_mol(smiles),
        num_bits=num_bits,
        use_chirality=True,
    )

    assert fp.num_bits == num_bits
    assert _vallis_on_bits(fp) == _legacy_rdkit_chiral_hashed_on_bits(smiles, num_bits=num_bits)


@pytest.mark.parametrize("smiles", _CHIRAL_SMILES)
@pytest.mark.parametrize("num_bits", [256, 2048])
def test_topological_torsion_count_matches_rdkit_with_chirality(
    smiles: str,
    num_bits: int,
):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion_count(
        _openeye_mol(smiles),
        num_bits=num_bits,
        use_chirality=True,
    )

    assert fp.num_bits == num_bits
    assert _vallis_counts(fp) == _legacy_rdkit_chiral_hashed_counts(smiles, num_bits=num_bits)


@pytest.mark.parametrize("smiles", _CHIRAL_SMILES)
def test_topological_torsion_sparse_count_matches_rdkit_with_chirality(smiles: str):
    from vallis.chem import fingerprint

    fp = fingerprint.topological_torsion_sparse_count(
        _openeye_mol(smiles),
        use_chirality=True,
    )

    assert _vallis_counts64(fp) == _legacy_rdkit_chiral_raw_counts(smiles)


def test_topological_torsion_sparse_binary_chirality_distinguishes_enantiomers():
    # The sparse binary fingerprint folds the hashed chirality-widened code into
    # the uint32 identifier domain, so there is no chirality-correct RDKit
    # reference at this fold (the legacy raw API uses 64-bit codes and the new
    # generator mis-encodes chirality). Assert the behavioral guarantee instead:
    # enantiomers map to different on-bit sets.
    from vallis.chem import fingerprint

    r_bits = _vallis_sparse_bits(
        fingerprint.topological_torsion_sparse(
            _openeye_mol("C[C@](F)(Cl)CC"),
            use_chirality=True,
            count_simulation=False,
        )
    )
    s_bits = _vallis_sparse_bits(
        fingerprint.topological_torsion_sparse(
            _openeye_mol("C[C@@](F)(Cl)CC"),
            use_chirality=True,
            count_simulation=False,
        )
    )

    assert r_bits and r_bits != s_bits


@pytest.mark.parametrize("smiles", _CHIRAL_SMILES)
def test_topological_torsion_match_rdkit_with_chirality(smiles: str):
    descriptor = pytest.importorskip("vallis.chem.descriptor")

    descriptors = descriptor.topological_torsion(
        _openeye_mol(smiles),
        use_chirality=True,
    )

    actual = {
        str(key): int(count)
        for key, count in zip(descriptors.string_keys, descriptors.counts, strict=True)
    }
    assert actual == _legacy_rdkit_chiral_descriptor_counts(smiles)


def test_topological_torsion_chirality_distinguishes_enantiomers():
    from vallis.chem import fingerprint

    r_fp = fingerprint.topological_torsion_sparse_count(
        _openeye_mol("C[C@](F)(Cl)CC"),
        use_chirality=True,
    )
    s_fp = fingerprint.topological_torsion_sparse_count(
        _openeye_mol("C[C@@](F)(Cl)CC"),
        use_chirality=True,
    )

    assert _vallis_counts64(r_fp) != _vallis_counts64(s_fp)


def test_topological_torsion_chirality_leaves_folded_achiral_output_unchanged():
    # For an achiral molecule the folded fingerprint is bit-identical whether or
    # not chirality is requested: the chirality bits reduce away in the folded
    # hash. (The raw sparse-count code legitimately changes width, matching
    # RDKit, so the invariant is asserted on the folded output.)
    from vallis.chem import fingerprint

    mol = _openeye_mol("CCCC")
    with_chirality = fingerprint.topological_torsion_count(mol, use_chirality=True, num_bits=2048)
    without_chirality = fingerprint.topological_torsion_count(
        mol, use_chirality=False, num_bits=2048
    )

    assert _vallis_counts(with_chirality) == _vallis_counts(without_chirality)


def test_topological_torsion_rejects_chirality_overflow_at_large_torsion_length():
    from vallis.chem import fingerprint

    # The raw sparse-count code packs torsion_atom_count * 11 bits with
    # chirality; lengths above five exceed the 64-bit code budget. SWIG maps the
    # native std::invalid_argument to ValueError.
    with pytest.raises(ValueError, match="torsion_atom_count"):
        fingerprint.topological_torsion_sparse_count(
            _openeye_mol("CCCCCCC"),
            torsion_atom_count=6,
            use_chirality=True,
        )
