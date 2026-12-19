"""RDKit conformance tests for vallis-chem Morgan binary fingerprints."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, cast

import numpy as np
import pytest

Chem = pytest.importorskip("rdkit.Chem", reason="RDKit is required for Morgan conformance tests")
rdFingerprintGenerator = pytest.importorskip(
    "rdkit.Chem.rdFingerprintGenerator",
    reason="RDKit is required for Morgan conformance tests",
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


def _vallis_sparse_on_bits(fp) -> set[int]:
    indices = np.asarray(fp.indices, dtype=np.uint32)
    assert indices.tolist() == sorted(indices.tolist())
    assert len(indices) == fp.popcount
    return {int(index) for index in indices}


def _rdkit_on_bits(
    smiles: str,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
    count_simulation: bool = False,
    count_bounds: Sequence[int] | None = None,
) -> set[int]:
    atom_invariants_generator = rdFingerprintGenerator.GetMorganAtomInvGen(include_ring_membership)
    rdkit_count_bounds = tuple(count_bounds) if count_bounds is not None else None
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        countSimulation=count_simulation,
        includeChirality=use_chirality,
        useBondTypes=use_bond_types,
        onlyNonzeroInvariants=only_nonzero_invariants,
        includeRingMembership=include_ring_membership,
        countBounds=rdkit_count_bounds,
        atomInvariantsGenerator=atom_invariants_generator,
        fpSize=num_bits,
        includeRedundantEnvironments=include_redundant_environments,
    )
    return set(generator.GetFingerprint(_rdkit_mol(smiles)).GetOnBits())


def _rdkit_sparse_on_bits(
    smiles: str,
    *,
    radius: int = 2,
    use_chirality: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> set[int]:
    atom_invariants_generator = rdFingerprintGenerator.GetMorganAtomInvGen(include_ring_membership)
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        countSimulation=False,
        includeChirality=use_chirality,
        useBondTypes=use_bond_types,
        onlyNonzeroInvariants=only_nonzero_invariants,
        includeRingMembership=include_ring_membership,
        atomInvariantsGenerator=atom_invariants_generator,
        includeRedundantEnvironments=include_redundant_environments,
    )
    return {
        int(bit) & 0xFFFFFFFF
        for bit in generator.GetSparseFingerprint(_rdkit_mol(smiles)).GetOnBits()
    }


def _rdkit_bit_info(
    smiles: str,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    sparse: bool = False,
    use_chirality: bool = False,
    use_bond_types: bool = True,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> dict[int, tuple[tuple[int, int], ...]]:
    atom_invariants_generator = rdFingerprintGenerator.GetMorganAtomInvGen(include_ring_membership)
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        countSimulation=False,
        includeChirality=use_chirality,
        useBondTypes=use_bond_types,
        onlyNonzeroInvariants=False,
        includeRingMembership=include_ring_membership,
        atomInvariantsGenerator=atom_invariants_generator,
        fpSize=num_bits,
        includeRedundantEnvironments=include_redundant_environments,
    )
    output = rdFingerprintGenerator.AdditionalOutput()
    output.AllocateBitInfoMap()
    if sparse:
        generator.GetSparseFingerprint(_rdkit_mol(smiles), additionalOutput=output)
    else:
        generator.GetFingerprint(_rdkit_mol(smiles), additionalOutput=output)
    return {
        int(bit_id) & 0xFFFFFFFF: tuple(
            (int(atom_id), int(radius)) for atom_id, radius in environments
        )
        for bit_id, environments in output.GetBitInfoMap().items()
    }


def _rdkit_count_simulation_bit_info(
    smiles: str,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    count_bounds: Sequence[int] | None = None,
) -> dict[int, tuple[tuple[int, int], ...]]:
    atom_invariants_generator = rdFingerprintGenerator.GetMorganAtomInvGen(True)
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        countSimulation=True,
        countBounds=tuple(count_bounds) if count_bounds is not None else None,
        includeChirality=False,
        useBondTypes=True,
        onlyNonzeroInvariants=False,
        includeRingMembership=True,
        atomInvariantsGenerator=atom_invariants_generator,
        fpSize=num_bits,
        includeRedundantEnvironments=False,
    )
    output = rdFingerprintGenerator.AdditionalOutput()
    output.AllocateBitInfoMap()
    generator.GetFingerprint(_rdkit_mol(smiles), additionalOutput=output)
    return {
        int(bit_id) & 0xFFFFFFFF: tuple(
            (int(atom_id), int(radius)) for atom_id, radius in environments
        )
        for bit_id, environments in output.GetBitInfoMap().items()
    }


_ALIGNED_CHIRALITY_SMILES = [
    "F[C@](Cl)(Br)I",
    "F[C@@](Cl)(Br)I",
    "C/C=C/C",
    "C/C=C\\C",
]


@pytest.mark.parametrize(
    "smiles",
    [
        "C",
        "CC",
        "CCO",
        "CC(C)O",
        "c1ccccc1",
        "c1ccc(O)cc1",
        "C1CCCCC1",
        "CC(=O)O",
        "C[NH+](C)C",
        "O=C([O-])C",
        "[2H]O",
        "[13CH3]CO",
        "OCl(=O)(=O)=O",
        "OBr(=O)(=O)=O",
        "OI(=O)(=O)=O",
    ],
)
@pytest.mark.parametrize("radius", [0, 1, 2])
@pytest.mark.parametrize("num_bits", [127, 128, 2048])
def test_morgan_binary_matches_rdkit_default_options(smiles: str, radius: int, num_bits: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan(_openeye_mol(smiles), radius=radius, num_bits=num_bits)

    assert fp.num_bits == num_bits
    assert _vallis_on_bits(fp) == _rdkit_on_bits(smiles, radius=radius, num_bits=num_bits)


@pytest.mark.parametrize(
    "smiles",
    [
        "C",
        "CC",
        "CCO",
        "CC(C)O",
        "c1ccccc1",
        "C1CCCCC1",
        "C[NH+](C)C",
        "[2H]O",
        "OCl(=O)(=O)=O",
        "OBr(=O)(=O)=O",
        "OI(=O)(=O)=O",
    ],
)
@pytest.mark.parametrize("radius", [0, 1, 2])
def test_morgan_sparse_binary_matches_rdkit_default_options(smiles: str, radius: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan_sparse(_openeye_mol(smiles), radius=radius)

    assert fp.num_bits == 2**64 - 1
    assert _vallis_sparse_on_bits(fp) == _rdkit_sparse_on_bits(smiles, radius=radius)


@pytest.mark.parametrize(
    ("kwargs", "smiles"),
    [
        ({"use_bond_types": False}, "c1ccccc1"),
        ({"include_ring_membership": False}, "C1CCCCC1"),
        ({"include_redundant_environments": True}, "CC"),
    ],
)
def test_morgan_binary_option_toggles_match_rdkit(kwargs: dict[str, bool], smiles: str):
    from vallis.chem import fingerprint

    default_bits = _rdkit_on_bits(smiles, radius=2, num_bits=256)
    expected_bits = _rdkit_on_bits(smiles, radius=2, num_bits=256, **cast(Any, kwargs))
    assert expected_bits != default_bits

    fp = fingerprint.morgan(
        _openeye_mol(smiles),
        radius=2,
        num_bits=256,
        **cast(Any, kwargs),
    )

    assert _vallis_on_bits(fp) == expected_bits


@pytest.mark.parametrize(
    ("kwargs", "smiles"),
    [
        ({"use_bond_types": False}, "c1ccccc1"),
        ({"include_ring_membership": False}, "C1CCCCC1"),
        ({"include_redundant_environments": True}, "CC"),
    ],
)
def test_morgan_sparse_binary_option_toggles_match_rdkit(kwargs: dict[str, bool], smiles: str):
    from vallis.chem import fingerprint

    default_bits = _rdkit_sparse_on_bits(smiles, radius=2)
    expected_bits = _rdkit_sparse_on_bits(smiles, radius=2, **cast(Any, kwargs))
    assert expected_bits != default_bits

    fp = fingerprint.morgan_sparse(
        _openeye_mol(smiles),
        radius=2,
        **cast(Any, kwargs),
    )

    assert _vallis_sparse_on_bits(fp) == expected_bits


@pytest.mark.parametrize("smiles", _ALIGNED_CHIRALITY_SMILES)
@pytest.mark.parametrize("radius", [1, 2])
@pytest.mark.parametrize("num_bits", [256, 1024])
def test_morgan_binary_matches_rdkit_with_chirality(smiles: str, radius: int, num_bits: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan(
        _openeye_mol(smiles),
        radius=radius,
        num_bits=num_bits,
        use_chirality=True,
    )

    assert fp.num_bits == num_bits
    assert _vallis_on_bits(fp) == _rdkit_on_bits(
        smiles,
        radius=radius,
        num_bits=num_bits,
        use_chirality=True,
    )


@pytest.mark.parametrize("smiles", _ALIGNED_CHIRALITY_SMILES)
@pytest.mark.parametrize("radius", [1, 2])
def test_morgan_sparse_binary_matches_rdkit_with_chirality(smiles: str, radius: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan_sparse(
        _openeye_mol(smiles),
        radius=radius,
        use_chirality=True,
    )

    assert fp.num_bits == 2**64 - 1
    assert _vallis_sparse_on_bits(fp) == _rdkit_sparse_on_bits(
        smiles,
        radius=radius,
        use_chirality=True,
    )


@pytest.mark.parametrize("smiles", _ALIGNED_CHIRALITY_SMILES)
@pytest.mark.parametrize("radius", [1, 2])
@pytest.mark.parametrize("num_bits", [256, 1024])
def test_morgan_binary_mapping_bit_info_matches_rdkit_with_chirality(
    smiles: str,
    radius: int,
    num_bits: int,
):
    from vallis.chem import fingerprint

    result = fingerprint.morgan_with_mapping(
        _openeye_mol(smiles),
        radius=radius,
        num_bits=num_bits,
        use_chirality=True,
    )
    expected = _rdkit_bit_info(
        smiles,
        radius=radius,
        num_bits=num_bits,
        use_chirality=True,
    )

    assert _vallis_on_bits(result.fingerprint) == set(expected)
    assert result.mapping.bit_info() == expected


@pytest.mark.parametrize("smiles", _ALIGNED_CHIRALITY_SMILES)
@pytest.mark.parametrize("radius", [1, 2])
def test_morgan_sparse_binary_mapping_bit_info_matches_rdkit_with_chirality(
    smiles: str,
    radius: int,
):
    from vallis.chem import fingerprint

    result = fingerprint.morgan_sparse_with_mapping(
        _openeye_mol(smiles),
        radius=radius,
        use_chirality=True,
    )
    expected = _rdkit_bit_info(
        smiles,
        radius=radius,
        sparse=True,
        use_chirality=True,
    )

    assert _vallis_sparse_on_bits(result.fingerprint) == set(expected)
    assert result.mapping.bit_info() == expected


def test_morgan_default_nonchiral_keeps_openeye_graph_boundary():
    from vallis.chem import fingerprint

    explicit_chiral = "C[C@H](F)Cl"
    implicit_achiral = "CC(F)Cl"
    chiral_fp = fingerprint.morgan(_openeye_mol(explicit_chiral), radius=2, num_bits=1024)
    achiral_fp = fingerprint.morgan(_openeye_mol(implicit_achiral), radius=2, num_bits=1024)

    assert _rdkit_on_bits(explicit_chiral, radius=2, num_bits=1024) == _rdkit_on_bits(
        implicit_achiral,
        radius=2,
        num_bits=1024,
    )
    assert _vallis_on_bits(chiral_fp) != _vallis_on_bits(achiral_fp)


@pytest.mark.parametrize("smiles", ["FC(Cl)(Br)I", "CC=CC"])
@pytest.mark.parametrize("radius", [1, 2])
def test_morgan_with_chirality_ignores_unspecified_stereo_candidates(
    smiles: str,
    radius: int,
):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan(
        _openeye_mol(smiles),
        radius=radius,
        num_bits=1024,
        use_chirality=True,
    )

    assert _vallis_on_bits(fp) == _rdkit_on_bits(
        smiles,
        radius=radius,
        num_bits=1024,
        use_chirality=True,
    )


def test_morgan_binary_mapping_bit_info_matches_rdkit():
    from vallis.chem import fingerprint

    smiles = "CCC(CC)CO"
    result = fingerprint.morgan_with_mapping(
        _openeye_mol(smiles),
        radius=1,
        num_bits=2048,
    )
    expected = _rdkit_bit_info(smiles, radius=1, num_bits=2048)

    assert _vallis_on_bits(result.fingerprint) == set(expected)
    assert result.mapping.bit_info() == expected
    assert result.mapping.environments_for_bit(80) == expected[80]


def test_morgan_sparse_binary_mapping_bit_info_matches_rdkit():
    from vallis.chem import fingerprint

    smiles = "CCC(CC)CO"
    result = fingerprint.morgan_sparse_with_mapping(
        _openeye_mol(smiles),
        radius=1,
    )
    expected = _rdkit_bit_info(smiles, radius=1, sparse=True)

    assert _vallis_sparse_on_bits(result.fingerprint) == set(expected)
    assert result.mapping.bit_info() == expected
    assert result.mapping.environments_for_bit(2245384272) == expected[2245384272]


@pytest.mark.parametrize("smiles", ["CC", "CCO", "CC(C)O", "c1ccccc1", "C1CCCCC1"])
@pytest.mark.parametrize("radius", [0, 1, 2])
@pytest.mark.parametrize("num_bits", [128, 2048])
def test_morgan_binary_count_simulation_matches_rdkit_default_bounds(
    smiles: str,
    radius: int,
    num_bits: int,
):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan(
        _openeye_mol(smiles),
        radius=radius,
        num_bits=num_bits,
        count_simulation=True,
    )

    assert fp.num_bits == num_bits
    assert _vallis_on_bits(fp) == _rdkit_on_bits(
        smiles,
        radius=radius,
        num_bits=num_bits,
        count_simulation=True,
    )


@pytest.mark.parametrize(
    ("count_bounds", "smiles"),
    [
        ([1, 3, 7], "CCO"),
        ([0, 1, 2], "CC"),
        ([1, 8, 16, 32], "c1ccccc1"),
    ],
)
def test_morgan_binary_count_simulation_custom_bounds_match_rdkit(
    count_bounds: Sequence[int],
    smiles: str,
):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan(
        _openeye_mol(smiles),
        radius=2,
        num_bits=256,
        count_simulation=True,
        count_bounds=count_bounds,
    )

    assert _vallis_on_bits(fp) == _rdkit_on_bits(
        smiles,
        radius=2,
        num_bits=256,
        count_simulation=True,
        count_bounds=count_bounds,
    )


@pytest.mark.parametrize(
    ("smiles", "radius", "num_bits", "count_bounds"),
    [
        ("CC", 1, 64, [1, 2, 4]),
        ("CCC(CC)CO", 1, 64, [1, 2, 4]),
        ("CCO", 2, 128, None),
        ("CCO", 2, 256, [1, 3, 7]),
        ("CC", 2, 256, [0, 1, 2]),
        ("c1ccccc1", 1, 64, [1, 2, 4]),
    ],
)
def test_morgan_binary_count_simulation_mapping_bit_info_matches_rdkit(
    smiles: str,
    radius: int,
    num_bits: int,
    count_bounds: Sequence[int] | None,
):
    from vallis.chem import fingerprint

    result = fingerprint.morgan_with_mapping(
        _openeye_mol(smiles),
        radius=radius,
        num_bits=num_bits,
        count_simulation=True,
        count_bounds=count_bounds,
    )
    expected_bits = _rdkit_on_bits(
        smiles,
        radius=radius,
        num_bits=num_bits,
        count_simulation=True,
        count_bounds=count_bounds,
    )
    expected_mapping = _rdkit_count_simulation_bit_info(
        smiles,
        radius=radius,
        num_bits=num_bits,
        count_bounds=count_bounds,
    )

    assert _vallis_on_bits(result.fingerprint) == expected_bits
    assert result.mapping.bit_info() == expected_mapping


# morgan_fingerprint is a Python convenience wrapper, so user-facing option
# validation should raise ValueError before native SWIG exception translation.
def test_morgan_rejects_zero_num_bits():
    from vallis.chem import fingerprint

    with pytest.raises(ValueError, match="num_bits"):
        fingerprint.morgan(_openeye_mol("CCO"), num_bits=0)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"radius": -1}, "radius"),
        ({"radius": 2**32}, "radius"),
        ({"num_bits": -128}, "num_bits"),
        ({"num_bits": 2**32}, "num_bits"),
    ],
)
def test_morgan_rejects_out_of_range_integer_options(kwargs: dict[str, int], match: str):
    from vallis.chem import fingerprint

    with pytest.raises(ValueError, match=match):
        fingerprint.morgan(_openeye_mol("CCO"), **cast(Any, kwargs))


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"radius": 1.5}, "radius"),
        ({"num_bits": 128.5}, "num_bits"),
    ],
)
def test_morgan_rejects_non_integral_options(kwargs: dict[str, float], match: str):
    from vallis.chem import fingerprint

    with pytest.raises(TypeError, match=match):
        fingerprint.morgan(_openeye_mol("CCO"), **cast(Any, kwargs))


@pytest.mark.parametrize(
    ("kwargs", "exception_type", "match"),
    [
        ({"count_simulation": True, "count_bounds": []}, ValueError, "count_bounds"),
        (
            {"count_simulation": True, "num_bits": 4, "count_bounds": [1, 2, 4, 8]},
            ValueError,
            "count_bounds",
        ),
        ({"count_bounds": [-1]}, ValueError, "count_bounds"),
        ({"count_bounds": [2**32]}, ValueError, "count_bounds"),
        ({"count_bounds": [1.5]}, TypeError, "count_bounds"),
    ],
)
def test_morgan_rejects_invalid_count_simulation_options(
    kwargs: dict[str, Any],
    exception_type: type[Exception],
    match: str,
):
    from vallis.chem import fingerprint

    with pytest.raises(exception_type, match=match):
        fingerprint.morgan(_openeye_mol("CCO"), **kwargs)


def test_morgan_accepts_chirality_option():
    from vallis.chem import fingerprint

    mol = _openeye_mol("F[C@](Cl)(Br)I")

    fp = fingerprint.morgan(mol, use_chirality=True)
    sparse_fp = fingerprint.morgan_sparse(mol, use_chirality=True)

    assert fp.num_bits == 2048
    assert sparse_fp.num_bits == 2**64 - 1


def test_morgan_batch_compatibility_uses_full_options():
    from vallis.chem import fingerprint

    fp_a = fingerprint.morgan(_openeye_mol("CCO"), radius=2, num_bits=128)
    fp_b = fingerprint.morgan(_openeye_mol("CCN"), radius=2, num_bits=128)

    batch = fingerprint.Batch.from_fingerprints([fp_a, fp_b])
    assert batch.size == 2

    mismatched_fps = [
        fingerprint.morgan(_openeye_mol("CCO"), radius=1, num_bits=128),
        fingerprint.morgan(_openeye_mol("CCO"), radius=2, num_bits=128, use_bond_types=False),
        # Default Morgan atom invariants are nonzero, so this option is a
        # metadata/spec compatibility check until custom invariants exist.
        fingerprint.morgan(
            _openeye_mol("CCO"), radius=2, num_bits=128, only_nonzero_invariants=True
        ),
        fingerprint.morgan(
            _openeye_mol("CCO"), radius=2, num_bits=128, include_ring_membership=False
        ),
        fingerprint.morgan(
            _openeye_mol("CCO"), radius=2, num_bits=128, include_redundant_environments=True
        ),
        fingerprint.morgan(_openeye_mol("CCO"), radius=2, num_bits=128, count_simulation=True),
        fingerprint.morgan(_openeye_mol("CCO"), radius=2, num_bits=128, count_bounds=[1, 3, 7]),
    ]

    for mismatched_fp in mismatched_fps:
        with pytest.raises(ValueError, match="spec"):
            fingerprint.Batch.from_fingerprints([fp_a, mismatched_fp])


# ---------------------------------------------------------------------------
# FCFP (feature-invariant Morgan) conformance.
#
# FCFP differs from ECFP only in the per-atom seed invariant: RDKit's six Gobbi
# pharmacophore features (Donor, Acceptor, Aromatic, Halogen, Basic, Acidic).
# Parity reference is GetMorganGenerator with the feature atom-invariant gen.
# ---------------------------------------------------------------------------

# Panel covering every feature type: donor/acceptor (alcohols, amines), aromatic
# (benzene, pyridine), halogen, basic amine, acidic carboxyl, plus drug-like.
_FEATURE_SMILES = [
    "CC(=O)Oc1ccccc1C(=O)O",  # aspirin
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",  # caffeine
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O",  # ibuprofen
    "c1ccncc1",  # pyridine
    "NC(=N)NCCCC(N)C(=O)O",  # arginine
    "CSCCC(N)C(=O)O",  # methionine
    "Clc1ccccc1Br",  # halobenzene
    "OCC1OC(O)C(O)C(O)C1O",  # glucose
]


def _rdkit_feature_generator(*, radius: int = 2, num_bits: int = 2048, use_chirality: bool = False):
    inv = rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        fpSize=num_bits,
        includeChirality=use_chirality,
        atomInvariantsGenerator=inv,
    )


@pytest.mark.parametrize("smiles", _FEATURE_SMILES)
@pytest.mark.parametrize("radius", [0, 2, 3])
@pytest.mark.parametrize("num_bits", [1024, 2048])
def test_morgan_binary_matches_rdkit_with_features(smiles: str, radius: int, num_bits: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan(
        _openeye_mol(smiles), radius=radius, num_bits=num_bits, use_features=True
    )
    expected = set(
        _rdkit_feature_generator(radius=radius, num_bits=num_bits)
        .GetFingerprint(_rdkit_mol(smiles))
        .GetOnBits()
    )
    assert fp.num_bits == num_bits
    assert _vallis_on_bits(fp) == expected


@pytest.mark.parametrize("smiles", _FEATURE_SMILES)
@pytest.mark.parametrize("radius", [2, 3])
def test_morgan_count_matches_rdkit_with_features(smiles: str, radius: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan_count(
        _openeye_mol(smiles), radius=radius, num_bits=2048, use_features=True
    )
    expected = {
        int(k): int(v)
        for k, v in _rdkit_feature_generator(radius=radius, num_bits=2048)
        .GetCountFingerprint(_rdkit_mol(smiles))
        .GetNonzeroElements()
        .items()
    }
    actual = {int(i): int(c) for i, c in zip(fp.indices, fp.counts, strict=True)}
    assert actual == expected


@pytest.mark.parametrize("smiles", _FEATURE_SMILES)
@pytest.mark.parametrize("radius", [2, 3])
def test_morgan_sparse_binary_matches_rdkit_with_features(smiles: str, radius: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan_sparse(_openeye_mol(smiles), radius=radius, use_features=True)
    # RDKit sparse on-bits are signed 32-bit IDs; mask to unsigned to match
    # vallis-chem (consistent with the file's _rdkit_sparse_on_bits helper).
    expected = {
        int(bit) & 0xFFFFFFFF
        for bit in _rdkit_feature_generator(radius=radius)
        .GetSparseFingerprint(_rdkit_mol(smiles))
        .GetOnBits()
    }
    assert _vallis_sparse_on_bits(fp) == expected


@pytest.mark.parametrize("smiles", _FEATURE_SMILES)
@pytest.mark.parametrize("radius", [2, 3])
def test_morgan_sparse_count_matches_rdkit_with_features(smiles: str, radius: int):
    from vallis.chem import fingerprint

    fp = fingerprint.morgan_sparse_count(_openeye_mol(smiles), radius=radius, use_features=True)
    expected = {
        int(k): int(v)
        for k, v in _rdkit_feature_generator(radius=radius)
        .GetSparseCountFingerprint(_rdkit_mol(smiles))
        .GetNonzeroElements()
        .items()
    }
    actual = {int(i): int(c) for i, c in zip(fp.indices, fp.counts, strict=True)}
    assert actual == expected


def test_morgan_features_combine_with_chirality():
    from vallis.chem import fingerprint

    # A fully substituted stereocenter (no [C@H] token) so OpenEye and RDKit
    # agree on the heavy/hydrogen atom set: an explicit-H SMILES would make
    # OpenEye retain a real H atom that RDKit treats as implicit, diverging the
    # fingerprints for reasons unrelated to feature invariants. Chirality
    # genuinely changes the fingerprint here, so this exercises FCFP+chirality.
    smiles = "C[C@](N)(O)C(=O)O"
    gen = _rdkit_feature_generator(radius=2, use_chirality=True)
    expected = {
        int(k): int(v)
        for k, v in gen.GetSparseCountFingerprint(_rdkit_mol(smiles)).GetNonzeroElements().items()
    }
    fp = fingerprint.morgan_sparse_count(
        _openeye_mol(smiles), radius=2, use_features=True, use_chirality=True
    )
    actual = {int(i): int(c) for i, c in zip(fp.indices, fp.counts, strict=True)}
    assert actual == expected


@pytest.mark.parametrize("smiles", _FEATURE_SMILES)
def test_morgan_use_features_false_matches_ecfp(smiles: str):
    # Regression: use_features=False must be byte-identical to the default
    # connectivity-invariant Morgan (ECFP).
    from vallis.chem import fingerprint

    default = fingerprint.morgan(_openeye_mol(smiles), radius=2)
    explicit = fingerprint.morgan(_openeye_mol(smiles), radius=2, use_features=False)
    assert _vallis_on_bits(default) == _vallis_on_bits(explicit)
