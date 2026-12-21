"""Tests for the public Python descriptor API."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from vallis.chem import descriptor


def _openeye_mol(smiles: str) -> Any:
    oechem = pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def _string_spec() -> Any:
    return descriptor.Spec(
        value_type=descriptor.ValueType_STRING,
        source_name="unit-test",
        source_type="manual",
        source_version="1",
        parameters="kind=string",
    )


def test_row_from_strings_aggregates_counts():
    descriptors = descriptor.Row.from_strings(
        ["beta", "alpha", "beta", "gamma", "alpha"],
        spec=_string_spec(),
    )

    assert descriptors.value_type == descriptor.ValueType_STRING
    assert descriptors.size == 3
    assert descriptors.total_count == 5
    assert descriptors.string_keys == ("alpha", "beta", "gamma")
    assert descriptors.integer_keys == ()
    assert descriptors.float_keys == ()
    assert descriptors.counts.tolist() == [2, 2, 1]
    assert descriptors.spec == _string_spec()

    with pytest.raises(TypeError, match="created by Row"):
        descriptor.Row(descriptors)


def test_row_supports_integer_and_float_keys_with_counts():
    integer_spec = descriptor.Spec(
        value_type=descriptor.ValueType_INTEGER,
        source_name="unit-test",
        source_type="manual",
        source_version="1",
        parameters="kind=integer",
    )
    integers = descriptor.Row.from_integers(
        [2, 7, 11],
        counts=[4, 1, 3],
        spec=integer_spec,
    )
    assert integers.value_type == descriptor.ValueType_INTEGER
    assert integers.integer_keys == (2, 7, 11)
    assert integers.counts.tolist() == [4, 1, 3]

    float_spec = descriptor.Spec(
        value_type=descriptor.ValueType_FLOAT,
        source_name="unit-test",
        source_type="manual",
        source_version="1",
        parameters="kind=float",
    )
    floats = descriptor.Row.from_floats(
        [1.5, 2.5],
        counts=[2, 5],
        spec=float_spec,
    )
    assert floats.value_type == descriptor.ValueType_FLOAT
    assert floats.float_keys == (1.5, 2.5)
    assert floats.counts.tolist() == [2, 5]


def test_batch_from_descriptors_exposes_flattened_rows():
    spec = _string_spec()
    first = descriptor.Row.from_strings(["alpha", "beta", "alpha"], spec=spec)
    second = descriptor.Row.from_strings(["beta", "gamma"], spec=spec)

    batch = descriptor.Batch.from_descriptors([first, second])

    assert batch.value_type == descriptor.ValueType_STRING
    assert batch.size == 2
    assert batch.entry_count == 4
    assert batch.string_keys == ("alpha", "beta", "beta", "gamma")
    assert batch.counts.tolist() == [2, 1, 1, 1]
    assert batch.offsets.tolist() == [0, 2, 4]
    assert batch.spec == spec


def test_descriptor_compare_modes_and_batches():
    from vallis.chem import similarity

    spec = _string_spec()
    left = descriptor.Row.from_strings(["a", "a", "b"], spec=spec)
    right = descriptor.Row.from_strings(["a", "b", "b"], spec=spec)
    exact_peer = descriptor.Row.from_strings(["a", "a", "a", "b"], spec=spec)
    only_a = descriptor.Row.from_strings(["a"], spec=spec)

    assert similarity.compare(left, right, similarity.Metric.tanimoto()) == pytest.approx(0.5)
    assert similarity.compare(
        left, right, similarity.Metric.tanimoto(), descriptor_mode="presence"
    ) == pytest.approx(1.0)
    assert similarity.compare(
        left, exact_peer, similarity.Metric.tanimoto(), descriptor_mode="exact_count"
    ) == pytest.approx(1 / 3)

    batch = descriptor.Batch.from_descriptors([left, right, only_a])
    np.testing.assert_allclose(
        similarity.compare(left, batch, similarity.Metric.tanimoto(), descriptor_mode="presence"),
        np.array([1.0, 1.0, 0.5]),
    )

    np.testing.assert_allclose(
        similarity.cdist(
            descriptor.Batch.from_descriptors([left, only_a]),
            descriptor.Batch.from_descriptors([right]),
            similarity.Metric.tanimoto(),
        ),
        np.array([[0.5], [1 / 3]]),
    )

    np.testing.assert_allclose(
        similarity.pdist(batch, similarity.Metric.tanimoto(), descriptor_mode="presence"),
        np.array([1.0, 0.5, 0.5]),
    )

    with pytest.raises(ValueError, match="Unknown descriptor comparison mode"):
        similarity.compare(left, right, similarity.Metric.tanimoto(), descriptor_mode="counts")


def test_atom_pair_expose_raw_keys_for_aromatic_heterocycle():
    descriptors = descriptor.atom_pair(_openeye_mol("c1ccncc1"))

    assert descriptors.value_type == descriptor.ValueType_STRING
    assert descriptors.size == 6
    assert descriptors.total_count == 15
    assert descriptors.string_keys == (
        "42_1_42",
        "42_1_74",
        "42_2_42",
        "42_2_74",
        "42_3_42",
        "42_3_74",
    )
    assert descriptors.counts.tolist() == [4, 2, 4, 2, 2, 1]
    assert descriptors.spec.value_type == descriptor.ValueType_STRING
    assert descriptors.spec.source_name == "vallis-chem"
    assert descriptors.spec.source_type == "TopologicalAtomPair"
    assert descriptors.spec.source_version == "TopologicalAtomPair-1.1.0"
    assert descriptors.spec.parameters == (
        "min_distance=1;max_distance=30;use_chirality=false;output=descriptors"
    )
    assert descriptor.ATOM_PAIR_PREREQUISITES == descriptor.PREREQUISITE_GRAPH
    assert not (descriptor.ATOM_PAIR_PREREQUISITES & descriptor.PREREQUISITE_COORDINATES_2D)
    assert not (descriptor.ATOM_PAIR_PREREQUISITES & descriptor.PREREQUISITE_COORDINATES_3D)

    distance_one = descriptor.atom_pair(
        _openeye_mol("c1ccncc1"),
        max_distance=1,
    )
    assert distance_one.total_count == 6
    assert distance_one.string_keys == ("42_1_42", "42_1_74")
    assert distance_one.counts.tolist() == [4, 2]


def test_morgan_expose_raw_integer_keys_for_complex_molecules():
    descriptors = descriptor.morgan(_openeye_mol("c1ccncc1"), radius=1)

    assert descriptors.value_type == descriptor.ValueType_INTEGER
    assert descriptors.size == 5
    assert descriptors.total_count == 12
    assert descriptors.integer_keys == (
        98513984,
        2041434490,
        3118255683,
        3218693969,
        3776905034,
    )
    assert descriptors.counts.tolist() == [3, 1, 1, 5, 2]
    assert descriptors.spec.value_type == descriptor.ValueType_INTEGER
    assert descriptors.spec.source_name == "vallis-chem"
    assert descriptors.spec.source_type == "Morgan"
    assert descriptors.spec.source_version == "Morgan-2026.03.1"
    assert descriptors.spec.parameters == (
        "radius=1;use_chirality=false;use_features=false;use_bond_types=true;"
        "only_nonzero_invariants=false;include_ring_membership=true;"
        "include_redundant_environments=false;output=descriptors"
    )


def test_generated_and_manual_rows_name_vallis_chem_as_their_source():
    mol = _openeye_mol("c1ccncc1")

    generated = (
        descriptor.morgan(mol),
        descriptor.atom_pair(mol),
        descriptor.topological_torsion(mol),
    )
    assert [row.spec.source_name for row in generated] == ["vallis-chem"] * 3
    assert descriptor.Row.from_strings(["alpha"]).spec.source_name == "vallis-chem"


def test_morgan_compare_as_rows():
    with pytest.raises(ValueError, match="count simulation is only supported"):
        descriptor.morgan(_openeye_mol("CCO"), count_simulation=True)

    from vallis.chem import similarity

    query = descriptor.morgan(_openeye_mol("CCO"), radius=1)
    library = [
        query,
        descriptor.morgan(_openeye_mol("CC=O"), radius=1),
        descriptor.morgan(_openeye_mol("CC(C)(C)Cl"), radius=1),
    ]
    batch = descriptor.Batch.from_descriptors(library)

    np.testing.assert_allclose(
        similarity.compare(query, batch, similarity.Metric.tanimoto()),
        np.array([1.0, 1 / 11, 1 / 15]),
    )
