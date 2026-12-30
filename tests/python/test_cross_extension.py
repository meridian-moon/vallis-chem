"""Objects built by one vallis extension, used by another; and batch row identity.

Each module has its own SWIG extension, and they share one SWIG runtime, so a
batch built by ``_fingerprint_ext`` or ``_descriptor_ext`` is a valid argument to
``_similarity_ext``. Every batch also carries a title and a record index per row
(per molecule for the atom and bond batches).

SWIG also shares its types between the extensions, by name, and the description of
the extension imported first is the one that counts. A container class that works
alone can therefore fail after the import of another extension.
"""

import pkgutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem")

TITLES = ["ethanol", "", "acetic acid", "ethanol"]


def _molecule(smiles, title):
    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    mol.SetTitle(title)
    return mol


@pytest.fixture
def mols():
    return [
        _molecule(smiles, title)
        for smiles, title in zip(("CCO", "c1ccccc1", "CC(=O)O", "CCN"), TITLES, strict=True)
    ]


def test_pdist_accepts_batches_from_other_extensions(mols):
    from vallis.chem import descriptor, fingerprint, similarity

    fp = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator())
    calc = descriptor.Calculator([descriptor.PropertySource()])
    rows = calc.calculate_batch(mols)
    pairs = len(mols) * (len(mols) - 1) // 2
    assert similarity.pdist(fp, similarity.Metric.tanimoto()).shape == (pairs,)
    columns = ["MolecularWeight", "HeavyAtomCount"]
    assert similarity.pdist(rows, similarity.Metric.euclidean(), columns=columns).shape == (pairs,)


def test_pdist_matches_scalar_compare_on_fingerprint_objects(mols):
    from vallis.chem import fingerprint, similarity

    fps = [fingerprint.morgan_count(mol) for mol in mols]
    batch = fingerprint.CountBatch.from_fingerprints(fps)
    metric = similarity.Metric.tanimoto()

    expected = [
        similarity.compare(fps[i], fps[j], metric)
        for i in range(len(fps))
        for j in range(i + 1, len(fps))
    ]
    values = similarity.pdist(batch, metric)

    np.testing.assert_allclose(values, expected)
    assert values.dtype == np.float64
    assert values.flags.owndata and values.flags.writeable
    np.testing.assert_allclose(similarity.compare(fps[0], batch, metric)[1], expected[0])
    assert similarity.cdist(batch, batch, metric).shape == (len(fps), len(fps))


def test_similarity_rejects_objects_it_does_not_compare(mols):
    from vallis.chem import fingerprint, similarity

    batch = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator())
    with pytest.raises(TypeError, match="pdist expects"):
        similarity.pdist(mols, similarity.Metric.tanimoto())
    with pytest.raises(TypeError, match="cdist expects"):
        similarity.cdist(batch, mols, similarity.Metric.tanimoto())


def test_similarity_takes_unfolded_torsion_counts():
    from vallis.chem import fingerprint, similarity

    # Chains long enough to share torsions, whose identifiers need 64 bits.
    mols = [_molecule(smiles, "") for smiles in ("CCCCO", "CCCCCO", "CCCCN")]
    batch = fingerprint.CountBatch64.from_molecules(mols, fingerprint.TopologicalTorsionGenerator())
    fps = [fingerprint.topological_torsion_sparse_count(mol) for mol in mols]
    assert batch.indices.max() >= 2**32
    metric = similarity.Metric.tanimoto()

    scalar = np.array([[similarity.compare(a, b, metric) for b in fps] for a in fps])

    # Some pairs share torsions and some do not, so the values are not all alike.
    assert 0.0 < scalar[0, 1] < 1.0
    np.testing.assert_array_equal(np.diag(scalar), 1.0)
    np.testing.assert_array_equal(similarity.cdist(batch, batch, metric), scalar)
    np.testing.assert_array_equal(similarity.pdist(batch, metric), scalar[[0, 0, 1], [1, 2, 2]])
    np.testing.assert_array_equal(similarity.compare(fps[0], batch, metric), scalar[0])


def test_mismatched_specs_raise_value_error(mols):
    from vallis.chem import fingerprint, similarity

    small = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator(num_bits=64))
    large = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator(num_bits=128))
    with pytest.raises(ValueError):
        similarity.cdist(small, large, similarity.Metric.tanimoto())


# ============================================================================
# Row identity
# ============================================================================


@pytest.mark.parametrize("batch_name", ["Batch", "CountBatch", "CountBatch64", "SparseBatch"])
def test_fingerprint_from_molecules_keeps_titles_and_positions(mols, batch_name):
    from vallis.chem import fingerprint

    if batch_name == "CountBatch64":
        generator = fingerprint.TopologicalTorsionGenerator()
    else:
        generator = fingerprint.MorganGenerator()
    batch = getattr(fingerprint, batch_name).from_molecules(mols, generator)

    assert batch.titles() == TITLES
    assert list(batch.record_indices()) == [0, 1, 2, 3]


def test_fingerprint_from_fingerprints_has_empty_titles(mols):
    from vallis.chem import fingerprint

    batch = fingerprint.CountBatch.from_fingerprints([fingerprint.morgan_count(m) for m in mols])

    assert batch.titles() == [""] * len(mols)
    assert list(batch.record_indices()) == [0, 1, 2, 3]
    assert fingerprint.Batch.from_molecules([], fingerprint.MorganGenerator()).titles() == []


def test_identity_accessors_return_copies(mols):
    from vallis.chem import fingerprint

    batch = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator())
    titles = batch.titles()
    indices = batch.record_indices()
    titles[0] = "changed"
    indices[0] = 99

    assert batch.titles() == TITLES
    assert list(batch.record_indices()) == [0, 1, 2, 3]
    # Appending reallocates the identity storage; the earlier copies are unaffected.
    batch.append(fingerprint.MorganGenerator().fingerprint(mols[0]), "fifth", 4)
    assert batch.titles() == [*TITLES, "fifth"]
    assert list(batch.record_indices()) == [0, 1, 2, 3, 4]
    assert titles == ["changed", *TITLES[1:]]


def test_identity_appends_leave_a_live_view_a_snapshot(mols):
    from vallis.chem import fingerprint

    generator = fingerprint.MorganGenerator()
    batch = fingerprint.Batch.from_molecules(mols, generator)
    fp = generator.fingerprint(mols[0])
    view = batch.words
    before = view.copy()

    batch.append(fp, "fifth", 4)
    batch.append(fp)

    assert (view == before).all()
    assert batch.titles() == [*TITLES, "fifth", ""]
    assert list(batch.record_indices()) == [0, 1, 2, 3, 4, 5]
    assert batch.size == 6


def test_descriptor_batches_keep_titles_and_positions(mols):
    from vallis.chem import descriptor

    calc = descriptor.Calculator([descriptor.PropertySource()])
    calculated = calc.calculate_batch(mols)
    assert calculated.titles() == TITLES
    assert list(calculated.record_indices()) == [0, 1, 2, 3]

    from_molecules = descriptor.Batch.from_molecules(mols, descriptor.morgan, radius=1)
    assert from_molecules.titles() == TITLES
    assert list(from_molecules.record_indices()) == [0, 1, 2, 3]

    from_rows = descriptor.Batch.from_descriptors([calc.compute(m) for m in mols])
    assert from_rows.titles() == [""] * len(mols)
    assert from_rows != calculated
    assert calculated.subset(["MolecularWeight"]).titles() == TITLES


SOURCE_TITLES = ["source-a", "source-b", "source-c", "source-d"]
SOURCE_INDICES = [17, 42, 99, 7]


def _sourced_descriptor_batch(mols, titles=SOURCE_TITLES, indices=SOURCE_INDICES):
    from vallis.chem import descriptor

    calc = descriptor.Calculator([descriptor.PropertySource()])
    rows = [calc.compute(mol) for mol in mols]
    batch = descriptor.Batch.empty(rows[0].schema)
    for row, title, index in zip(rows, titles, indices, strict=True):
        batch.append(row, title, index)
    return batch


@pytest.mark.parametrize(
    "key",
    [slice(1, 3), slice(None, None, 2), slice(None, None, -1), slice(None)],
    ids=["range", "step", "reversed", "all"],
)
def test_descriptor_slice_keeps_titles_and_record_indices(mols, key):
    batch = _sourced_descriptor_batch(mols)

    head = batch[key]

    assert head.titles() == SOURCE_TITLES[key]
    assert list(head.record_indices()) == SOURCE_INDICES[key]
    assert head.to_records() == batch.to_records()[key]


def test_descriptor_slice_of_everything_equals_the_source(mols):
    batch = _sourced_descriptor_batch(mols)

    assert batch[:] == batch
    assert batch[:0].titles() == []


def test_descriptor_concatenation_keeps_titles_and_record_indices(mols):
    first = _sourced_descriptor_batch(mols)
    second = _sourced_descriptor_batch(mols, ["x", "", "y", "x"], [5, 3, 1000, 2])

    combined = first + second

    assert combined.titles() == [*SOURCE_TITLES, "x", "", "y", "x"]
    assert list(combined.record_indices()) == [*SOURCE_INDICES, 5, 3, 1000, 2]
    assert combined[: len(first)] == first
    assert combined[len(first) :] == second
    assert first[:2] + first[2:] == first


def test_atom_and_bond_batches_keep_one_title_per_molecule(mols):
    from vallis.chem import descriptor

    empty = oechem.OEGraphMol()
    empty.SetTitle("empty")
    molecules = [mols[0], empty, mols[2]]

    atoms = descriptor.kallisto_atom_batch(molecules)
    bonds = descriptor.kallisto_bond_batch(molecules)

    for batch in (atoms, bonds):
        assert batch.titles() == ["ethanol", "empty", "acetic acid"]
        assert list(batch.record_indices()) == [0, 1, 2]


# ============================================================================
# Import order
# ============================================================================

# Imports the extensions named on the command line in that order, then reads the elements
# of a vector or array of every class they wrap. Prints the classes that were read.
_READ_CONTAINERS = """
import importlib
import sys

sys.path.insert(0, sys.argv[1])
from _vector_constructors import has_size_constructor

modules = [importlib.import_module(f"vallis.chem.{name}") for name in sys.argv[2:]]
for module in modules:
    for name, cls in sorted(vars(module).items()):
        if not isinstance(cls, type) or not name.endswith(("Vector", "Array")):
            continue
        label = f"{module.__name__}.{name}"
        try:
            # A vector of an element type without a default constructor has no
            # cls(2); test_vector_iterators checks that such a class rejects it.
            # Built empty, it still shows that the class's type description works.
            if name.endswith("Vector") and not has_size_constructor(cls):
                assert len(cls()) == 0
            else:
                container = cls(2) if name.endswith("Vector") else cls()
                assert len([container[i] for i in range(len(container))]) == len(container) > 0
        except Exception as error:
            sys.exit(f"{label}: {type(error).__name__}: {error}")
        print(label)
"""


def _read_containers(modules):
    return subprocess.run(
        [sys.executable, "-c", _READ_CONTAINERS, str(Path(__file__).parent), *modules],
        capture_output=True,
        text=True,
    )


def test_containers_work_whichever_extension_is_imported_first():
    import vallis.chem

    # The proxy module of each extension, so that a new one is covered without being named here.
    modules = [
        module.name.removesuffix("_ext")
        for module in pkgutil.iter_modules(vallis.chem.__path__)
        if module.name.endswith("_ext")
    ]
    orders = [[first, *(name for name in modules if name != first)] for first in modules]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(zip(modules, pool.map(_read_containers, orders), strict=True))

    assert {first: r.stderr for first, r in results.items() if r.returncode != 0} == {}
    read = {first: set(r.stdout.split()) for first, r in results.items()}
    assert {
        "vallis.chem._fingerprint.DoubleVector",
        "vallis.chem._grid.Double3Array",
        "vallis.chem._grid.DoubleVector",
    } <= read["_geometry"]
    assert all(names == read["_geometry"] for names in read.values())
