"""Descriptor batches built from io readers and Python iterables.

``Calculator.calculate_batch``, ``kallisto_atom_batch`` and ``kallisto_bond_batch``
take an ``io.Reader`` or any iterable of molecules and run through the C++ build
pipeline, with the ``on_error`` policy and :class:`vallis.chem.BuildError` the
fingerprint builders use.
"""

import signal
import time
from pathlib import Path

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

import vallis.chem  # noqa: E402
from vallis.chem import descriptor, io  # noqa: E402

DATA = Path(__file__).resolve().parents[2] / "data"
SMILES = ("CCO", "c1ccccc1", "CC(=O)O", "CCN", "c1ccncc1")

CIF_ATOMS = """loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 5 GLY A N  1
ATOM   2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 5 GLY A CA 1
HETATM 3 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1
"""
CIF_BAD_BLOCK = "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n"


def _mol(smiles, title=""):
    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    mol.SetTitle(title)
    return mol


def _calculator():
    return descriptor.Calculator([descriptor.PropertySource()])


@pytest.fixture
def sdf_path(tmp_path):
    """A five-molecule 2D SDF file with titles mol0..mol4."""
    path = tmp_path / "small.sdf"
    ofs = oechem.oemolostream(str(path))
    for i, smi in enumerate(SMILES):
        oechem.OEWriteMolecule(ofs, _mol(smi, f"mol{i}"))
    ofs.close()
    return str(path)


@pytest.fixture
def sdf_3d_path(tmp_path):
    """Three titled copies of a 3D ligand, which the kallisto sources accept."""
    ifs = oechem.oemolistream(str(DATA / "STI_ideal.sdf"))
    ligand = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(ifs, ligand)
    path = tmp_path / "ligands.sdf"
    ofs = oechem.oemolostream(str(path))
    for i in range(3):
        copy = oechem.OEGraphMol(ligand)
        copy.SetTitle(f"ligand{i}")
        oechem.OEWriteMolecule(ofs, copy)
    ofs.close()
    return str(path)


@pytest.fixture
def bad_block_cif(tmp_path):
    """An mmCIF file of three blocks whose middle one fails to read (record 1)."""
    path = tmp_path / "three.cif"
    path.write_text("data_first\n" + CIF_ATOMS + CIF_BAD_BLOCK + "data_last\n" + CIF_ATOMS)
    return str(path)


class _WarningCapture(oechem.OEErrorHandlerImplBase):  # type: ignore[name-defined]
    """A Python OEThrow handler that keeps every warning."""

    def __init__(self):
        super().__init__()
        self.warnings = []

    def Msg(self, level, message):
        if level == oechem.OEErrorLevel_Warning:
            self.warnings.append(message)

    def CreateCopy(self):
        return _WarningCapture().__disown__()


@pytest.fixture
def warnings_captured():
    """Route OEThrow to a Python handler for one test, then restore the previous one."""
    previous = oechem.OEThrow.GetHandlerImpl().CreateCopy()
    handler = _WarningCapture()
    oechem.OEThrow.SetHandlerImpl(handler, False)
    try:
        yield handler.warnings
    finally:
        # OEThrow takes ownership of the copy it is given back.
        previous.thisown = False
        oechem.OEThrow.SetHandlerImpl(previous, True)


def _assert_same_segments(a, b):
    """Assert two kallisto batches hold the same identity and segment columns."""
    assert a.size == b.size
    assert a.titles() == b.titles()
    assert list(a.record_indices()) == list(b.record_indices())
    for index in range(a.size):
        left, right = a[index], b[index]
        assert left.keys() == right.keys()
        assert left["validity"].keys() == right["validity"].keys()
        for name, flags in left["validity"].items():
            np.testing.assert_array_equal(flags, right["validity"][name], err_msg=name)
        for name in left.keys() - {"validity"}:
            # assert_array_equal treats NaN as equal to NaN.
            np.testing.assert_array_equal(left[name], right[name], err_msg=name)


# ============================================================================
# Readers and iterables
# ============================================================================


def test_reader_and_iterable_give_the_same_batch(sdf_path):
    calc = _calculator()
    a = calc.calculate_batch(io.read(sdf_path))
    b = calc.calculate_batch(list(io.read(sdf_path)))
    assert a is not b
    assert a == b
    assert a.titles() == b.titles() == [f"mol{i}" for i in range(len(SMILES))]
    assert list(a.record_indices()) == list(b.record_indices()) == list(range(len(SMILES)))


def test_list_callers_keep_working_with_options():
    calc = _calculator()
    mols = [_mol(s, f"m{i}") for i, s in enumerate(SMILES)]
    default = calc.calculate_batch(mols)
    tuned = calc.calculate_batch(tuple(mols), threads=1, chunk_size=1, on_error="raise")
    assert default == tuned
    assert default.size == len(SMILES)
    assert list(default.record_indices()) == list(range(len(SMILES)))


def test_kallisto_batches_from_reader_and_iterable(sdf_3d_path):
    atoms_reader = descriptor.kallisto_atom_batch(io.read(sdf_3d_path))
    atoms_list = descriptor.kallisto_atom_batch(list(io.read(sdf_3d_path)), threads=2)
    assert atoms_reader.size == 3
    assert atoms_reader.atom_count > 0
    _assert_same_segments(atoms_reader, atoms_list)
    assert atoms_reader.titles() == ["ligand0", "ligand1", "ligand2"]

    bonds_reader = descriptor.kallisto_bond_batch(io.read(sdf_3d_path), chunk_size=1)
    bonds_list = descriptor.kallisto_bond_batch(list(io.read(sdf_3d_path)))
    assert bonds_reader.size == 3
    assert bonds_reader.bond_count > 0
    _assert_same_segments(bonds_reader, bonds_list)


def test_kallisto_atom_batch_keeps_its_charge_argument(sdf_3d_path):
    mols = list(io.read(sdf_3d_path))
    _assert_same_segments(
        descriptor.kallisto_atom_batch(mols, 0),
        descriptor.kallisto_atom_batch(mols, charge=0),
    )


# ============================================================================
# Errors
# ============================================================================


def test_raise_names_the_record_index(bad_block_cif):
    with pytest.raises(vallis.chem.BuildError) as caught:
        _calculator().calculate_batch(io.read(bad_block_cif), on_error="raise")
    assert isinstance(caught.value, RuntimeError)
    assert caught.value.record_index == 1


@pytest.mark.parametrize("build", ["atoms", "bonds"])
def test_kallisto_raise_names_the_record_index(bad_block_cif, build):
    make = {"atoms": descriptor.kallisto_atom_batch, "bonds": descriptor.kallisto_bond_batch}
    with pytest.raises(vallis.chem.BuildError) as caught:
        make[build](io.read(bad_block_cif), on_error="raise")
    assert caught.value.record_index == 1


def test_skip_gives_fewer_rows_and_one_warning(bad_block_cif, warnings_captured):
    batch = _calculator().calculate_batch(io.read(bad_block_cif))
    assert batch.size == 2
    assert list(batch.record_indices()) == [0, 2]
    summaries = [w for w in warnings_captured if w.startswith("descriptor:")]
    assert len(summaries) == 1, warnings_captured
    assert summaries[0].startswith("descriptor: 1 of 3 records were skipped (first: ")


@pytest.mark.parametrize("on_error", ["warn", None])
def test_bad_on_error_value_is_value_error(on_error):
    mols = [_mol("CCO")]
    with pytest.raises(ValueError, match="on_error"):
        _calculator().calculate_batch(mols, on_error=on_error)
    with pytest.raises(ValueError, match="on_error"):
        descriptor.kallisto_atom_batch(mols, on_error=on_error)
    with pytest.raises(ValueError, match="on_error"):
        descriptor.kallisto_bond_batch(mols, on_error=on_error)


@pytest.mark.parametrize("option", ["threads", "chunk_size"])
def test_count_above_the_64_bit_bound_is_value_error(option):
    with pytest.raises(ValueError, match=option):
        _calculator().calculate_batch([_mol("CCO")], **{option: 2**70})
    with pytest.raises(ValueError, match=option):
        descriptor.kallisto_bond_batch([_mol("CCO")], **{option: 2**70})


def test_wrong_call_names_the_public_method():
    with pytest.raises(TypeError) as info:
        _calculator().calculate_batch()
    assert "calculate_batch" in str(info.value)
    assert "_calculate_batch" not in str(info.value)


def test_build_docs_mention_the_active_conformer():
    assert "active conformer" in descriptor.Calculator.calculate_batch.__doc__
    assert "active conformer" in descriptor.kallisto_atom_batch.__doc__


def test_non_molecule_item_is_type_error_even_under_skip():
    with pytest.raises(TypeError, match="item 2 is int, not an OEMolBase"):
        _calculator().calculate_batch([_mol("CCO"), _mol("CCN"), 5], on_error="skip")
    with pytest.raises(TypeError, match="item 0 is NoneType"):
        descriptor.kallisto_bond_batch([None])


def test_build_error_is_shared_with_fingerprint(bad_block_cif):
    from vallis.chem import fingerprint

    with pytest.raises(vallis.chem.BuildError) as descriptor_caught:
        _calculator().calculate_batch(io.read(bad_block_cif), on_error="raise")
    with pytest.raises(vallis.chem.BuildError) as fingerprint_caught:
        fingerprint.Batch.from_reader(
            io.read(bad_block_cif), fingerprint.MorganGenerator(), on_error="raise"
        )
    assert (
        type(descriptor_caught.value) is type(fingerprint_caught.value) is vallis.chem.BuildError
    )
    assert vallis.chem.BuildError.__module__ == "vallis.chem._build"
    assert issubclass(vallis.chem.BuildError, RuntimeError)


@pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs setitimer")
def test_keyboard_interrupt_stops_a_calculation():
    mol = _mol("c1ccccc1")

    def slow_molecules():
        for _ in range(5000):
            time.sleep(0.002)
            yield mol

    def interrupt(signum, frame):
        raise KeyboardInterrupt

    previous = signal.signal(signal.SIGALRM, interrupt)
    start = time.monotonic()
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.2)
        with pytest.raises(KeyboardInterrupt):
            _calculator().calculate_batch(slow_molecules(), threads=1, chunk_size=5000)
        elapsed = time.monotonic() - start
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert elapsed < 3
