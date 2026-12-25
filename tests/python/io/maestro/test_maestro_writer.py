"""Tests for the Maestro writer and the one-call write in vallis.chem.io."""

import pytest
from openeye import oechem

from vallis.chem import io


def _make_simple_mol():
    mol = oechem.OEGraphMol()
    c = mol.NewAtom(6)
    o = mol.NewAtom(8)
    mol.NewBond(c, o, 2)
    coords = oechem.OEFloatArray([0.0, 0.0, 0.0, 1.2, 0.0, 0.0])
    mol.SetCoords(coords)
    mol.SetTitle("test_mol")
    return mol


class TestMaestroWriter:
    def test_write_and_read_back(self, tmp_path):
        mol = _make_simple_mol()
        path = tmp_path / "test.mae"

        with io.MaestroWriter(str(path)) as writer:
            assert writer.write(mol)

        reader = io.MaestroReader(str(path))
        read_mol = next(iter(reader))
        assert read_mol.GetTitle() == "test_mol"
        assert read_mol.NumAtoms() == 2
        assert read_mol.NumBonds() == 1

    def test_context_manager(self, tmp_path):
        mol = _make_simple_mol()
        path = tmp_path / "ctx.mae"

        with io.MaestroWriter(path) as writer:
            writer.write(mol)
        # File should be closed and readable
        reader = io.MaestroReader(str(path))
        assert next(iter(reader)).NumAtoms() == 2

    def test_pathlib_support(self, tmp_path):
        mol = _make_simple_mol()
        path = tmp_path / "pathlib.mae"
        with io.MaestroWriter(path) as writer:
            writer.write(mol)

    def test_gzip(self, tmp_path):
        mol = _make_simple_mol()
        path = tmp_path / "test.mae.gz"

        with io.MaestroWriter(str(path)) as writer:
            writer.write(mol)

        reader = io.MaestroReader(str(path))
        read_mol = next(iter(reader))
        assert read_mol.GetTitle() == "test_mol"

    def test_multi_mol(self, tmp_path):
        mol1 = _make_simple_mol()
        mol1.SetTitle("mol1")
        mol2 = _make_simple_mol()
        mol2.SetTitle("mol2")

        path = tmp_path / "multi.mae"
        with io.MaestroWriter(str(path)) as writer:
            writer.write(mol1)
            writer.write(mol2)

        reader = io.MaestroReader(str(path))
        mols = list(reader)
        assert len(mols) == 2
        assert mols[0].GetTitle() == "mol1"
        assert mols[1].GetTitle() == "mol2"

    def test_reversed_bond_order_normalized(self, tmp_path):
        """Regression: a bond built with begin-idx > end-idx must emit i_m_from < i_m_to.

        The legacy MMCT m2io reader (structconvert / Maestro import) rejects
        files where i_m_from > i_m_to, even though maeparser tolerates either
        ordering.
        """
        mol = oechem.OEGraphMol()
        a = mol.NewAtom(6)  # atom index 0
        b = mol.NewAtom(6)  # atom index 1
        mol.SetCoords(a, (0.0, 0.0, 0.0))
        mol.SetCoords(b, (1.5, 0.0, 0.0))
        mol.NewBond(b, a, 1)  # begin=idx1, end=idx0 -> reversed order
        mol.SetTitle("revbond")

        path = tmp_path / "revbond.mae"
        with io.MaestroWriter(str(path)) as writer:
            assert writer.write(mol)

        # The reader keeps the file's atom order and makes each bond from i_m_from to
        # i_m_to, so the read-back bond's begin and end show the emitted ordering.
        read_mol = oechem.OEGraphMol()
        assert io.MaestroReader(str(path)).read(read_mol)
        assert read_mol.NumBonds() == 1
        bond = next(iter(read_mol.GetBonds()))
        assert bond.GetBgnIdx() < bond.GetEndIdx()

    def test_sd_data_key_with_space_is_readable(self, tmp_path):
        """Regression: SD-data tags with spaces must produce readable files.

        POSIT emits tags like ``POSIT receptor filename`` (with a space). A
        Maestro property key cannot contain whitespace, so both the legacy MMCT
        reader and maeparser reject such a file. The writer must sanitize the
        key so the file round-trips.
        """
        mol = oechem.OEGraphMol()
        c = mol.NewAtom(6)
        mol.SetCoords(c, (0.0, 0.0, 0.0))
        mol.SetTitle("posit")
        oechem.OESetSDData(mol, "POSIT receptor filename", "receptor.oedu")

        path = tmp_path / "posit.mae"
        with io.MaestroWriter(str(path)) as writer:
            assert writer.write(mol)

        # Before the fix, maeparser rejects the spaced key and the read raises.
        read_mol = oechem.OEGraphMol()
        assert io.MaestroReader(str(path)).read(read_mol)
        data = {oechem.OEGetTag(item.GetTag()): item.GetData() for item in read_mol.GetDataIter()}
        assert "receptor.oedu" in data.values()
        for key in data:
            assert " " not in key, f"emitted key contains whitespace: {key!r}"

    def test_partial_charges_round_trip(self, tmp_path):
        mol = _make_simple_mol()
        charges = [0.375, -0.375]
        for atom, charge in zip(mol.GetAtoms(), charges, strict=True):
            atom.SetPartialCharge(charge)

        path = tmp_path / "charges.mae"
        with io.MaestroWriter(path) as writer:
            assert writer.write(mol)

        read_mol = oechem.OEGraphMol()
        assert io.MaestroReader(path).read(read_mol)
        for atom, charge in zip(read_mol.GetAtoms(), charges, strict=True):
            assert atom.GetPartialCharge() == pytest.approx(charge)
            tags = {oechem.OEGetTag(item.GetTag()) for item in atom.GetDataIter()}
            assert "r_m_charge1" not in tags


class TestWriteMaestro:
    def test_free_function(self, tmp_path):
        mol = _make_simple_mol()
        path = tmp_path / "free_fn.mae"
        assert io.write_maestro(str(path), mol)

        read_mol = oechem.OEGraphMol()
        assert io.read_maestro(str(path), read_mol)
        assert read_mol.GetTitle() == "test_mol"

    def test_round_trip(self, tmp_path, data_dir):
        """Read fixture, write, read back, compare."""
        input_path = f"{data_dir}/simple.mae"
        reader = io.MaestroReader(input_path)
        mol = next(iter(reader))
        original_title = mol.GetTitle()
        original_natoms = mol.NumAtoms()

        output_path = tmp_path / "roundtrip.mae"
        io.write_maestro(str(output_path), mol)

        read_mol = oechem.OEGraphMol()
        io.read_maestro(str(output_path), read_mol)
        assert read_mol.GetTitle() == original_title
        assert read_mol.NumAtoms() == original_natoms


class TestRoundTripFixtures:
    """Round-trip integration tests reading all fixture files, writing, and reading back."""

    def test_round_trip_simple(self, tmp_path, data_dir):
        reader = io.MaestroReader(f"{data_dir}/simple.mae")
        mol = next(iter(reader))
        path = tmp_path / "rt_simple.mae"
        io.write_maestro(str(path), mol)

        read_mol = oechem.OEGraphMol()
        io.read_maestro(str(path), read_mol)
        assert read_mol.GetTitle() == mol.GetTitle()
        assert read_mol.NumAtoms() == mol.NumAtoms()
        assert read_mol.NumBonds() == mol.NumBonds()

    def test_round_trip_simple_gz(self, tmp_path, data_dir):
        reader = io.MaestroReader(f"{data_dir}/simple.mae.gz")
        mol = next(iter(reader))
        path = tmp_path / "rt_simple.mae.gz"
        io.write_maestro(str(path), mol)

        read_mol = oechem.OEGraphMol()
        io.read_maestro(str(path), read_mol)
        assert read_mol.GetTitle() == mol.GetTitle()
        assert read_mol.NumAtoms() == mol.NumAtoms()

    def test_round_trip_multi(self, tmp_path, data_dir):
        input_mols = list(io.MaestroReader(f"{data_dir}/multi.mae"))
        assert len(input_mols) > 1

        path = tmp_path / "rt_multi.mae"
        with io.MaestroWriter(str(path)) as writer:
            for mol in input_mols:
                writer.write(mol)

        output_mols = list(io.MaestroReader(str(path)))
        assert len(output_mols) == len(input_mols)
        for orig, written in zip(input_mols, output_mols, strict=True):
            assert written.GetTitle() == orig.GetTitle()
            assert written.NumAtoms() == orig.NumAtoms()
            assert written.NumBonds() == orig.NumBonds()

    def test_round_trip_protein(self, tmp_path, data_dir):
        reader = io.MaestroReader(f"{data_dir}/protein.mae")
        mol = next(iter(reader))
        path = tmp_path / "rt_protein.mae"
        io.write_maestro(str(path), mol)

        read_mol = oechem.OEGraphMol()
        io.read_maestro(str(path), read_mol)
        assert read_mol.NumAtoms() == mol.NumAtoms()
        assert read_mol.NumBonds() == mol.NumBonds()

        # Verify residue info survives round-trip
        orig_atoms = list(mol.GetAtoms())
        read_atoms = list(read_mol.GetAtoms())
        for oa, ra in zip(orig_atoms[:10], read_atoms[:10], strict=True):
            orig_res = oechem.OEAtomGetResidue(oa)
            read_res = oechem.OEAtomGetResidue(ra)
            assert read_res.GetName().strip() == orig_res.GetName().strip()
            assert read_res.GetResidueNumber() == orig_res.GetResidueNumber()
            assert read_res.GetChainID() == orig_res.GetChainID()

    def test_round_trip_maegz(self, tmp_path, data_dir):
        reader = io.MaestroReader(f"{data_dir}/8G66.maegz")
        mol = next(iter(reader))
        path = tmp_path / "rt_8G66.mae"
        io.write_maestro(str(path), mol)

        read_mol = oechem.OEGraphMol()
        io.read_maestro(str(path), read_mol)
        assert read_mol.NumAtoms() == mol.NumAtoms()
        assert read_mol.NumBonds() == mol.NumBonds()

    def test_round_trip_coordinates(self, tmp_path, data_dir):
        """Verify 3D coordinates survive round-trip."""
        reader = io.MaestroReader(f"{data_dir}/simple.mae")
        mol = next(iter(reader))

        # Collect original coords
        orig_coords = {}
        for atom in mol.GetAtoms():
            xyz = oechem.OEFloatArray(3)
            mol.GetCoords(atom, xyz)
            orig_coords[atom.GetIdx()] = (xyz[0], xyz[1], xyz[2])

        path = tmp_path / "rt_coords.mae"
        io.write_maestro(str(path), mol)

        read_mol = oechem.OEGraphMol()
        io.read_maestro(str(path), read_mol)

        for atom in read_mol.GetAtoms():
            xyz = oechem.OEFloatArray(3)
            read_mol.GetCoords(atom, xyz)
            ox, oy, oz = orig_coords[atom.GetIdx()]
            assert abs(xyz[0] - ox) < 0.01
            assert abs(xyz[1] - oy) < 0.01
            assert abs(xyz[2] - oz) < 0.01
