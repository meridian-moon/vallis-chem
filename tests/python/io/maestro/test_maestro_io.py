"""Tests for the Maestro readers and writer through vallis.chem.io."""

import gc
import gzip
import subprocess
import sys
import textwrap

import pytest
from openeye import oechem

from vallis.chem import io
from vallis.chem.io import maestro


def _isomeric_config():
    cfg = maestro.ReaderConfig()
    cfg.set_conf_test(io.CONF_TEST_ISOMERIC)
    return cfg


def _titles_and_atoms(mols):
    return [(mol.GetTitle(), mol.NumAtoms()) for mol in mols]


def test_iteration_groups_conformers_from_config(data_dir):
    # As the C++ GroupsConformersFromConfig: one molecule with two conformers, on the
    # sequential and the threaded path.
    for num_threads in (1, 4):
        cfg = _isomeric_config()
        cfg.set_num_threads(num_threads)
        mols = list(io.MaestroReader(str(data_dir / "conformers.mae"), cfg))
        assert len(mols) == 1
        assert isinstance(mols[0], oechem.OEMol)
        assert mols[0].NumConfs() == 2


def test_iteration_without_grouping_yields_graph_mols(data_dir):
    mols = list(io.MaestroReader(str(data_dir / "conformers.mae")))
    assert len(mols) == 2
    assert all(isinstance(mol, oechem.OEGraphMol) for mol in mols)


def test_read_into_oemol_groups_and_into_graph_mol_does_not(data_dir):
    path = str(data_dir / "conformers.mae")
    reader = io.MaestroReader(path, _isomeric_config())
    mol = oechem.OEMol()
    assert reader.read(mol)
    assert mol.NumConfs() == 2
    assert not reader.read(mol)

    reader = io.MaestroReader(path, _isomeric_config())
    graph = oechem.OEGraphMol()
    count = 0
    while reader.read(graph):
        count += 1
    assert count == 2


def test_io_read_groups_conformers_by_default_oemol(data_dir):
    cfg = io.ReaderConfig()
    cfg.conf_test = io.CONF_TEST_ISOMERIC
    with io.read(str(data_dir / "conformers.mae"), cfg) as reader:
        mols = list(reader)
    assert len(mols) == 1
    assert mols[0].NumConfs() == 2


def test_grouped_read_returns_group_before_corrupt_block(data_dir):
    # The reader looks ahead from block 0 and finds block 1 corrupt: block 0 is
    # returned, and the next read raises the held error.
    reader = io.MaestroReader(str(data_dir / "corrupt_second_ct.mae"), _isomeric_config())
    mol = next(reader)
    assert mol.GetTitle() == "Ethanol"
    with pytest.raises(io.FormatError):
        next(reader)


@pytest.mark.parametrize("suffix", [".mae", ".mae.gz", ".maegz"])
def test_io_round_trip_each_extension(data_dir, tmp_path, suffix):
    with io.read(str(data_dir / "multi.mae")) as reader:
        originals = list(reader)
    out = tmp_path / f"out{suffix}"
    with io.write(str(out)) as writer:
        for mol in originals:
            assert writer.append(mol)
    with io.read(str(out)) as reader:
        back = list(reader)
    assert len(originals) == 2
    assert _titles_and_atoms(back) == _titles_and_atoms(originals)


def test_io_read_and_write_convert_maestro_to_sdf(data_dir, tmp_path):
    with io.read(str(data_dir / "multi.mae")) as reader:
        originals = list(reader)
    out = tmp_path / "out.sdf"
    with io.write(str(out)) as writer:
        for mol in originals:
            assert writer.append(mol)
    with io.read(str(out)) as reader:
        back = list(reader)
    assert [mol.GetTitle() for mol in back] == [mol.GetTitle() for mol in originals]


def test_path_objects_are_accepted(data_dir, tmp_path):
    simple = data_dir / "simple.mae"
    assert len(list(io.MaestroReader(simple))) == 1
    assert len(list(io.MaestroReader(simple, None))) == 1
    assert len(list(io.MaestroReader(simple, config=None))) == 1
    assert len(list(io.MaestroReader(simple, config=maestro.ReaderConfig()))) == 1
    assert len(list(io.MaestroDesignUnitReader(simple))) == 1
    assert len(list(io.MaestroDesignUnitReader(simple, None))) == 1
    assert len(list(io.MaestroDesignUnitReader(simple, config=maestro.ReaderConfig()))) == 1
    assert len(list(io.read_maestro(simple))) == 1
    du = oechem.OEDesignUnit()
    assert io.read_maestro_design_unit(simple, du)
    assert len(list(io.read_maestro_design_unit(simple))) == 1

    mol = oechem.OEGraphMol()
    assert io.read_maestro(simple, mol)
    out = tmp_path / "written.mae"
    with io.MaestroWriter(out) as writer:
        assert writer.write(mol)
    with io.MaestroWriter(out, config=None, mode=None) as writer:
        assert writer.write(mol)
    assert len(list(io.MaestroReader(out))) == 1
    appended = tmp_path / "written_by_function.mae"
    assert io.write_maestro(appended, mol)
    assert len(list(io.MaestroReader(appended))) == 1


def test_read_maestro_forms(data_dir):
    path = str(data_dir / "multi.mae")
    reader = io.read_maestro(path)
    assert isinstance(reader, io.MaestroReader)
    assert len(list(reader)) == 2

    mol = oechem.OEGraphMol()
    assert io.read_maestro(path, mol) is True
    assert mol.NumAtoms() > 0
    assert mol.GetTitle()


def test_read_maestro_from_oeifstream(data_dir):
    stream = oechem.oeifstream(str(data_dir / "multi.mae"))
    mols = list(io.read_maestro(stream))
    assert len(mols) == 2

    # The reader keeps a stream passed by keyword alive too.
    path = str(data_dir / "multi.mae")
    reader = io.MaestroReader(oechem.oeifstream(path), config=maestro.ReaderConfig())
    gc.collect()
    assert len(list(reader)) == 2


def test_write_maestro_returns_true_and_reads_back(tmp_path):
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    out = tmp_path / "one.mae"
    assert io.write_maestro(str(out), mol) is True
    back = oechem.OEGraphMol()
    assert io.read_maestro(str(out), back)
    assert back.GetTitle() == "ethanol"
    assert back.NumAtoms() == mol.NumAtoms()


def test_writer_close_is_idempotent(tmp_path):
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "C")
    writer = io.MaestroWriter(str(tmp_path / "close.mae"))
    assert writer.write(mol)
    writer.close()
    writer.close()
    with pytest.raises(io.Error):
        writer.write(mol)


def test_writer_takes_a_write_mode_or_a_config(tmp_path):
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "C")
    mol.SetTitle("first")
    path = str(tmp_path / "modes.mae")
    with io.MaestroWriter(path, maestro.WRITE_CREATE) as writer:
        writer.write(mol)
    mol.SetTitle("second")
    with io.MaestroWriter(path, maestro.WriterConfig(maestro.TAG_ALL, maestro.WRITE_APPEND)) as w:
        w.write(mol)
    mol.SetTitle("third")
    with io.MaestroWriter(path, mode=maestro.WRITE_APPEND) as w:
        w.write(mol)
    mol.SetTitle("fourth")
    append = maestro.WriterConfig(maestro.TAG_ALL, maestro.WRITE_APPEND)
    with io.MaestroWriter(path, config=append) as w:
        w.write(mol)
    mol.SetTitle("fifth")
    with io.MaestroWriter(destination=path, config=None, mode=maestro.WRITE_APPEND) as w:
        w.write(mol)
    titles = [m.GetTitle() for m in io.MaestroReader(path)]
    assert titles == ["first", "second", "third", "fourth", "fifth"]


def test_writer_rejects_both_config_and_mode(tmp_path):
    path = tmp_path / "both.mae"
    with pytest.raises(TypeError):
        io.MaestroWriter(path, config=maestro.WriterConfig(), mode=maestro.WRITE_CREATE)
    with pytest.raises(TypeError):
        io.MaestroWriter(path, maestro.WriterConfig(), mode=maestro.WRITE_CREATE)
    with pytest.raises(TypeError):
        io.MaestroWriter(path, config_or_mode=maestro.WRITE_CREATE)
    assert not path.exists()


def test_writer_and_reader_docstrings_name_python_parameters():
    init_doc = io.MaestroWriter.__init__.__doc__
    for name in ("destination", "config", "mode"):
        assert f":param {name}:" in init_doc
    assert ":param ofs:" not in init_doc
    assert io.MaestroReader.close.__doc__
    assert ":param" not in io.MaestroReader.close.__doc__


def test_missing_file_raises_file_error(tmp_path):
    missing = str(tmp_path / "missing.mae")
    with pytest.raises(io.FileError):
        io.MaestroReader(missing)
    with pytest.raises(io.FileError):
        io.MaestroDesignUnitReader(missing)
    with pytest.raises(io.FileError):
        io.read_maestro(missing, oechem.OEGraphMol())


def test_unopened_stream_raises_file_error():
    with pytest.raises(io.FileError):
        io.MaestroReader(oechem.oeifstream())
    with pytest.raises(io.FileError):
        io.MaestroWriter(oechem.oeofstream())


def test_invalid_bond_index_raises_format_error(data_dir):
    # Block 0 is valid; block 1 names a bond atom past the end of its atom list.
    reader = io.MaestroReader(str(data_dir / "invalid_bond_index.mae"))
    assert next(reader).GetTitle() == "Ethanol"
    with pytest.raises(io.FormatError):
        next(reader)


def _write_many(data_dir, path):
    with io.read(str(data_dir / "simple.mae")) as reader:
        mol = next(reader)
    with io.MaestroWriter(str(path)) as writer:
        for _ in range(100):
            assert writer.write(mol)


def test_breaking_out_of_threaded_iteration_shuts_down(data_dir, tmp_path):
    path = tmp_path / "many.mae"
    _write_many(data_dir, path)

    # Far more CT blocks than the reader's queues hold, so its threads are blocked
    # on a full queue when the reader is dropped; destroying it must stop and join them.
    script = textwrap.dedent(
        """
        import sys
        from vallis.chem import io
        from vallis.chem.io import maestro

        cfg = maestro.ReaderConfig()
        cfg.set_num_threads(4)
        reader = io.MaestroReader(sys.argv[1], cfg)
        for mol in reader:
            break
        del reader
        print("done")
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", script, str(path)],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "done"


def test_closing_threaded_reader_after_break_shuts_down(data_dir, tmp_path):
    path = tmp_path / "many.mae"
    _write_many(data_dir, path)

    # As above, but close() must stop and join the threads while the reader lives on.
    script = textwrap.dedent(
        """
        import sys
        from openeye import oechem
        from vallis.chem import io
        from vallis.chem.io import maestro

        cfg = maestro.ReaderConfig()
        cfg.set_num_threads(4)
        reader = io.MaestroReader(sys.argv[1], cfg)
        for mol in reader:
            break
        reader.close()
        assert reader.read(oechem.OEGraphMol()) is False
        assert list(reader) == []
        print("done")
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", script, str(path)],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "done"


def test_reader_close_ends_reading(data_dir):
    for num_threads in (1, 4):
        cfg = maestro.ReaderConfig()
        cfg.set_num_threads(num_threads)
        reader = io.MaestroReader(data_dir / "multi.mae", cfg)
        assert reader.read(oechem.OEGraphMol())
        reader.close()
        assert reader.read(oechem.OEGraphMol()) is False
        assert reader.read(oechem.OEMol()) is False
        with pytest.raises(StopIteration):
            next(reader)
        assert "MaestroReader(" in repr(reader)


def test_reader_close_twice_is_harmless(data_dir):
    reader = io.MaestroReader(data_dir / "multi.mae")
    reader.close()
    reader.close()
    assert list(reader) == []


def test_with_block_closes_reader(data_dir):
    with io.MaestroReader(data_dir / "multi.mae") as reader:
        assert next(reader).GetTitle()
    assert reader.read(oechem.OEGraphMol()) is False
    assert list(reader) == []


def test_design_unit_iteration_yields_new_design_units(data_dir):
    dus = list(io.MaestroDesignUnitReader(str(data_dir / "multi.mae")))
    assert len(dus) == 2
    assert all(isinstance(du, oechem.OEDesignUnit) for du in dus)
    assert dus[0] is not dus[1]


def test_design_unit_predicate_from_python(data_dir):
    reader = io.MaestroDesignUnitReader(str(data_dir / "simple.mae"))
    predicate = oechem.OEIsHydrogen()
    reader.set_ligand_predicate(predicate)
    # The reader keeps its own copy of the predicate.
    del predicate
    gc.collect()
    du = oechem.OEDesignUnit()
    assert reader.read(du)
    assert du.HasLigand()
    ligand = oechem.OEGraphMol()
    du.GetLigand(ligand)
    assert ligand.NumAtoms() > 0
    assert all(atom.GetAtomicNum() == 1 for atom in ligand.GetAtoms())


def test_context_managers_return_false(data_dir, tmp_path):
    reader = io.MaestroReader(str(data_dir / "simple.mae"))
    with reader as entered:
        assert entered is reader
    assert reader.__exit__(None, None, None) is False
    writer = io.MaestroWriter(str(tmp_path / "ctx.mae"))
    assert writer.__exit__(None, None, None) is False


def test_plain_import_registers_maestro_format(data_dir):
    script = textwrap.dedent(
        """
        import sys
        from vallis.chem import io

        assert "vallis.chem.io.maestro" not in sys.modules
        extensions = {ext for info in io.formats() for ext in info.extensions}
        assert {".mae", ".mae.gz", ".maegz"} <= extensions, extensions
        with io.read(sys.argv[1]) as reader:
            print(len(list(reader)))
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", script, str(data_dir / "multi.mae")],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "2"


def _damaged_gzip(data_dir, path, copies):
    """Write ``copies`` copies of multi.mae to ``path`` with a zeroed gzip trailer."""
    with io.read(str(data_dir / "multi.mae")) as reader:
        mols = list(reader)
    with io.MaestroWriter(str(path)) as writer:
        for _ in range(copies):
            for mol in mols:
                assert writer.write(mol)
    data = path.read_bytes()
    path.write_bytes(data[:-8] + bytes(8))
    return str(path)


def test_damaged_gzip_raises_format_error(data_dir, tmp_path, oe_warnings):
    # One copy: zlib finds the zeroed CRC and length before it hands over any data,
    # which used to read as an empty file. Thirty copies: the first molecules arrive
    # before the error.
    small = _damaged_gzip(data_dir, tmp_path / "small.mae.gz", 1)
    large = _damaged_gzip(data_dir, tmp_path / "large.mae.gz", 30)
    for path, expect_some in ((small, False), (large, True)):
        for num_threads in (1, 4):
            cfg = maestro.ReaderConfig()
            cfg.set_num_threads(num_threads)
            count = 0
            with pytest.raises(io.FormatError, match="incorrect data check"):
                for _ in io.MaestroReader(path, cfg):
                    count += 1
            assert (count > 0) == expect_some
            assert count < 60

    # io.read reports a record error as a warning and ends the iteration.
    with io.read(large) as reader:
        count = sum(1 for _ in reader)
    assert 0 < count < 60
    assert any("incorrect data check" in w for w in oe_warnings)


def test_valid_gzip_variants_read_without_error(data_dir, tmp_path, oe_warnings):
    # zlib reads these to a clean end of file, so the check for damaged data must not
    # reject them: one member per CT block, an empty member, an empty file, and text
    # that is not compressed at all.
    text = (data_dir / "multi.mae").read_bytes()
    second_block = text.index(b"f_m_ct", text.index(b"f_m_ct") + 1)
    variants = {
        "members": (gzip.compress(text[:second_block]) + gzip.compress(text[second_block:]), 2),
        "empty_member": (gzip.compress(b""), 0),
        "empty_file": (b"", 0),
        "plain_text": (text, 2),
    }
    for name, (data, num_mols) in variants.items():
        path = tmp_path / f"{name}.mae.gz"
        path.write_bytes(data)
        for num_threads in (1, 4):
            cfg = maestro.ReaderConfig()
            cfg.set_num_threads(num_threads)
            assert len(list(io.MaestroReader(path, cfg))) == num_mols, name
        with io.read(path) as reader:
            assert len(list(reader)) == num_mols, name
    assert oe_warnings == []


def test_gzip_cut_between_blocks_raises_format_error(data_dir, tmp_path):
    # Everything before the cut is a well-formed Maestro file, so only zlib can tell
    # that the rest is missing.
    text = (data_dir / "multi.mae").read_bytes()
    second_block = text.index(b"f_m_ct", text.index(b"f_m_ct") + 1)
    path = tmp_path / "cut.mae.gz"
    path.write_bytes(gzip.compress(text[:second_block])[:-8])
    for reader, item in (
        (io.MaestroReader(path), oechem.OEGraphMol()),
        (io.MaestroDesignUnitReader(path), oechem.OEDesignUnit()),
    ):
        assert reader.read(item)
        with pytest.raises(io.FormatError, match="unexpected end of file"):
            reader.read(item)


def test_writer_config_default_owner_qualifies_unqualified_tags(tmp_path):
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "C")
    oechem.OESetSDData(mol, "foo", "bar")
    path = tmp_path / "owner.mae"
    config = maestro.WriterConfig(maestro.TAG_ALL, maestro.WRITE_CREATE, "owner")
    with io.MaestroWriter(path, config) as writer:
        assert writer.write(mol)
    text = path.read_text()
    assert "s_owner_foo" in text
    assert "s_user_foo" not in text
