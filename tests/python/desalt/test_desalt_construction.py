"""Tests of how ``vallis.chem.desalt.Desalter`` is constructed and owned."""

import gc
import os
import pathlib

import pytest

from vallis.chem import desalt


class _FsPathOnly:
    """A path object that offers ``__fspath__`` and no useful ``str()``."""

    def __init__(self, path):
        self._path = path

    def __fspath__(self):
        return os.fspath(self._path)


@pytest.fixture
def one_pattern_file(tmp_path):
    """Write a pattern file that holds a single pattern."""
    path = tmp_path / "one.smarts"
    path.write_text("[F,Cl,Br,I]   Halides\n", encoding="utf-8")
    return path


def test_pattern_counts(one_pattern_file):
    assert desalt.Desalter().pattern_count == 103
    assert desalt.Desalter(strip_solvents=True).pattern_count == 148
    # A solvent file alone keeps the bundled salts.
    assert desalt.Desalter(solvent_file=one_pattern_file).pattern_count == 104
    assert desalt.Desalter(solvent_file="").pattern_count == 103
    assert desalt.Desalter(strip_solvents=True, solvent_file="").pattern_count == 103


def test_positional_arguments_match_keywords(tmp_path, one_pattern_file):
    solvents = tmp_path / "solvents.smarts"
    solvents.write_text("[OX2H2]   Water\n", encoding="utf-8")
    by_position = desalt.Desalter(one_pattern_file, solvents, False, True)
    by_name = desalt.Desalter(
        aggressive=True, strip_solvents=False, solvent_file=solvents, salt_file=one_pattern_file
    )
    for d in (by_position, by_name):
        assert (d.pattern_count, d.aggressive) == (2, True)


@pytest.mark.parametrize("convert", [str, os.fsencode, pathlib.Path, _FsPathOnly])
def test_path_types(convert, one_pattern_file):
    assert desalt.Desalter(convert(one_pattern_file)).pattern_count == 1


@pytest.mark.parametrize("argument", ["salt_file", "solvent_file"])
def test_non_path_raises_type_error(argument):
    with pytest.raises(TypeError):
        desalt.Desalter(**{argument: 3})


def test_empty_salt_path_raises_pattern_file_error():
    with pytest.raises(desalt.PatternFileError):
        desalt.Desalter(salt_file="")


@pytest.mark.parametrize("argument", ["salt_file", "solvent_file"])
def test_embedded_nul_raises_pattern_file_error(argument, one_pattern_file):
    # The part before the NUL names a valid file, so a path cut there would load.
    with pytest.raises(desalt.PatternFileError):
        desalt.Desalter(**{argument: f"{one_pattern_file}\0-x"})


@pytest.mark.parametrize("argument", ["salt_file", "solvent_file"])
def test_directory_raises_pattern_file_error(argument, tmp_path):
    with pytest.raises(desalt.PatternFileError, match="is a directory") as excinfo:
        desalt.Desalter(**{argument: tmp_path})
    assert str(tmp_path) in str(excinfo.value)


def test_flags_take_truthy_values():
    d = desalt.Desalter(strip_solvents=1, aggressive="yes")
    assert (d.pattern_count, d.aggressive) == (148, True)


@pytest.mark.parametrize("name", ["aggressive", "pattern_count", "new_attribute"])
def test_attributes_cannot_be_set(name):
    with pytest.raises(AttributeError):
        setattr(desalt.Desalter(), name, 1)


def test_proxy_owns_its_object():
    assert desalt.Desalter().thisown is True


def test_many_constructions_and_failures(aspirin_hcl_mol):
    for _ in range(200):
        desalt.Desalter()
        with pytest.raises(desalt.PatternFileError):
            desalt.Desalter("/no/such/file")
    gc.collect()
    assert desalt.Desalter().desalt(aspirin_hcl_mol).stripped_names == ["Halides"]
