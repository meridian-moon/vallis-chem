"""Tests for the Maestro config types in vallis.chem.io.maestro."""

import pytest

from vallis.chem import io
from vallis.chem.io import maestro


def test_maestro_module_exports_exactly_the_short_names():
    assert set(maestro.__all__) == {
        "ReaderConfig", "WriterConfig", "TagConverter", "TAG_NONE", "TAG_TYPE",
        "TAG_OWNER", "TAG_NAME", "TAG_ALL", "PERCEPTION_NONE", "PERCEPTION_CONNECTIVITY",
        "PERCEPTION_RINGS", "PERCEPTION_BOND_ORDERS", "PERCEPTION_IMPLICIT_HYDROGENS",
        "PERCEPTION_FORMAL_CHARGES", "PERCEPTION_ALL", "PERCEPTION_DEFAULT", "WRITE_CREATE",
        "WRITE_APPEND",
    }
    for name in maestro.__all__:
        assert hasattr(maestro, name), name


def test_maestro_config_does_not_shadow_oechem_config():
    assert io.ReaderConfig is not maestro.ReaderConfig
    assert io.WriterConfig is not maestro.WriterConfig
    for name in ("MaestroReaderConfig", "MaestroWriterConfig", "MaestroTagConverter"):
        assert name not in io.__all__


def test_set_conf_test_rejects_unknown_value():
    with pytest.raises(RuntimeError):
        maestro.ReaderConfig().set_conf_test(5)


def test_set_conf_test_accepts_io_constants():
    cfg = maestro.ReaderConfig()
    assert cfg.get_conf_test() == io.CONF_TEST_DEFAULT
    cfg.set_conf_test(io.CONF_TEST_ISOMERIC)
    assert cfg.get_conf_test() == io.CONF_TEST_ISOMERIC


def test_reader_config_defaults_and_constructor():
    cfg = maestro.ReaderConfig()
    assert cfg.get_tags() == maestro.TAG_ALL
    assert cfg.get_perception() == maestro.PERCEPTION_DEFAULT
    cfg = maestro.ReaderConfig(maestro.TAG_NAME, maestro.PERCEPTION_NONE, 3)
    assert cfg.get_tags() == maestro.TAG_NAME
    assert cfg.get_perception() == maestro.PERCEPTION_NONE
    assert cfg.get_num_threads() == 3


def test_writer_config_round_trips_its_fields():
    cfg = maestro.WriterConfig(maestro.TAG_NAME, maestro.WRITE_APPEND, "owner")
    assert cfg.get_tags() == maestro.TAG_NAME
    assert cfg.get_mode() == maestro.WRITE_APPEND
    assert cfg.get_default_owner() == "owner"
    default = maestro.WriterConfig()
    assert default.get_mode() == maestro.WRITE_CREATE
    assert default.get_default_owner() == "user"


def test_tag_converter_converts_both_ways():
    converter = maestro.TagConverter(maestro.TAG_NAME)
    assert converter.to_formatted("r_m_pdb_tfactor") == "pdb_tfactor"
    assert converter.to_maestro_tag("pdb_tfactor", "r") == "r_user_pdb_tfactor"
    assert converter.to_maestro_tag("myfield") == "s_user_myfield"
    assert maestro.TagConverter.is_full_maestro_key("r_m_pdb_tfactor")
    assert not maestro.TagConverter.is_full_maestro_key("myfield")
