"""Maestro config types and constants for :mod:`vallis.chem.io`.

The readers and the writer are :class:`vallis.chem.io.MaestroReader`,
:class:`vallis.chem.io.MaestroWriter` and
:class:`vallis.chem.io.MaestroDesignUnitReader`. This module holds what
configures them, under names that would collide with io's own
:class:`~vallis.chem.io.ReaderConfig` and :class:`~vallis.chem.io.WriterConfig`
if io exported them.

Example::

    from vallis.chem import io
    from vallis.chem.io import maestro

    cfg = maestro.ReaderConfig()
    cfg.set_num_threads(4)
    cfg.set_conf_test(io.CONF_TEST_ISOMERIC)
    for mol in io.MaestroReader("poses.maegz", cfg):
        print(mol.GetTitle(), mol.NumConfs())
"""

from vallis.chem._io import (
    PERCEPTION_ALL,
    PERCEPTION_BOND_ORDERS,
    PERCEPTION_CONNECTIVITY,
    PERCEPTION_DEFAULT,
    PERCEPTION_FORMAL_CHARGES,
    PERCEPTION_IMPLICIT_HYDROGENS,
    PERCEPTION_NONE,
    PERCEPTION_RINGS,
    TAG_ALL,
    TAG_NAME,
    TAG_NONE,
    TAG_OWNER,
    TAG_TYPE,
    WRITE_APPEND,
    WRITE_CREATE,
)
from vallis.chem._io import MaestroReaderConfig as ReaderConfig
from vallis.chem._io import MaestroTagConverter as TagConverter
from vallis.chem._io import MaestroWriterConfig as WriterConfig

__all__ = [
    "PERCEPTION_ALL",
    "PERCEPTION_BOND_ORDERS",
    "PERCEPTION_CONNECTIVITY",
    "PERCEPTION_DEFAULT",
    "PERCEPTION_FORMAL_CHARGES",
    "PERCEPTION_IMPLICIT_HYDROGENS",
    "PERCEPTION_NONE",
    "PERCEPTION_RINGS",
    "TAG_ALL",
    "TAG_NAME",
    "TAG_NONE",
    "TAG_OWNER",
    "TAG_TYPE",
    "WRITE_APPEND",
    "WRITE_CREATE",
    "ReaderConfig",
    "TagConverter",
    "WriterConfig",
]
