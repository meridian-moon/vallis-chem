"""vallis.chem.grid - density grid geometry, sampling and map I/O for OpenEye grids.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_grid_ext`` extension loads.
The grid code, ported from maptitude 0.6.5, is compiled into
``libvallis_chem``; functions take and return ``openeye.oegrid.OESkewGrid``
objects.

Errors raised by the C++ code are :class:`GridError`, :class:`CellError` and
:class:`SymOpError`, all subclasses of :class:`Error`.

Example::

    from vallis.chem import grid

    skew_grid, symops = grid.read_map("2fofc.ccp4")
    params = grid.get_grid_params(skew_grid)
    value = grid.interpolate_density(skew_grid, 1.0, 2.0, 3.0)
    total = grid.combine_maps(skew_grid, other, grid.MapOp.ADD)
    grid.write_map("total.ccp4", total, symops)
"""

# The namespace test requires every public attribute to come from this package
# or its extension, so the stdlib imports are bound privately and there is no
# ``from __future__ import annotations`` (it would bind ``annotations``).
import os as _os
from typing import TYPE_CHECKING as _TYPE_CHECKING

from vallis.chem import _grid
from vallis.chem._grid import (
    CellError,
    Double3Array,
    Double9Array,
    DoubleVector,
    Error,
    GridError,
    GridParams,
    SymOp,
    SymOpError,
    SymOpVector,
    UnitCell,
    UnitCellParams,
    UnsignedIntVector,
    combine_maps,
    get_atom_grid_points,
    get_grid_params,
    get_unit_cell,
    grid_contains,
    interpolate_density,
    interpolate_density_batch,
    interpolate_density_periodic,
    interpolate_density_periodic_batch,
    same_grid_geometry,
    scale_map,
)

if _TYPE_CHECKING:
    from openeye import oegrid

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    # Geometry and symmetry types
    "UnitCell",
    "SymOp",
    "GridParams",
    "UnitCellParams",
    "MapOp",
    "OriginSource",
    # Grid sampling
    "get_grid_params",
    "get_unit_cell",
    "grid_contains",
    "same_grid_geometry",
    "interpolate_density",
    "interpolate_density_batch",
    "interpolate_density_periodic",
    "interpolate_density_periodic_batch",
    "get_atom_grid_points",
    # Map arithmetic
    "scale_map",
    "combine_maps",
    # Map I/O
    "MapFile",
    "read_map",
    "write_map",
    # Symmetry parsing
    "parse_symop",
    "parse_symops",
    # Container types
    "DoubleVector",
    "UnsignedIntVector",
    "SymOpVector",
    "Double3Array",
    "Double9Array",
    # Exceptions
    "Error",
    "GridError",
    "CellError",
    "SymOpError",
]


class MapOp:
    """Element-wise operations for :func:`combine_maps`, as in C++."""

    ADD = _grid.MapOp_ADD
    SUBTRACT = _grid.MapOp_SUBTRACT
    MIN = _grid.MapOp_MIN
    MAX = _grid.MapOp_MAX


class OriginSource:
    """Which header record places a map when both encode a nonzero origin."""

    ORIGIN_RECORD = _grid.OriginSource_ORIGIN_RECORD
    NXSTART = _grid.OriginSource_NXSTART


def parse_symop(s: str) -> SymOp:
    """Parse a single symmetry operator from triplet notation.

    :param s: Symmetry operator string (e.g., "x,y,z" or "-x,y+1/2,-z").
    :returns: SymOp object.
    """
    return SymOp.parse(s)


def parse_symops(text: str) -> list[SymOp]:
    """Parse multiple symmetry operators from newline/semicolon-separated text.

    :param text: Block of symmetry operators.
    :returns: List of SymOp objects.
    """
    return list(SymOp.parse_all(text))


class MapFile(tuple):
    """The contents of a map file: its density grid and its symmetry text.

    A 2-tuple of ``(grid, symops)`` with the two members also reachable by
    name, so ``result.grid`` and ``grid, symops = read_map(path)`` both work.
    """

    __slots__ = ()

    def __new__(cls, grid: "oegrid.OESkewGrid", symops: str) -> "MapFile":
        return tuple.__new__(cls, (grid, symops))

    @property
    def grid(self) -> "oegrid.OESkewGrid":
        """The density carrier, an ``OESkewGrid`` at the file's origin."""
        return self[0]

    @property
    def symops(self) -> str:
        """Newline-separated triplets; ``""`` when the file carries none."""
        return self[1]

    def __repr__(self) -> str:
        return f"MapFile(grid={self[0]!r}, symops={self[1]!r})"


def read_map(
    path: "str | _os.PathLike[str]", tiebreak: int = OriginSource.ORIGIN_RECORD
) -> MapFile:
    """Read a CCP4 or MRC map, preserving its ORIGIN record and symmetry block.

    OEReadGrid returns the payload, the cell and the space group but never
    consults the MRC2000 ORIGIN record and does not expose the symmetry block.
    This reads both and returns a grid already moved onto the file's origin.

    :param path: Map file to read. A ``str`` or any :class:`os.PathLike`.
    :param tiebreak: Which record wins when ORIGIN and NxSTART both encode a
        nonzero origin, whether or not the two agree -- nothing here compares
        them. One of ``OriginSource.ORIGIN_RECORD`` (the default) or
        ``OriginSource.NXSTART``. Ignored when at most one is nonzero.
    :returns: A :class:`MapFile` of ``(grid, symops)``.
    :raises TypeError: If ``path`` is neither a ``str`` nor an
        :class:`os.PathLike`. A ``bytes`` path is also rejected, by the
        ``std::string`` typemap rather than by ``os.fspath``. Also when
        ``tiebreak`` is not a Python ``int``, or is a ``bool``. ``bool``
        subclasses ``int``, but neither ``True`` nor ``False`` names a tiebreak
        rule, so both are rejected. A NumPy integer scalar is rejected here
        too, since the check is on the Python type.
    :raises CellError: If the file's sampling is not axis-aligned.
        vallis.chem.grid requires an orthorhombic cell; a skewed one is
        rejected on read.
    :raises GridError: If ``path``'s extension is not one OpenEye maps to the
        CCP4 format, or names a compressed file such as ``.ccp4.gz``: this
        function reads the file's own first 1024 bytes as a CCP4 header, and
        neither admits that. The admitted class is the one :func:`write_map`'s
        ``path`` documents. Also if the file cannot be read, its header cannot
        be parsed, or the copy that returns the grid to Python did not preserve
        the source geometry -- a degenerate cell edge reaches this. Also if
        ``path`` contains an embedded NUL, which ``os.fspath`` passes through
        unchanged: the calls that open the file stop at the NUL, so the name
        given and the name opened are not the same name.
    :raises SymOpError: If the symmetry block is present and does not parse,
        or if one of its 80-byte records still holds a ``;`` or a newline once
        its padding is stripped. A CCP4 record carries one operator, so a
        separator inside one separates nothing on disk; a record holding two
        triplets that way is refused rather than read as two operators, which
        would give a :func:`write_map` round trip one more record than the file
        has.
    :raises ValueError: When ``tiebreak`` is an ``int`` outside 0-1 that fits
        in a C ``long``. One too large to fit raises ``OverflowError``.

    Example::

        result = read_map("2fofc.ccp4")
        symops = parse_symops(result.symops) if result.symops else None
    """
    grid, symops = _grid.read_map(_os.fspath(path), tiebreak)
    return MapFile(grid, symops)


def write_map(path: "str | _os.PathLike[str]", grid: "oegrid.OESkewGrid", symops: str = "") -> None:
    """Write a grid as CCP4 or MRC, restoring the ORIGIN and symmetry records.

    The file is written and verified under a temporary name and renamed onto
    ``path`` only once it reads back as the grid it came from, so a grid that
    cannot be written faithfully raises with ``path`` untouched rather than
    leaving a wrong map on disk or destroying a good one.

    A relative ``path`` is resolved against the working directory once, on
    entry, and that resolved path is what the temporary is placed beside and
    what the rename targets; a thread moving the working directory during the
    write changes nothing after that point.

    An absent space group is defaulted to P1 on the way out, so a successful
    write of a grid carrying none lands at ``ISPG`` 1 rather than 0. Measured
    on ``tests/data/grid/390_emd_30342_A_z4.mrc``, whose ``ISPG`` is 0: the
    file this writes for it carries 1. The default is what keeps the payload
    intact -- an unset space group makes ``OEWriteGrid`` double the cell and
    regrid, and it does so silently, returning success over a self-consistent
    header describing a different grid. Defaulting happens on a copy, so
    ``grid`` itself is untouched; it is that copy the re-read map is compared
    against, not ``grid``.

    A successful write replaces the destination's inode rather than rewriting
    it in place, so three properties of an existing destination do not survive.
    Its mode resets to whatever an ordinary create gives, which under POSIX is
    0666 narrowed by the process umask, widening a permission the caller had
    narrowed. Hard links to it keep the old contents under their own names. A
    destination that was a symlink becomes a regular file, with its former
    target left untouched.

    The verification covers the bytes this function wrote, not the bytes that
    arrive at ``path``. It writes and checks a temporary beside the destination
    and then renames that onto ``path``, and every step addresses the temporary
    by path. So a process able to write the destination's directory can replace
    the temporary between the last check and the rename, and this function will
    publish its bytes and return successfully. Such a process can already
    create, replace and remove ``path`` itself; what this adds is that a
    successful return stops implying the published bytes are the ones that were
    verified. A destination directory only the caller can write closes the
    replacement, while the process umask denies others write on the temporary
    itself: under POSIX it is created at 0666 narrowed by the umask, so a umask
    that leaves it group- or world-writable lets a process able to enter the
    directory write its bytes without being able to replace it.

    Node 0 is written twice, into the MRC2000 ORIGIN record exactly and into
    NxSTART as an integer node count. A map this function wrote reproduces node
    0 to float32 under ``OriginSource.ORIGIN_RECORD`` and only to half a node
    interval per axis under ``OriginSource.NXSTART``, and the write is refused
    unless the two records agree on every axis to within that bound.

    That bound is per axis, and there is no second one over the three together:
    each axis is compared against its own node interval. So the straight-line
    distance between the two placements can reach the root-sum-square of the
    three half-intervals -- ``sqrt(3)`` times half a node interval on a grid
    sampled equally on all three axes -- and a caller budgeting one distance
    rather than three per-axis bounds needs that larger figure.

    The padded grid vallis-bio's ``wrap_and_pad_grid`` allocates when padding
    is needed is refused: its declared cell forces the written node count one
    higher per axis than the grid carries. That is a property of the newly
    allocated grid, not of every value that function returns: when no padding
    is needed it hands back the grid it was given.

    :param path: Destination. The format follows the extension; the admitted
        class is every spelling whose first three characters are ``ccp``,
        ``map`` or ``mrc``, compared case-insensitively. ``.ccp4``, ``.mrc``
        and ``.map`` are the spellings this writer is tested on, not the
        accepted set. A compressed destination such as ``.ccp4.gz`` is refused,
        as is a filename that is nothing but an extension. A ``str`` or any
        :class:`os.PathLike`.
    :param grid: Grid to write, an ``OESkewGrid``.
    :param symops: Symmetry text in the form :func:`read_map` returns, one
        triplet per line. Empty writes no symmetry block. The semicolon
        separator is normalized to a newline, so the operator set survives
        a round trip but that spelling does not.
    :raises TypeError: If ``path`` is neither a ``str`` nor an :class:`os.PathLike`.
        A ``bytes`` path is also rejected, by the ``std::string`` typemap rather than
        by ``os.fspath``.
    :raises CellError: If the grid's sampling is not axis-aligned.
        vallis.chem.grid requires an orthorhombic cell; a skewed one is
        rejected on write.
    :raises GridError: If the extension is not one OpenEye maps to the CCP4
        format or names a compressed file, if the temporary this function
        writes beside ``path`` cannot be created, which an unwritable or absent
        destination directory produces, if eight attempts at a temporary name
        beside ``path`` all collide with an existing file, if the write fails,
        if the re-read map differs from the space-group-defaulted copy
        described above -- not from ``grid`` itself -- in dimensions, cell,
        per-axis spacing, node 0 or any voxel, if either the grid or the
        re-read map has an axis with fewer than two nodes, so its spacing is
        undefined, if on any axis the ORIGIN and NxSTART records place node 0
        more than half that axis's node interval apart, or if the verified
        temporary file cannot be renamed onto ``path``. Also if ``path``
        contains an embedded NUL, which ``os.fspath`` passes through
        unchanged: the extension gate reads the whole string while the calls
        that write and publish the file stop at the NUL, so the name checked
        and the name written are not the same name. That list is not closed:
        this function raises ``GridError`` from further internal checks, among
        them the header re-reads and the NSYMBT and symop-block byte
        comparisons. Catch the class rather than switching on the list.
    :raises SymOpError: If ``symops`` is non-empty and does not parse, or if
        any of its records is longer than the format's 80-character field.
    """
    _grid.write_map(_os.fspath(path), grid, symops)
