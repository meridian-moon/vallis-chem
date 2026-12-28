"""vallis.chem.io - modular readers and writers for the OpenEye Toolkits.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_io`` extension loads.
"""

import warnings

from vallis.chem import __version__, __version_info__
from vallis.chem._io import (
    _STATIC_LINK,
    CONF_TEST_ABS_CANONICAL,
    CONF_TEST_ABSOLUTE,
    CONF_TEST_DEFAULT,
    CONF_TEST_ISOMERIC,
    CONF_TEST_OMEGA,
    ArrowStream,
    AttachedAnnotations_CLEAR,
    AttachedAnnotations_REWRITE,
    AttachedAnnotations_THROW,
    Compression,
    Error,
    FileError,
    FormatError,
    FormatInfo,
    FormatRegistry,  # noqa: F401
    MaestroDesignUnitReader,
    MaestroReader,
    MaestroWriter,
    Reader,
    ReaderConfig,
    WriterConfig,
    _decode_oeb,
    _encode_oeb,
    _handoff_kind,
    _mol_from_bytes,
    _mol_from_bytes_oeb,
    _mol_from_bytes_token,
    _mol_from_bytes_token_oeb,
    _mol_from_string,
    _mol_from_string_oeb,
    _mol_from_string_token,
    _mol_from_string_token_oeb,
    _mol_to_bytes,
    _mol_to_bytes_oeb,
    _mol_to_bytes_token,
    _mol_to_bytes_token_oeb,
    _mol_to_string,
    _mol_to_string_oeb,
    _mol_to_string_token,
    _mol_to_string_token_oeb,
    _open_reader,  # noqa: F401
    _open_writer,  # noqa: F401
    _ReaderHandle,  # noqa: F401
    _reject_table_path,
    _resolve_format,
    _WriterHandle,  # noqa: F401
    filter,
    read_table,
    remove_chains,
    rename_chains,
    transform,
    write_table,
)
from vallis.chem._io import MaestroReaderConfig as _MaestroReaderConfig
from vallis.chem._io import formats as _cpp_formats
from vallis.chem._io import read as _cpp_read
from vallis.chem._io import write as _cpp_write


def _load_plugins():
    """Discover and load io format handler plugins via entry points.

    Scans for packages that declare a ``vallis.chem.io.plugins`` entry-point
    group.
    Each entry point should point to a module whose import triggers
    VALLIS_IO_REGISTER_FORMAT registration at the C++ level.

    A broken or missing plugin emits a warning but does not prevent io
    from loading.
    """
    from importlib.metadata import entry_points

    for ep in entry_points(group="vallis.chem.io.plugins"):
        try:
            ep.load()
        except Exception as exc:  # noqa: BLE001 - a broken plugin must not break the import
            warnings.warn(
                f"io: failed to load plugin '{ep.name}': {exc}",
                RuntimeWarning,
                stacklevel=2,
            )


# ============================================================================
# Python-level plugin registry
# ============================================================================
# Plugins that are installed as separate packages each get
# their own copy of the io C++ FormatRegistry when statically linked.
# The Python-level registry bridges this gap: plugins register their
# reader/writer factories here, and the top-level read()/write()/formats()
# functions check this registry alongside the C++ one.

class _PluginHandler:
    """Descriptor for a Python-registered format handler.

    :param name: Human-readable format name (e.g. "Maestro").
    :param extensions: List of file extensions (e.g. [".mae", ".mae.gz"]).
    :param description: Short description of the format.
    :param reader_factory: Callable(path) -> iterable of oechem molecules
        (any type; not required to be OEGraphMol), or None.
    :param writer_factory: Callable(path) -> context manager with append(mol), or None.
    """

    def __init__(self, name, extensions, description="",
                 reader_factory=None, writer_factory=None):
        self.name = name
        self.extensions = list(extensions)
        self.description = description
        self.reader_factory = reader_factory
        self.writer_factory = writer_factory

    def matches(self, path):
        """Return True if the path ends with one of this handler's extensions.

        Longest extensions are checked first so that compound extensions
        like ``.mae.gz`` match before ``.gz``.
        """
        lower = path.lower()
        for ext in sorted(self.extensions, key=len, reverse=True):
            if lower.endswith(ext):
                return True
        return False

    def to_format_info(self):
        """Return a FormatInfo-compatible object for this handler."""
        return _PyFormatInfo(
            name=self.name,
            extensions=self.extensions,
            description=self.description,
            supports_read=self.reader_factory is not None,
            supports_write=self.writer_factory is not None,
            supports_threaded_read=False,
            supports_threaded_write=False,
        )


class _PyFormatInfo:
    """Pure-Python FormatInfo compatible with the SWIG FormatInfo struct."""

    def __init__(self, name, extensions, description,
                 supports_read, supports_write,
                 supports_threaded_read, supports_threaded_write):
        self.name = name
        self.extensions = extensions
        self.description = description
        self.supports_read = supports_read
        self.supports_write = supports_write
        self.supports_threaded_read = supports_threaded_read
        self.supports_threaded_write = supports_threaded_write

    def __repr__(self):
        return (f"FormatInfo(name={self.name!r}, "
                f"extensions={self.extensions!r})")


class _PluginRegistry:
    """Python-level format handler registry for cross-package plugins."""

    def __init__(self):
        self._handlers = []

    def register(self, handler):
        """Register a _PluginHandler."""
        self._handlers.append(handler)

    def lookup(self, path):
        """Find a handler matching the given path, or None."""
        for h in self._handlers:
            if h.matches(path):
                return h
        return None

    def formats(self):
        """Return FormatInfo objects for all registered Python handlers."""
        return [h.to_format_info() for h in self._handlers]


_plugin_registry = _PluginRegistry()


def register_handler(name, extensions, description="",
                     reader_factory=None, writer_factory=None):
    """Register a Python-level format handler with io.

    This is used by separately installed plugin packages to register their
    format handlers so that ``io.read()`` and ``io.write()`` can
    dispatch to them.

    :param name: Human-readable format name (e.g. "Maestro").
    :param extensions: List of file extensions (e.g. [".mae", ".mae.gz"]).
    :param description: Short description of the format.
    :param reader_factory: Callable(path) -> iterable of oechem molecules
        (any type; the iterable is returned to the caller as-is and is not
        required to expose as_type/read_into), or None.
    :param writer_factory: Callable(path) -> context manager with append(mol), or None.
    """
    _plugin_registry.register(_PluginHandler(
        name=name,
        extensions=extensions,
        description=description,
        reader_factory=reader_factory,
        writer_factory=writer_factory,
    ))


def read(path, config=None):
    """Open a molecule reader for ``path``.

    Checks Python-registered plugin handlers first, then falls back to the
    C++ FormatRegistry. Table formats (``.parquet``, ``.arrow``, ``.feather``)
    are refused before either, even when a plugin registers their extension.

    .. note::
        The default ``OEMol`` iteration, :meth:`Reader.as_type`, and
        :meth:`Reader.read_into` apply to the built-in
        :class:`Reader`. When a registered plugin handler matches ``path``,
        this returns the plugin's ``reader_factory`` result instead, which is
        governed by that plugin's own contract and may not expose ``as_type``/
        ``read_into`` or default to ``OEMol``.

    :param path: Path to a molecular file.
    :param config: Optional :class:`ReaderConfig` for OEChem-native formats.
        Plugin handlers are opened by path alone and do not receive it. Its
        ``conf_test`` applies when reading ``OEMol`` (the default);
        ``OEGraphMol`` reads, e.g. ``as_type(oechem.OEGraphMol)``, ignore it.
    :returns: A :class:`Reader` (built-in formats) or a plugin-specific iterable.
    :raises FormatError: For a table path; use :func:`read_table`.
    """
    path = str(path)
    _reject_table_path(path)
    handler = _plugin_registry.lookup(path)
    if handler and handler.reader_factory:
        return handler.reader_factory(path)
    return _cpp_read(path, config)


def write(path, config=None):
    """Open a molecule writer for ``path``.

    Checks Python-registered plugin handlers first, then falls back to the
    C++ FormatRegistry. Table formats (``.parquet``, ``.arrow``, ``.feather``)
    are refused before either, even when a plugin registers their extension.

    :param path: Path to write to.
    :param config: Optional :class:`WriterConfig` for OEChem-native formats.
        Plugin handlers are opened by path alone and do not receive it.
    :returns: A context manager with an ``append(mol, *grids)`` method, or the
        writer of the plugin that handles ``path``.
    :raises FormatError: For a table path; use :func:`write_table`.
    """
    path = str(path)
    _reject_table_path(path)
    handler = _plugin_registry.lookup(path)
    if handler and handler.writer_factory:
        return handler.writer_factory(path)
    return _cpp_write(path, config)


def formats():
    """List all registered molecular file formats.

    Includes both C++ and Python-registered format handlers.

    :returns: List of FormatInfo objects.
    """
    cpp_fmts = _cpp_formats()
    py_fmts = _plugin_registry.formats()
    return cpp_fmts + py_fmts


# ============================================================================
# In-memory molecule serialization
# ============================================================================


def _as_format_code(format):
    """Resolve a format (str token or OEFormat_* int) to an OEFormat int.

    :param format: A format token (``"oeb"``, ``".sdf"``) or an ``OEFormat_*``
        integer.
    :returns: The integer OEFormat code.
    :raises FormatError: If a string token is not a recognized OEChem format.
    """
    if isinstance(format, str):
        return _resolve_format(format)
    return int(format)


def _is_mmcif_token(format):
    """Whether ``format`` selects io's mmCIF adapter.

    Matches the C++ ``is_mmcif_token``: ``"cif"`` or ``"mmcif"`` in any case,
    with an optional leading dot. ``OEFormat_*`` integers never match, so
    ``OEFormat_MMCIF`` keeps reaching OEChem's own mmCIF support.

    :param format: A format token or an ``OEFormat_*`` integer.
    :returns: ``True`` for an mmCIF token.
    """
    if not isinstance(format, str):
        return False
    token = format.removeprefix(".")
    return token.lower() in ("cif", "mmcif")


def _new_mol(mol_type):
    """Validate ``mol_type`` and return a fresh instance.

    :param mol_type: An ``oechem`` molecule class.
    :returns: A new ``mol_type`` instance.
    :raises TypeError: If ``mol_type`` is not an ``OEMolBase`` subclass.
    """
    from openeye import oechem

    if not (isinstance(mol_type, type) and issubclass(mol_type, oechem.OEMolBase)):
        raise TypeError(
            f"mol_type must be an oechem OEMolBase subclass, got {mol_type!r}")
    return mol_type()


def _decode_payload(mol, payload):
    """Decode a parsing hand-off's result into ``mol``.

    :param mol: The caller's molecule.
    :param payload: OEB bytes from a ``_mol_from_*_oeb`` function, or ``None``
        when io's OEChem could not parse the input.
    :returns: ``False`` when ``payload`` is ``None``, ``True`` otherwise.
    """
    if payload is None:
        return False
    _decode_oeb(mol, payload)
    return True


def _parse_bytes(mol, data, format, fl, gzip):
    """Parse the first record of ``data`` into ``mol``.

    On a static OpenEye link, io's own OEChem parses the record and hands it
    to ``mol`` as OEB bytes, so ``mol`` only ever holds data keyed by Python's
    OEChem.

    :param mol: The molecule to fill.
    :param data: The bytes to parse.
    :param format: Format token or ``OEFormat_*`` int.
    :param fl: Input flavor; ``0`` uses the per-format default.
    :param gzip: Whether ``data`` is gzip-compressed.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    :raises FormatError: If the format is unknown or not readable.
    """
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _decode_payload(
                mol, _mol_from_bytes_token_oeb(_handoff_kind(mol), data, format, fl, gzip))
        return _mol_from_bytes_token(mol, data, format, fl, gzip)
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _decode_payload(mol, _mol_from_bytes_oeb(_handoff_kind(mol), data, fmt, fl, gzip))
    return _mol_from_bytes(mol, data, fmt, fl, gzip)


def _parse_string(mol, data, format, fl):
    """Parse the first record of the text ``data`` into ``mol``.

    The static-link hand-off works as in :func:`_parse_bytes`.

    :param mol: The molecule to fill.
    :param data: The text to parse.
    :param format: Format token or ``OEFormat_*`` int.
    :param fl: Input flavor; ``0`` uses the per-format default.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    :raises FormatError: If the format is unknown or not readable.
    """
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _decode_payload(
                mol, _mol_from_string_token_oeb(_handoff_kind(mol), data, format, fl))
        return _mol_from_string_token(mol, data, format, fl)
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _decode_payload(mol, _mol_from_string_oeb(_handoff_kind(mol), data, fmt, fl))
    return _mol_from_string(mol, data, fmt, fl)


def to_bytes(mol, format="oeb", flavor=None, gzip=False):
    """Serialize a single molecule to binary ``bytes`` (default OEB).

    :param mol: The molecule to serialize (single- or multi-conformer).
    :param format: Format token or ``OEFormat_*`` int; defaults to ``"oeb"``.
        The tokens ``"cif"`` and ``"mmcif"`` use io's mmCIF converter.
    :param flavor: Output flavor; ``None`` uses the per-format default.
    :param gzip: Whether to gzip-compress the output.
    :returns: The serialized bytes.
    :raises FormatError: If the format is not writeable.
    """
    fl = 0 if flavor is None else int(flavor)
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _mol_to_bytes_token_oeb(
                _encode_oeb(mol), _handoff_kind(mol), format, fl, bool(gzip))
        return _mol_to_bytes_token(mol, format, fl, bool(gzip))
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _mol_to_bytes_oeb(_encode_oeb(mol), _handoff_kind(mol), fmt, fl, bool(gzip))
    return _mol_to_bytes(mol, fmt, fl, bool(gzip))


def from_bytes(data, format="oeb", flavor=None, gzip=False, mol_type=None):
    """Deserialize a single molecule from binary ``bytes`` (default OEB).

    :param data: The bytes to parse (first record only).
    :param format: Format token or ``OEFormat_*`` int; defaults to ``"oeb"``.
        The tokens ``"cif"`` and ``"mmcif"`` use io's mmCIF converter.
    :param flavor: Input flavor; ``None`` uses the per-format default.
    :param gzip: Whether the input is gzip-compressed.
    :param mol_type: Molecule class to return; defaults to ``oechem.OEMol``.
    :returns: A new molecule of ``mol_type``.
    :raises FormatError: If parsing fails or the format is not readable.
    :raises TypeError: If ``mol_type`` is not an ``OEMolBase`` subclass.
    """
    from openeye import oechem

    mol = _new_mol(oechem.OEMol if mol_type is None else mol_type)
    fl = 0 if flavor is None else int(flavor)
    if not _parse_bytes(mol, data, format, fl, bool(gzip)):
        raise FormatError("io: failed to parse molecule from bytes")
    return mol


def from_bytes_into(mol, data, format="oeb", flavor=None, gzip=False):
    """Deserialize into a caller-provided molecule (zero-allocation).

    :param mol: The molecule to populate.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    """
    fl = 0 if flavor is None else int(flavor)
    return _parse_bytes(mol, data, format, fl, bool(gzip))


def to_string(mol, format, flavor=None):
    """Serialize a single molecule to a text ``str`` (uncompressed).

    :param mol: The molecule to serialize.
    :param format: Format token or ``OEFormat_*`` int (required). The tokens
        ``"cif"`` and ``"mmcif"`` use io's mmCIF converter.
    :param flavor: Output flavor; ``None`` uses the per-format default.
    :returns: The serialized text.
    :raises FormatError: If the format is not writeable.
    """
    fl = 0 if flavor is None else int(flavor)
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _mol_to_string_token_oeb(_encode_oeb(mol), _handoff_kind(mol), format, fl)
        return _mol_to_string_token(mol, format, fl)
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _mol_to_string_oeb(_encode_oeb(mol), _handoff_kind(mol), fmt, fl)
    return _mol_to_string(mol, fmt, fl)


def from_string(data, format, flavor=None, mol_type=None):
    """Deserialize a single molecule from a text ``str``.

    :param data: The text to parse (first record only).
    :param format: Format token or ``OEFormat_*`` int (required). The tokens
        ``"cif"`` and ``"mmcif"`` use io's mmCIF converter.
    :param flavor: Input flavor; ``None`` uses the per-format default.
    :param mol_type: Molecule class to return; defaults to ``oechem.OEMol``.
    :returns: A new molecule of ``mol_type``.
    :raises FormatError: If parsing fails or the format is not readable.
    """
    from openeye import oechem

    mol = _new_mol(oechem.OEMol if mol_type is None else mol_type)
    fl = 0 if flavor is None else int(flavor)
    if not _parse_string(mol, data, format, fl):
        raise FormatError("io: failed to parse molecule from string")
    return mol


def from_string_into(mol, data, format, flavor=None):
    """Deserialize text into a caller-provided molecule.

    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    """
    fl = 0 if flavor is None else int(flavor)
    return _parse_string(mol, data, format, fl)


# ============================================================================
# Maestro one-call functions
# ============================================================================
# SWIG cannot return the move-only C++ readers by value, so these are built on
# the reader and writer classes, as the C++ functions are.


def read_maestro(source, mol=None, config=None):
    """Open a Maestro reader, or read the first molecule of a Maestro file.

    :param source: Path (``str`` or ``os.PathLike``) to a ``.mae``,
        ``.mae.gz`` or ``.maegz`` file, or an open ``oechem.oeifstream``.
    :param mol: ``None`` to return a reader; otherwise the molecule to fill
        with the first CT block, which is read as one molecule whatever the
        conformer test.
    :param config: Optional :class:`vallis.chem.io.maestro.ReaderConfig`. A
        one-molecule read ignores its thread count.
    :returns: A :class:`MaestroReader` when ``mol`` is ``None``; otherwise
        ``True`` if a molecule was read, ``False`` if the file holds no CT block.
    :raises FileError: If the file or stream cannot be opened.
    :raises FormatError: If the CT block is malformed or cannot be converted.

    Example::

        mol = oechem.OEGraphMol()
        if io.read_maestro("ligand.mae", mol):
            print(mol.GetTitle())
    """
    if mol is None:
        return MaestroReader(source, config)
    # One block needs no worker threads, so read it on the calling thread.
    single = _MaestroReaderConfig() if config is None else _MaestroReaderConfig(config)
    single.set_num_threads(1)
    return MaestroReader(source, single)._read_one(mol)


def read_maestro_design_unit(source, du=None, config=None):
    """Open a Maestro design unit reader, or read the first design unit of a file.

    :param source: Path (``str`` or ``os.PathLike``) to a ``.mae``,
        ``.mae.gz`` or ``.maegz`` file, or an open ``oechem.oeifstream``.
    :param du: ``None`` to return a reader; otherwise the
        ``oechem.OEDesignUnit`` to fill with the first CT block.
    :param config: Optional :class:`vallis.chem.io.maestro.ReaderConfig`.
    :returns: A :class:`MaestroDesignUnitReader` when ``du`` is ``None``;
        otherwise ``True`` if a design unit was read, ``False`` if the file
        holds no CT block.
    :raises FileError: If the file or stream cannot be opened.
    :raises FormatError: If the CT block is malformed or cannot be converted.
    """
    reader = MaestroDesignUnitReader(source, config)
    if du is None:
        return reader
    return reader.read(du)


def write_maestro(destination, mol, config=None):
    """Write one molecule to a new Maestro file or an output stream.

    :param destination: Path (``str`` or ``os.PathLike``); a ``.mae.gz`` or
        ``.maegz`` name writes gzip. Or an open ``oechem.oeofstream``.
    :param mol: The molecule to write, one CT block per conformer.
    :param config: Optional :class:`vallis.chem.io.maestro.WriterConfig`.
    :returns: ``True`` on success, ``False`` if writing or closing failed.
    :raises FileError: If the file or stream cannot be opened.
    :raises Error: If the config appends to a gzip name.
    """
    writer = MaestroWriter(destination, config)
    ok = writer.write(mol)
    try:
        writer.close()
    except Error:
        return False
    return ok


_load_plugins()

__all__ = [
    "CONF_TEST_ABSOLUTE",
    "CONF_TEST_ABS_CANONICAL",
    "CONF_TEST_DEFAULT",
    "CONF_TEST_ISOMERIC",
    "CONF_TEST_OMEGA",
    "ArrowStream",
    "AttachedAnnotations_CLEAR",
    "AttachedAnnotations_REWRITE",
    "AttachedAnnotations_THROW",
    "Compression",
    "Error",
    "FileError",
    "FormatError",
    "FormatInfo",
    "MaestroDesignUnitReader",
    "MaestroReader",
    "MaestroWriter",
    "Reader",
    "ReaderConfig",
    "WriterConfig",
    "__version__",
    "__version_info__",
    "filter",
    "formats",
    "from_bytes",
    "from_bytes_into",
    "from_string",
    "from_string_into",
    "read",
    "read_maestro",
    "read_maestro_design_unit",
    "read_table",
    "register_handler",
    "remove_chains",
    "rename_chains",
    "to_bytes",
    "to_string",
    "transform",
    "write",
    "write_maestro",
    "write_table",
]
