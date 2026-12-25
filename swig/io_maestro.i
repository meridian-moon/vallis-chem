// swig/io_maestro.i
// Maestro readers and writer for the vallis.chem.io Python bindings.
//
// %include'd by io.i, so the declarations build into the io extension and take
// io's undercase rename, its exception mapping (io::FileError, FormatError and
// Error become the Python classes of the same names) and its OpenEye typemaps.

%{
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro/tag_converter.h"
#include "vallis/chem/io/maestro_design_unit_reader.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/maestro_writer.h"
#include <oebio.h>
%}

// ============================================================================
// Config types
// ============================================================================
// SWIG's Python namespace is flat, so the maestro:: classes take a prefix that
// keeps them apart from oechem::ReaderConfig and WriterConfig (io.ReaderConfig,
// io.WriterConfig). vallis.chem.io.maestro binds them under their short names.
%rename(MaestroReaderConfig) vallis::chem::io::maestro::ReaderConfig;
%rename(MaestroWriterConfig) vallis::chem::io::maestro::WriterConfig;
%rename(MaestroTagConverter) vallis::chem::io::maestro::TagConverter;

// The bitmask operators have no Python name to bind to; Python's own int
// operators combine the constants.
%ignore vallis::chem::io::maestro::operator|;
%ignore vallis::chem::io::maestro::operator&;
%ignore vallis::chem::io::maestro::operator^;
%ignore vallis::chem::io::maestro::operator~;
%ignore vallis::chem::io::maestro::detail::default_num_threads;

// read_maestro and the other one-call functions copy a config to read on the
// calling thread.
%copyctor vallis::chem::io::maestro::ReaderConfig;

%include "vallis/chem/io/maestro/config.h"
%include "vallis/chem/io/maestro/tag_converter.h"

// ============================================================================
// Readers and writer
// ============================================================================
// SWIG cannot return the move-only readers by value, so the one-call functions
// are Python functions in vallis/chem/io/__init__.py built on these classes.
%ignore vallis::chem::io::read_maestro;
%ignore vallis::chem::io::write_maestro;
%ignore vallis::chem::io::read_maestro_design_unit;

%ignore vallis::chem::io::MaestroReader::MaestroReader(MaestroReader&&);
%ignore vallis::chem::io::MaestroReader::operator=;
%ignore vallis::chem::io::MaestroWriter::MaestroWriter(MaestroWriter&&);
%ignore vallis::chem::io::MaestroWriter::operator=;
%ignore vallis::chem::io::MaestroDesignUnitReader::MaestroDesignUnitReader(MaestroDesignUnitReader&&);
%ignore vallis::chem::io::MaestroDesignUnitReader::operator=;

// TryRead's ReadResult has no Python binding; read() raises FormatError instead.
%ignore vallis::chem::io::MaestroReader::TryRead;

// A Python OEMol hands over its OEMCMolBase, not an OEChem::OEMol, so the
// OEMol& overload cannot take it. _read_grouped (below) reads into one through
// a C++ OEMol, and Python's read() chooses between the two.
%ignore vallis::chem::io::MaestroReader::Read(OEChem::OEMol&);
%rename(_read_one) vallis::chem::io::MaestroReader::Read(OEChem::OEMolBase&);

// The readers and the writer keep the path or stream they were given: the C++
// classes need a stream to outlive them, and a threaded reader reads it from a
// background thread.
%define VALLIS_MAESTRO_SOURCE_ARGUMENTS(CLASS)
%pythonprepend vallis::chem::io::CLASS::CLASS %{
    import os

    if args and isinstance(args[0], os.PathLike):
        args = (os.fsdecode(args[0]), *args[1:])
    if len(args) == 2 and args[1] is None:
        args = args[:1]
%}
%pythonappend vallis::chem::io::CLASS::CLASS %{
    self._source = args[0]
%}
%enddef
VALLIS_MAESTRO_SOURCE_ARGUMENTS(MaestroReader)
VALLIS_MAESTRO_SOURCE_ARGUMENTS(MaestroWriter)
VALLIS_MAESTRO_SOURCE_ARGUMENTS(MaestroDesignUnitReader)

%rename(_read_grouped) vallis::chem::io::MaestroReader::ReadGrouped;

%include "vallis/chem/io/maestro_reader.h"
%include "vallis/chem/io/maestro_writer.h"
%include "vallis/chem/io/maestro_design_unit_reader.h"

%extend vallis::chem::io::MaestroReader {
    // Reads the next molecule, grouping conformers under the config's
    // conformer test, into the OEMCMolBase a Python OEMol hands over.
    bool ReadGrouped(OEChem::OEMCMolBase& mol) {
        OEChem::OEMol grouped;
        if (!$self->Read(grouped)) {
            mol.Clear();
            return false;
        }
        OEChem::OECopyMol(mol, grouped);
        return true;
    }

%pythoncode %{
    # SWIG gives overloaded constructors no keyword arguments, so this
    # wrapper adds the config= keyword oemaestro accepted. The generated
    # constructor still converts the arguments and keeps the source alive.
    _swig_init = __init__

    def __init__(self, source, config=None):
        self._swig_init(source, config)

    __init__.__doc__ = _swig_init.__doc__

    def read(self, mol):
        """Read the next molecule into ``mol``.

        An ``oechem.OEMol`` receives the next group of conformers under the
        config's conformer test (one CT block each with the default,
        ``io.CONF_TEST_DEFAULT``); any other molecule receives the next CT
        block.

        :param mol: The molecule to fill.
        :returns: ``True`` if a molecule was read, ``False`` at end of file.
        :raises FormatError: If a CT block is malformed or cannot be converted.
            When grouping, the group read before a malformed block is returned
            first and the next read raises.
        """
        from openeye import oechem

        if isinstance(mol, oechem.OEMCMolBase):
            return self._read_grouped(mol)
        return self._read_one(mol)

    def __iter__(self):
        return self

    def __next__(self):
        """Return the next molecule, raising ``StopIteration`` at end of file.

        Each step returns a new ``oechem.OEGraphMol``, or a new
        ``oechem.OEMol`` when the config's conformer test groups conformers.

        :returns: The next molecule.
        :raises StopIteration: At end of file.
        :raises FormatError: If a CT block is malformed or cannot be converted.
        """
        from openeye import oechem

        if self.get_config().get_conf_test() != CONF_TEST_DEFAULT:
            mol = oechem.OEMol()
        else:
            mol = oechem.OEGraphMol()
        if not self.read(mol):
            raise StopIteration
        return mol

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def __repr__(self):
        config = self.get_config()
        return f"MaestroReader(tags={config.get_tags()}, perception={config.get_perception()})"
%}
}

%extend vallis::chem::io::MaestroDesignUnitReader {
%pythoncode %{
    # SWIG gives overloaded constructors no keyword arguments, so this
    # wrapper adds the config= keyword oemaestro accepted. The generated
    # constructor still converts the arguments and keeps the source alive.
    _swig_init = __init__

    def __init__(self, source, config=None):
        self._swig_init(source, config)

    __init__.__doc__ = _swig_init.__doc__

    def __iter__(self):
        return self

    def __next__(self):
        """Return the next design unit, raising ``StopIteration`` at end of file.

        :returns: A new ``oechem.OEDesignUnit``.
        :raises StopIteration: At end of file.
        :raises FormatError: If a CT block is malformed or cannot be converted.
        """
        from openeye import oechem

        du = oechem.OEDesignUnit()
        if not self.read(du):
            raise StopIteration
        return du
%}
}

%extend vallis::chem::io::MaestroWriter {
%pythoncode %{
    # SWIG gives overloaded constructors no keyword arguments, so this
    # wrapper adds the config= and mode= keywords oemaestro's Python writer
    # took. The C++ overloads take one or the other as the second argument, so a
    # positional second argument may be either. The generated constructor still
    # converts the arguments and keeps the destination alive.
    _swig_init = __init__

    def __init__(self, destination, config=None, mode=None):
        """Open a writer for a Maestro file or stream.

        A ``.mae.gz`` or ``.maegz`` name (any letter case) writes gzip.

        :param destination: Output path (``str`` or ``os.PathLike``), or an open
            ``oechem.oeofstream``, which must stay open until the writer is closed.
        :param config: A ``maestro.WriterConfig`` (write mode and default owner). As a
            positional argument, a ``maestro.WRITE_*`` mode is accepted too.
        :param mode: ``maestro.WRITE_CREATE`` (the default) or ``maestro.WRITE_APPEND``.
        :raises TypeError: If both ``config`` and ``mode`` are given.
        :raises Error: If the mode is ``WRITE_APPEND`` and the name is a gzip name.
        :raises FileError: If the file cannot be opened or the stream is not open.
        """
        if config is not None and mode is not None:
            raise TypeError("MaestroWriter takes config or mode, not both")
        self._swig_init(destination, mode if config is None else config)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False
%}
}
