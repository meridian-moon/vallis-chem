# Maestro port: oemaestro into vallis-chem's io module

## Goal

Move oemaestro (the Schrodinger Maestro `.mae`, `.mae.gz` and `.maegz` reader
and writer for OpenEye molecules) into vallis-chem's `vallis::chem::io` module
without the OpenEye ("OE") branding, so that oemaestro can be retired. Maestro
becomes a built-in io format: `io::read` and `io::write` handle Maestro files
in C++ and Python with no plugin, and the Maestro-specific readers and writers
stay available for callers that need Maestro options (tag formatting,
perception, design units).

Names stay simple: `io::MaestroReader`, not `io::OEMaestroReader`.

## Scope

In scope:

- Port oemaestro at commit `8410083` (version 0.9.1): its C++ library, the
  oeio handler (rewritten as a built-in io handler), its SWIG bindings and its
  tests. Only files tracked at `8410083` are imported.
- Python bindings for the public API in vallis-chem's existing io extension.
- Build changes: maeparser and Boost headers.
- Wheel CI, licence notices, README, CHANGELOG, BACKLOG, decision records, and
  an archive note in oemaestro's README.

Out of scope:

- Migrating oemaestro's users (macroprep, oepandas-mae, cadd-scripts,
  pydinger, oecluster's `tools/MolReader.cpp`).
- A compatibility shim for `import oemaestro` or the `OE*` names.
- The `oemaestro` console command (see Decisions).
- Windows, still deferred as in the repository layout spec.
- Changes to oemaestro other than the archive note, including its stale
  `.worktrees/swig-build-consistency` worktree and untracked files.
- Replacing maeparser with a native parser.

## Global Constraints

- The work builds on the `vallis::chem::io` API produced by Stage 2 of the
  fingerprint integration plan (`docs/hyperpowers/plans/2026-12-17-fingerprint-integration.md`,
  Tasks 6 to 9), and follows that spec's naming convention: C++ classes and
  methods PascalCase, free functions lower_snake_case, constants and
  enumerators CAPITAL_SNAKE_CASE; Python PEP 8 through the
  `%rename("%(undercase)s", ...)` rule Stage 2 adds to `io.i`. Every io name
  in this spec is the post-Stage-2 name: `io::Source` and `io::Sink` (formerly
  `MolSource` and `MolSink`), `io::Reader` (formerly `MolRange`), and
  PascalCase methods such as `FormatHandler::Info`, `MakeReader`,
  `MakeWriter`, `Source::Next`, `TryNext`, `CanResynchronize`, `Position`,
  `Sink::Write` and `Close`. The free functions `read_ok`, `read_end` and
  `read_error` and the types `ReadResult`, `ReadStatus`, `FormatInfo`,
  `Error`, `FileError` and `FormatError` keep their names.
- C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, cmake-openeye v1.3.0,
  OpenEye linked as shared libraries from the `openeye-toolkits` wheel.
- All Maestro code compiles into `libvallis_chem` and binds into the existing
  io extension; no new library or extension.
- Python environment: the repository's project-local `.venv`; nothing is
  installed into a global environment.
- Tooling: ruff and mypy cover all new Python. clang-format and clang-tidy
  coverage stays as it is for io (the Maestro files sit under io and follow
  io's exclusion).
- Tests: GoogleTest for C++, pytest for Python.
- Commits follow the user's global git rules and pass the staged-diff leak
  scan.

## Branch and sequencing

The port runs in its own worktree, `.worktrees/maestro-port`, on branch
`maestro-port`, created from `fingerprint-integration` at the commit that
completes that plan's Stage 2 (Task 9, "Stage 2 verification"). That commit
also carries Stage 0 and Stage 1 of the fingerprint plan, including
`scripts/migration/api_inventory.py`, `scripts/migration/check_manifest.py`
and `scripts/check_exported_symbols.py`, which this port reuses. Stage 0 below
does not touch vallis-chem's source and can run before that commit exists.

`maestro-port` merges into `main` after fingerprint integration phase 1 has
merged, by merging `main` into `maestro-port` (resolving conflicts in the
files both branches edit: `CMakeLists.txt`, `swig/io.i`,
`python/vallis/chem/io/__init__.py`, `.github/workflows/build-wheels.yml`,
`LICENSES/`, `THIRD_PARTY_NOTICES.txt`, `README.md`, `CHANGELOG.md`,
`BACKLOG.md`) and then merging `maestro-port` into `main` locally.

The port has no version bump of its own. Its CHANGELOG entry goes under the
first unreleased version that contains it (0.2.0 if fingerprint phase 1 has
not been released when the port merges).

### oemaestro archive note

After `maestro-port` has merged into vallis-chem's `main`, one commit on
oemaestro's default branch (`master`) adds an archive notice as the first
section of oemaestro's `README.md`, above the existing content, which stays.
The notice states:

- oemaestro is archived and gets no further releases;
- its code now lives in vallis-chem's `vallis.chem.io` (C++
  `vallis::chem::io`), from the vallis-chem version whose CHANGELOG entry
  carries the port;
- the old-to-new name mapping is
  `docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv` in
  vallis-chem, with the three most common renames shown inline
  (`OEMaestroReader` to `vallis.chem.io.MaestroReader`, `OEReadMaestro` to
  `vallis.chem.io.read_maestro`, `OEMaestroReaderConfig` to
  `vallis.chem.io.maestro.ReaderConfig`);
- the `oemaestro` command has no replacement command, and `io.read` with
  `io.write` converts files.

The commit message is `docs: archive oemaestro in favor of vallis-chem's io
module`. It is committed locally and not pushed; pushing is offered to the
user. oemaestro's `CHANGELOG.md`, version and code are not changed.

## Naming

### Placement

- `vallis::chem::io`: the readers, the writer and the one-call functions
  (`MaestroReader`, `MaestroWriter`, `MaestroDesignUnitReader`,
  `read_maestro`, `write_maestro`, `read_maestro_design_unit`).
- `vallis::chem::io::maestro`: the types those take (`ReaderConfig`,
  `WriterConfig`, `Tag`, `Perception`, `WriteMode` and their enumerators,
  `TagConverter`). `maestro::ReaderConfig` sits beside `io::oechem::ReaderConfig`,
  the other per-format config type `io::read` accepts.
- `vallis::chem::io::maestro::detail`: everything else (the parser layer,
  stream adapters, gzip streams, the bounded queue, the residue classifier),
  declared in headers under `src/io/maestro/` that are not installed and not
  in the SDK.
- `vallis::chem::io::builtin`: the format handler, `MaestroHandler`, with
  `MaestroSource` and `MaestroSink`, as for mmCIF.

### Rename table

oemaestro's C++ methods are already PascalCase and keep their names; in Python
they become snake_case (`SetTags` becomes `set_tags`, `Read` becomes `read`).

| oemaestro | vallis-chem |
|---|---|
| `OEMaestroReader`, `OEMaestroWriter`, `OEMaestroDesignUnitReader` | `io::MaestroReader`, `io::MaestroWriter`, `io::MaestroDesignUnitReader` |
| `OEReadMaestro`, `OEWriteMaestro`, `OEReadMaestroDesignUnit` | `io::read_maestro`, `io::write_maestro`, `io::read_maestro_design_unit` |
| `OEMaestroReaderConfig`, `OEMaestroWriterConfig` | `maestro::ReaderConfig`, `maestro::WriterConfig` |
| `OEMaestroTag`, `OEMaestroPerception`, `OEMaestroWriteMode` | `maestro::Tag`, `maestro::Perception`, `maestro::WriteMode`; enumerators keep their names (`TAG_ALL`, `PERCEPTION_DEFAULT`, `WRITE_APPEND`) |
| `OEMaestroTagConverter` | `maestro::TagConverter` |
| `ReadStatus`, `ReadResult` (oemaestro's) | io's `ReadStatus`, `ReadResult` |
| `OEMaestroError`, `MaestroParseError`, `MaestroConvertError` | `io::Error`; `io::FileError` where a file or stream cannot be opened, `io::FormatError` for parse and conversion failures |
| `MaestroMol`, `MaestroAtom`, `MaestroBond` | `detail::Mol`, `detail::Atom`, `detail::Bond` |
| `MaestroReader`, `MaestroWriter` (CT-block level) | `detail::CtReader`, `detail::CtWriter` |
| `MolConverter` | `detail::Converter` |
| `OEStreamBuf`, `StreamAdapter`, `make_maeparser_stream`, `OEOutputStreamBuf`, `OutputStreamAdapter`, `make_maeparser_ostream` | `detail::InputStreamBuf`, `InputStreamAdapter`, `make_input_stream`, `OutputStreamBuf`, `OutputStreamAdapter`, `make_output_stream` |
| gzip streams, `BoundedQueue`, `default_num_threads` | `detail::`, same names |
| `GetSolventCodes`, `GetCofactorCodes`, `IsSolventResidue`, `IsCofactorResidue` | `detail::solvent_codes`, `cofactor_codes`, `is_solvent_residue`, `is_cofactor_residue` |
| `MaestroFormatHandler`, `MaestroMolSource`, `MaestroMolSink` (oeio plugin) | `builtin::MaestroHandler`, `MaestroSource`, `MaestroSink` |
| `OEMAESTRO_*` macros and CMake options | removed, or folded into the existing `VALLIS_CHEM_*` options |

The complete mapping is `2026-12-17-maestro-port-api-map.tsv`, beside this
spec: one row for every public type, function, enumerator, macro and CMake
option in oemaestro's headers and `CMakeLists.txt` at `8410083`, every name in
its Python `__all__`, and the console script and entry point (113 rows). Each
row has a destination and a disposition: `renamed` (58), `replaced` (16: io's
exceptions and status types, existing CMake options, config methods that
replace constructor arguments), `internal` (26: moved to `detail` and not
bound in Python), `reused` (2) or `removed` (11, each with its reason). The two
`reused` rows are oemaestro's Python `MaestroReader` and `MaestroWriter`: the
CT-level classes become internal, and the names now refer to the former
`OEMaestroReader` and `OEMaestroWriter`. Where this table and the map
disagree, the map is right.

### Files

```
include/vallis/chem/io/maestro_reader.h               MaestroReader, read_maestro
include/vallis/chem/io/maestro_writer.h               MaestroWriter, write_maestro
include/vallis/chem/io/maestro_design_unit_reader.h   MaestroDesignUnitReader, read_maestro_design_unit
include/vallis/chem/io/maestro_handler.h              builtin::MaestroHandler, MaestroSource, MaestroSink
include/vallis/chem/io/maestro/config.h               ReaderConfig, WriterConfig, Tag, Perception, WriteMode
include/vallis/chem/io/maestro/tag_converter.h        TagConverter
src/io/maestro/*.cpp, src/io/maestro/*.h              implementation and detail headers
src/io/maestro/data/pdb_solvent_codes.txt             source lists cited by the residue classifier
src/io/maestro/data/pdb_cofactor_codes.txt
swig/io_maestro.i                                     %include'd by swig/io.i
python/vallis/chem/io/maestro.py                      short Python names for the maestro types
tests/cpp/io/maestro/                                 C++ tests
tests/python/io/maestro/                              Python tests
tests/data/maestro/                                   oemaestro's test fixtures
```

The io umbrella header includes the four public Maestro headers and the two
`maestro/` headers. The residue code sets stay compiled into the source, as in
oemaestro; the two text files are the lists they were taken from.

## Behavior

### Readers and writers

The readers and writers behave as oemaestro 0.9.1's do, apart from the changes
below. The multi-threaded parse pipeline and its default thread count
(min(2, hardware threads), at least 1) are unchanged.

Conformer grouping moves into the config. `maestro::ReaderConfig` gains
`GetConfTest`/`SetConfTest`, taking io's existing `CONF_TEST_*` constants
(`CONF_TEST_DEFAULT`, `CONF_TEST_OMEGA`, `CONF_TEST_ABSOLUTE`,
`CONF_TEST_ISOMERIC`, `CONF_TEST_ABS_CANONICAL`) as `oechem::ReaderConfig`
does; the default is `CONF_TEST_DEFAULT`. `MaestroReader` builds the matching
OpenEye conformer test itself. `MaestroReader::SetConfTest(OEConfTestBase*)`,
which took ownership of the caller's object, is removed. A value other than
the five constants raises `std::invalid_argument` from `SetConfTest`.

Errors use io's exceptions. Where oemaestro threw `MaestroParseError` because
a file or stream could not be opened, the port throws `io::FileError`; where
it threw `MaestroParseError` for a malformed CT block or `MaestroConvertError`
for an invalid conversion (such as a bond to a missing atom), it throws
`io::FormatError`; `OEMaestroError` itself (for example, writing to a closed
writer or `WRITE_APPEND` with a gzip file name) becomes `io::Error`. In
Python these are the `FileError`, `FormatError` and `Error` classes io already
raises. `TryRead` returns io's `ReadResult`, whose fields match oemaestro's.

### The io handler

`builtin::MaestroHandler` registers as format "Maestro" with the extensions
`.mae.gz`, `.maegz` and `.mae`, read and write supported, and
`supports_threaded_read` and `supports_threaded_write` false (as oemaestro's
oeio handler declared). It overrides `FormatHandler::Info`, `MakeReader` and
`MakeWriter`; `MaestroSource` derives from `io::Source` and `MaestroSink` from
`io::Sink`. It registers with io's registration macro in
`src/io/maestro/maestro_handler.cpp`, which also defines
`void vallis::chem::io::force_link_maestro_handler()`, an empty function. The
io SWIG module declares it in its `%{ %}` block beside the force-link
functions of the other built-in handlers and calls it from the same static
initializer, so the linker keeps the handler's registration in
`libvallis_chem`.

`MaestroSource::CanResynchronize()` returns false and `Position()` returns no
value: maeparser leaves no stream position after a failed CT block, so a
record error ends the input. Following io's `Source` contract and the mmCIF
source's behavior, `Next()` at a CT block that fails to parse or convert
issues an OpenEye warning naming the block's record index (0-based, counting
CT blocks) and the parse message, returns
false, and returns false on every later call; `TryNext()` returns a
`RecordError` with that message and `resynchronized` false, and
`EndOfStream` on every later call. (oemaestro's oeio handler let
`MaestroParseError` escape from `next()`; the port does not.) `MaestroSink`'s
`Write` and `Close` call `MaestroWriter::Write` and `Close`.

When `Next()` or `TryNext()` is given a multi-conformer molecule
(`OEMCMolBase`, which is what io's readers pass when reading `OEMol`, the
default in Python), the source reads with `MaestroReader`'s conformer grouping
under the config's `conf_test`; given a single-conformer molecule such as
`OEGraphMol`, it reads one CT block per molecule. This matches io's documented
rule for OEChem formats: `conf_test` applies to `OEMol` reads and is ignored
for `OEGraphMol` reads.

The handler's `std::any` config accepts:

- `maestro::ReaderConfig` (reader) or `maestro::WriterConfig` (writer), used
  as given;
- `oechem::ReaderConfig`, from which the reader takes `num_threads` (0 keeps
  the Maestro default) and `conf_test`, and ignores the format and flavor
  fields; `oechem::WriterConfig`, which the writer ignores. These are the
  config types io's Python `read` and `write` pass;
- an empty value, meaning the defaults;
- anything else: an OpenEye warning naming the handler, then the defaults, as
  oemaestro's handler did.

Correction (2026-12-24): main removed `io::oechem::ReaderConfig::num_threads`,
so the handler takes only `conf_test` from an `oechem::ReaderConfig`, and
`io::read` on a Maestro file reads with `maestro::ReaderConfig`'s default
thread count. The `num_threads` mapping above no longer applies.

## Build and packaging

- maeparser v1.3.2 is fetched with FetchContent and built static and
  position-independent, with `MAEPARSER_USE_BOOST_IOSTREAMS`,
  `MAEPARSER_BUILD_SHARED_LIBS` and `MAEPARSER_BUILD_TESTS` off, and compiled
  with hidden symbol visibility. It links PRIVATE into `libvallis_chem`.
  `STATIC_MAEPARSER` is made a PUBLIC definition on the maeparser target, as
  in oemaestro, so its headers do not take the dllimport branch.
- Boost is found as headers only (`find_package(Boost REQUIRED)`) and its
  include directory is added PRIVATE to the maeparser target and to
  `vallis_chem`. No Boost library is linked.
- No public header includes maeparser or Boost (oemaestro's public classes
  already hide maeparser behind pimpl), so the SDK ships neither and vallis-bio
  never sees them.
- `scripts/check_exported_symbols.py`, which the fingerprint plan's Stage 1
  adds for Arrow, also fails on an exported symbol that demangles into the
  `schrodinger::` or `boost::` namespaces.
- `.github/workflows/build-wheels.yml` adds `boost-devel` to the Rocky Linux
  `dnf install` line and `brew install boost` to the macOS job. The existing
  Windows wheel job gains oemaestro's pinned Boost 1.86.0 header download
  (oemaestro `.github/workflows/build-wheels.yml` at `8410083`), so
  `find_package(Boost REQUIRED)` does not break it; Windows testing stays
  deferred.
- `LICENSES/` and `THIRD_PARTY_NOTICES.txt` gain maeparser (MIT) and Boost
  (BSL-1.0).
- oemaestro's static `liboemaestro.a`, its cmake-openeye v1.2.1 setup, its oeio
  FetchContent, its OpenEye runtime-loading code in `oemaestro/__init__.py` and
  its `scripts/build_python.py` are not carried; vallis-chem's existing build
  and `_openeye_runtime.py` cover them.
- io already has its own gunzip helpers. oemaestro's gzip streams move into
  `detail` unchanged, and a `BACKLOG.md` item records merging the two.

## Python layer

Python uses the SWIG classes directly, following
`decisions/2026-12-17-python-uses-the-swig-classes-without-oefp-s-wrapper-layer.md`.
oemaestro's 1,009-line `__init__.py` (runtime loading, wrapper classes, the
oeio registration shim) is not carried.

- `swig/io_maestro.i` holds the Maestro declarations and is `%include`d by
  `swig/io.i`, so it builds into the io extension, inherits io's undercase
  rename and exception handling, and ships in the SDK's `swig/` directory.
- It uses vallis-chem's `swig/openeye_typemaps.i`; oemaestro's own copy of the
  OpenEye typemaps is dropped. vallis-chem's typemaps already cover
  `OEMolBase`, `OEMol`, `OEGraphMol`, `OEDesignUnit`, `oeifstream` and
  `oeofstream`; the port adds `OEUnaryAtomPred` for the design unit reader's
  predicate setters.
- In the extension, SWIG names the three `maestro::` classes
  `MaestroReaderConfig`, `MaestroWriterConfig` and `MaestroTagConverter`, so
  they do not collide with `oechem::ReaderConfig` (`vallis.chem.io.ReaderConfig`)
  in SWIG's flat Python namespace. These prefixed names are not in
  `vallis.chem.io.__all__`.
- `python/vallis/chem/io/maestro.py` binds the short names: `ReaderConfig`,
  `WriterConfig`, `TagConverter`, `TAG_*`, `PERCEPTION_*` and `WRITE_*`, with
  its own `__all__`.
- `vallis.chem.io` exports `MaestroReader`, `MaestroWriter`,
  `MaestroDesignUnitReader`, `read_maestro`, `write_maestro` and
  `read_maestro_design_unit`.
- `%pythoncode` adds iteration to `MaestroReader` (each step yields a new
  `oechem.OEGraphMol`, or an `oechem.OEMol` when the config's conformer test
  groups conformers) and to `MaestroDesignUnitReader` (each step yields a new
  `oechem.OEDesignUnit`), and `__enter__`/`__exit__` to `MaestroReader` and
  `MaestroWriter`.
- `read_maestro`, `write_maestro` and `read_maestro_design_unit` are Python
  functions in `vallis/chem/io/__init__.py`, because SWIG cannot return the
  move-only C++ reader by value. They keep oemaestro's calling forms:
  `read_maestro(source, mol=None, config=None)` returns a `MaestroReader` when
  `mol` is `None` and otherwise reads one molecule into `mol` and returns a
  bool; `read_maestro_design_unit` does the same with a design unit;
  `write_maestro(destination, mol, config=None)` writes one molecule and
  returns a bool. For the two read functions `source` is a path string or an
  `oechem.oeifstream`; for `write_maestro`, `destination` is a path string or
  an `oechem.oeofstream`.
- Dropped Python behaviors, listed in the CHANGELOG: the `num_threads=`
  keyword on the reader constructors (use `ReaderConfig.set_num_threads`) and
  `set_conf_test(conf_test_object)` (use `ReaderConfig.set_conf_test` with an
  `io.CONF_TEST_*` constant).

Usage:

```python
from vallis.chem import io
from vallis.chem.io import maestro

cfg = maestro.ReaderConfig()
cfg.set_num_threads(4)
cfg.set_conf_test(io.CONF_TEST_ISOMERIC)
for mol in io.MaestroReader("poses.maegz", cfg):
    print(mol.GetTitle(), mol.NumConfs())

with io.MaestroWriter("out.mae") as writer:
    writer.write(mol)

# Conversion through the format registry
with io.write("out.sdf") as out:
    for mol in io.read("in.mae"):
        out.append(mol)
```

The README's io section gains a Maestro subsection with these examples,
including conversion with `io.read`/`io.write` in place of the dropped
command.

## Testing and acceptance

### Stage 0 baseline

Build oemaestro at `8410083` in a throwaway build directory and record a
per-test manifest: every GoogleTest name and pytest node ID (parameterized
cases included) with its outcome. At the time of writing there are 160 C++
tests in 15 files under `tests/cpp/` and 77 Python tests in 4 files under
`tests/python/`. From the manifest, write a disposition manifest that assigns
every test to `ported` (with its new ID) or `removed` (with a reason). Expected
removals: tests of the oeio plugin registration (`test_oeio_handler.cpp`,
`test_oeio_integration.py`), which the new handler tests replace; tests of the
Python wrapper classes' internals and of oemaestro's OpenEye runtime loading;
`test_package_imports.py`; Python tests of `MaestroMol`, `MolConverter` and the
CT-level reader and writer, whose C++ tests are ported instead. Tests of the
parser layer stay as C++ tests and include the `src/io/maestro/` headers, as
io's existing tests include `src/` headers. A test that fails or errors in the
baseline keeps that outcome as its expected outcome and gets a `BACKLOG.md`
line.

The baseline must come from a build of `8410083` itself, confirmed by
`git rev-parse HEAD` in the checkout that was built. If that build fails,
Stage 0 stops and the failure goes to the user; no other build's outcomes
stand in for it.

Stage 0 also writes `docs/migration/oemaestro-inventory.tsv`, an inventory of
oemaestro's public API made independently of the API map, with the fingerprint
plan's `scripts/migration/api_inventory.py`:
`api_inventory.py cpp --include-root include/oemaestro --namespace OEMaestro`
(over oemaestro's headers at `8410083`, with the OpenEye include directory on
`-I`) and `api_inventory.py python --source python/oemaestro/__init__.py
--package oemaestro` (the script's Python form gains a `--package` option,
default `oefp`, so its fourth column names the package it read).
Every inventory row must have a row in the API map; where it does not, the map
gains one in Stage 0, so the map's 109 rows are a floor, not a fixed count.

The vallis-chem baseline is the fingerprint integration's own Stage 2 result:
every vallis-chem test at the branch point.

### Acceptance

The port is done when, in the worktree, built from a clean build directory:

- every vallis-chem test at the branch point passes, or keeps its recorded
  outcome;
- every oemaestro test marked `ported` exists under its new ID with its
  expected outcome;
- these new tests pass:
  - `io::read`/`io::write` round trips for `.mae`, `.mae.gz` and `.maegz`
    through the format registry, in C++ and in Python (`io.read`, `io.write`);
  - `corrupt_second_ct.mae` read through the handler with `Next()` yields one
    molecule, then false with one warning naming record 1, then false again;
    with `TryNext()` it yields `Ok`, then `RecordError` with
    `resynchronized` false, then `EndOfStream`;
  - reading `conformers.mae` through `io::read` into `OEMol` with
    `CONF_TEST_ISOMERIC` groups conformers, and into `OEGraphMol` gives one
    molecule per CT block;
  - the handler honors `num_threads` and `conf_test` from an
    `oechem::ReaderConfig`, honors a `maestro::ReaderConfig`, and warns and
    uses the defaults for a config of another type;

    Correction (2026-12-24): main removed
    `io::oechem::ReaderConfig::num_threads`, so only `conf_test` is honored
    from an `oechem::ReaderConfig`; `io::read` on a Maestro file uses
    `maestro::ReaderConfig`'s default thread count.

  - `conformers.mae` read with `CONF_TEST_ISOMERIC` gives the same molecules
    and conformer counts as oemaestro's conformer grouping tests, in C++
    through `MaestroReader` and in Python through `io.MaestroReader` and
    `io.read`;
  - `maestro::ReaderConfig::SetConfTest` rejects a value outside the five
    constants;
  - a missing file raises `io::FileError` (Python `FileError`), and
    `invalid_bond_index.mae` raises `io::FormatError` (Python `FormatError`);
  - every `renamed`, `replaced` and `reused` destination in the API map exists
    in the built package or headers; every `removed` and `internal` source name
    is absent from `vallis.chem.io` and `vallis.chem.io.maestro`; each `reused`
    name refers to the class its `renamed` row names (a test reads the map);
  - every row of `docs/migration/oemaestro-inventory.tsv` has a row in the API
    map (a test reads both);
  - no legacy name survives in the shipped surface: the SDK headers under
    `get_include()`, the `.i` files under `get_swig_dir()`, the CMake package
    files under `get_cmake_dir()` and the Python sources of `vallis.chem.io`
    contain no `OEMaestro`, `oemaestro/` include path or `OEMAESTRO_`
    identifier, and no unqualified C++ source name from the map's `renamed`,
    `replaced`, `internal` and `removed` rows appears as an identifier in the
    SDK headers, except names that are also a destination in the map (such as
    `MaestroReader`, `MaestroWriter`, `ReadResult` and `ReadStatus`) (a test
    scans them);
  - `get_include()` contains `vallis/chem/io/maestro_reader.h` and no maeparser
    or Boost header, and `get_swig_dir()` contains `io_maestro.i`;
  - the symbol-export check finds no exported maeparser or Boost symbol;
- ruff and mypy pass on all Python, and clang-format and clang-tidy pass where
  they ran before.

After the merge into vallis-chem's `main`, the archive note is done when
`git -C <oemaestro> log -1 -- README.md` shows the commit described under
"oemaestro archive note" and the README's first section carries each fact that
section lists.

## Build order

One plan, in stages.

0. **Baseline.** `docs/migration/baseline-oemaestro.tsv`,
   `docs/migration/disposition-maestro.tsv` and
   `docs/migration/oemaestro-inventory.tsv`, in the format the fingerprint
   work's manifests use and checked by its `scripts/migration/check_manifest.py`;
   any API map rows the inventory adds. The oemaestro build and the inventory
   (run with the scripts from the fingerprint-integration checkout, read-only)
   can run before fingerprint Stage 2 lands; the files are kept in the scratch
   directory and committed in the worktree once it exists.
1. **Worktree.** Create `.worktrees/maestro-port` from `fingerprint-integration`
   at its Stage 2 commit; confirm the vallis-chem baseline passes there.
2. **Import.** One commit copies oemaestro's tracked files under `include/`,
   `src/`, `swig/`, `data/` and `tests/` (and `LICENSE` text for the notices)
   to their new paths unchanged, naming `oemaestro@8410083`. Nothing is built
   in this commit.
3. **C++.** Renames, io exceptions and status types, the conformer-test config
   field, `builtin::MaestroHandler`, CMake (maeparser, Boost, symbol check).
   C++ tests pass.
4. **Python.** `swig/io_maestro.i`, the `OEUnaryAtomPred` typemap,
   `vallis/chem/io/maestro.py`, the convenience functions, the API-map test.
   Python tests pass.
5. **Finish.** Wheel CI, `LICENSES/`, `THIRD_PARTY_NOTICES.txt`, README,
   CHANGELOG, `BACKLOG.md` (the gzip merge), and the decision records
   committed with this spec checked against what was built.
6. **Merge and archive.** After fingerprint phase 1 is on `main`: merge
   `main` into `maestro-port`, rerun the acceptance checks, merge into `main`,
   then commit the oemaestro archive note as described above.

## Decisions

- **Readers in `io`, their types in `io::maestro`.** `io::MaestroReader` and
  the other entry points sit in `io`; configs, enums and `TagConverter` sit in
  `io::maestro`, beside `io::oechem::ReaderConfig`; Python mirrors this with a
  `vallis.chem.io.maestro` module. Rejected: every name flat in `io` with a
  Maestro prefix (about 25 Maestro names in io and enumerators such as
  `MAESTRO_PERCEPTION_DEFAULT`), and everything in `io::maestro` with short
  names (`maestro::Reader`), which departs from the requested `MaestroReader`.
  Recorded in
  `decisions/2026-12-17-maestro-readers-in-io-and-their-types-in-io-maestro.md`.
- **The parser layer is internal.** `MaestroMol`, the CT-level reader and
  writer and `MolConverter` move to `detail` and leave Python; no downstream
  user found in the user's repositories calls them, and their old names
  collide with the new public `MaestroReader` and `MaestroWriter`. Rejected:
  keeping them public under new names, which keeps a second API to maintain
  with no known user.
- **maeparser stays, Boost headers become a build dependency.** The port moves
  tested code and keeps maeparser static and private inside `libvallis_chem`.
  Rejected: writing a native parser now (rewrites the most-tested part of
  oemaestro; it can still be done later behind the same API), and fetching a
  Boost archive in CMake (a download of more than 100 MB on every fresh
  configure). Recorded in
  `decisions/2026-12-17-maeparser-stays-private-with-boost-as-a-build-dependency.md`.
- **Conformer grouping is a config field.** `maestro::ReaderConfig` takes io's
  `CONF_TEST_*` constants and the reader builds the conformer test, so
  grouping happens in C++ for C++, Python and `io::read` alike. Rejected:
  keeping `SetConfTest(OEConfTestBase*)`, which takes ownership of an OpenEye
  object and is unsafe to call from Python (oemaestro's Python layer
  re-implemented grouping in Python to avoid it). Recorded in
  `decisions/2026-12-17-maestro-conformer-grouping-is-a-config-field.md`.
- **Maestro errors become io's exceptions.** `FileError`, `FormatError` and
  `Error` replace oemaestro's three exception types. Rejected: Maestro
  subclasses of `FormatError`, which add types to map in Python without a
  caller that needs to tell them apart.
- **The `oemaestro` command is dropped.** `io.read` and `io.write` convert
  Maestro files in a few lines, shown in the README. Rejected: porting it as a
  Maestro-only command (about 370 lines and a rich-click dependency for one
  format), and generalizing it into an io conversion command (new design
  beyond a port).
- **oemaestro's own gzip streams stay for now.** Rejected: merging them with
  io's gunzip helpers during the port, which changes parser input code while
  it moves; recorded in `BACKLOG.md`.
- **Fresh import, as for oeio and oehealth.** One commit copies the files
  unchanged naming `oemaestro@8410083`, and later commits rename them; history
  is not carried, following
  `decisions/2026-12-15-fresh-import-without-oeio-or-oehealth-history.md`.

## Assumptions

- Assumption: maeparser v1.3.2 built with hidden visibility and linked PRIVATE
  leaves no exported maeparser or Boost symbol in `libvallis_chem` on macOS
  and Linux, validate via the symbol-export check in Stage 3.
- Assumption: `boost-devel` from the Rocky Linux 8 (powertools) and 9 (crb)
  repositories and Homebrew's `boost` provide the headers maeparser v1.3.2
  needs, as they do in oemaestro's CI, validate via the first wheel CI run in
  Stage 5.
- Assumption: oemaestro at `8410083` still builds in a throwaway directory
  (it fetches oeio v0.6.0, cmake-openeye v1.2.1 and maeparser at configure
  time), validate in Stage 0; if it does not, Stage 0 stops and the failure
  goes to the user.
- Assumption: OpenEye's built-in atom predicates passed from Python through
  the new `OEUnaryAtomPred` typemap work with `MaestroDesignUnitReader`, which
  stores a `CreateCopy()` of the predicate, validate via the ported design unit
  predicate tests in Stage 4.
