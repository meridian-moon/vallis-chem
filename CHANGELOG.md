# Changelog

## 0.6.0

vallis-chem 0.6.0 adds the `desalt` module, imported from oedesalt 0.1.3
(commit 2cd4f51) without its history. The change is additive for vallis-chem's
own callers: no existing name, header or behavior changes.

### Added: desalt

- `vallis::chem::desalt` in C++ (headers under `include/vallis/chem/desalt/`,
  umbrella `vallis/chem/desalt.h`) and `vallis.chem.desalt` in Python (the SWIG
  extension `_desalt_ext`, interface `desalt.i`). `Desalter` removes the
  disconnected components of a molecule that are salts or, on request,
  solvents, with patterns compiled into the library or read from files.
- oedesalt's matching rules and pattern sets are unchanged.
- New C++ functions `bundled_salt_patterns` and `bundled_solvent_patterns`
  return the compiled-in sets, so that one of them can be combined with your own
  pattern file.
- The wheel's SDK ships desalt's headers and `desalt.i`. The wheel ships no
  `.smarts` files.

### Changes for oedesalt callers

- Python: `import oedesalt` becomes `from vallis.chem import desalt`.
- `OEDesaltError` is `DesaltError`, in Python and in C++.
  `PatternFileError` and `InvalidPatternError` keep their names.
- There is no `desalt.__version__` or `__version_info__`; use
  `vallis.chem.__version__`. In C++ the `OEDESALT_VERSION_*` macros are gone, and
  the module shares `VALLIS_CHEM_VERSION_*`.
- C++: namespace `OEDESALT` is `vallis::chem::desalt`; the headers are
  `vallis/chem/desalt.h`, `vallis/chem/desalt/desalter.h` and
  `vallis/chem/desalt/error.h`; the code is part of the shared
  `libvallis_chem`, which needs C++20, in place of a static library.
- A file argument that is not a `str`, `bytes` or `os.PathLike` raises
  `TypeError`. oedesalt converted it with `str()`.
- A pattern file path with an embedded NUL raises `PatternFileError`. oedesalt
  read the file named before the NUL.
- A pattern file path that names a directory raises `PatternFileError`. oedesalt
  could open it, read no patterns and strip nothing.
- oedesalt installed `data/salts.smarts` and `data/solvents.smarts`; the wheel
  does not. To extend a bundled set from Python, copy its file from
  `src/desalt/data/` in the source repository.

### Fixed

- When several components of a molecule survive, its SD and generic data appear
  on the result as often as on the input. oedesalt repeated each entry once for
  every surviving component.
- For an `OEMol`, the result includes the SD and generic data of the active
  conformer, after the molecule's own. OEChem stores the SD data it reads into an
  `OEMol` there, and oedesalt dropped it. Data on other conformers is not
  included.

### Build and test

- The wheel manifest check (`scripts/check_wheel.py manifest`) now requires
  desalt's files, among them `_desalt_ext`, `_desalt.py`, `desalt/__init__.py`,
  `_sdk/include/vallis/chem/desalt/desalter.h` and `_sdk/swig/desalt.i`.
- `scripts/generate_desalt_patterns.py` writes the C++ source that embeds the
  pattern files. The generated file is committed, and a test compares it with
  the generator's output.

## 0.5.0

vallis-chem 0.5.0 adds the `grid` module, imported from maptitude 0.6.5
(commit f21800c) without its history. The change is additive: no existing
name, header or behavior changes.

### Added: grid

- `vallis::chem::grid` in C++ (headers under `include/vallis/chem/grid/`,
  umbrella `vallis/chem/grid.h`) and `vallis.chem.grid` in Python (the SWIG
  extension `_grid_ext`, interface `grid.i`). It reads and writes CCP4 and MRC
  density maps as `OESkewGrid` objects with their ORIGIN and symmetry records,
  interpolates density (plain and periodic, single and batch), combines and
  scales maps, and parses symmetry operators.
- maptitude's numerical behavior is preserved, and its pinned test values moved
  with their tests unchanged.
- The wheel's SDK ships grid's headers and `grid.i`, so downstream libraries
  can `%import "grid.i"`.

### Build and test

- gemmi is now a test-only dependency: the `dev` extra and the CI wheel-test
  installs carry it, for the grid tests that compare against gemmi. The
  runtime dependencies do not change.
- The wheel manifest check (`scripts/check_wheel.py manifest`) now requires
  grid's files: `_grid_ext`, `_grid.py`, `grid/__init__.py`,
  `_sdk/include/vallis/chem/grid/map_io.h` and `_sdk/swig/grid.i`.

## 0.4.0

vallis-chem 0.4.0 follows the untagged 0.3.0, which added the `annotation` and
`select` modules. It renames two modules, `MolIO` and `MolHealth`, to `io`
and `health`, and adds three more, imported from oefp 0.3.0 (commit df00397)
without its history: `fingerprint`, `descriptor` and `similarity`. It breaks
C++ and Python callers of earlier vallis-chem versions and of oefp, and there
is no compatibility shim for the old names or for `import oefp`.

### Breaking: io and health

- `Vallis::MolIO` is `vallis::chem::io` and `Vallis::MolHealth` is
  `vallis::chem::health`; in Python, `vallis.chem.MolIO` is `vallis.chem.io`
  and `vallis.chem.MolHealth` is `vallis.chem.health`, with
  `vallis.chem.health.cli` and `vallis.chem.health.view`.
- Headers moved from `vallis/chem/MolIO/` and `vallis/chem/MolHealth/` to
  `vallis/chem/io/` and `vallis/chem/health/`, with umbrella headers
  `vallis/chem/io.h` and `vallis/chem/health.h`. The SWIG interfaces are
  `io.i` and `health.i` and the extensions `_io_ext` and `_health_ext`.
  Macros use `VALLIS_IO_*` and `VALLIS_HEALTH_*`
  (`VALLIS_IO_REGISTER_FORMAT`), and the Allen table's PDF check reads
  `VALLIS_HEALTH_ALLEN_PDF`.
- The format plugin entry-point group is `vallis.chem.io.plugins`.
- io's error and warning messages start with `io:` instead of `MolIO:`.
- io types lose the `Mol` prefix: `MolRange`, `TypedMolRange<T>` and
  `GridMolRange` are `io::Reader`, `io::TypedReader<T>` and `io::GridReader`;
  `MolSource` and `MolSink` are `io::Source` and `io::Sink`, and the cube,
  fchk, mmCIF and OEChem sources and sinks follow (`CubeSource`,
  `MmcifSink`, `oechem::Handler`). The C++ functions `mol_to_string`,
  `mol_from_string`, `mol_to_bytes` and `mol_from_bytes` are `to_string`,
  `from_string`, `to_bytes` and `from_bytes`. io's C++ methods are PascalCase
  (`FormatHandler::make_reader` is `MakeReader`, `Table::column` is
  `Table::ResolveColumn`). io's Python names do not change.
- health: `AssessmentResult`, `AssessmentSuite` and `StructureContext` are
  `Result`, `Suite` and `Context`, `make_ligand_geometry_suite` is
  `ligand_geometry_suite`, and the Python vector of results is
  `ResultVector`. health's Python methods are snake_case (`run`, `get_name`,
  `get_description`, `get_children`, `get_options`, and `FindingIndex`'s
  `findings`, `for_atom`, `for_residue`, `atom_severities` and
  `residue_severities`). `mol_doctor`'s output does not change.
- C++ follows one convention in every module: classes and methods PascalCase,
  free functions snake_case, constants and enumerators CAPITAL_SNAKE_CASE.
  Python methods are snake_case, except in `annotation`, whose Python methods
  keep their C++ names (`AnnotationSet.Add`, `Get`) for now.
- The library is compiled as C++20 (Arrow 23 and later need it).

### Breaking: oefp names

`OEFP::` and the `oefp` Python package split into three namespaces, and the
`OE`, `OEFP` and redundant type prefixes are dropped. Every public oefp name,
with its destination and disposition (renamed, replaced, internal or
removed), is listed in
`docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv`. In
summary:

- `fingerprint`: `OEFP`, `OEFPSparse`, `OEFPCount`, `OEFPCount64` and the
  batches `OEFPBatch`, `OEFPSparseBatch`, `OEFPCountBatch` are `Fingerprint`,
  `SparseFingerprint`, `CountFingerprint`, `CountFingerprint64`, `Batch`,
  `SparseBatch` and `CountBatch`; `FingerprintSpec` is `Spec`;
  `TopologicalTorsionsGenerator` is `TopologicalTorsionGenerator`;
  `OEFPMappingSet` is `BitMapping`. The functions drop `make_` and
  `_fingerprint`: `morgan_fingerprint` is `fingerprint.morgan`,
  `atom_pair_sparse_count_fingerprint` is `fingerprint.atom_pair_sparse_count`,
  `from_openeye_fingerprint` is `fingerprint.from_openeye`, and in C++
  `MakeMorganFingerprint` is `fingerprint::morgan`.
- `descriptor`: `DescriptorBatch`, `DescriptorCalculator`, `DescriptorSchema`,
  `DescriptorSet` and the other `Descriptor*` types drop the prefix (`Batch`,
  `Calculator`, `Schema`, `Row`); `MordredDescriptorSource`,
  `RDKitDescriptorSource` and `OpenEyePropertyDescriptorSource` are
  `MordredSource`, `RDKitSource` and `PropertySource`; the kallisto types are
  `AtomRow`, `AtomBatch`, `BondRow` and `BondBatch`. `mordred_descriptors` is
  `descriptor.mordred`, `kallisto_atom_descriptors_batch` is
  `descriptor.kallisto_atom_batch`, `sterimol` is
  `descriptor.kallisto_sterimol`, and `DESCRIPTOR_PREREQUISITE_*` is
  `descriptor.PREREQUISITE_*`.
- `similarity`: `Metric`, `compare`, `pdist` and `cdist`. In C++ the
  metric's nested enums are the namespace-level `MetricName`, `MetricType`
  and `MetricSpace`, and `MissingPolicy::Ignore` is `IGNORE_MISSING`.
- Removed: the `distance_atom_pair_*` functions and
  `DISTANCE_ATOM_PAIR_PREREQUISITES`, which only raised "not implemented";
  the aliases `TopologicalAtomPairGenerator` and `topological_atom_pair_*`;
  and `AtomPairGenerator`'s `use_2d` option.
- `from_molecules` takes a generator (`Batch.from_molecules(mols,
  fingerprint.MorganGenerator(radius=2))`); oefp's form that took a function
  and keyword options is gone.
- Python objects are the SWIG classes; oefp's wrapper classes in `api.py` are
  gone, and the numpy views and Arrow entry points sit on the SWIG classes.

### Behaviour changes for oefp users

- `std::invalid_argument` maps to Python `ValueError` in the fingerprint,
  descriptor and similarity modules, so several errors oefp raised as
  `RuntimeError` are now `ValueError`: a Morgan batch whose spec does not
  match, torsion overflow, and the similarity input checks.
- The numpy view of a single fingerprint is a snapshot: a later `set_bit` does
  not show in a view taken before it. Batch views are copy-on-write
  snapshots: appending to a batch while a view or an Arrow export of it is
  alive copies the storage once instead of raising `BufferError`.
- Every raw `*_data_address` and `*_address` storage method is gone from
  Python; use the numpy views or the Arrow stream.
- oefp's Arrow functions (`descriptor/arrow.h`, `atom_arrow.h`:
  `ToArrowRecordBatch`, `FromArrowRecordBatch`, `WriteDescriptorParquet`,
  `ReadKallistoAtomIpc` and the rest) are replaced by `ToArrow` and
  `FromArrow` on every batch, `__arrow_c_stream__` and `from_arrow` in Python,
  and `io.read_table` and `io.write_table`.
- The descriptor table layout and metadata changed. Metadata keys are
  `vallis.*`, and `vallis.descriptor_schema_json` is a JSON array of
  definitions, not oefp's `{"definitions": [...]}` object. Row ids are no
  longer exported: the `record_index` and `title` columns replace them.
  Batches of counted-key descriptor rows cannot be exported, as in oefp.
  kallisto atom and bond tables have one row per molecule with list columns
  instead of one row per atom or bond.
- `FromArrow` and `from_arrow` reject tables without vallis metadata, so
  files written by oefp read as plain tables only.
- The raw-key descriptors from `descriptor::morgan`, `atom_pair` and
  `topological_torsion`, `Fingerprint.from_on_bits` and the `Row.from_strings`,
  `from_integers` and `from_floats` defaults name `vallis-chem` as their
  `source_name` instead of `OEFP`. Specs compare unequal to oefp's as a result.
- Descriptor schema ids hash a `vallis-descriptor-schema-v1` serialization
  instead of oefp's `oefp-descriptor-schema-v1`, so every schema id differs
  from the one oefp computed for the same definitions (Mordred's is
  `14fa7b6777724488`, RDKit's `5d5409367cc23f62`). Nothing reads oefp's ids.
- pyarrow is no longer needed: vallis-chem links its own private static Arrow
  C++ and exchanges data through the Arrow C Data Interface, so any pyarrow
  from 14 on works beside it.

### New

- Batches from readers: `fingerprint.Batch.from_reader`, the same on
  `SparseBatch` and `CountBatch`, and `descriptor.Calculator.calculate_batch`
  (with `kallisto_atom_batch` and `kallisto_bond_batch`) take an `io.Reader`
  or any iterable of molecules (C++: `FromReader` and `CalculateBatch` with
  `BuildOptions`). One thread reads, a worker pool computes with the GIL
  released, and rows come out in input order whatever the thread count; the
  pipeline keeps at most 3 x `threads` chunks in flight. `on_error="skip"`
  (the default) leaves failed records out with one warning, and
  `on_error="raise"` raises `vallis.chem.BuildError` with the lowest failing
  `record_index`.
- Every batch stores `titles()` and `record_indices()`, the zero-based
  position of each row's record among those the reader reported. `io.Reader`
  gains the `record_index` and `records_reported` properties.
- Table I/O in io: `io.write_table` and `io.read_table` (C++
  `io::write_table`, `io::read_table` and `io::ArrowStream`) write and read
  Parquet and Arrow IPC files in C++, with zstd, lz4 or (Parquet only) snappy
  compression.
  `io.read` and `io.write` refuse table paths and point to them.
- Arrow export without copying: every batch implements `__arrow_c_stream__`
  (C++ `ToArrow`), with `record_index` and `title` first, and exports
  fingerprint storage, titles, record indices, float and int descriptor
  columns and kallisto lists without copying. Round trips through
  `from_arrow` and through files are lossless.
- `similarity.pdist` and `cdist` accept batches built by any of the
  extensions.
- The package depends on numpy (`numpy>=1.24`).

## 0.3.0

0.2.0 and 0.3.0 were version bumps on the main branch and were never tagged or
published; this section covers both. Names are as they were then (`MolIO`,
`MolHealth`); 0.4.0 renames them.

- New `annotation` module: structure annotations as C++
  `vallis::chem::annotation` and Python `vallis.chem.annotation`. An
  `AnnotationSet` holds typed annotations (site, region, segment, variant,
  missing, connection and interaction classes, and the plain `Annotation`), each
  pointing at residues, atoms, reference-sequence positions, components or
  points through targets, together with reference sequences and the sequence
  maps that align chains to them. The set is queried by kind, type, tag,
  source, residue, atom or reference range, and `resolve` maps its targets to
  atoms of an OEMol, OEGraphMol or OEDesignUnit, reporting the targets that
  match nothing (or raising, in strict mode). `align_to_reference` aligns a
  chain to a reference sequence, `annotate_sequence_differences`,
  `annotate_chain_breaks` and `find_motifs` add annotations from the sequence,
  and `annotate_from_header` recovers reference sequences, helices and strands,
  disulfides, covalent links, missing residues and sites from mmCIF and PDB
  headers. A set attaches to a molecule or design unit with `set_annotations`
  and survives OEB and OEDU files, `mirror_to_atoms` tags the atoms with the
  annotation ids, and interaction annotations match OpenEye interaction hints.
  Sets read and write as versioned JSON (schema `vallis.annotations`) with
  options that filter by kind, type, tag and source and leave out references,
  maps or provenance. Python raises `ValueError` for invalid input and
  `IndexError` for an unknown id.
- New `select` module: PyMOL-style atom selection for OpenEye molecules, as C++
  `vallis::chem::select` and Python `vallis.chem.select`, ported from oeselect
  1.4.1 with the `OE` prefixes dropped (`OESelection` is `Selection`,
  `OESelect` is `Select`, `OEResidueSelector` is `ResidueSelector`,
  `OEHasResidueName` is `HasResidueName`, `OEHasAtomNameAdvanced` is
  `HasAtomName`). Python functions and methods are snake_case. `PredicateType`
  members are spelled as in C++ and now include `CAPPING`. `EvaluateSelection`
  and `CountSelection` are removed, because `select` and `count` do the same.
  The OEChem tags the tagger writes on atoms are renamed from `OESel_*` to
  `vallis_select_*`, which matters to code that reads them by name. The
  helper that returns an `OEAtomBondSet` to Python checks the SWIG type name
  of the object it wraps. Parse failures raise `ValueError`.
- `select`: `xor` combines its operands. Before, `A xor B` selected what `B`
  selects, and a chain of `xor`s selected its last operand (oeselect's fix
  a9c6fc8, which landed after the port's baseline).
- `mol_doctor check --annotate` writes the annotated file atomically, through a
  temporary file renamed into place, and replaces a symlink at its path
  instead of writing through it. A failure while annotating keeps the report
  written so far, and an annotation write error no longer drops report lines
  still in the buffer. The target's directory must be writable, because the
  temporary file is created beside it. Replacing the file gives it a new
  inode, so hard links to the old file and its owner are not kept.
- The summary table prints whole metric values below 1e15 in full instead of
  rounding them to six significant digits, and larger ones in exponent form. A
  metric that is not a finite number prints `n/a` instead of stopping the run.
- When a molecule's result cannot be recorded because it holds text that is
  not valid UTF-8, `mol_doctor check` says so instead of printing the JSON
  library's raw message.
- `vallis.chem.MolHealth.view.show_3d` accepts a retry with the same entry name
  after a failed add.
- `make_cli` rejects a default suite that is missing from the suite table with
  a clear message.
- SWIG argument conversion raises `TypeError` for an OpenEye object whose
  `this` is not a SWIG pointer, instead of crashing the interpreter.
- `VALLIS_MOLIO_REGISTER_FORMAT` can be used more than once in one translation
  unit.
- `make_cli` rejects a bare string for `default_suites`.
- `check_wheel.py manifest` reports an unreadable wheel, a non-UTF-8
  `entry_points.txt` and unexpected files under `vallis/chem/_sdk/`.
- The grid-returning SWIG wrapper raises `TypeError` for a `this` that is not
  a SWIG pointer, or is a SWIG pointer of another type, and a missing `this`
  raises `AttributeError` instead of `SystemError`.
- A cached extension load sets the module as an attribute of the `vallis.chem`
  package, so `vallis.chem._MolIO_ext` no longer raises `AttributeError`.
- Wheel builds no longer write into the checkout's `python/vallis/chem/`
  directory.

## 0.1.0

First release of vallis-chem. It is a fresh import of two projects, without
their histories:

- oeio 0.7.6 (commit 9bfde6c) becomes the `MolIO` module, `vallis.chem.MolIO`
  in Python and `Vallis::MolIO` in C++.
- oehealth 0.4.0 (commit 31aa4dc), its framework, generic checks and ligand
  checks, becomes the `MolHealth` module, `vallis.chem.MolHealth` and
  `Vallis::MolHealth`. The protein checks and protein suites moved to
  vallis-bio.

Changes from the sources:

- One shared library, `libvallis_chem`, replaces `liboeio.a` and
  `liboehealth.a`, and OpenEye is linked as shared libraries from the
  `openeye-toolkits` wheel. One SWIG extension per module
  (`_MolIO_ext`, `_MolHealth_ext`) is written beside it.
- Public headers moved to `vallis/chem/MolIO/` and `vallis/chem/MolHealth/`;
  header guards, macros and CMake options use the `VALLIS_MOLIO_*`,
  `VALLIS_MOLHEALTH_*` and `VALLIS_CHEM_*` prefixes; the version macros are
  `VALLIS_CHEM_VERSION_*`, defined once in `vallis/chem/MolIO/version.h`.
- The format plugin entry-point group is `vallis.chem.MolIO.plugins`.
- mmCIF private categories are named `_vallis_*`. The `_oeio_*` categories
  written by oeio 0.7.x are not read: such a file still reads, but the data
  those categories carried is not restored.
- The command line is `mol_doctor` (`check` and `list`), built from tables of
  suites and assessments so that vallis-bio can add `structure_doctor`. Its
  default suite is `ligand_geometry`. It no longer offers
  `--completeness-severity`, which only the missing-atom and chain-break
  checks in vallis-bio read; `make_cli(..., completeness_option=True)` adds
  it, as `structure_doctor` does.
- The package provides `vallis.chem.get_include()`, `get_swig_dir()`,
  `get_cmake_dir()` and `get_library_dir()`, and every build stages an SDK for
  downstream libraries.
- The JSON report's version key `oehealth_version` is now `health_version`,
  and the annotation tags `oehealth_severity` and `oehealth_codes` are now
  `health_severity` and `health_codes`. The report's `schema_version` is now 3
  (oehealth wrote 2 with the old keys), so readers can tell the layouts apart.
  Tools that read reports or annotated files written by oehealth must look for
  the new names.
- The Allen table's PDF check reads `VALLIS_MOLHEALTH_ALLEN_PDF` instead of
  `OEHEALTH_ALLEN_PDF`.
- Decision records of oehealth whose subject is the framework, the generic
  checks or the ligand checks are in `docs/hyperpowers/decisions/`.
- Versions are managed with vrzn (`vrzn.toml`).
- Wheels ship `vallis/chem/` with the extensions, `libvallis_chem` and the SDK,
  use relative search paths only, and are checked by `scripts/check_wheel.py`.
