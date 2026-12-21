# Fingerprint integration: oefp into vallis-chem, and simpler module names

## Goal

Move all of oefp (fingerprints, descriptors, comparison metrics, Arrow and
Parquet interchange) into vallis-chem without the OpenEye ("OE") branding, and
rename vallis-chem's modules to short lowercase names under `vallis::chem`.
Fingerprints and descriptors are computed straight from vallis-chem's molecule
readers, in C++ and in parallel, and Arrow and Parquet tables are read and
written by the io module, in C++, without going through Python.

Names should be simple and easy to find: a namespace carries the concept, so
the names inside it do not repeat it (`descriptor::Batch`, not
`descriptor::DescriptorBatch`).

## Scope

The work has two phases. This spec designs phase 1 in full and names what
phase 2 covers; phase 2 gets its own design pass once its inputs exist.

Phase 1, in a worktree off `main` (`.worktrees/fingerprint-integration`, branch
`fingerprint-integration`):

- Rename `Vallis::MolIO` to `vallis::chem::io` and `Vallis::MolHealth` to
  `vallis::chem::health` in C++, SWIG, Python, the SDK, tests and docs, and
  apply the naming convention below to both.
- Move all of oefp (at commit `df00397`, version 0.3.0) into three new
  modules: `vallis::chem::fingerprint`, `vallis::chem::descriptor` and
  `vallis::chem::similarity`.
- Compute fingerprint and descriptor batches from io readers, multi-threaded
  and in input order, with each row keeping its molecule's title and source
  record index.
- Read and write Arrow IPC and Parquet tables in io, on a private static Arrow
  C++ behind the Arrow C Data Interface.
- Decision records, README, CHANGELOG, BACKLOG, version 0.4.0, and an archive
  note in oefp's README.

Phase 2, after the `structure-annotations` branch merges into `main`: its
`MolAnnotation` module becomes `vallis::chem::annotation` under the conventions
here, and fingerprint bit provenance (`BitMapping`, `BitEnvironment`,
`BitLabels`, see the rename table) is connected to it. See "Phase 2" below.

Out of scope:

- vallis-bio. The user renames it separately. Phase 1 breaks its build (it
  `%import`s `MolHealth.i` and uses `Vallis::MolHealth`); the renames it needs
  are listed under "vallis-bio follow-up" and copied into vallis-chem's
  `BACKLOG.md`.
- Migrating oefp's downstream users (oecluster, oepandas, oepolars, cnotebook,
  oemlflow, oechemicalspace, smartr and others).
- A compatibility shim for `import oefp` or the old vallis-chem names.
- Windows (still deferred, as in the repository layout spec).
- Changes to the oefp repository other than the archive note.
- oefp's Sphinx documentation site (`docs/` with `conf.py`, `cpp-api/`,
  `python-lib/`). vallis-chem has no documentation site yet; usage moves into
  the README and docstrings, and a `BACKLOG.md` item records the site.
- Untracked files in the oefp checkout (`benchmarks/bench_descriptor_batch.py`
  and two feature-request notes). Only files tracked at `df00397` are imported.

## Global Constraints

- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, cmake-openeye v1.3.0,
  OpenEye linked as shared libraries from the `openeye-toolkits` wheel, as in
  the repository layout spec. (Changed from C++17 on 2026-12-18: Arrow 23 and
  later need C++20 in every file that includes Arrow headers.)
- Every module compiles into the one shared library `libvallis_chem`; each
  module has its own SWIG extension in `python/vallis/chem/`.
- Python environment: the repository's project-local `.venv`. Test-only
  packages (pytest, pyarrow, polars, RDKit, SciPy, scikit-learn, as oefp's
  conformance tests need) go into `.venv`, never into a global environment.
- oefp stays unmodified apart from the archive note in its README, written at
  the end of phase 1.
- Tooling: clang-format and clang-tidy cover `health`, `fingerprint`,
  `descriptor` and `similarity` (io stays excluded, as today); ruff and mypy
  cover all Python.
- Tests: GoogleTest for C++, pytest for Python.
- Commits follow the user's global git rules and pass the staged-diff leak scan.

## Naming

### Convention

- C++: classes and methods PascalCase, free functions lower_snake_case,
  constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case.
  Names the C++ standard library requires for its protocols keep their
  standard spelling (`begin`, `end`, iterator operators, `size` where a type
  models a standard container).
- Python: PEP 8. Each `.i` file applies
  `%rename("%(undercase)s", %$isfunction, %$ismember)` so methods are
  snake_case; classes stay PascalCase; free functions are already snake_case.
- All `OE`/`OEFP` prefixes and the `Mol` prefix are dropped from vallis-chem's
  own names. OpenEye's own types and functions (`OEMolBase`, `OEFormat`,
  `OEGraphSim::OEFingerPrint`) keep their names.
- Macros: `VALLIS_<MODULE>_*` (`VALLIS_IO_*`, `VALLIS_HEALTH_*`,
  `VALLIS_FINGERPRINT_*`, `VALLIS_DESCRIPTOR_*`, `VALLIS_SIMILARITY_*`).
  oefp's `OEFP_*` CMake options fold into the existing `VALLIS_CHEM_*` options
  (`OEFP_BUILD_BENCHMARKS` becomes `VALLIS_CHEM_BUILD_BENCHMARKS`).

### Layout

Each module `<m>` sits at the same path everywhere:

```
include/vallis/chem/<m>.h          umbrella header
include/vallis/chem/<m>/...        public headers (detail/ for unstable helpers)
src/<m>/...
swig/<m>.i
python/vallis/chem/<m>/__init__.py
python/vallis/chem/_<m>.py, __<m>_ext*.so   (build output)
tests/cpp/<m>/  tests/python/<m>/
benchmarks/<m>/
```

The modules are `io`, `health`, `fingerprint`, `descriptor` and `similarity`.
Python code imports them as `from vallis.chem import io, fingerprint,
descriptor, similarity, health`. Inside the package, `vallis.chem.io` does not
shadow the standard-library `io`: Python 3 imports are absolute, and the
package directory is not on `sys.path`.

Other renamed paths: the entry-point group `vallis.chem.MolIO.plugins` becomes
`vallis.chem.io.plugins`; `vallis.chem.MolHealth.cli` becomes
`vallis.chem.health.cli`; `vallis.chem.MolHealth.view` becomes
`vallis.chem.health.view`. The console script `mol_doctor` keeps its name: a
command on `PATH` needs a distinctive name, and `health` alone is too generic.

### Rename table: io and health

Method names change by the convention (io's snake_case methods become
PascalCase in C++, for example `FormatHandler::make_reader` becomes
`MakeReader`; health's methods are already PascalCase). The table lists
everything else.

| Old | New |
|---|---|
| `Vallis::MolIO` (`structure`, `builtin`, `cube`, `oechem`, `detail` keep their names) | `vallis::chem::io` |
| `MolRange` | `io::Reader` |
| `TypedMolRange<T>` | `io::TypedReader<T>` |
| `GridMolRange` | `io::GridReader` |
| `MolSource`, `MolSink` | `io::Source`, `io::Sink` |
| `CubeMolSource`, `CubeMolSink`, `FchkMolSource`, `MmcifMolSource`, `MmcifMolSink` | `CubeSource`, `CubeSink`, `FchkSource`, `MmcifSource`, `MmcifSink` |
| `OEChemHandler`, `OEChemMolSource`, `OEChemMolSink` (internal) | `oechem::Handler`, `oechem::Source`, `oechem::Sink` |
| `mol_to_string`, `mol_from_string`, `mol_to_bytes`, `mol_from_bytes` | `to_string`, `from_string`, `to_bytes`, `from_bytes` |
| `read`, `write`, `filter`, `transform`, `Writer`, `FormatHandler`, `FormatRegistry`, `FormatInfo`, `ReadResult`, `ReadStatus`, exceptions, the `structure` model | unchanged |
| `Vallis::MolHealth` (`ligand`, `geometry`, `data` keep their names) | `vallis::chem::health` |
| `AssessmentResult` | `health::Result` |
| `AssessmentSuite` | `health::Suite` |
| `StructureContext` | `health::Context` |
| `make_ligand_geometry_suite` | `ligand_geometry_suite` |
| `Assessment`, the five `*Assessment` checks and their `*Options`, `Finding`, `FindingIndex`, `to_json`, `annotate_molecule`, `worst_status` | unchanged |
| headers `vallis/chem/MolIO/...`, `vallis/chem/MolHealth/...` | `vallis/chem/io/...`, `vallis/chem/health/...` |
| `MolIO.i`, `MolHealth.i`, extensions `_MolIO_ext`, `_MolHealth_ext` | `io.i`, `health.i`, `_io_ext`, `_health_ext` |

The checks keep the `Assessment` suffix (`ClashAssessment`) because a bare
`Clash` reads as one clash rather than the check that finds them.

### Rename table: oefp

`OEFP::` becomes the namespace in the "New" column. oefp's methods are
already PascalCase and keep their names unless listed. Free functions become
snake_case as listed.

| Old | New |
|---|---|
| `OEFP` (dense binary) | `fingerprint::Fingerprint` |
| `OEFPSparse` | `fingerprint::SparseFingerprint` |
| `OEFPCount`, `OEFPCount64` | `fingerprint::CountFingerprint`, `fingerprint::CountFingerprint64` |
| `OEFPBatch`, `OEFPSparseBatch`, `OEFPCountBatch` | `fingerprint::Batch`, `fingerprint::SparseBatch`, `fingerprint::CountBatch` |
| `FingerprintSpec`, `FingerprintValueType`, `DenseWordCount` | `fingerprint::Spec`, `fingerprint::ValueType`, `fingerprint::dense_word_count` |
| `MorganGenerator`, `AtomPairGenerator`, `TopologicalTorsionsGenerator` | `fingerprint::MorganGenerator`, `fingerprint::AtomPairGenerator`, `fingerprint::TopologicalTorsionGenerator` |
| `MorganOptions`, `AtomPairOptions`, `TopologicalTorsionsOptions` | `fingerprint::MorganOptions`, `fingerprint::AtomPairOptions`, `fingerprint::TopologicalTorsionOptions` |
| `MorganGenerationProfile`, `AtomPairGenerationProfile`, `ProfileMorganFingerprint`, `ProfileAtomPairFingerprint` | `fingerprint::MorganProfile`, `fingerprint::AtomPairProfile`, `fingerprint::profile_morgan`, `fingerprint::profile_atom_pair` |
| `MakeMorganFingerprint`, `MakeMorganSparseFingerprint`, `MakeMorganCountFingerprint`, `MakeMorganSparseCountFingerprint` | `fingerprint::morgan`, `morgan_sparse`, `morgan_count`, `morgan_sparse_count` |
| `MakeMorgan*WithMapping` | `fingerprint::morgan_with_mapping`, `morgan_sparse_with_mapping`, `morgan_count_with_mapping`, `morgan_sparse_count_with_mapping` |
| `MorganFingerprintResult`, `MorganSparseFingerprintResult`, `MorganCountFingerprintResult`, `MorganSparseCountFingerprintResult` | `fingerprint::MappedFingerprint`, `MappedSparseFingerprint`, `MappedCountFingerprint`, `MappedSparseCountFingerprint` |
| `MakeAtomPair{,Sparse,Count,SparseCount}Fingerprint` | `fingerprint::atom_pair`, `atom_pair_sparse`, `atom_pair_count`, `atom_pair_sparse_count` |
| `MakeTopologicalTorsions{,Sparse,Count,SparseCount}Fingerprint` | `fingerprint::topological_torsion`, `topological_torsion_sparse`, `topological_torsion_count`, `topological_torsion_sparse_count` |
| `OEFPMappingSet`, `OEFPBitEnvironment`, `OEFPAnnotationSet` | `fingerprint::BitMapping`, `fingerprint::BitEnvironment`, `fingerprint::BitLabels` |
| `FromOEFingerPrint`, `ToOEFingerPrint` | `fingerprint::from_openeye`, `fingerprint::to_openeye` |
| Python `distance_atom_pair_*` (always raise "not implemented") | removed |
| `DescriptorSchema`, `DescriptorSchemaBuilder`, `DescriptorDefinition`, `DescriptorShape`, `DescriptorValueKind` | `descriptor::Schema`, `SchemaBuilder`, `Definition`, `Shape`, `ValueKind` |
| `DescriptorValue`, `DescriptorValueType`, `CountedStringKeyValues`, `CountedIntegerKeyValues` | `descriptor::Value`, `ValueType`, `CountedStringKeys`, `CountedIntegerKeys` |
| `DescriptorSet`, `DescriptorSetBuilder` | `descriptor::Row`, `descriptor::RowBuilder` |
| `DescriptorBatch`, `DescriptorNumericMatrix` | `descriptor::Batch`, `descriptor::NumericMatrix` |
| `DescriptorSpec`, `DescriptorSelection`, `ColumnRequest`, `DescriptorComparisonMode` | `descriptor::Spec`, `Selection`, `ColumnRequest`, `ComparisonMode` |
| `DescriptorSource`, `MordredDescriptorSource`, `RDKitDescriptorSource`, `OpenEyePropertyDescriptorSource` | `descriptor::Source`, `MordredSource`, `RDKitSource`, `PropertySource` |
| `DescriptorCalculator`, `DescriptorSourceEntry`, `ComputeContext` | `descriptor::Calculator`, `SourceEntry`, `ComputeContext` |
| `AtomDescriptorSet`, `AtomDescriptorBatch`, `BondDescriptorSet`, `BondDescriptorBatch` | `descriptor::AtomRow`, `AtomBatch`, `BondRow`, `BondBatch` |
| `KallistoAtomDescriptorSource`, `KallistoBondDescriptorSource`, `KallistoGeometryContext`, `Sterimol` | `descriptor::KallistoAtomSource`, `KallistoBondSource`, `KallistoGeometryContext`, `Sterimol` |
| `MakeMordredDescriptors`, `MakeRDKitDescriptors`, `MordredDescriptorSchema`, `RDKitDescriptorSchema` | `descriptor::mordred`, `descriptor::rdkit`, `descriptor::mordred_schema`, `descriptor::rdkit_schema` |
| `MakeKallistoAtomDescriptors`, `MakeKallistoBondDescriptors`, `MakeKallistoAtomDescriptorBatch`, `KallistoAtomDescriptorSchema`, `KallistoBondDescriptorSchema`, `KallistoSterimol` | `descriptor::kallisto_atoms`, `kallisto_bonds`, `kallisto_atom_batch`, `kallisto_atom_schema`, `kallisto_bond_schema`, `kallisto_sterimol` |
| `MakeMorganDescriptors`, `MakeAtomPairDescriptors`, `MakeTopologicalTorsionsDescriptors` (counted-key rows) | `descriptor::morgan`, `descriptor::atom_pair`, `descriptor::topological_torsion` |
| `DescriptorPrerequisitesSatisfied`, `MissingDescriptorPrerequisites`, `DESCRIPTOR_PREREQUISITE_*` | `descriptor::prerequisites_satisfied`, `descriptor::missing_prerequisites`, `descriptor::PREREQUISITE_*` |
| `ExactMolecularWeight`, `AverageMolecularWeight`, `StandardMolecularWeight`, `HeavyAtomCount`, `TotalAtomCount`, `RoundTopologicalPsa` | `descriptor::exact_molecular_weight`, `average_molecular_weight`, `standard_molecular_weight`, `heavy_atom_count`, `total_atom_count`, `round_topological_psa` |
| `DescriptorColumnStatistics`, `DescriptorCovariance`, `DescriptorInverseCovariance`, `ColumnStatistics`, `CovarianceMatrix`, `InverseCovarianceMatrix` | `descriptor::ColumnStatistics`, `Covariance`, `InverseCovariance`, `column_statistics`, `covariance_matrix`, `inverse_covariance_matrix` |
| Mordred intermediates, `RDKitStereogenicity`, stereo perception, input normalization, kallisto tables, `linear_algebra`, `thread_pool` | `descriptor::detail` (or `src/` only where no other module needs them) |
| `Metric`, `MetricName`, `MetricType`, `MetricSpace` | `similarity::Metric`, `MetricName`, `MetricType`, `MetricSpace` (namespace-level: a nested `Metric::Name` would be hidden by the `Name()` accessor) |
| `Compare`, `PDist`, `CDist` (fingerprint and descriptor overloads), `PDistNumeric`, `CDistNumeric` | `similarity::compare`, `pdist`, `cdist` (overloaded on batch type), `pdist_numeric`, `cdist_numeric` |
| `DescriptorMissingPolicy`, `DescriptorNumericOptions`, `BatchKernelOptions` | `similarity::MissingPolicy`, `similarity::NumericOptions`, `similarity::KernelOptions` |
| `*Into`, `*IntoAddress`, `*Address` buffer entry points | kept for the SWIG layer under `similarity::detail` and `descriptor::detail`; not part of the public C++ API |
| headers `oefp/x.h` | `vallis/chem/<module>/x.h`; umbrella `oefp/oefp.h` is replaced by the three module umbrella headers |

The complete mapping is `2026-12-17-fingerprint-integration-api-map.tsv`,
beside this spec. It has one row for every public type, type alias, free
function, comparison operator, constant, parameter table and macro in oefp's
C++ headers at `df00397` (include guards excepted) and for every name in
oefp's Python `__all__` (342 rows), each with its destination and a
disposition: `renamed` (238), `replaced` (18: the Arrow functions, now
`ToArrow`/`FromArrow` and `io::read_table`/`io::write_table`), `internal`
(73: moved to a `detail` namespace, not public API) or `removed` (13, each
with its reason). The
removals are the five Python `distance_atom_pair_*` functions,
`DISTANCE_ATOM_PAIR_PREREQUISITES` and its C++ counterpart
`kDistanceAtomPairPrerequisites` (they only described or raised "not
implemented"), and six Python aliases that duplicated another name: `TopologicalAtomPairGenerator`
and the five `topological_atom_pair_*` functions, which called the
`atom_pair_*` functions with the same arguments. `AtomPairGenerator` also loses
its `use_2d` option, whose only other value raised "not implemented". Where
the table above and the map disagree, the map is right. Methods are not listed
in the map: they keep their names, apart from the convention's changes
(PascalCase in C++, snake_case in Python).

## Computing from readers

### Row identity

Every batch type (`fingerprint::Batch`, `SparseBatch`, `CountBatch`,
`descriptor::Batch`, `AtomBatch`, `BondBatch`) stores two columns beside its
data: `Titles()` (`std::vector<std::string>`) and `RecordIndices()`
(`std::vector<std::uint64_t>`).

A record index is the zero-based position of the record among the records
the reader reports: each `ReadStatus::Ok` result and each
`ReadStatus::RecordError` result takes the next index. `io::Reader` keeps the
count and gains `RecordIndex()` for the record it last reported. What that
means in practice:

- A record whose computation fails (it throws) has an index, and under
  `OnError::SKIP` its index is missing from the batch, so the gap shows which
  input record was dropped.
- A record that fails to parse in a source that can resynchronize
  (`can_resynchronize()` is true) also takes an index and leaves a gap.
- A record that fails to parse in a source that cannot resynchronize ends the
  input; see "Errors". OEChem's sources cannot resynchronize
  (`oechem_handler.cpp`), so for OEChem formats a reported parse failure is
  always the last record read.
- A malformed record that the format reader skips without reporting it takes
  no index. OEChem's SDF reader does this (documented by
  `OEChemBehavior.SdfReaderIsLenientAboutMalformedCountsLines` in
  `tests/cpp/MolIO/test_read_status.cpp`), so for such files record indices
  count the records OEChem returned, not the records in the file. Detecting
  those records needs raw-record framing, which phase 1 does not add; the
  README says so next to `from_reader`.

A batch built from a list of molecules gets indices 0 to n-1 and each
molecule's `GetTitle()`. oefp's existing row ids (`oefp.row_ids_json`
metadata) are replaced by these columns.

Titles are stored in Arrow's string layout inside the batch (an int64 offsets
array and one character buffer, `large_string`), and record indices as one
contiguous `uint64` array, so both export without copying.

For `AtomBatch` and `BondBatch`, which hold a variable number of atoms or
bonds per molecule, titles and record indices are per molecule (one per
segment), including molecules with zero atoms or bonds.

### API

- `fingerprint::Generator` is a new abstract base of the three generators. It
  declares `Fingerprint(mol)`, `Sparse(mol)` and `Count(mol)`, each matching
  the generator's existing folded free functions.
- `fingerprint::Batch::FromReader(io::Reader&&, const Generator&,
  const BuildOptions& = {})`, and the same on `SparseBatch` (calls `Sparse`)
  and `CountBatch` (calls `Count`).
- `descriptor::Calculator::CalculateBatch(io::Reader&&, const BuildOptions& =
  {})`, beside the existing `std::vector<const OEMolBase*>` overload, and the
  same for `KallistoAtomSource` and `KallistoBondSource`. The vector overloads
  run through the same pipeline.
- Unfolded counted fingerprints (`*_sparse_count`) stay available per molecule
  through the free functions. Building batches of them from a reader is not in
  phase 1: oefp has no batch type for `CountFingerprint64`, and a
  `BACKLOG.md` item records the gap.
- Python: `fingerprint.Batch.from_reader(source, generator, *, threads=0,
  chunk_size=256, on_error="skip")`, the same on the other batch types, and
  `Calculator.calculate_batch(source, ...)`. `source` is an `io.Reader` (the
  whole build runs in C++ with the GIL released) or any Python iterable of
  molecules (the reader thread takes molecules from it in chunks, holding the
  GIL only while it takes them, and the compute still runs in parallel with
  the GIL released). `from_molecules(mols, generator, ...)` stays as a name
  for the same call; oefp's form that took a generating function plus
  keyword options (`from_molecules(mols, oefp.morgan_fingerprint, radius=2)`)
  is not kept, because a generator object carries the options.

### Threading

- One reader thread pulls records from the `io::Reader`; OEChem input streams
  are not thread-safe. It fills a bounded queue of chunks, each holding a
  record index, a title and a molecule per record.
- A worker pool (oefp's `thread_pool.h`, moved to `src/`) computes each chunk,
  with one `ComputeContext` per molecule per thread, which is oefp's existing
  rule.
- A collector appends finished chunks to the batch in input order.
- `BuildOptions{threads = 0, chunk_size = 256, on_error = OnError::SKIP}`.
  `threads = 0` means `max(1, std::thread::hardware_concurrency())`, since
  the standard allows that call to return 0. The queue holds at most
  `3 * threads` chunks, so memory stays bounded.
- Output is identical whatever the thread count.
- io's `ReaderConfig.num_threads` has no effect: `src/io/oechem_handler.cpp`
  never reads it and always reads with a single-threaded `oemolistream`.
  (This spec first said it turned on OEChem's threaded parsing; the Task 26
  benchmarks found builds with 0 and 4 time the same, and `oemolithread` read
  directly was no faster.) A `BACKLOG.md` item records it. Parallel parsing
  of raw records by vallis-chem is not in phase 1; the benchmarks put the
  best file-to-Morgan setting at 98% of the parse-only ceiling.

### Errors

- `OnError::SKIP`: a record that throws during compute, or fails to parse in
  a source that can resynchronize, is left out and its index leaves a gap. A
  parse failure in a source that cannot resynchronize ends the input: the
  batch keeps every row read before it, and the build does not throw. The
  build ends with one warning, matching the one warning io's
  `Reader | Writer` pipe gives today:
  `<module>: N of M records were skipped (first: <message> at record K)`,
  with `; input ended at record K: <message>` appended when a parse failure
  ended the input. No warning is written when nothing was skipped and the
  input ran to its end.
- `OnError::RAISE`: any failure, including a parse failure that ends the
  input, throws (Python: raises) an error naming the record index and the
  message. When several workers fail, the error reported is the one with the
  lowest record index, so the result does not depend on the thread count:
  the collector stops accepting chunks past the first failing one, workers
  finish the chunks they hold, and the error is thrown after they join.
- A descriptor whose prerequisites are missing (3D coordinates, for example)
  is still a missing value, not an error, as in oefp today.

## Arrow and Parquet tables

### io functions

- `io::write_table(const std::string& path, ArrowStream&& stream, const
  TableOptions& options = {})` and `io::ArrowStream io::read_table(const
  std::string& path)`.
- The format comes from the extension: `.parquet` for Parquet, `.arrow` or
  `.feather` for an Arrow IPC file. Any other extension raises
  `io::FormatError`.
- `TableOptions{compression = ZSTD, parquet_row_group_size = 65536}`; the
  compression applies to Parquet and to IPC.
- `io::ArrowStream` is a movable owning wrapper around the C
  `ArrowArrayStream`. Its destructor calls `release`; `Release()` hands the raw
  struct to another Arrow implementation. It is declared in
  `vallis/chem/io/arrow_stream.h`, which includes a vendored copy of Arrow's
  `abi.h` (Arrow publishes that header to be copied, behind its
  `ARROW_C_DATA_INTERFACE` guard).
- Molecule `read` and `write` and the format registry are unchanged. Passing a
  `.parquet`, `.arrow` or `.feather` path to `io::read` or `io::write` raises
  `io::FormatError` with a message that points to `read_table`/`write_table`.
- Python: `io.write_table(path, obj, *, compression="zstd",
  row_group_size=65536)` accepts any object implementing `__arrow_c_stream__`
  (a pyarrow Table or RecordBatchReader, a polars DataFrame, vallis-chem
  batches). `io.read_table(path)` returns an object implementing
  `__arrow_c_stream__`, so `pyarrow.table(io.read_table(p))` and
  `descriptor.Batch.from_arrow(io.read_table(p))` both work. The stream can be
  consumed once.

### Batches

- Every batch type has `io::ArrowStream ToArrow() const` and
  `static FromArrow(io::ArrowStream&&)`. In Python each batch implements
  `__arrow_c_stream__`, and `from_arrow` accepts any object implementing it.
- Every exported table has one row per molecule and starts with
  `record_index` (uint64) and `title` (large_string).
- Layouts:
  - `descriptor::Batch`: one column per descriptor, typed float64, int64,
    bool or string by the definition's value type, as oefp's Arrow export does
    today. Batches of counted-key rows cannot be exported, as in oefp, whose
    export took scalar columns only.
  - `fingerprint::Batch`: one `fingerprint` column of
    `fixed_size_list<uint64, words>` over the existing words.
  - `fingerprint::SparseBatch`: an `indices` column of `large_list<uint32>`.
    `large_list` has 64-bit offsets, so the batch's existing `uint64` row
    offsets (`RowOffsets()`, starting at 0) serve as the list offsets without
    copying.
  - `fingerprint::CountBatch`: `indices` and `counts` columns of
    `large_list`, sharing the batch's `uint64` row offsets the same way.
  - `AtomBatch`: one row per molecule, with `atom_index` as
    `large_list<uint32>` and one `large_list<float64>` column per descriptor,
    all sharing the batch's segment offsets as the list offsets. A molecule
    with no atoms is a row with empty lists, so empty segments and their
    identity survive a round trip without metadata.
  - `BondBatch`: the same, with `begin` and `end` as `large_list<uint32>`.
  - This replaces oefp's long layout (one row per atom or bond, a
    `molecule_id` column and `oefp.kallisto.molecule_count` metadata), which
    has no place for per-molecule identity. Assumption: oefp's segment offsets
    are a contiguous unsigned 64-bit array starting at 0, so they serve as
    Arrow int64 offsets without copying, validate via Stage 6's zero-copy
    test on an `AtomBatch`; if they are not, export builds an offsets array,
    a linear pass over the molecules.
- The fingerprint spec (bit count, algorithm, options) and the descriptor
  schema are stored in schema metadata under `vallis.*` keys
  (`vallis.format_version`, `vallis.schema_id`, `vallis.descriptor_schema_json`,
  `vallis.fingerprint_spec_json`). A round trip through `ToArrow` and
  `FromArrow`, or through a file, is lossless, titles and record indices
  included.

### Export without copying

- A batch's column storage is immutable once the batch is built and is held by
  `std::shared_ptr`. Exported Arrow buffers point at the batch's own memory;
  the exported array's private data holds one reference, and the consumer's
  `release` drops it. No copy is made, and no GIL is needed even when a
  consumer releases on another thread.
- The few methods that change a built batch (oefp's `Append` and `Reserve*`)
  copy the storage first when it is shared.
- What export does per batch type: fingerprint batches, titles, record
  indices, descriptor float64 and int64 value columns and atom/bond lists are
  exported without copying, so their export time does not grow with the row
  count. Descriptor bool and string columns are not: they are packed into new
  buffers (bit-packed bools, string offsets and characters) on every export.
  Descriptor validity stays one byte per entry inside the batch and is packed
  into an Arrow bitmap for every column on every export, a linear pass over
  the validity bytes (one bit written per byte read). The benchmarks show
  that these passes matter: a 100,000-row Mordred batch exports in 68.1 ms,
  22.1 times a `memcpy` of its validity bytes against a target of 2 times, and
  16 bool and string columns take 5.4 ms at 100,000 rows against 1.0 ms for 16
  float and int columns (`benchmarks/results/2026-12-fingerprint-integration.md`).
  The `BACKLOG.md` item on descriptor `ToArrow` records the fix: store
  validity as Arrow bitmaps, or cache the packed buffers between exports.
- `FromArrow` copies into batch storage, because Arrow's layout and the
  batch's differ (validity in particular) and import is not the hot path.

### Compatibility with oefp files

Files written by oefp 0.3 still read as plain tables, but their `oefp.*`
metadata is not recognized, so `FromArrow` cannot rebuild a descriptor schema
from them and raises an error saying the `vallis.*` metadata is missing. A
reader for the old keys can be added later without changing what vallis-chem
writes.

## Build and packaging

### Library and extensions

- `VALLIS_CHEM_MODULES` becomes `io health fingerprint descriptor similarity`.
  Each module contributes `VALLIS_CHEM_<m>_SOURCES` to `libvallis_chem` and
  gets a SWIG extension `_<m>_ext` written to `python/vallis/chem/`, with the
  existing `INSTALL_RPATH` overrides.
- oefp's static `liboefp.a`, its cmake-openeye v1.2.1 setup, its copied
  OpenEye dylibs and its OpenEye runtime and alias code in `oefp/__init__.py`
  are not carried. `vallis/chem/__init__.py` prepares the OpenEye runtime for
  the five extensions.
- OEMolProp (Mordred descriptors) links from the same `openeye-toolkits`
  wheel; the installed wheel ships `liboemolprop-2.7.0.0.dylib`. oefp's
  `OpenEye::OEMolProp` imported target moves into vallis-chem's CMake.

### Arrow

- Arrow C++ is fetched at a pinned release (the newest release when Stage 1
  starts, recorded in `CMakeLists.txt`) and built static with: IPC and Parquet
  on; compute, acero, dataset, JSON, CSV, Flight, Gandiva, S3, GCS, HDFS and
  jemalloc off; mimalloc on; `ARROW_SIMD_LEVEL=NONE` with
  `ARROW_RUNTIME_SIMD_LEVEL=MAX`, so the baseline instruction set stays
  portable and faster kernels are picked at run time, as in pyarrow's wheels;
  zstd, lz4, snappy and zlib codecs; `ARROW_DEPENDENCY_SOURCE=BUNDLED`; hidden
  visibility.
- Arrow links PRIVATE into `libvallis_chem`, with
  `-Wl,--exclude-libs,ALL` on Linux. macOS's two-level namespace keeps the
  symbols apart without a flag, and the export check below confirms it.
- A test runs `nm` over `libvallis_chem` and fails if any exported symbol
  demangles into the `arrow::` or `parquet::` namespaces, or names a bundled
  dependency (thrift, zstd, lz4, snappy, mimalloc).
- The SDK ships no Arrow headers; `arrow_stream.h` needs only the vendored
  `abi.h`. vallis-bio never sees Arrow.
- `.github/workflows/build-wheels.yml` caches the Arrow build per platform and
  Arrow version. The evidence note records wheel size before and after.
- `LICENSES/` and `THIRD_PARTY_NOTICES.txt` gain Arrow (Apache-2.0) and its
  bundled dependencies, and oefp's notices (kallisto, Mordred, RDKit-derived
  algorithms, as listed in oefp's `THIRD_PARTY_NOTICES`).

### Python layer

- The `.i` files `%import` each other where needed: `fingerprint.i` and
  `descriptor.i` import `io.i` (for `Reader` and `ArrowStream`), and
  `similarity.i` imports both. Python objects are the SWIG classes, so a batch
  built by one extension is accepted by another, and by vallis-bio later.
- `vallis/chem/<m>/__init__.py` re-exports the SWIG names and adds only what
  SWIG does not express well:
  - numpy views over batch buffers (`Batch.words`, `Batch.indices`,
    `Batch.counts`, descriptor columns), built on the `detail` buffer entry
    points;
  - `from_reader`, `from_molecules`, `from_arrow` and `__arrow_c_stream__`;
  - the keyword-argument convenience functions with cached generators
    (`fingerprint.morgan(mol, radius=2, num_bits=2048)`);
  - oefp's argument validation, keeping its error messages.

  Estimate: 800 to 1,200 lines in total, against oefp's 4,907-line `api.py`.
  The exact figure is reported at the end of Stage 4.
- oefp's `mordred_references.json`, `rdkit_references.json` and
  `kallisto_references.json` are not read by its C++. Assumption: the C++
  schemas (`mordred_schema.cpp`, `rdkit_schema.cpp`, the kallisto schema
  functions) carry everything `api.py` reads from these files at run time,
  validate via Stage 4 by building every Python schema from C++ and comparing
  it field by field with the JSON; if they match, the files move to
  `tests/data/` as test fixtures, and if not, the missing fields are added to
  the C++ schemas.

### Package

- New runtime dependency: `numpy>=1.24`. pyarrow is neither a runtime
  dependency nor an extra.
- The SDK (`_sdk/`) gains the new headers and `.i` files.
- `vrzn set 0.4.0 -y` sets 0.4.0 (`main` reached an untagged 0.3.0 while
  phase 1 was in progress). The CHANGELOG entry lists every breaking
  rename and names oefp 0.3.0 as a source.
- oefp's `examples/getting_started.ipynb` and assets move to
  `examples/fingerprint/` with the new names; its benchmarks move to
  `benchmarks/fingerprint/`, `benchmarks/descriptor/` and
  `benchmarks/similarity/` (`benchmark_oecluster_fingerprint.*` becomes
  `benchmark_cluster_fingerprint.*`).

## Testing and acceptance

### Stage 0 baseline

Before anything moves, build oefp at `df00397` and vallis-chem at the phase 1
base commit in throwaway build directories and record a per-test manifest for
each: every GoogleTest name and pytest node ID (parameterized cases included)
with its outcome. From the oefp manifest, the plan writes a disposition
manifest assigning every oefp test to `ported` (with its new ID) or `removed`
(with a reason, such as a test of `api.py` wrapper internals that no longer
exist, of the `distance_atom_pair` stubs, or of oefp's own OpenEye runtime
loading). A test that fails or errors in the baseline keeps that outcome as
its expected outcome and gets a `BACKLOG.md` line.

### Phase 1 acceptance

Phase 1 is done when, in the worktree, built from a clean build directory:

- every vallis-chem baseline test exists under its new ID with its expected
  outcome;
- every oefp test marked `ported` exists under its new ID with its expected
  outcome, including the RDKit, Mordred, kallisto, SciPy and scikit-learn
  conformance tests at oefp's tolerance tiers;
- these new tests pass:
  - a C++ test with a test-only `fingerprint::Generator` that throws for one
    title yields a batch whose record indices skip that record, and one
    warning;
  - a source that cannot resynchronize and reports a parse error at record
    K yields, under `SKIP`, the K rows before it and the "input ended"
    warning, and under `RAISE` an error naming record K;
  - a source that can resynchronize (a test `io::Source` in C++) and reports
    a parse error at record K yields a gap at K under `SKIP`;
  - the lenient SDF fixture (`OEChemBehavior` tests) yields record indices
    0 and 1 for its two returned molecules, documenting the silent-skip
    limit;
  - with several failing records under `RAISE`, the error names the lowest
    record index at 1 and at 8 threads;
  - an `AtomBatch` containing a molecule with no atoms round-trips through
    Parquet with that molecule's title and record index;
  - every `renamed` and `replaced` destination in the API map exists in the
    built package or headers, and every `removed` and `internal` source name
    is absent from the public Python modules (a test reads the map);
  - an independent inventory, written in Stage 0 from oefp's headers at
    `df00397` (Clang's AST dump or Doxygen XML over `include/oefp/`, not the
    regular expressions that built the map) and from oefp's Python `__all__`,
    finds no public symbol without a row in the map;
  - a batch built with 1 thread and with 8 threads is identical (data, titles,
    record indices);
  - `on_error="raise"` raises with the record index;
  - building from a Python iterable gives the same batch as building from the
    `io.Reader` over the same file;
  - export without copying: the address of a pyarrow buffer imported from a
    batch equals the address of the batch's own storage, for a
    `fingerprint::Batch`'s words, a `SparseBatch`'s indices and offsets, a
    `CountBatch`'s indices, counts and offsets, an `AtomBatch`'s offsets and
    values, the title and record-index columns, and a descriptor batch's
    float64 and int64 value columns (descriptor validity, bool and string
    columns are packed on export, so their buffers are new);
  - Parquet and IPC round trips are lossless for every batch type;
  - pyarrow and polars consume a batch's stream and an `io.read_table` stream;
  - an Arrow file written by oefp 0.3 reads as a plain table, and
    `descriptor.Batch.from_arrow` on it raises the missing-metadata error;
  - the symbol-export check finds no Arrow or bundled-dependency symbols;
  - `similarity.pdist` accepts a `fingerprint.Batch` and a `descriptor.Batch`
    built by the other extensions;
  - `get_include()` contains `vallis/chem/fingerprint.h` and
    `get_swig_dir()` contains `similarity.i`;
- clang-format, clang-tidy (outside io), ruff and mypy pass;
- the benchmarks below have been run and their results recorded.

### Benchmarks

Results, the dataset, the machine and the commit go in
`benchmarks/results/<date>-fingerprint-integration.md`. The dataset is a fixed
100,000-molecule SDF that the plan names in Stage 0 and uses for every run.
oefp's numbers come from the Stage 0 baseline on the same machine.

| Measure | Target |
|---|---|
| File to Morgan-2048 `fingerprint::Batch`, 1 thread | at least as fast as oefp's path (read the file in Python, then `from_molecules`) |
| File to Morgan-2048 batch, 1/2/4/8 threads, with and without OEChem's threaded reader | at least 80% of the parse-only ceiling (reading the file with no compute) at the best setting |
| File to Mordred and RDKit `descriptor::Batch` | at least 5 times faster at 8 threads than at 1 |
| `ToArrow` export of `fingerprint::Batch`, `SparseBatch` and `CountBatch` | time does not grow with row count: 100,000 rows within 2 times the time for 100 rows, for each type |
| `ToArrow` export of a descriptor batch | no more than 2 times the time of a `memcpy` of the batch's validity bytes, at 100,000 rows of Mordred descriptors |
| Parquet write of a descriptor batch | within 10% of pyarrow writing the same table |
| `pdist`, `cdist` on fingerprint and descriptor batches | within 5% of oefp |

A missed target is reported with its numbers and a profile of where the time
went (hyperpowers:profiling-performance), and the user decides whether to fix
it in phase 1 or record it in `BACKLOG.md`.

## Build order

Phase 1 is one plan in stages.

0. **Baseline.** Test manifests, the disposition manifest, the benchmark
   dataset and oefp's benchmark numbers.
1. **Arrow probe.** Build the trimmed static Arrow in vallis-chem's CMake on
   macOS arm64 and on Linux (the CI image), write and read Parquet and IPC from
   C++, hand a stream to pyarrow 25 and to polars in the same process, and run
   the symbol-export check. Checkpoint: if any of these fails because of the
   approach rather than a local bug, stop and return to design before Stage 2.
2. **io and health renames** with the naming convention, across C++, SWIG,
   Python, the SDK, tests and the README. Every vallis-chem baseline test
   passes under its new ID.
3. **oefp C++.** One commit copies oefp's tracked files to their new paths
   unchanged, naming `oefp@df00397`; following commits rename them into
   `fingerprint`, `descriptor` and `similarity` and fix the build. C++ tests
   pass.
4. **Python layer** for the three modules. Ported oefp Python tests pass;
   the reference-JSON assumption is checked.
5. **Row identity and the reader pipeline.**
6. **Arrow tables** in io, batch export and import, the PyCapsule protocol.
7. **Benchmarks** and the evidence file; decision records already committed
   with this spec are checked against what was built; README, CHANGELOG,
   `BACKLOG.md` (vallis-bio follow-up, the documentation site, the unfolded
   count batch), version 0.4.0, and the archive note in oefp's README.

Then a brainstorm checkpoint for phase 2.

## Phase 2

`structure-annotations` merged into `main` before phase 1 finished, already
renamed to `vallis::chem::annotation`, but still on the `MolIO`/`MolHealth`
layout. Phase 1 finishes first: its final review, then the merge into `main`,
which moves the annotation and select modules' includes, `%import` lines and
CMake module entries to `io` and `health`. Phase 2 is planned separately from
`main` and adds no tasks to the phase 1 plan.

### Atom-index targets in the annotation module

Annotation targets name atoms by `AtomKey` (residue key, atom name, alternate
location), which survives atom reordering but cannot tell apart the unnamed
atoms of most SDF molecules, the main fingerprint input. Phase 2 adds
index-based targets:

- `Target::AtomIndex(index, role)` and
  `Target::FragmentOfAtomIndices(indices, role)`, with their own `TargetForm`
  values.
- JSON reads and writes them; `AnnotationSet` indexes them by atom index, so a
  query finds them without reading atoms.
- `resolve` maps an index straight to an `AtomPosition`. On a design unit an
  index target needs a component tag, and the index counts atoms within that
  component's molecule. An index outside the molecule is reported in
  `Unresolved()` with a reason, not thrown.
- An index holds only for the molecule as annotated: reordering, adding or
  deleting atoms invalidates it. The module documentation says so.

### Bit annotations from fingerprints

`fingerprint::bit_annotations(mapping, row, labels)` (Python:
`fingerprint.bit_annotations(mapping, row, labels=None)`) returns one
annotation per bit set in `row` of a `BitMapping`:

- one fragment target holding the bit's atom indices;
- type `fingerprint_bit`, with properties `bit_id`, `radius` (from the bit's
  environments) and the fingerprint spec;
- the bit's `BitLabels` text as its label when `labels` is given and holds
  one.

The annotation kind is chosen from the annotation module's existing general
classes when phase 2 is planned. `fingerprint` depends on `annotation`; the
annotation module learns nothing about fingerprints. `BitLabels` stays a
fingerprint type, unchanged.

### Phase 2 tests

- Index targets: JSON round trip, `AnnotationSet` queries by atom index,
  resolution on a molecule and on a design unit, and an out-of-range index
  reported as unresolved.
- Bit annotations: for a Morgan fingerprint of an SDF molecule with blank atom
  names, each bit's annotation resolves to exactly the atoms `BitMapping`
  holds for that bit; a label in `BitLabels` is copied to the annotation's
  label; C++ and Python give the same records.

## vallis-bio follow-up

Recorded here and in `BACKLOG.md` for the separate vallis-bio rename:

- `%import "MolHealth.i"` becomes `%import "health.i"`.
- `Vallis::MolHealth::` becomes `vallis::chem::health::`; headers
  `vallis/chem/MolHealth/...` become `vallis/chem/health/...`, including
  `detail/`.
- `AssessmentResult`, `AssessmentSuite`, `StructureContext` become `Result`,
  `Suite`, `Context`.
- `make_ligand_geometry_suite` becomes `ligand_geometry_suite`, in C++ and
  Python.
- Python: `vallis.chem.MolHealth` becomes `vallis.chem.health`, the CLI
  factory moves to `vallis.chem.health.cli`, and methods are snake_case
  (`get_name`, `run`). `Assessment::Assess` stays hidden from Python, as
  before; Python calls `run`.
- `VALLIS_MOLHEALTH_*` macros become `VALLIS_HEALTH_*`.
- vallis-bio's own module (`Vallis::StructureHealth`) is renamed in that work,
  presumably to `vallis::bio::health`.

## Decisions

- **Module names are lowercase under `vallis::chem`.** C++
  `vallis::chem::io`, `health`, `fingerprint`, `descriptor`, `similarity`;
  Python `vallis.chem.<m>`; vallis-bio later `vallis::bio::<m>`. Rejected: a
  flat `vallis::io` (chem and bio would be shaped differently, and chem's
  `health` would take the plain name bio also needs), and flat C++ with nested
  Python (the two would no longer mirror each other). Reverses the
  2026-12-15 RDKit-style Mol module decision, whose record is deleted; its
  objection to `vallis.chem.io` (shadowing the standard-library `io`) does not
  hold for absolute imports. Recorded in
  `decisions/2026-12-17-lowercase-module-names-under-vallis-chem.md`.
- **oefp splits into `fingerprint`, `descriptor` and `similarity`.** Short
  names inside each namespace. Rejected: one `features` module keeping oefp's
  Python wrapper layer (one broad namespace, two Python class hierarchies, no
  cross-extension type sharing), and a table-first redesign where fingerprints
  and descriptors become column transforms (redesigns oefp's object model and
  moves every downstream caller; batches export Arrow streams, so a table
  layer can be added later). Recorded in
  `decisions/2026-12-17-oefp-splits-into-fingerprint-descriptor-and-similarity.md`.
- **Python uses the SWIG classes, without oefp's wrapper layer.** A thin
  per-module layer adds numpy views, reader and Arrow entry points and keyword
  convenience functions. Rejected: keeping `api.py`'s parallel Python classes,
  because Python objects must be the SWIG classes for other extensions (and
  vallis-bio) to accept them, and two hierarchies double the maintenance.
  Recorded in
  `decisions/2026-12-17-python-uses-the-swig-classes-without-oefp-s-wrapper-layer.md`.
- **One naming convention: PascalCase methods in C++, PEP 8 in Python.** C++
  follows the user's convention (PascalCase classes and methods, snake_case
  free functions); Python gets snake_case methods through SWIG's undercase
  rename. Rejected: Python mirroring C++ method names (breaks more Python
  callers, since oefp and io are snake_case in Python today), and keeping each
  module's style (three styles in one package). Recorded in
  `decisions/2026-12-17-pascalcase-methods-in-c-and-pep-8-in-python.md`.
- **Arrow is a private static library behind the C Data Interface.** C++
  reads and writes Arrow and Parquet itself; Python interoperates with any
  pyarrow from 14 on, polars and DuckDB through `__arrow_c_stream__`.
  Rejected: linking pyarrow's `libarrow` as oefp does (pyarrow required and
  pinned to one major version for every vallis-chem and vallis-bio user,
  `arrow::` types in public headers), an optional Arrow add-on library (C++
  callers would not always have table I/O), and Python-only table writing (C++
  loses table I/O). Accepted costs: larger wheels, an Arrow build in CI, and
  Arrow upgrades on our schedule. Recorded in
  `decisions/2026-12-17-arrow-is-a-private-static-library-behind-the-c-data-interface.md`.
- **Table I/O is separate from molecule I/O.** `io::read_table` and
  `io::write_table` take and return Arrow streams; the molecule format
  registry is not extended. Rejected: registering Parquet and IPC as format
  handlers, because handlers produce molecule records and a table is not one.
- **Rows carry the record index the reader reports.** Every record the reader
  reports, as a molecule or as a parse error, takes an index, so gaps show
  which reported records were dropped. Rejected: renumbering rows densely,
  which loses the link back to the input; and raw-record framing so that
  records OEChem skips silently also take an index, which means a record
  splitter per format and is not needed to deliver the reader integration.
  Accepted cost: for lenient OEChem formats such as SDF, indices count the
  records OEChem returned.
- **A parse failure that ends the input is not an error under `SKIP`.**
  OEChem sources cannot resynchronize, so the batch keeps the rows read so
  far and the warning says where the input ended. Rejected: throwing under
  `SKIP`, which would discard a long run's results for one bad record at the
  end.
- **Atom and bond tables have one row per molecule with list columns.**
  Rejected: oefp's one-row-per-atom layout with a molecule-count in metadata,
  which cannot carry per-molecule titles and record indices or tell which
  empty molecule was which.
- **Failures are skipped with one warning by default.** Matches io's pipe.
  Rejected: raising by default, which stops a 10-million-record run on one bad
  record; `on_error="raise"` is available.
- **Batch storage is immutable and shared once built.** Export hands out the
  batch's own buffers. Rejected: copying on export (defeats the zero-copy
  goal), and keeping the exporter's Python object alive from the release
  callback (needs the GIL on whatever thread releases).
- **oefp-era Arrow files are not rebuilt into batches.** `oefp.*` metadata
  keys become `vallis.*` without a compatibility read, following the mmCIF
  `_oeio_*` decision. Rejected: reading both prefixes (new code for files that
  may not matter; it can be added later).
- **The `mol_doctor` command keeps its name.** A command on `PATH` needs a
  distinctive name; `health` is too generic.
- **Unfolded counted fingerprints are not batched from readers in phase 1.**
  oefp has no batch type for `CountFingerprint64`; adding one is new design.
- **Phase 1 finishes before phase 2 starts.** Annotation merged into `main`
  first; the phase 1 merge moves it to the `io`/`health` layout, and phase 2
  gets its own plan from `main`. Rejected: merging `main` into this branch and
  adding phase 2 tasks to the phase 1 plan (a much larger final review of a
  plan that is already accepted).
- **Fingerprints emit annotations.** `fingerprint::bit_annotations` turns a
  `BitMapping` row into annotation records; annotation does not depend on
  fingerprint. Rejected: an annotation function that reads a `BitMapping`
  (every future producer would add a dependency to annotation), and no bridge
  at all.
- **Annotation gains atom-index targets.** Unnamed small-molecule atoms need
  them. Rejected: requiring unique atom keys (fails for most SDF input) and
  naming atoms on request (mutates or copies the caller's molecule, and
  generated names can clash).
- **`BitLabels` stays a fingerprint type.** A label belongs to the bit
  definition, not to one molecule; the bridge copies it into each bit
  annotation's label. Rejected: folding it into annotation values (an API
  removal, and labels would exist only on emitted annotations).

## Assumptions

- Assumption: Arrow C++ with IPC and Parquet builds static with hidden
  symbols on macOS arm64 and Linux using bundled dependencies, validate via
  Stage 1.
- Assumption: a private static Arrow in `libvallis_chem` and pyarrow 25 can
  run in one process and exchange data through the C Data Interface, validate
  via Stage 1's pyarrow and polars test.
- Assumption: SWIG `%import` across five extensions shares the batch and
  reader types the same way it already does for two, validate via the
  cross-extension `similarity.pdist` test in Stage 4.
- Assumption: the C++ schemas carry everything oefp's Python reads from its
  reference JSON files at run time, validate via the Stage 4 comparison (see
  "Python layer").
- Assumption: oefp's tests pass when built against the shared OpenEye
  libraries from the wheel instead of its own copied dylibs, validate via
  Stage 3 against the Stage 0 manifest.
