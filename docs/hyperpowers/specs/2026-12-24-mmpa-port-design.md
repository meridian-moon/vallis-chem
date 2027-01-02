# MMPA port: oemmpa into vallis-chem as `vallis::chem::mmpa`

## Goal

Move oemmpa, the matched molecular pair toolkit for OpenEye molecules, into
vallis-chem as the module `vallis::chem::mmpa`, without the OpenEye ("OE")
branding, so oemmpa can be retired. Pairing, fragmentation, statistics and the
store keep their behaviour, which oemmpa's tests and its mmpdb and RDKit parity
suite pin. Python is rebuilt on the SWIG classes, as oefp was
(`decisions/2026-12-17-python-uses-the-swig-classes-without-oefp-s-wrapper-layer.md`),
so the Python API changes; `2026-12-24-mmpa-port-api-map.tsv` beside this spec
records where every public name went.

The port keeps one copy of each piece of machinery. Where oemmpa duplicates
itself (statistics computed in both C++ and Python, two SMILES readers, two
desalter builders) or duplicates vallis-chem (a thread pool), one C++ copy
remains. Work that oemmpa does in Python loops over C++ objects moves to C++.

Names and layout follow the desalt port (`2026-12-23-desalt-port-design.md`),
the oefp port (`2026-12-17-fingerprint-integration-design.md`) and the Arrow
build (`decisions/2026-12-17-arrow-is-a-private-static-library-behind-the-c-data-interface.md`).

## Scope

In scope:

- oemmpa at commit `9a6e2e1` (tag `v6.0.0`) becomes the module `mmpa`: C++
  compiled into `libvallis_chem`, the DuckDB store in a second shared library
  `libvallis_chem_mmpa_store`, a SWIG extension `_mmpa_ext`, the Python package
  `vallis.chem.mmpa`, the CLI as the console script `mol_mmpa`, the C++ and
  Python tests, the mmpdb and RDKit parity suite with its fixtures, and the
  benchmarks under `benchmarks/mmpa/`.
- A private static DuckDB built from source, `cmake/VallisDuckDB.cmake`.
- The consolidations in "One copy of each piece".
- Version 0.7.0, README, CHANGELOG, `BACKLOG.md` and four decision records.
- oemmpa 6.1.0 in the oemmpa repository: 6.0.0 plus a deprecation warning and
  a README notice.

Out of scope:

- oemmpa's two example notebooks and its Sphinx and Doxygen pages. The README
  section replaces them; the archived repository keeps them.
- oemmpa's `tasks.py`, `scripts/build_python.py`, `CMakePresets.json`,
  `vrzn.toml`, CI workflow and `cmake/cmake-openeye`, which vallis-chem already
  covers, and oemmpa's DuckDB discovery (`FindDuckDB`, `DuckDBVersion.cmake`,
  `tests/cpp/duckdb_version_floor.cmake`) and `_duckdb_runtime.py`, which the
  private build makes unnecessary.
- A compatibility shim for `import oemmpa` or `#include <oemmpa/...>`.
- Any change to which pairs, transforms, environments or series are found.
- Calling the thread-safe memory pool guard from fingerprint and descriptor;
  `BACKLOG.md` records the question.

## Global Constraints

- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye linked as
  shared libraries from the `openeye-toolkits` wheel, as the repository builds
  today. OEMedChem becomes a required OpenEye library.
- Work happens in `.worktrees/mmpa-port` on the branch `mmpa-port`, with a
  virtual environment and build directory of its own. The untracked
  `_MolHealth.py` and `_MolIO.py` in the main checkout are left alone.
- Nothing is installed into a global Python environment. mmpdb, RDKit, SciPy,
  pandas and polars go into the worktree's `.venv` as test dependencies.
- clang-format and clang-tidy cover the new C++; ruff and mypy cover the new
  Python.
- C++ naming follows the user's rules and vallis-chem's: classes and methods
  PascalCase, free functions and variables lower_snake_case, constants and
  enumerators CAPITAL_SNAKE_CASE. Python follows PEP 8 through each interface
  file's `%rename("%(undercase)s", ...)` rule
  (`decisions/2026-12-17-pascalcase-methods-in-c-and-pep-8-in-python.md`).
- No change may slow the code down. "Performance" in Testing has the measure.
- Commits follow the user's global git rules and pass the staged-diff leak
  scan. Pushing, tagging and publishing each wait for the user's approval, in
  both repositories.

## Layout

```
include/vallis/chem/mmpa.h                       umbrella header (core)
include/vallis/chem/mmpa/*.h                     one header per public oemmpa header,
                                                 lowercase snake_case
include/vallis/chem/mmpa/duckdb_store.h          store library
src/mmpa/*.cpp                                   core sources
src/mmpa/ring_perception.cpp                     derived from RDKit, BSD-3-Clause
src/mmpa_store/duckdb_store.cpp                  store library sources
cmake/VallisDuckDB.cmake
swig/mmpa.i                                      %module(package="vallis.chem") _mmpa
python/vallis/chem/mmpa/__init__.py              re-exports and thin helpers
python/vallis/chem/mmpa/_dataframe.py            pandas and polars through Arrow
python/vallis/chem/mmpa/_rgroup.py               R-group SMARTS (RDKit, optional)
python/vallis/chem/mmpa/cli/                     mol_mmpa, split by command group
tests/cpp/mmpa/                                  core tests
tests/cpp/mmpa_store/                            store tests
tests/python/mmpa/                               Python, CLI and parity tests
tests/data/mmpa/                                 fixtures, golden store tables
tests/parity/mmpa/                               parity matrices
benchmarks/mmpa/
docs/migration/baseline-oemmpa.tsv
docs/migration/disposition-mmpa.tsv
```

Include guards are `VALLIS_MMPA_*`. The store header lives under
`vallis/chem/mmpa/` with the rest of the module; only the library differs.

## Naming

| oemmpa | vallis-chem |
|---|---|
| namespace `OEMMPA` | `vallis::chem::mmpa` |
| classes, methods, structs | unchanged, except as the API map says |
| `OEMMPAError` | `MMPAError` |
| `oemmpa/FooBar.h`, `oemmpa/oemmpa.h` | `vallis/chem/mmpa/foo_bar.h`, `vallis/chem/mmpa.h` |
| `oemmpa/ThreadSupport.h` | private, merged into `src/detail/thread_pool.h` |
| `oemmpa/MCSCommon.h` | private, `src/mmpa/mcs_common.h` (it needs the thread pool) |
| `OEMMPA_HAS_DUCKDB`, `OEMMPA_HAS_OEMEDCHEM` | removed; both are always built |
| `OEMMPA_DISABLE_WIZEPAIRZ_PREFILTER` | `VALLIS_MMPA_DISABLE_WIZEPAIRZ_PREFILTER` (test builds only) |
| environment `OEMMPA_ANALYZE_THREADS` | `VALLIS_MMPA_ANALYZE_THREADS` |
| Python `import oemmpa` | `from vallis.chem import mmpa` |
| Python `oemmpa.__version__`, `__version_info__` | `vallis.chem.__version__`, `__version_info__` |
| console script `oemmpa` | `mol_mmpa` |

The API map has the complete list, including the Python classes that become
SWIG classes under new names (`PairResult` becomes `MatchedPair`,
`PairCollection` becomes `MatchedPairList`, and so on).

Stores keep the `dataset.oemmpa_schema_version` column and its values, so a
store built by oemmpa 6.0.0 opens unchanged and a store built by vallis-chem
opens in oemmpa 6.0.0. A comment at the column's definition says why the name
stays. It is the one place `oemmpa` may appear in the ported code.

## Build

### DuckDB

`cmake/VallisDuckDB.cmake` follows `cmake/VallisArrow.cmake`:

- ExternalProject builds DuckDB 1.5.4, oemmpa's tested pin, from the release
  source archive, checked by SHA-256, as static libraries, with DuckDB's own
  unity build and no shell. The only extension built is `core_functions`,
  linked statically and loaded at startup, because the store's SQL calls
  `median` (`DuckDBStore.cpp:505`), which DuckDB 1.x supplies there. Every
  other bundled extension (parquet, json, httpfs and the rest) is left out.
- Every connection the store opens sets `autoinstall_known_extensions` and
  `autoload_known_extensions` to false, so a missing function fails with
  DuckDB's error instead of a network fetch. The store test suite runs with
  those settings, which is how a function from an extension that was not
  built is caught.
- A prefix that already holds this version (from a CI cache) is used as is.
- `vallis_link_duckdb_private(<target>)` links the archives PRIVATE and hides
  their symbols from the target's exports, as `vallis_link_arrow_private` does.

Hidden static DuckDB cannot share symbols with the pip `duckdb` package's
copy on any platform, which is the clash oemmpa's `_duckdb_runtime.py` detected
on macOS. That module, its import-time check, `duckdb_available()`, and the
`DUCKDB_LINKAGE` build fact are removed. `duckdb_library_version()` stays.

Assumption: DuckDB 1.5.4's static build with hidden visibility works on the
three CI platforms and coexists with pip `duckdb` in one process whatever its
version, validate via the coexistence test (Testing, "New tests"), run
locally in stage 2 with pip `duckdb` 1.5.4 and with the newest 2.x, and in
CI on all three platforms with the newest pip `duckdb`, which the wheel test
jobs install.

### Libraries

- The core sources compile into `libvallis_chem` as module `mmpa` in
  `VALLIS_CHEM_MODULES`. `libvallis_chem` gains `OpenEye::OEMedChem`, and does
  not link DuckDB.
- `libvallis_chem_mmpa_store` is a new shared library: `src/mmpa_store/`,
  linking `libvallis_chem` PUBLIC and DuckDB through
  `vallis_link_duckdb_private`. It is installed, exported in the SDK's CMake
  package as its own target, and copied into the wheel beside
  `libvallis_chem`.
- `_mmpa_ext` links both libraries.
- Tests keep oemmpa's second compilation with the WizePairZ prefilter compiled
  out, as a test-only static library built from the mmpa core sources.

`scripts/check_wheel.py` (manifest and linking) and
`scripts/check_exported_symbols.py` learn the new library; the second checks
that no DuckDB symbol is exported from it.

### Registration

`mmpa` is added wherever `desalt` is registered (the list in the desalt
spec's "Build and packaging"), plus the store library's targets, the
`mol_mmpa` console script in both `pyproject.toml` files, and the DuckDB cache
in `.github/workflows/build-wheels.yml` beside the Arrow cache.

### Licensing

`src/mmpa/ring_perception.cpp` keeps its BSD-3-Clause header.
`THIRD_PARTY_NOTICES.txt` gains an RDKit entry and `LICENSES/` gains
`RDKit-BSD-3-Clause.txt` from oemmpa. DuckDB (MIT) gets an entry and its
license file, and so do the libraries DuckDB bundles into the core build, read
from the release's `third_party` notices. The `license` expression in both
`pyproject.toml` files gains `BSD-3-Clause` if it is not already present.

## C++ changes for the Python rebuild

oemmpa's Python `Analyzer` keeps state the C++ class lacks. That state moves
into C++, so the SWIG class can be the public one:

- `Analyzer` generates `molecule_N` IDs for molecules added without one, with
  the rules of oemmpa's `_facade.py` (never reusing an ID a caller gave).
  `Analyzer::AddMolecule` returns the external ID, generated or given, as
  oemmpa's Python did; oemmpa's C++ returned the internal ID.
- `Analyzer` looks up by external ID wherever Python did, starting with
  `GetStrippedNames(const std::string& external_id)`, and exposes its desalter
  as `GetDesalter()`.
- `Analyzer`'s constructor desalts salts with the bundled patterns, as
  oemmpa's Python did. This changes the C++ default, which did not desalt;
  `ConfigureDesalting` still turns it off.
- `Analyzer` keeps each molecule's input SMILES before desalting, the
  `LoadReport` of every load, and the property names, which Python's
  `AnalysisResult` held. `AnalysisResult`'s methods become `Analyzer`
  methods, as "Query and workflow API" below lists.
- `Analyzer::SaveTo(DuckDBStore&[, QueryOptions])` becomes
  `DuckDBStore::SaveAnalyzer(const Analyzer&[, QueryOptions])`, because the
  core library cannot depend on the store library. What it reads from the
  analyzer becomes public const accessors on `Analyzer`.
- `ConfigureFragmentation`'s 16 positional arguments with paired `set_*` and
  `clear_*` flags become one `FragmentationUpdate` struct of `std::optional`
  fields, which also holds `max_up_enumerations`. An empty optional leaves the
  setting unchanged. The two clearable bounds, `max_heavy_atoms` and
  `max_rotatable_bonds`, are `std::optional<int>`, where -1 clears the bound
  (no limit), as -1 already means no limit for `max_variable_heavies` in
  oemmpa 6.0.0; any other negative value is `std::invalid_argument`. Python's
  `configure_fragmentation(**kwargs)` leaves an omitted keyword unset and
  passes `None` as -1 for the two clearable bounds; `None` for any other
  keyword is a `TypeError`. The transactional behaviour (all or nothing) is
  kept. The per-field `SetFragmentation*` and `ClearFragmentation*`
  setters are removed, so there is one way to configure fragmentation.
- The C++ errors become Python exceptions. The extension's init block creates
  one Python class per C++ error type, reused if the block runs again, as in
  `grid.i` and `desalt.i`, reporting the module `vallis.chem.mmpa`. `MMPAError`
  derives from `Exception` and the others follow the C++ hierarchy.
  `std::invalid_argument` becomes `ValueError`, `std::out_of_range` becomes
  `KeyError`, and any other exception becomes `RuntimeError`. Every place
  oemmpa's Python turned a `RuntimeError` into a `ValueError` by matching its
  message gets the typed error from C++ instead;
  the API map lists those that change type.

## Query and workflow API

oemmpa's `analyze_dataframe` returns an `AnalysisResult` that wraps the
`Analyzer` and offers chainable queries. In vallis-chem `analyze_dataframe`
returns the `Analyzer`, and the query objects are C++ classes:

- `PairQuery` holds a shared, immutable pair list, the indices it selects,
  and the delta properties to export. `WithDelta`, `Improves`, `Decreases`,
  `Unchanged`, `WhereConstantMatches`, `WhereFromMatches`, `WhereToMatches`
  and `WhereVariablesMatch` each return a new `PairQuery` over the same list,
  so chaining copies indices, never pairs. A SMARTS is compiled once per call
  and matched once per distinct SMILES. `Size`, `Get` and `GetPairs` read it;
  Python adds `__len__`, `__iter__`, `__getitem__`, `to_dicts`,
  `to_dataframe`, `__arrow_c_stream__` and `_repr_html_`.
- `TransformQuery` holds transforms, optional statistics, a property, a
  direction and an aggregation: `WithStatistics`, `Improves`, `Decreases`,
  `Unchanged` and `Top` return new queries; `GetStatistics` reads them.
- `Objective` is a C++ struct (property name, direction, aggregation).
  oemmpa's `ObjectiveAnalysis`, a view that passed one objective to every
  call, is removed: the methods below take `objective` directly.
- `Selection`, which oemmpa converted into `RuleSelectionOptions`, and
  `RuleSelectionOptions` itself both become the one C++ struct
  `RuleSelection`.
- `OpportunityResult` becomes the C++ struct `Opportunity`.

oemmpa's `AnalysisResult` members map to `Analyzer` as follows. Two of them
would otherwise collide with existing names: `AnalysisResult.pairs` returned a
query while `Analyzer.pairs()` returned a list, so the query methods are named
`Query*`.

| oemmpa `AnalysisResult` | vallis-chem `Analyzer` (C++, then Python) |
|---|---|
| `pairs` (property) | `QueryPairs()`, `query_pairs()` -> `PairQuery` |
| `transforms` (property) | `QueryTransforms()`, `query_transforms()` -> `TransformQuery` |
| `series` (property) | `GetSeries(SeriesSelection)`, `get_series(...)` -> `SeriesList`; `SeriesQuery.filter(constant, cut_count, min_length)` becomes fields of `SeriesSelection`, which gains `constant` if it lacks it |
| `summary()` | `GetSummary()`, `get_summary()` -> `AnalysisSummary` with `to_dict()` |
| `generate(source, ...)` | `Generate(source, GenerateOptions)`, `generate(source, **kwargs)` -> `GeneratedProductList` |
| `opportunities(source, ...)` | `FindOpportunities(source, OpportunityOptions)`, `find_opportunities(source, **kwargs)` -> `Opportunity` |
| `objective(...)` | removed; pass `objective=` to `query_transforms`, `generate` and `find_opportunities` |
| `save(path, ...)` | `save(path, **kwargs)` in `%pythoncode`: opens a `DuckDBStore` and calls `SaveAnalyzer` |
| `analyzer`, `load_report`, `molecule_smiles`, `property_names` | the `Analyzer` itself, `GetLoadReport()`, `GetInputSmiles()`, `GetPropertyNames()` |

The `GenerateOptions` and `OpportunityOptions` structs take the keyword
arguments oemmpa's methods took, with the same defaults. Every public method,
property and field of every oemmpa Python class has a row in the API map,
which "Python API" below says how to check.

Every C++ struct that replaces an oemmpa Python dataclass or keyword set
(`KramerConfig`, `KramerResult`, `ExperimentalUncertainty`'s settings,
`Objective`, `RuleSelection`, `GenerateOptions`, `OpportunityOptions`,
`FragmentationUpdate`, `TransformStatistics`, `Prediction`, `Opportunity`,
`AnalysisSummary`) follows one rule:

- It has one public data member per field or keyword, with the same name.
  Types map as `float` to `double`, `int` to `int` (or `unsigned int` where
  oemmpa rejected negatives), `bool` to `bool`, `str` to `std::string`, a
  sequence of `str` to `std::vector<std::string>`, and `X | None` to
  `std::optional<X>`. Defaults are oemmpa's defaults.
- Aliases are dropped: `Selection.substructure_smarts` and `substructure`
  become `variable_smarts`, and an alias with a map row says so. String
  enumerations (`direction`, `aggregation`, `score`, `rule_view`,
  `alternative`) become C++ enums with CAPITAL_SNAKE_CASE enumerators;
  Python's keyword constructor accepts oemmpa's strings, including its
  aliases such as `"increase"`, and converts them.
- The checks oemmpa ran in `__init__` or `__post_init__` run in one
  `Validate()` member that throws `std::invalid_argument` with oemmpa's
  message. Every function that takes the struct calls it, so a struct built
  field by field from C++ is checked too.
- Python constructs it by keyword through a `%pythoncode` `__init__` that
  sets the fields and calls `validate()`, as `desalt.i` builds `Desalter`.
  Fields read and write by value.

## One copy of each piece

- **Threads.** oemmpa's `for_each_index` (per-worker state, one atomic cursor,
  the lowest-numbered worker's exception rethrown) and
  `ensure_thread_safe_mempool` move to `src/detail/thread_pool.h` beside
  `ParallelFor`. `ParallelFor`'s callers do not change.
- **Delta statistics.** One function in the core summarizes a list of deltas
  (count, mean, standard deviation, kurtosis, skewness, minimum, quartiles,
  median, maximum, paired t, p-value) with the arithmetic `DuckDBStore.cpp`
  uses today, which is the version checked against mmpdb. The store calls it,
  and so do the new `compute_transform_statistics` and
  `predict_transform_delta`, which replace `_analytics.py`.
  Assumption: the store's arithmetic gives the same values as oemmpa's
  `_aggregate_values` on oemmpa's test inputs (equal, or within 1e-12
  relative where Python's order of operations differs), validate via a test
  run on oemmpa 6.0.0 in stage 3 before the Python copy is dropped.
- **Kramer and uncertainty.** The Kramer overlay
  (`annotate_kramer_statistics`, `KramerConfig`, `KramerResult`) and
  `ExperimentalUncertainty` move to C++. A Kramer result is an optional
  `kramer` field on `TransformStatistics` and `RuleEnvironmentStatistics`,
  which replaces oemmpa's six `Uncertainty*` wrapper types and their
  attribute delegation. The `model=` hook (`TransformEffectModel`, with
  `AnalyticKramerModel` its only implementation) is removed. The quantiles SciPy supplied (Student t and normal, and their
  distribution functions) are computed from the core's
  `regularized_incomplete_beta` and `std::erfc`. SciPy becomes a test
  dependency: tests compare the C++ quantiles with SciPy's to 1e-10 relative,
  and oemmpa's Kramer reproduction tests pin the published values.
- **Readers.** The SMILES-file reader (Python `_smiles_file.py` and the
  store's C++ reader) and the CSV property reader (the CLI's Python reader and
  the store's C++ reader) each become one C++ reader in the core, used by
  `Analyzer`, the store and the CLI. Row errors keep oemmpa's line numbers and
  messages.
- **Queries.** `PairQuery` and `TransformQuery` filtering and ranking, rule
  environment selection, and `predict_query_property_delta` move to C++. In
  oemmpa they loop in Python with an OEChem call per pair.
- **Desalter.** The CLI's own desalter builder goes; it uses `Analyzer`'s.
- **Molecular weight.** `calculate_molecular_weight` is removed; it
  duplicates `vallis.chem.descriptor`.
- **Rule environments.** `RuleSelectionOptions` becomes the C++ struct
  `RuleSelection`. `RuleEnvironmentMatch`, which paired a statistics row with
  a Python reference to its store, becomes the plain
  `RuleEnvironmentStatistics`; its `supporting_pairs()` becomes
  `DuckDBStore::GetPairsForRuleEnvironment(rule_environment_id)`.
- **Tables.** `MatchedPairList`, `TransformList`, the statistics lists and the
  series result lists export `__arrow_c_stream__` through
  `src/detail/arrow_export.cpp`, as fingerprint batches do. `to_dataframe`
  goes through that export. `to_dicts` keeps oemmpa's single crossing
  (`matched_pair_dicts`, `series_row_dicts`). One helper serves every
  collection's `_repr_html_`.

## Python API

The SWIG classes are the public classes. `%extend` and `%pythoncode` add what
oemmpa's facade added: keyword constructors and methods, `property_delta`,
`to_dict`, `to_dicts`, `to_dataframe`, `apply_transform`, `__repr__` and
`_repr_html_`. Requests and options that oemmpa built as Python dataclasses
and converted with `to_raw()` are the SWIG structs, constructed by keyword.

Python method names are the C++ names through the rename rule, so oemmpa's
facade names that differed from C++ change (`pairs` becomes `get_pairs`,
`summary` becomes `get_summary`, `add_molecules_from_file` becomes
`add_molecules_from_smiles_file`). Where oemmpa returned a dict or a JSON
string (`summary`, `fragment_options`), the method returns the SWIG struct,
which has `to_dict()`. Enumerators are CAPITAL_SNAKE_CASE in C++ and keep
those names in Python. Series results are the C++ `*Result` structs, which
carry their metadata (`query_used`, `evidence`, `nodes`); `SeriesSelectionOptions`
becomes the SWIG `SeriesSelection`.

What stays in Python is what SWIG does not express well, as the decision
record allows: `analyze_dataframe` and `analyze`, `open` and `open_store`, the
pandas and polars adapters (lazy imports), the R-group helpers (RDKit, lazy),
and the CLI.

Results are read by value
(`decisions/2026-11-18-python-reads-result-fields-and-options-by-value.md`).
oemmpa's existing `view._owner` pins on the three request types stay.

The GIL is released for every method that analyzes, saves, reads the store,
queries or computes statistics over a collection: oemmpa's eleven
`%threadallow` methods under their new names, plus the C++ code that replaces
Python loops. `tests/python/mmpa/test_mmpa_gil_release.py` checks the list.

Importing `vallis.chem.mmpa` does not import `openeye.oechem`, pandas, polars,
RDKit or SciPy.

The API map is checked by `tests/python/test_api_map.py`, which is
generalized to read every `*-api-map.tsv` under `docs/hyperpowers/specs/` with
its module list, so the oefp and mmpa maps share one checker. The checker
learns three things the mmpa map needs: a Python destination may be a
method (`vallis.chem.mmpa.Analyzer.get_pairs`), resolved as a module path
followed by attributes; C++ method destinations are checked with
`scripts/migration/api_inventory.py --methods`; and the inventory lists static
data members (`DuckDBStore::SCHEMA_VERSION`). `internal` rows whose
destination is under `src/detail/` are checked to exist as text in that
directory.

That check only covers names the map lists. Completeness is checked the way
the oefp port did it (`docs/migration/oefp-inventory.tsv` and
`tests/migration/test_oefp_inventory.py`): `docs/migration/oemmpa-inventory.tsv`
is a committed inventory of oemmpa 6.0.0's public C++ names
(`api_inventory.py --methods` over its headers, plus the public data members
of its structs and classes) and Python names (every name in `__all__`, and
every public method, property, dataclass field and public instance attribute
of each public class), and
`tests/migration/test_oemmpa_inventory.py` fails when an inventory entry has
no map row. The inventory is generated once in stage 1 by a committed script
run against the oemmpa export.

## CLI

`mol_mmpa` is oemmpa's CLI on the rebuilt API: argparse, the same
subcommands, options, outputs and exit codes (`build`, `rgroup2smarts`,
`list`/`summary`, `series`, `series-rank`, `series-similar`,
`series-network`, `refresh-stats`/`stats`, `predict`, `generate`). It becomes
the package `vallis.chem.mmpa.cli`, split by command group as `mol_doctor` is.
`python -m vallis.chem.mmpa.cli` runs it.

## Build order

One plan in six stages.

1. **Import.** One commit copies oemmpa's headers, sources, interface file,
   Python package, tests, fixtures, parity files and benchmarks to their new
   paths unchanged, naming `oemmpa@9a6e2e1`. Before it, build that commit in a
   temporary export and record its test results with
   `scripts/migration/run_tests.sh` as `docs/migration/baseline-oemmpa.tsv`,
   with the OpenEye version and any failing test by name. A test that fails
   there is expected to fail the same way after the port and goes in
   `BACKLOG.md`.
2. **C++ port.** The rename; `VallisDuckDB.cmake` and the store library;
   OEMedChem; the C++ tests passing under their new names.
3. **C++ consolidation.** Threads, statistics, readers, Kramer and
   uncertainty, queries, the Analyzer state from "C++ changes for the Python
   rebuild", `SaveAnalyzer` and `FragmentationUpdate`. Each is test-first, and
   each moves oemmpa's Python tests for that behaviour to C++ or keeps them
   for stage 4.
4. **SWIG and Python.** `swig/mmpa.i` with the rename rule and exceptions,
   then the Python API area by area: analyzer and results; statistics and
   Kramer; store and queries; series; dataframes, display and Arrow. The
   API map test passes at the end of this stage.
5. **CLI, parity and benchmarks.**
6. **Documentation, version and retirement.** README, CHANGELOG, BACKLOG,
   decision records and `vrzn bump minor` to 0.7.0, then the oemmpa commits.

## Testing and acceptance

### Disposition of oemmpa's tests

oemmpa has about 664 C++ and 885 Python test definitions. The baseline is
written by `scripts/migration/check_manifest.py --emit-baseline` from the
stage 1 results. Every baseline test gets one row in
`docs/migration/disposition-mmpa.tsv`, in the format of
`disposition-fingerprint.tsv`: destination `chem` with the replacing test IDs
and the stage that delivers them, or `removed` with a reason. A test whose
behaviour moved to C++ names its C++ replacement and gives the reason
`moved to C++`; a test rewritten against the new Python API gives
`rewritten`. `check_manifest.py` learns the `oemmpa` source, and checks at the
end of each stage that every row due by then has passing replacements. Tests
that only exercised removed machinery are removed: the DuckDB version floor,
the shared-library runtime check, `test_build_configuration.py`'s oemmpa
build options, and `test_docs_*.py` for the Sphinx pages.

### New tests

- C++: generated IDs, external-ID lookups, the desalting default,
  `FragmentationUpdate` (each field, clearing, all or nothing),
  `SaveAnalyzer`, the per-worker-state thread pool, the shared delta
  statistics against the stage 3 reference values, the t and normal
  quantiles against SciPy values stored in a fixture, and the shared readers'
  row errors.
- Python: each exception's class and `__module__`, and that exception classes
  survive re-import; `__arrow_c_stream__` on each collection, read by pyarrow
  and polars; `to_dataframe` equal to the old `to_dicts`-based frame; import
  does not load `openeye.oechem`, pandas, polars, RDKit or SciPy; importing
  pip `duckdb` before `vallis.chem.mmpa` and then writing and reading a store
  works, and so does importing it after; a store built by oemmpa 6.0.0 (a
  committed fixture) opens and reads with the same results oemmpa gave.
- Store compatibility in the other direction is checked once, locally, by
  `scripts/migration/check_store_compat.py`: it builds a store with
  vallis-chem from the parity fixture and reads it with oemmpa 6.0.0 from the
  stage 1 export, each in its own virtual environment, and compares the
  summary, pairs and rule-environment statistics both read. It runs at the
  end of stage 4 and again before stage 6; its output goes in the commit
  message that adds it.
- The alias-cache test loads `_mmpa_ext` from the cache and analyzes one pair.

### Parity

oemmpa's mmpdb and RDKit parity suite passes with its fixtures and golden
store tables unchanged. It runs in the worktree's `.venv` with mmpdb and RDKit
installed. Assumption: the mmpdb and RDKit versions oemmpa's parity suite
was last run with install on Python 3.13 on macOS arm64, validate via
installing them in stage 1 and running oemmpa's own suite as part of the
baseline.

### Performance

`benchmarks/mmpa/` keeps oemmpa's stage benchmark and store-query
benchmark. Their corpus defaults to the committed public fixture
`tests/data/mmpa/surechembl_headtohead.smi`; a larger corpus can come from a
Parquet file named by `VALLIS_MMPA_BENCHMARK_PARQUET`. oemmpa's default path
into a personal Downloads folder and its guard token naming a proprietary
dataset are not ported, and the acceptance `rg` check below looks for both.

The comparison: a Release build of vallis-chem and a Release build of oemmpa
6.0.0 (the stage 1 export) run the stage benchmark on the committed fixture
on the same machine, with `VALLIS_MMPA_ANALYZE_THREADS` and
`OEMMPA_ANALYZE_THREADS` set to 1 and then to 8, five runs of each build per
setting, alternating builds, after one discarded warm-up run of each. For
each of the analyze, save and store-read stages, the vallis-chem median must
be at most `max(1.03 × median_oemmpa, max_oemmpa)`, where `max_oemmpa` is the
slowest of oemmpa's five runs. The script that runs this is
`benchmarks/mmpa/compare_oemmpa.py`; it prints every run's timings and the
verdict, and its output goes in the stage 5 commit that records the result.
It runs at the end of stage 5. Each C++ change in stage 3 that replaces a
Python loop records its own before-and-after timing in its commit message.

### Acceptance of vallis-chem 0.7.0

- The full C++ and Python suites, the parity suite and
  `check_manifest.py` pass from a clean build directory.
- A wheel builds locally, and `scripts/check_wheel.py manifest` and `linking`
  and `scripts/check_exported_symbols.py` pass on it.
- `scripts/lint_cpp.sh`, ruff and mypy pass.
- No code under `include`, `src`, `swig`, `python`, `scripts`, `tests` or
  `benchmarks` imports or calls oemmpa, except `check_store_compat.py`,
  `compare_oemmpa.py`, the benchmark and parity harnesses that run oemmpa as
  the other tool, and the migration tooling that has to name its source.
  Prose that names oemmpa (a comment explaining a behaviour kept for parity,
  an error message oemmpa also gave), the `oemmpa_schema_version` column,
  the benchmark report's oemmpa tool labels and the parity tables may stay.
  The lines this port adds contain no `/Users/` path, apart from
  the string `test_compare_oemmpa.py` asserts is absent, and no file under
  those directories contains the value of `PROPRIETARY_TOKEN` in oemmpa's
  `benchmarks/corpus.py`.
- The performance comparison passes.
- `build-wheels.yml` passes on every platform. This needs a push, which waits
  for the user's approval; no Windows build can run locally.

### Acceptance of oemmpa 6.1.0

- Every version location in its `vrzn.toml` says 6.1.0, and its full suites
  pass.
- `import oemmpa` emits exactly one `DeprecationWarning`, whose text names
  `vallis.chem.mmpa` and points to the API map, and the `oemmpa` CLI prints
  the same notice to stderr once per run. Everything else behaves as in
  6.0.0.
- A wheel built locally installs into a fresh virtual environment, where the
  import, the warning and one analysis are checked.
- Work stops there. The user approves the push, and then the tag and PyPI
  release, after vallis-chem 0.7.0 is installable.

## Documentation

- README: an `mmpa` section with Python, C++ and CLI usage, the four methods,
  statistics and Kramer uncertainty, the store, series queries, and a short
  migration table from oemmpa pointing to the API map; `mmpa` in the module
  lists.
- CHANGELOG: 0.7.0 names oemmpa 6.0.0 (commit `9a6e2e1`) as the source and
  lists the Python API changes, the new C++ desalting default, the removed
  names and the store library.
- `BACKLOG.md`: the memory pool guard for fingerprint and descriptor; the
  oemmpa line in the desalt section is removed, since this port does it.

## Retiring oemmpa

oemmpa is on PyPI, so it retires as oedesalt does. Version 6.1.0 is 6.0.0
plus a `DeprecationWarning` on import, a notice from the CLI, and a README
notice, all naming `vallis.chem.mmpa`; the README notice links the API map.
Existing code and stores keep working. The commits are made locally in the
oemmpa repository; publishing waits for vallis-chem 0.7.0 to be installable.

## Decisions

- **oemmpa becomes `vallis::chem::mmpa`, and only the OE branding goes from
  the C++ names.** `OEMMPAError` becomes `MMPAError`; classes and methods keep
  their names. Rejected: a longer module name such as `matched_pairs`, which
  matches no name users know. Recorded in
  `decisions/2026-12-24-oemmpa-becomes-vallis-chem-mmpa.md`.
- **The DuckDB store is a library of its own.** The user chose this.
  `libvallis_chem_mmpa_store` holds `DuckDBStore` and DuckDB; the analysis
  code is in `libvallis_chem`. Rejected: DuckDB inside `libvallis_chem`,
  which adds roughly 75 MB to every install and every vallis-bio build;
  leaving the store out, which drops a feature oemmpa users have. The cost is
  a second shared library in the wheel and the SDK, and `SaveTo` moving to
  the store. Recorded in
  `decisions/2026-12-24-the-mmpa-store-is-a-library-of-its-own.md`.
- **DuckDB is a private static library built from source.** It follows the
  Arrow decision: pinned, hidden symbols, cached in CI. Rejected: oemmpa's
  mix of shared DuckDB on Linux and Windows and static on macOS with a runtime
  check for the pip `duckdb` clash, which keeps the clash on two platforms
  and needs a DuckDB installation to build. The cost is a DuckDB build in CI
  and choosing DuckDB upgrades ourselves. Recorded in
  `decisions/2026-12-24-duckdb-is-a-private-static-library-built-from-source.md`.
- **Python uses the SWIG classes.** The user chose this over keeping
  oemmpa's facade, so mmpa follows the existing decision record and needs no
  exception to it. The cost is moving the facade's state and loops into C++
  and rewriting most Python tests against the new API.
- **Statistics, Kramer and queries are C++.** Rejected: keeping them in
  Python over the SWIG classes, which keeps two statistics implementations
  and SciPy as a runtime dependency, and leaves per-pair Python loops in the
  query path. The cost is C++ quantile functions that tests must hold to
  SciPy's values. Recorded in
  `decisions/2026-12-24-mmpa-statistics-kramer-and-queries-are-c.md`.
- **Analyzer desalts by default in C++.** Rejected: keeping the default in
  Python only, which would make C++ and Python analyses of the same input
  differ.
- **Stores keep `oemmpa_schema_version`.** Rejected: renaming the column,
  which would need a migration on open and break opening vallis-chem stores
  in oemmpa during the transition.
- **The CLI is `mol_mmpa`.** It sits beside `mol_doctor`. Rejected: keeping
  `oemmpa`, which would clash with the retiring package's own script.
- **oemmpa retires through a release that warns**, as oedesalt does.
- **A lookup that finds nothing raises `KeyError`, as in oemmpa.** The user
  chose this on 2026-12-26. C++ throws `std::out_of_range` for an unknown key
  (an unknown transform in `predict_transform_delta`, a property
  `ExperimentalUncertainty` does not cover), and the extension maps
  `std::out_of_range` to `KeyError`. Rejected: letting it become
  `RuntimeError` and noting the type change in the API map, which breaks
  callers that catch `KeyError`.
- **`find_opportunities` returns one `Opportunity`, as oemmpa's
  `opportunities` returned one `OpportunityResult`.** The user chose this on
  2026-12-27. C++ `Analyzer::FindOpportunities` returns `Opportunity`, and
  there is no `OpportunityList`. Rejected: a list that always holds one
  element, which would make every caller and ported test index `[0]`.
- **The 0.7.0 acceptance checks oemmpa use, not every mention of the name,
  and checks `/Users/` paths only in the port's files.** The user chose this
  on 2026-12-30. Stage 5 found about 580 prose mentions of oemmpa in 132
  files (comments explaining parity, the benchmark report's tool labels, the
  parity tables) and none that imports it outside the allowed scripts; and
  `/Users/` paths only in older fingerprint and descriptor files outside this
  port, which BACKLOG.md records. Rejected: scrubbing every mention, which
  churns reviewed code and hides why parity choices were made; scrubbing only
  the shipped code; fixing the older files in this port.
- **The port releases as 0.11.0, after main is merged into the branch.** The
  user chose this on 2026-12-30. While the port ran, main released 0.7.0
  through 0.10.0, and merging main into the branch conflicted in 18 files,
  among them the CMake files, the wheel workflow and the wheel and symbol
  checks. Every "0.7.0" in this spec reads 0.11.0. A new task merges main and
  re-runs the stage 5 checks before the documentation task, so the version
  bump, the changelog and the wheel run are written against main's files.
  Rejected: writing 0.11.0 now and resolving the conflicts at finish, which
  leaves the documentation and wheel tasks working on stale files and the
  final review looking at code never tested on top of main.
- **mmpa follows main's container rule and keeps iteration fast with its own
  `__iter__`.** The user chose this on 2026-12-30. Main defines
  `SWIG_NO_EXPORT_ITERATOR_METHODS` in every `.i` file, because a SWIG
  iterator points into the vector's buffer and an append or resize leaves it
  dangling. Adopting the define alone doubled Python iteration of mmpa lists
  (30,476 pairs: 28.7 ms to 55.3 ms), against the performance rule. So every
  mmpa list also gets an `__iter__` that copies the elements out in one C++
  call and holds no C++ iterator, and is no slower than the SWIG iterator was.
  Rejected: the define alone, which breaks the performance rule; keeping
  mmpa's iterators, which keeps the dangling-iterator bug main fixed.
- **mmpa lists iterate in growing blocks, so reading the start of a list
  stays cheap.** The user chose this on 2026-12-30, after the Task 34 review.
  Decision 14's `__iter__` copied the whole list in one C++ call before
  yielding anything: full iteration of 30,476 pairs fell from 28.7 ms to
  14.3 ms, but `next(iter(pairs))`, `islice(pairs, 20)` and every notebook
  preview rose from microseconds to about 14.6 ms. `__iter__` is now a
  generator that copies the list in blocks, one C++ call per block, and holds
  no C++ iterator between blocks. Decision 14 otherwise stands. Appends made
  during iteration are seen, as with a Python list. Rejected: making only the
  notebook preview read by index, which leaves every early exit copying the
  whole list; keeping the one-call copy, which breaks the performance rule
  for partial reads.
- **mmpa gets a page on main's documentation site.** The user chose this on
  2026-12-30, during Task 31. Main added a Sphinx site (`docs/site`) after this
  spec was written, and its README's "Adding a module" asks every module for a
  page there. mmpa follows that rule: `docs/site/python/mmpa.rst`, `mmpa` in
  `PYTHON_MODULES` in `docs/site/conf.py`, and its entries in
  `docs/site/index.rst` and `docs/site/python/index.rst`. The out-of-scope
  line about oemmpa's own Sphinx pages still holds: they are not ported, and
  the README section stays. Rejected: the README alone with a BACKLOG entry,
  which leaves mmpa the only module without a site page.
- **The port releases as 0.12.0, after main's 0.11.0 is merged into the
  branch.** The user chose this on 2027-01-01, during Task 33. While Task 33
  ran, main merged the cluster port and released it as 0.11.0 (b8fa014), the
  version decision 13 gave this port. Main is merged into the branch again
  now, the branch moves to 0.12.0 with `vrzn`, its CHANGELOG entry goes above
  main's 0.11.0 entry, and oemmpa 6.1.0's retirement notice names vallis-chem
  0.12.0. Decision 13 otherwise stands. Rejected: merging main only at
  finish, which leaves the final review and the wheel run on code that differs
  from what lands on main.
- **The port fixes main's Windows annotation crash.** The user chose this on
  2027-01-01, during Task 33. The wheel test step on Windows dies with no
  traceback at
  `tests/python/annotation/test_attach_resolve.py::test_resolution_outlives_the_set_and_the_molecule`,
  on main (b8fa014) as on this branch, and the crash stops every later test,
  mmpa's included. The fix is made on this branch, with its own test, so the
  wheels can pass on every platform. Rejected: fixing it on a separate branch
  off main, and recording it in BACKLOG with the Windows tests unverified.
- **The port also makes main's cluster and distance tests pass in the wheel
  test environment.** The user chose this on 2027-01-01, during Task 33, after
  main's 0.11.0 was merged. 17 of main's cluster tests import scikit-learn,
  which the wheel test environment does not install, and fail instead of
  skipping; they get narrow `pytest.importorskip("sklearn")` skips, as the
  mmpa tests got for RDKit. The 4 `test_golden[distance.rocs.*]` cases differ
  from their golden values by up to 1.7e-3 on a build of main alone; the cause
  is found and fixed on this branch, in the code or in the golden data and its
  tolerance, whichever is wrong. Rejected: marking the ROCS cases xfail with a
  BACKLOG entry, which leaves the discrepancy unexplained; leaving main's tests
  alone, which keeps the wheel test step failing on every platform.
- **Main's release fixes replace decision 18 and most of decision 19.** On
  2027-01-01, during Task 33, main merged `release-fixes` (d7b0294), which
  skips its scikit-learn comparisons, compares golden results away from macOS
  on arm64 with a tolerance (1e-2 for ROCS), fixes its Windows tests and stops
  loading OpenEye globally. Its wheel run (53234845400, d8e2dfd) passed on
  every platform, with
  `test_resolution_outlives_the_set_and_the_molecule` passing on Windows.
  Main is merged into the branch again, and main's version wins wherever it
  and round 7 fix the same test. The branch keeps what main lacks: the header
  constants as `inline constexpr const char*`, and the ROCS tolerance of 5e-3
  on macOS on arm64, where the Python 3.13 wheel of openeye-toolkits 2026.1.0
  ships another OEShape build that moves up to 6 of 780 values by up to
  1.7e-3. No crash fix is made on this branch; if the next wheel run crashes
  on Windows at that test, decision 18 applies again. Rejected: keeping round
  7's scikit-learn skips beside main's, which duplicates them.
