# Fingerprint Integration (Phase 1) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-17-fingerprint-integration-design.md` (with `docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv`, which is authoritative for every oefp name)

**Goal:** Move all of oefp into vallis-chem as `vallis::chem::fingerprint`, `descriptor` and `similarity`, rename `MolIO`/`MolHealth` to `io`/`health`, build batches from io readers in parallel with row identity, and read and write Arrow/Parquet tables in io on a private static Arrow.

**Architecture:** Every module compiles into the one shared `libvallis_chem`; each module has its own SWIG extension in `python/vallis/chem/`. Arrow C++ is linked statically with hidden symbols and crosses every boundary as an `ArrowArrayStream` (`io::ArrowStream` in C++, `__arrow_c_stream__` in Python). Batches are built by one reader thread feeding a bounded queue of numbered chunks to a set of worker threads, with the calling thread collecting chunks in input order.

**Tech Stack:** C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye Toolkits (shared, from the `openeye-toolkits` wheel), Apache Arrow C++ (static), GoogleTest, pytest, numpy.

## Global Constraints

- Work happens in the worktree `.worktrees/fingerprint-integration` on branch `fingerprint-integration`, created from `main` at or after the commit carrying this plan.
- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, cmake-openeye v1.3.0, OpenEye linked as shared libraries from the `openeye-toolkits` wheel. (Correction (2026-12-18), decision "Whole library C++20": the plan first said C++17, but Arrow 23 and later need C++20 in every file that includes Arrow headers. The whole of `libvallis_chem` builds as C++20, and the Linux CI jobs compile with gcc-toolset-13; Task 5 makes both changes.)
- Every module compiles into the one shared library `libvallis_chem`; each module has its own SWIG extension in `python/vallis/chem/`.
- Python environment: the worktree's own project-local `.venv`. Test-only packages (pytest, pyarrow, polars, RDKit, SciPy, scikit-learn) go into `.venv`, never into a global environment.
- oefp (`/Users/johnss51/Development/cpp/oefp`, commit `df00397`, version 0.3.0) stays unmodified apart from the archive note in its README (Task 27). Read it at `df00397` (`git -C /Users/johnss51/Development/cpp/oefp show df00397:<path>`); its working tree has untracked files that are not imported.
- Naming: C++ classes and methods PascalCase, free functions lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case; standard-library protocol names (`begin`, `end`, iterator operators, `size` on container-like types) keep their spelling. Python is PEP 8; each `.i` file applies `%rename("%(undercase)s", %$isfunction, %$ismember)`.
- All `OE`/`OEFP` prefixes and the `Mol` prefix are dropped from vallis-chem's own names; OpenEye's own types and functions keep theirs. Macros are `VALLIS_<MODULE>_*`; oefp's `OEFP_*` CMake options fold into `VALLIS_CHEM_*`.
- Module layout: `include/vallis/chem/<m>.h` (umbrella), `include/vallis/chem/<m>/...`, `src/<m>/...`, `swig/<m>.i`, `python/vallis/chem/<m>/__init__.py`, extension `_<m>_ext` with proxy `_<m>.py`, `tests/cpp/<m>/`, `tests/python/<m>/`, `benchmarks/<m>/`, for `<m>` in `io health fingerprint descriptor similarity`.
- Tooling: clang-format and clang-tidy cover `health`, `fingerprint`, `descriptor`, `similarity` (io stays excluded); ruff and mypy cover all Python.
- Tests: GoogleTest for C++, pytest for Python. Test runs for acceptance use `bash scripts/migration/run_tests.sh <worktree> build/debug` and are judged by `scripts/migration/check_manifest.py`.
- `threads = 0` means `max(1, std::thread::hardware_concurrency())`; `BuildOptions` defaults are `threads = 0`, `chunk_size = 256`, `on_error = OnError::SKIP`.
- Arrow tables: one row per molecule, first columns `record_index` (uint64) and `title` (large_string); metadata keys `vallis.format_version`, `vallis.schema_id`, `vallis.descriptor_schema_json`, `vallis.fingerprint_spec_json`; `TableOptions{compression = ZSTD, parquet_row_group_size = 65536}`.
- No `arrow::` or `parquet::` type in any public header; the SDK ships no Arrow headers.
- Every commit passes `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` with `hits: 0`, and carries no attribution lines.
- Minor review findings go to `BACKLOG.md` unless the fix is one line.
- **Merge-expected files:** `CMakeLists.txt`, `swig/CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `BACKLOG.md`, `python/vallis/chem/__init__.py`, `docs/migration/disposition-fingerprint.tsv`, `THIRD_PARTY_NOTICES.txt`

## Review Focus

- An input file with zero records: `from_reader` returns an empty batch that keeps its spec or schema, and `to_arrow`/`write_table` of it produce a valid zero-row table that round-trips (Tasks 19, 23).
- A reader that was partly consumed before `from_reader`: the build starts at the reader's current position and record indices continue from the reader's count rather than restarting at 0 (Task 19).
- A Python iterable yielding something that is not an `OEMolBase` (a SMILES string, `None`): `TypeError` naming the item's position, whatever `on_error` says, because it is a calling error, not a bad record (Task 20).
- Ctrl-C during a long `from_reader` with the GIL released: `KeyboardInterrupt` within about one chunk's compute time, with worker threads joined (Tasks 19, 20).
- Molecules with empty or repeated titles: the title column holds `""` (not null) and duplicates unchanged; record indices stay unique (Task 16).

## Grounding

- Naming and namespaces today: `include/vallis/chem/MolIO/pipeline.h:13-65` (namespace, snake_case free functions that become `vallis::chem::io`), `include/vallis/chem/MolHealth/assessment.h:25-46` (PascalCase methods).
- Error handling: `include/vallis/chem/MolIO/exceptions.h:11-29` (`io::Error`, `FormatError`, `FileError`); one summary warning instead of a throw: `src/MolIO/pipeline.cpp:153-176` (`warn_rejected` with `OESystem::OEThrow.Warning`).
- Reader status and resynchronization: `include/vallis/chem/MolIO/read_status.h:16-40`, `src/MolIO/oechem_handler.cpp:190-245`; the lenient SDF behavior: `tests/cpp/MolIO/test_read_status.cpp:172-215`.
- C++ test shape: `tests/cpp/MolIO/test_read_status.cpp:172-215` (TEST with documented behavior); test target per module: `tests/cpp/MolHealth/CMakeLists.txt:1-31` (`vallis_chem_molhealth_tests`, private include of `src/<module>`).
- Python test shape: `tests/python/MolIO/test_cube.py:1-30` (class-grouped pytest, imports inside tests, fixtures from `conftest.py`); SDK path tests: `tests/python/test_sdk.py:1-30`.
- Module source lists and the one library: `CMakeLists.txt:128-200` (`VALLIS_CHEM_MODULES`, `VALLIS_CHEM_<Module>_SOURCES`, `add_library(vallis_chem SHARED ...)`); SDK staging: `CMakeLists.txt:279-365`.
- One SWIG extension per module: `swig/CMakeLists.txt:56-100` (`openeye_add_swig_module`, `OUTPUT_NAME _<Module>_ext`); interface file shape and exception mapping: `swig/MolHealth.i:1-45`.
- Python re-export of a SWIG module: `python/vallis/chem/MolHealth/__init__.py:1-40`; runtime preparation of extensions: `python/vallis/chem/__init__.py:14-18` (`_prepare(__name__, ..., ["_MolIO_ext", "_MolHealth_ext"])`).
- Migration manifests: `scripts/migration/check_manifest.py:1-60` and `scripts/migration/run_tests.sh:1-40`; formats in `docs/migration/baseline-oeio.tsv:1-3` and `docs/migration/disposition.tsv:1-3`.
- oefp patterns to carry: `ParallelFor` in oefp `src/thread_pool.h:16-84`; Arrow conversion in oefp `src/descriptor_arrow.cpp`; numpy views from buffer addresses in oefp `python/oefp/_views.py`; CSR row offsets in oefp `include/oefp/sparse_batch.h:66-94`.
- Arrow build from source, the C Data Interface, PyCapsule export: none: no existing pattern in either repository.
- Version macros: `include/vallis/chem/MolIO/version.h:1-8` (`VALLIS_CHEM_VERSION_*`, managed by vrzn).

---

## Stage 0: Baseline

### Task 1: Worktree environment, baselines and the disposition manifest

**Risk tier:** high — `check_manifest.py` produces the migration verdict every stage's verification trusts

**Depends on:** none

**Files:**
- Create: `docs/migration/baseline-oefp.tsv`, `docs/migration/baseline-vallis-chem-0.1.tsv`, `docs/migration/disposition-fingerprint.tsv`
- Modify: `scripts/migration/check_manifest.py` (`STAGES = range(1, 5)` at line 74 becomes `range(1, 8)`, the diagnostic at lines 334-335 becomes `stage must be 1-7`, and the docstring and `--help` text name oefp and vallis-chem as baseline sources)
- Test: `tests/migration/test_check_manifest.py`

**Interfaces:**
- Produces: `docs/migration/disposition-fingerprint.tsv` with the existing columns `source old_test_id destination new_test_ids stage reason`; `source` is `oefp` or `vallis-chem`; `destination` is `chem` or `removed`; `stage` is the plan stage (2 to 7) by whose end the new IDs must exist. Later tasks read it with `check_manifest.py --baseline docs/migration/baseline-oefp.tsv --baseline docs/migration/baseline-vallis-chem-0.1.tsv --disposition docs/migration/disposition-fingerprint.tsv --repo chem --through-stage <N> --results build/debug/results`.

- [ ] **Step 1: Set up the worktree environment**

In the worktree: `uv venv --python 3.12`, then the README's installs (`README.md:60-121`): `openeye-toolkits>=2026.1` from OpenEye's index, `pytest click rich rich-click`, plus `numpy>=1.24 pyarrow polars rdkit scipy scikit-learn pytest-reportlog`. Copy the main checkout's gitignored `CMakeUserPresets.json` into the worktree unchanged (its paths use `${sourceDir}`). Configure, build and editable-install exactly as `README.md:95-121`.
Expected: `ctest --test-dir build/debug --output-on-failure` and `.venv/bin/python -m pytest tests/python -q` pass as on `main`.

- [ ] **Step 2: Record the vallis-chem baseline**

Run: `bash scripts/migration/run_tests.sh . build/debug` then `python3 scripts/migration/check_manifest.py --emit-baseline vallis-chem --results build/debug/results > docs/migration/baseline-vallis-chem-0.1.tsv`
Expected: one row per GoogleTest test and pytest node ID with its outcome; no aborted-run error.

- [ ] **Step 3: Record the oefp baseline**

Build oefp at `df00397` in a throwaway directory outside both trees, extracted with `git -C /Users/johnss51/Development/cpp/oefp archive df00397 | tar -x -C <dir>` so oefp's repository gains no worktree, with its own `uv` venv per its README. Run `run_tests.sh` against it and emit `docs/migration/baseline-oefp.tsv` with source `oefp`.
Expected: every oefp C++ and Python test listed with its outcome. A test that fails or errors keeps that outcome as its expected outcome and gets a `BACKLOG.md` line.

- [ ] **Step 4: Write the disposition manifest**

One row per baseline test. vallis-chem rows: destination `chem`, stage `2`, new IDs as renamed by Tasks 6 to 8 (Python node IDs change path from `tests/python/MolIO/` to `tests/python/io/` and `MolHealth` to `health`; GoogleTest suite names keep their names unless they contain `MolIO`, `MolHealth` or a renamed type). oefp rows: destination `chem` with stage `3` for C++ tests and `4` for Python tests, new IDs under the file placement in Task 10, suite and test names renamed by the API map; or `removed` with a reason. Remove, with that reason: tests of `api.py` wrapper internals that have no counterpart on the SWIG classes, tests of `distance_atom_pair_*`, tests of `topological_atom_pair_*` aliases, tests of oefp's own OpenEye runtime and alias loading, and `test_package_imports.py`/`test_public_api.py` (replaced by Task 17's API map test). Arrow tests (`test_descriptor_arrow.*`, `test_kallisto_batch_arrow.cpp`) get stage `6`.

- [ ] **Step 5: Add tests for the stage range and that the new manifest is well formed**

```python
def test_stages_five_to_seven_are_valid():
    # a disposition row with stage 7 is accepted; stage 8 is "invalid" with "stage must be 1-7"
    ...

def test_fingerprint_disposition_covers_both_baselines(tmp_path):
    # results that match every baseline outcome under its new ID, synthesized from the disposition,
    # make the check pass at --through-stage 7; nothing is undisposed, duplicate or invalid
    result = run_check(["--baseline", "docs/migration/baseline-oefp.tsv",
                        "--baseline", "docs/migration/baseline-vallis-chem-0.1.tsv",
                        "--disposition", "docs/migration/disposition-fingerprint.tsv",
                        "--repo", "chem", "--through-stage", "7",
                        "--results", str(synthesized_results(tmp_path))])
    assert result.returncode == 0
    for prefix in ("undisposed", "duplicate", "invalid"):
        assert prefix not in result.stdout
```

Existing tests of `check_manifest.py` (the stage 1-4 migration) keep passing: the old `docs/migration/disposition.tsv` uses stages 1-4, which stay valid.

Run: `.venv/bin/python -m pytest tests/migration/test_check_manifest.py -v`
Expected: PASS

- [ ] **Step 6: Commit**

```bash
git add docs/migration/baseline-oefp.tsv docs/migration/baseline-vallis-chem-0.1.tsv docs/migration/disposition-fingerprint.tsv scripts/migration/check_manifest.py tests/migration/test_check_manifest.py BACKLOG.md
git commit -m "test: record oefp and vallis-chem baselines and the fingerprint disposition"
```

### Task 2: Independent inventory of oefp's public API

**Risk tier:** low — a test-support script and data; no product code

**Depends on:** none

**Files:**
- Create: `scripts/migration/api_inventory.py`, `docs/migration/oefp-inventory.tsv`
- Test: `tests/migration/test_oefp_inventory.py`

**Interfaces:**
- Produces: `api_inventory.py cpp --include-root <dir> --namespace <ns> [--methods] [-I <dir>...]`, printing TSV rows `language kind name header` (`language` is `C++`) for every public class, struct, enum, nested type, type alias, free function (one row per name), comparison operator (`operator==(T, T)`), `extern`/`constexpr` constant and non-guard macro declared in a header under `<dir>`; with `--methods`, also one row per public method as `Class::Method`. Declarations come from `clang++ -std=c++17 -Xclang -ast-dump=json -fsyntax-only` over each header (with the OpenEye include directory on `-I`), not regular expressions. Macros do not appear in that AST, so they come from a second pass, `clang++ -std=c++17 -E -dD` over each header, keeping `#define`s whose line marker names a file under `<dir>` and dropping each header's include guard (the macro tested by its leading `#ifndef`). Names are written relative to `<ns>` (`--namespace vallis::chem` turns `vallis::chem::fingerprint::Batch` into `fingerprint::Batch`).
- Produces: `api_inventory.py python --source <file>`, printing one row `Python name oefp` per string in the literal `__all__` list of the given `__init__.py`, read with `ast.literal_eval` (nothing is imported).
- Task 17 and Task 25 reuse the `cpp` form over vallis-chem's new headers.

- [ ] **Step 1: Write the failing test**

```python
def test_every_oefp_public_symbol_has_a_map_row():
    inventory = read_tsv("docs/migration/oefp-inventory.tsv")
    mapped = {row["old"] for row in read_tsv(API_MAP)}
    missing = [r["name"] for r in inventory if normalize(r) not in mapped]
    assert missing == []

def test_map_has_no_row_without_an_inventory_entry():
    inventory = {normalize(r) for r in read_tsv("docs/migration/oefp-inventory.tsv")}
    assert [r["old"] for r in read_tsv(API_MAP) if r["old"] not in inventory] == []

def test_inventory_has_both_languages_and_the_version_macros():
    rows = read_tsv("docs/migration/oefp-inventory.tsv")
    assert sum(r["language"] == "Python" for r in rows) == 95      # oefp's __all__ at df00397
    assert {"OEFP_VERSION_MAJOR", "OEFP_VERSION_MINOR", "OEFP_VERSION_PATCH"} <= {r["name"] for r in rows}
```

`normalize` writes names in the map's `old` form: `OEFP::Name`, `OEFP::operator==(T, T)`, bare macro names; Python names as `oefp.<name>`. Both tests cover C++ and Python rows.

- [ ] **Step 2: Run it to verify it fails**

Run: `.venv/bin/python -m pytest tests/migration/test_oefp_inventory.py -v`
Expected: FAIL (inventory file missing)

- [ ] **Step 3: Implement `api_inventory.py` and generate `docs/migration/oefp-inventory.tsv` at `df00397`**

Extract the commit with `git -C /Users/johnss51/Development/cpp/oefp archive df00397 | tar -x -C <dir>`, then write `api_inventory.py cpp --include-root <dir>/include/oefp --namespace "" -I <OpenEye include dir>` followed by `api_inventory.py python --source <dir>/python/oefp/__init__.py` into the one TSV.

- [ ] **Step 4: Run the test**

Expected: PASS. If the inventory finds a symbol the map lacks, add its row to the API map with a disposition that follows the spec's rename rules and note it in the commit message; a symbol with no obvious destination is a plan conflict for your human partner.

- [ ] **Step 5: Commit**

```bash
git add scripts/migration/api_inventory.py docs/migration/oefp-inventory.tsv tests/migration/test_oefp_inventory.py docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv
git commit -m "test: inventory oefp's public API independently of the API map"
```

### Task 3: Benchmark dataset and oefp's numbers

**Risk tier:** low — benchmark scripts and recorded numbers

**Depends on:** Task 1

**Files:**
- Create: `benchmarks/fingerprint/dataset.md` (how the dataset is obtained, its checksum), `benchmarks/fingerprint/oefp_baseline.py`, `benchmarks/results/2026-12-fingerprint-integration.md` (baseline section only)

**Interfaces:**
- Produces: a fixed 100,000-molecule SDF at a path outside the repository named in `dataset.md` with its SHA-256; `oefp_baseline.py --sdf <path>` printing, for oefp at `df00397`: Morgan-2048 batch build time via Python read plus `from_molecules`; Mordred and RDKit batch build time; `pdist`/`cdist` time on fingerprint and descriptor batches (first 10,000 molecules for `pdist`); and parse-only time (read every record, no compute).

- [ ] **Step 1: Choose and record the dataset**

Unknown: the source of 100,000 drug-like molecules, validate via asking your human partner which internal or public set to use (for example the first 100,000 records of a ChEMBL SDF release), before Task 3 Step 2. Record source, extraction command and SHA-256 in `dataset.md`; the SDF itself is not committed.

- [ ] **Step 2: Run the oefp baseline on this machine**

Run: `<oefp-baseline-venv>/bin/python benchmarks/fingerprint/oefp_baseline.py --sdf <path>` (median of 3 runs each)
Expected: one line per measure; copy them into the results file's "oefp 0.3.0 baseline" table with machine, OS, commit and date.

- [ ] **Step 3: Commit**

```bash
git add benchmarks/fingerprint/dataset.md benchmarks/fingerprint/oefp_baseline.py benchmarks/results/2026-12-fingerprint-integration.md
git commit -m "bench: record the fingerprint dataset and oefp 0.3.0 baseline numbers"
```

## Stage 1: Arrow probe

### Task 4: Static Arrow build and the C Data Interface probe

**Risk tier:** standard — new build dependency and symbol-visibility rules

**Depends on:** none

**Files:**
- Create: `cmake/VallisArrow.cmake`, `tests/arrow_probe/CMakeLists.txt`, `tests/arrow_probe/probe.cpp`, `tests/arrow_probe/test_probe.py`, `scripts/check_exported_symbols.py`, `include/vallis/chem/io/detail/arrow_abi.h`
- Modify: `LICENSES/` (add `Apache-Arrow.txt` and the bundled dependencies' licenses), `THIRD_PARTY_NOTICES.txt`, `.gitignore`

**Interfaces:**
- Produces: `cmake/VallisArrow.cmake` defining the imported static targets `VallisArrow::arrow` and `VallisArrow::parquet` (an `ExternalProject` build of Arrow C++ at a pinned tag, with the options below) and a function `vallis_link_arrow_private(<target>)` that links both PRIVATE and adds `-Wl,--exclude-libs,ALL` on Linux. `include/vallis/chem/io/detail/arrow_abi.h` is Arrow's `cpp/src/arrow/c/abi.h` copied verbatim at the pinned tag (it carries its own `ARROW_C_DATA_INTERFACE` guard). `scripts/check_exported_symbols.py <library>` exits 1 and lists offenders when `nm` shows an exported symbol that demangles into `arrow::` or `parquet::` or names thrift, zstd, lz4, snappy or mimalloc.
- Arrow options: `ARROW_IPC=ON ARROW_PARQUET=ON ARROW_COMPUTE=OFF ARROW_ACERO=OFF ARROW_DATASET=OFF ARROW_JSON=OFF ARROW_CSV=OFF ARROW_FLIGHT=OFF ARROW_GANDIVA=OFF ARROW_S3=OFF ARROW_GCS=OFF ARROW_HDFS=OFF ARROW_JEMALLOC=OFF ARROW_MIMALLOC=ON ARROW_SIMD_LEVEL=NONE ARROW_RUNTIME_SIMD_LEVEL=MAX ARROW_WITH_ZSTD=ON ARROW_WITH_LZ4=ON ARROW_WITH_SNAPPY=ON ARROW_WITH_ZLIB=ON ARROW_DEPENDENCY_SOURCE=BUNDLED ARROW_BUILD_STATIC=ON ARROW_BUILD_SHARED=OFF CMAKE_POSITION_INDEPENDENT_CODE=ON CMAKE_CXX_VISIBILITY_PRESET=hidden CMAKE_VISIBILITY_INLINES_HIDDEN=ON`.

- [ ] **Step 1: Pin the Arrow release**

Unknown: the newest Apache Arrow release tag, validate via `git ls-remote --tags https://github.com/apache/arrow 'apache-arrow-*'`, before Task 4 Step 2. Record the tag in `cmake/VallisArrow.cmake` with a one-line comment giving the date it was chosen.

- [ ] **Step 2: Write the probe test**

`tests/arrow_probe/` is a standalone CMake project (it does not need OpenEye) that includes `cmake/VallisArrow.cmake` and builds `libvallis_arrow_probe` (shared) from `probe.cpp`, exporting only:

```cpp
extern "C" int vallis_probe_make_stream(struct ArrowArrayStream* out);   // 3 rows: record_index 0..2, title "a","b","",  value 1.5, null, 3.5
extern "C" int vallis_probe_roundtrip(const char* path);                  // write .parquet and .arrow, read back, compare; 0 on success
```

```python
def test_pyarrow_reads_the_probe_stream(probe_lib):
    reader = pa.RecordBatchReader._import_from_c(make_stream_address(probe_lib))
    table = reader.read_all()
    assert table.column("record_index").to_pylist() == [0, 1, 2]
    assert table.column("title").to_pylist() == ["a", "b", ""]
    assert table.column("value").to_pylist() == [1.5, None, 3.5]

def test_polars_reads_the_probe_stream(probe_lib):
    frame = pl.from_arrow(pa.RecordBatchReader._import_from_c(make_stream_address(probe_lib)))
    assert frame.shape == (3, 3)

def test_parquet_and_ipc_round_trip_in_cpp(probe_lib, tmp_path):
    assert probe_lib.vallis_probe_roundtrip(str(tmp_path / "t").encode()) == 0
    assert pq.read_table(tmp_path / "t.parquet").num_rows == 3   # pyarrow reads what static Arrow wrote

def test_probe_exports_no_arrow_symbols(probe_lib_path):
    assert subprocess.run([sys.executable, "scripts/check_exported_symbols.py", probe_lib_path]).returncode == 0
```

`pyarrow` is imported before the probe library is loaded in every test, so both Arrow copies share the process.

- [ ] **Step 3: Run it to verify it fails**

Run: `.venv/bin/python -m pytest tests/arrow_probe/test_probe.py -v`
Expected: FAIL (library not built)

- [ ] **Step 4: Implement `cmake/VallisArrow.cmake`, the probe and `check_exported_symbols.py`; build the probe**

Run: `cmake -S tests/arrow_probe -B build/arrow-probe -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build/arrow-probe`

- [ ] **Step 5: Run the probe tests on macOS arm64**

Expected: 4 passed. Record the time of the clean Arrow build and the probe library's size in the commit message.

Then run the same tests against the oldest pyarrow the spec names (decision "Arrow is a private static library": pyarrow from 14 on): `uv venv --python 3.12 .venv-pyarrow14`, `uv pip install --python .venv-pyarrow14/bin/python "pyarrow==14.*" "numpy<2" polars pytest`, `.venv-pyarrow14/bin/python -m pytest tests/arrow_probe/test_probe.py -v`.
Expected: 4 passed. Add `.venv-*/` to `.gitignore` so this scratch environment, reused by Task 25, stays untracked.

- [ ] **Step 6: Run the probe tests on Linux**

Run, unsandboxed: `docker run --rm -v "$PWD":/src -w /src rockylinux:9 bash -lc '<install gcc-toolset, cmake, ninja, python3.11, pip install pyarrow==25.* polars pytest; build tests/arrow_probe; pytest tests/arrow_probe/test_probe.py>'` (rockylinux:9 is the aarch64 CI container, `.github/workflows/build-wheels.yml:29-34`).
Expected: 4 passed.

- [ ] **Step 7: Stage 1 decision**

If any probe test fails because of the approach (a static Arrow that cannot be built with hidden symbols, or that crashes or corrupts data alongside pyarrow 25), stop, mark this task BLOCKED, and surface it to your human partner: the spec's Stage 1 checkpoint says to return to design before Stage 2. A local bug is fixed here.

- [ ] **Step 8: Commit**

```bash
git add cmake/VallisArrow.cmake tests/arrow_probe include/vallis/chem/io/detail/arrow_abi.h scripts/check_exported_symbols.py LICENSES THIRD_PARTY_NOTICES.txt .gitignore
git commit -m "build: add a private static Arrow and prove it coexists with pyarrow and polars"
```

### Task 5: Stage 1 verification and CI cache

**Risk tier:** standard — CI workflow change and the C++20 switch

**Depends on:** Task 4

**Files:**
- Modify: `.github/workflows/build-wheels.yml`, `CMakeLists.txt`

- [ ] **Step 0: Build the library as C++20 and compile Linux CI with gcc-toolset-13**

Correction (2026-12-18), decision "Whole library C++20" (see Global Constraints). In `CMakeLists.txt:12`, `set(CMAKE_CXX_STANDARD 17)` becomes `set(CMAKE_CXX_STANDARD 20)`. In `build-wheels.yml`, both Linux jobs (rockylinux:8 and rockylinux:9) install `gcc-toolset-13-gcc` and `gcc-toolset-13-gcc-c++` and use that compiler for every later build step (for example by exporting `CC` and `CXX` pointing at `/opt/rh/gcc-toolset-13/root/usr/bin/gcc` and `g++` through `$GITHUB_ENV`); the distro gcc 8 on rockylinux:8 cannot compile C++20 Arrow. The macOS (Apple clang) and Windows (MSVC) jobs need no compiler change. Fix any code that C++20 rejects or warns about in this commit, keeping each fix minimal.

Run: `rm -rf build/debug && cmake --preset local && cmake --build --preset local && uv pip install --config-settings editable_mode=compat -e python/ && bash scripts/migration/run_tests.sh . build/debug && python3 scripts/migration/check_manifest.py --baseline docs/migration/baseline-oefp.tsv --baseline docs/migration/baseline-vallis-chem-0.1.tsv --disposition docs/migration/disposition-fingerprint.tsv --repo chem --through-stage 1 --results build/debug/results`
Expected: the build has no new warnings, and `check_manifest.py` reports no `unexpected-outcome` lines and no `unexpected-failure` line except one for `tests/python/MolHealth/test_cli.py::TestWriteFailures::test_annotation_failure_keeps_the_table_rows_so_far`. That test fails in this worktree because of its path length; `docs/migration/baseline-vallis-chem-0.1.tsv` records it as failed and BACKLOG.md tracks the fix, but no disposition row applies before stage 2, so `check_manifest.py` lists it and exits 1 at `--through-stage 1`.

- [ ] **Step 1: Add an Arrow build cache to both CI jobs**

`actions/cache` keyed on `runner.os`, `matrix.arch`, the Arrow tag read from `cmake/VallisArrow.cmake`, and the hash of `cmake/VallisArrow.cmake`; the cached path is the Arrow install prefix the ExternalProject writes. A cache hit skips the Arrow build; a miss builds it.

- [ ] **Step 2: Verify the workflow parses**

Run: `.venv/bin/python -c "import yaml,sys; yaml.safe_load(open('.github/workflows/build-wheels.yml'))"`
Expected: no output, exit 0. (The workflow runs only on push; it is exercised when your human partner pushes.)

- [ ] **Step 3: Commit**

```bash
git add .github/workflows/build-wheels.yml CMakeLists.txt
git commit -m "build: compile as C++20 and cache the static Arrow build in CI"
```

(Add any source files Step 0 changed to the `git add`.)

## Stage 2: io and health renames

### Task 6: Move MolIO and MolHealth to io and health

**Risk tier:** low — mechanical rename of paths, namespaces, macros and module names; behavior unchanged

**Depends on:** Task 1, Task 5

**Files:**
- Move: `include/vallis/chem/MolIO/` → `include/vallis/chem/io/`, `include/vallis/chem/MolHealth/` → `include/vallis/chem/health/`, `src/MolIO/` → `src/io/`, `src/MolHealth/` → `src/health/`, `swig/MolIO.i` → `swig/io.i`, `swig/MolHealth.i` → `swig/health.i`, `python/vallis/chem/MolIO/` → `python/vallis/chem/io/`, `python/vallis/chem/MolHealth/` → `python/vallis/chem/health/`, `tests/cpp/MolIO/` → `tests/cpp/io/`, `tests/cpp/MolHealth/` → `tests/cpp/health/`, `tests/python/MolIO/` → `tests/python/io/`, `tests/python/MolHealth/` → `tests/python/health/`, `benchmarks/MolIO/` → `benchmarks/io/`
- Create: `include/vallis/chem/io.h`, `include/vallis/chem/health.h` (umbrella headers replacing `MolIO/MolIO.h` and `MolHealth/MolHealth.h`)
- Modify: `CMakeLists.txt`, `swig/CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `python/vallis/chem/__init__.py`, `python/pyproject.toml` and `pyproject.toml` (entry points, package data), `.clang-format`/`.clang-tidy`/`scripts/lint_cpp.sh` path filters, `cmake/VallisChemPruneSdk.cmake`, `README.md`, `docs/migration/disposition-fingerprint.tsv`

**Interfaces:**
- Produces: C++ namespaces `vallis::chem::io` (sub-namespaces `structure`, `builtin`, `cube`, `oechem`, `detail` unchanged) and `vallis::chem::health` (`ligand`, `geometry`, `data` unchanged); macros `VALLIS_IO_*`, `VALLIS_HEALTH_*`; SWIG modules `%module(package="vallis.chem") _io` and `_health`, extensions `_io_ext`, `_health_ext`; `VALLIS_CHEM_MODULES io health`; Python `vallis.chem.io`, `vallis.chem.health`, `vallis.chem.health.cli`, `vallis.chem.health.view`; entry-point group `vallis.chem.io.plugins`; console script `mol_doctor` → `vallis.chem.health.cli:main` (name unchanged). Correction (2026-12-17), decision "The `molhealth` command keeps its name": the existing command is `mol_doctor` (`pyproject.toml`, `python/pyproject.toml`, README); it keeps that name.

- [ ] **Step 1: Move the files with `git mv` and rewrite paths, namespaces, macros, include guards, SWIG module names and Python imports**

Type names and method names do not change in this task.

- [ ] **Step 2: Add the stdlib-shadowing test**

```python
def test_io_package_does_not_shadow_stdlib_io():
    from vallis.chem import io as vio
    import io
    assert io.BytesIO is not None and vio.__name__ == "vallis.chem.io"
    assert "read" in dir(vio)
```

in `tests/python/io/test_package_imports.py`.

- [ ] **Step 3: Rebuild from a clean build directory and run everything**

Run: `rm -rf build/debug && cmake --preset local && cmake --build --preset local && uv pip install --config-settings editable_mode=compat -e python/ && bash scripts/migration/run_tests.sh . build/debug && python3 scripts/migration/check_manifest.py --baseline docs/migration/baseline-oefp.tsv --baseline docs/migration/baseline-vallis-chem-0.1.tsv --disposition docs/migration/disposition-fingerprint.tsv --repo chem --through-stage 2 --results build/debug/results`
Expected: exit 0. Where a test ID changed in a way Task 1 did not predict, correct the disposition row in this commit.

- [ ] **Step 4: Commit**

```bash
git add -A include src swig python tests benchmarks CMakeLists.txt cmake pyproject.toml README.md scripts .clang-format .clang-tidy docs/migration/disposition-fingerprint.tsv
git commit -m "refactor: rename MolIO and MolHealth to io and health under vallis::chem"
```

### Task 7: io type renames and PascalCase methods

**Risk tier:** standard — public API change across C++, SWIG and Python

**Depends on:** Task 6

**Files:**
- Modify: everything under `include/vallis/chem/io/`, `src/io/`, `swig/io.i`, `python/vallis/chem/io/__init__.py`, `tests/cpp/io/`, `tests/python/io/`, `src/health/` (callers), `README.md`

**Interfaces:**
- Produces (C++): `io::Reader` (was `MolRange`), `io::TypedReader<T>`, `io::GridReader`, `io::Source`, `io::Sink`, `io::CubeSource`, `io::CubeSink`, `io::FchkSource`, `io::MmcifSource`, `io::MmcifSink`, internal `io::oechem::Handler`/`Source`/`Sink`; free functions `io::to_string`, `io::from_string`, `io::to_bytes`, `io::from_bytes`; every io method PascalCase (`FormatHandler::MakeReader`, `Reader::TryReadInto`, `Source::TryNext`, `Source::CanResynchronize`, `Source::Position`, ...), except `begin`/`end`/iterator operators. `read`, `write`, `filter`, `transform`, `Writer`, `FormatHandler`, `FormatRegistry`, `FormatInfo`, `ReadResult`, `ReadStatus` and the exceptions keep their names.
- Produces (Python): `swig/io.i` applies `%rename("%(undercase)s", %$isfunction, %$ismember)`; Python method names are therefore unchanged from today's snake_case; class names follow C++ (`io.Reader`).

- [ ] **Step 1: Update the C++ and Python tests to the new names first**

Rename uses in `tests/cpp/io/` and `tests/python/io/`; add to `tests/python/io/test_package_imports.py`:

```python
def test_reader_is_the_type_read_returns(sdf_file):
    from vallis.chem import io
    with io.read(sdf_file) as reader:
        assert type(reader).__name__ == "Reader"
        assert hasattr(reader, "read_into")
```

Correction (2026-12-18): the test first asserted `try_read_into`, but `io.read()` returns the pure-Python `Reader` defined in `swig/io.i`, which wraps a handle and has never exposed the C++ `TryReadInto`; `read_into` is its existing snake_case method.

- [ ] **Step 2: Run to verify the build fails on the old names**

Run: `cmake --build --preset local`
Expected: compile errors naming `Reader`/`Source`.

- [ ] **Step 3: Rename types, functions and methods; add the undercase rule to `swig/io.i`**

- [ ] **Step 4: Rebuild and run the stage 2 manifest check (command as Task 6 Step 3)**

Expected: exit 0.

- [ ] **Step 5: Commit**

```bash
git add -A include/vallis/chem/io src/io src/health swig/io.i python/vallis/chem/io tests/cpp/io tests/python/io README.md docs/migration/disposition-fingerprint.tsv
git commit -m "refactor: simplify io type names and use PascalCase methods"
```

### Task 8: health type renames and snake_case Python methods

**Risk tier:** standard — public API change including the CLI's Python calls

**Depends on:** Task 7

**Files:**
- Modify: `include/vallis/chem/health/`, `src/health/`, `swig/health.i`, `python/vallis/chem/health/__init__.py`, `python/vallis/chem/health/cli/*.py`, `python/vallis/chem/health/view.py`, `tests/cpp/health/`, `tests/python/health/`, `README.md`, `BACKLOG.md`

**Interfaces:**
- Produces (C++): `health::Result` (was `AssessmentResult`), `health::Suite` (was `AssessmentSuite`), `health::Context` (was `StructureContext`), `health::ligand_geometry_suite` (was `make_ligand_geometry_suite`); `Assessment`, the five `*Assessment` checks and their `*Options`, `Finding`, `FindingIndex`, `to_json`, `annotate_molecule`, `worst_status` unchanged.
- Produces (Python): `swig/health.i` applies the undercase rule, so `GetName` → `get_name`, `GetDescription` → `get_description`, `Assess` → `assess`, `Run` → `run`; `health.Result`, `health.Suite`, `health.ligand_geometry_suite`.

- [ ] **Step 1: Update tests to the new names; add**

```python
def test_result_and_suite_have_simple_names():
    from vallis.chem import health
    suite = health.ligand_geometry_suite()
    assert type(suite).__name__ == "Suite"
    assert suite.get_name() == "ligand_geometry"
```

- [ ] **Step 2: Run to verify it fails**

Run: `.venv/bin/python -m pytest tests/python/health -q`
Expected: FAIL on the new names

- [ ] **Step 3: Rename; update the CLI, view module and golden files' Python calls; add the vallis-bio follow-up to `BACKLOG.md`**

The BACKLOG entry lists the spec's "vallis-bio follow-up" items verbatim. The `mol_doctor` CLI's output must not change: `tests/python/health/test_cli_golden.py` is the check.

- [ ] **Step 4: Rebuild and run the stage 2 manifest check**

Expected: exit 0, including the CLI golden tests.

- [ ] **Step 5: Commit**

```bash
git add -A include/vallis/chem/health src/health swig/health.i python/vallis/chem/health tests/cpp/health tests/python/health README.md BACKLOG.md docs/migration/disposition-fingerprint.tsv
git commit -m "refactor: simplify health type names and use snake_case Python methods"
```

### Task 9: Stage 2 verification

**Risk tier:** low — verification and lint only

**Depends on:** Task 8

**Files:**
- Modify: `python/vallis/chem/__init__.py` (docstring module names), `tests/python/test_sdk.py`

- [ ] **Step 1: Extend the SDK test**

```python
def test_sdk_has_the_renamed_modules():
    assert (Path(get_include()) / "vallis/chem/io.h").is_file()
    assert (Path(get_include()) / "vallis/chem/health.h").is_file()
    assert (Path(get_swig_dir()) / "io.i").is_file()
    assert not (Path(get_include()) / "vallis/chem/MolIO").exists()
```

- [ ] **Step 2: Clean build, full run, manifest through stage 2, lint**

Run: the Task 6 Step 3 sequence, then `bash scripts/lint_cpp.sh`, `ruff check python tests scripts`, `mypy python/vallis`
Expected: all exit 0.

- [ ] **Step 3: Commit**

```bash
git add python/vallis/chem/__init__.py tests/python/test_sdk.py
git commit -m "test: check the SDK carries the io and health modules"
```

## Stage 3: oefp C++

### Task 10: Verbatim import of oefp's tracked files

**Risk tier:** low — files copied unchanged; nothing is built from them yet

**Depends on:** Task 1, Task 5

**Files:**
- Create (contents byte-identical to `df00397`), headers:
  - `include/vallis/chem/fingerprint/`: `bit_mapping.h` (annotation.h), `atom_pair.h`, `batch.h`, `count.h`, `count_batch.h`, `fingerprint.h`, `morgan.h`, `openeye.h`, `sparse.h`, `sparse_batch.h`, `topological_torsion.h` (topological_torsions.h)
  - `include/vallis/chem/descriptor/`: `atom_batch.h` (atom_descriptor.h), `atom_arrow.h` (atom_descriptor_arrow.h), `column_request.h`, `compute_context.h`, `row.h` (descriptor.h), `arrow.h` (descriptor_arrow.h), `batch.h` (descriptor_batch.h), `calculator.h` (descriptor_calculator.h), `schema.h` (descriptor_schema.h), `selection.h` (descriptor_selection.h), `source.h` (descriptor_source.h), `statistics.h` (descriptor_statistics.h), `value.h` (descriptor_value.h), `kallisto.h` (kallisto_descriptors.h), `kallisto_geometry.h`, `properties.h` (molecular_properties.h), `mordred.h`, `rdkit.h` (rdkit_descriptors.h), and in `detail/`: `input_normalization.h`, `kallisto_data.h`, `mordred_intermediates.h`, `rdkit_stereogenicity.h`, `stereo.h`
  - `include/vallis/chem/similarity/`: `kernel_options.h` (batch_kernel_options.h), `compare.h`, `descriptor_compare.h`, `metric.h`
  - `oefp.h` is not copied (its version macros already exist as `VALLIS_CHEM_VERSION_*`).
- Create, sources: each `src/<x>.cpp` to `src/<module>/<new base name of its header>.cpp`; `mordred_schema.cpp`, `rdkit_schema.cpp`, `kallisto_data.cpp`, `stereo.cpp`, `rdkit_stereogenicity.cpp`, `input_normalization.cpp` → `src/descriptor/`; `compare_detail.h`, `descriptor_compare.cpp` → `src/similarity/`; `thread_pool.h`, `linear_algebra.h`, `linear_algebra.cpp` → `src/detail/`.
- Create, tests: `tests/cpp/<x>.cpp` → `tests/cpp/<module>/` by the module of the header it tests (`test_descriptor_compare.cpp`, `test_descriptor_numeric_compare.cpp`, `test_compare.cpp`, `test_metric*.cpp` → similarity; `test_linear_algebra.cpp` → descriptor); `tests/python/*` → `tests/python/fingerprint/` (`test_atom_pair_*`, `test_canonical_identity_audit`, `test_fingerprint_core`, `test_morgan_*`, `test_openeye_interop`, `test_profile_generation_benchmark`, `test_surechembl_sweep_robustness`, `test_topological_torsions_*`, `test_repr`, `test_native_*`, `surechembl_identity_sweep.py`), `tests/python/descriptor/` (`test_descriptor_api`, `test_descriptor_arrow`, `test_descriptor_batch*`, `test_descriptor_calculator*`, `test_descriptor_schema`, `test_descriptor_set`, `test_kallisto_descriptors`, `test_mordred_descriptors`, `test_rdkit_descriptors`, the `generate_*`, `build_kallisto_panel.py`, `compare_mordred_parity.py`, the `*_references.json` and `mordred_divergences.json`), `tests/python/similarity/` (`test_batch_kernels`, `test_count_batch_kernels`, `test_descriptor_numeric*`, `test_metric_*`, `test_sparse_binary_*`); `conftest.py` to each of the three; `tests/data/kallisto_panel` → `tests/data/descriptor/kallisto_panel`. Tests the disposition marks `removed` are not copied.
- Create, other: `benchmarks/fingerprint/` (`benchmark_cluster_fingerprint.cpp`/`.py` from `benchmark_oecluster_fingerprint.*`, `benchmark_rdkit_generation.py`, `profile_generation.py`, `fingerprint_vs_rdkit_benchmark.ipynb` from `oefp_vs_rdkit_benchmark.ipynb`, `CMakeLists.txt` from oefp's `benchmarks/CMakeLists.txt`), `benchmarks/similarity/descriptor_comparison.py`, `examples/fingerprint/` (`getting_started.ipynb`, `assets/`; not `.ipynb_checkpoints`); the text of oefp's `python/oefp/THIRD_PARTY_NOTICES` appended to `THIRD_PARTY_NOTICES.txt`.
- Not copied: `python/oefp/*` and `swig/oefp.i` (Stage 4 reads them at `df00397`), oefp's `CMakeLists.txt`, docs, `tasks.py`, build output.
- Modify: `tests/python/conftest.py` gains `collect_ignore = ["fingerprint", "descriptor", "similarity"]` with a comment saying why. Correction (2026-12-18): the copied tests still `import oefp`, and `run_tests.sh` collects all of `tests/`, so without this every full run from here to Stage 4 would end in collection errors, which `check_manifest.py` rejects as an incomplete run. Tasks 14, 15 and 16 each remove their directory's entry when they port its tests.

- [ ] **Step 1: Copy with a script kept outside the repository; verify byte identity**

Run: for each copied file, `cmp <(git -C <oefp> show df00397:<old>) <new>`
Expected: no output.

- [ ] **Step 2: Commit**

```bash
git add include/vallis/chem/fingerprint include/vallis/chem/descriptor include/vallis/chem/similarity src/fingerprint src/descriptor src/similarity src/detail tests/cpp/fingerprint tests/cpp/descriptor tests/cpp/similarity tests/python/fingerprint tests/python/descriptor tests/python/similarity tests/data/descriptor benchmarks examples THIRD_PARTY_NOTICES.txt tests/python/conftest.py
git commit -m "chore: import oefp@df00397 tracked sources unchanged"
```

### Task 11: Build oefp's C++ inside vallis-chem

**Risk tier:** standard — build integration and a dependency switch (pyarrow's Arrow to the static Arrow)

**Depends on:** Task 4, Task 9, Task 10

**Files:**
- Modify: the imported headers, sources and C++ tests (include paths only: `#include "oefp/x.h"` → the new paths), `CMakeLists.txt` (modules `io health fingerprint descriptor similarity`, their source lists, `OpenEye::OEMolProp` imported target from oefp's `CMakeLists.txt:130-148`, `include(cmake/VallisArrow.cmake)`, `vallis_link_arrow_private(vallis_chem)`), `tests/cpp/CMakeLists.txt`, new `tests/cpp/{fingerprint,descriptor,similarity}/CMakeLists.txt` (shaped like `tests/cpp/MolHealth/CMakeLists.txt`), `benchmarks/fingerprint/CMakeLists.txt` (added beside `add_subdirectory(benchmarks/io)` under `VALLIS_CHEM_BUILD_BENCHMARKS`, `CMakeLists.txt:373-375`)

**Interfaces:**
- Produces: `libvallis_chem` containing oefp's code still in `namespace OEFP`; test executables `vallis_chem_fingerprint_tests`, `vallis_chem_descriptor_tests`, `vallis_chem_similarity_tests`; `scripts/check_exported_symbols.py build/debug/.../libvallis_chem*` passes.

- [ ] **Step 1: Add a CTest that runs the symbol check over `libvallis_chem`**

`add_test(NAME vallis_chem_exports_no_arrow COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/check_exported_symbols.py $<TARGET_FILE:vallis_chem>)`

- [ ] **Step 2: Rewrite include paths, wire CMake, build**

Run: `cmake --preset local && cmake --build --preset local`
Expected: builds. oefp's headers still mention `arrow::RecordBatch` in `descriptor/arrow.h` and `descriptor/atom_arrow.h`; they are excluded from the SDK by `cmake/VallisChemPruneSdk.cmake` until Task 22 deletes them.

- [ ] **Step 3: Run the C++ tests and the symbol check**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: every imported C++ test has its baseline outcome; `vallis_chem_exports_no_arrow` passes.

- [ ] **Step 4: Commit**

```bash
git add -A CMakeLists.txt cmake tests/cpp benchmarks include/vallis/chem/fingerprint include/vallis/chem/descriptor include/vallis/chem/similarity src
git commit -m "build: compile oefp's sources into libvallis_chem against the static Arrow"
```

### Task 12: Rename oefp's C++ to the three modules

**Risk tier:** standard — public C++ API defined by the API map

**Depends on:** Task 11

**Files:**
- Create: `include/vallis/chem/fingerprint.h`, `include/vallis/chem/descriptor.h`, `include/vallis/chem/similarity.h`, `include/vallis/chem/descriptor/counted_keys.h`
- Modify: all files under `include/vallis/chem/{fingerprint,descriptor,similarity}/`, `src/{fingerprint,descriptor,similarity,detail}/`, `tests/cpp/{fingerprint,descriptor,similarity}/`, `benchmarks/fingerprint/*.cpp`, `docs/migration/disposition-fingerprint.tsv`

**Interfaces:**
- Produces: every C++ row of the API map with disposition `renamed` or `internal` at its `new` name; namespaces `vallis::chem::fingerprint`, `vallis::chem::descriptor` (+ `detail`), `vallis::chem::similarity` (+ `detail`), and `vallis::chem::detail` for `src/detail/` (`ParallelFor`, linear algebra). `descriptor::morgan`, `descriptor::atom_pair`, `descriptor::topological_torsion` are declared in `descriptor/counted_keys.h`. `descriptor::kallisto_bond_batch(const std::vector<const OEChem::OEMolBase*>&)` is added beside `kallisto_atom_batch` (API map row for Python `kallisto_bond_descriptors_batch`). Macros `OEFP_*` → `VALLIS_FINGERPRINT_*`/`VALLIS_DESCRIPTOR_*`/`VALLIS_SIMILARITY_*`; include guards follow. `replaced` rows are not touched yet (Task 24).
- The umbrella headers include every public header of their module (not `detail/`, not `arrow.h`/`atom_arrow.h`).

- [ ] **Step 1: Rename C++ test suites and calls to the new names, matching the disposition's new IDs**

- [ ] **Step 2: Run to verify the build fails**

Run: `cmake --build --preset local`
Expected: compile errors on the new names.

- [ ] **Step 3: Rename per the API map; apply clang-format to the three modules**

- [ ] **Step 4: Build, run the C++ tests and the stage 3 manifest check**

Run: `cmake --build --preset local && bash scripts/migration/run_tests.sh . build/debug && python3 scripts/migration/check_manifest.py ... --through-stage 3 ...`
Expected: exit 0.

- [ ] **Step 5: Commit**

```bash
git add -A include/vallis/chem src tests/cpp benchmarks docs/migration/disposition-fingerprint.tsv
git commit -m "refactor: move oefp's C++ into the fingerprint, descriptor and similarity namespaces"
```

### Task 13: Stage 3 verification

**Risk tier:** low — verification and lint only

**Depends on:** Task 12

**Files:**
- Modify: `.clang-tidy` / `scripts/lint_cpp.sh` (include the three modules), fixes the linters ask for in the three modules

- [ ] **Step 1: Clean build, manifest through stage 3, symbol check, lint**

Run: `rm -rf build/debug`, the Task 6 Step 3 sequence with `--through-stage 3`, then `bash scripts/lint_cpp.sh`
Expected: all exit 0. A clang-tidy finding whose fix would change behavior is recorded in `BACKLOG.md` with a `NOLINT(<check>)` and a comment instead.

- [ ] **Step 2: Commit**

```bash
git add -A .clang-tidy scripts/lint_cpp.sh include/vallis/chem src BACKLOG.md
git commit -m "style: lint the fingerprint, descriptor and similarity modules"
```

## Stage 4: Python layer

### Task 14: fingerprint extension and Python package

**Risk tier:** standard — new SWIG extension and the Python API for fingerprints

**Depends on:** Task 13

**Files:**
- Modify: `tests/python/conftest.py` (remove `"fingerprint"` from `collect_ignore`, added by Task 10, so its ported tests are collected)
- Create: `swig/fingerprint.i`, `python/vallis/chem/fingerprint/__init__.py`, `python/vallis/chem/fingerprint/_views.py`
- Modify: `swig/CMakeLists.txt`, `python/vallis/chem/__init__.py` (`_prepare` list gains `_fingerprint_ext`, `_descriptor_ext`, `_similarity_ext`), `python/pyproject.toml` (dependency `numpy>=1.24`), `tests/python/fingerprint/*`, `CMakeLists.txt` (SDK `add_dependencies`)

**Interfaces:**
- Consumes: Task 12's C++ names.
- Produces: `%module(package="vallis.chem") _fingerprint` with `%import "io.i"` (for `Reader` and `ArrowStream`), the undercase rule and oefp's exception mapping (`std::invalid_argument` → `ValueError`, others → `RuntimeError`, as `swig/health.i`); every Python row of the API map whose `new` starts `vallis.chem.fingerprint.`; numpy views `Batch.words` (2-D uint64, rows × words), `SparseBatch.indices`/`row_offsets`, `CountBatch.indices`/`counts`/`row_offsets`, read-only, sharing memory with the batch (built from the `*DataAddress` methods as oefp `python/oefp/_views.py` does); keyword convenience functions `fingerprint.morgan(mol, *, radius=2, num_bits=2048, ...)` and the others with oefp's keyword names and defaults and cached generators; `Batch.from_molecules(mols, generator)` (calls the C++ build over a list until Task 18 adds `from_reader`).

- [ ] **Step 1: Port the fingerprint Python tests to the new names**

The tests the disposition marks `chem`/stage 4 under `tests/python/fingerprint/`, renamed per the API map; oefp's `from_molecules(mols, oefp.morgan_fingerprint, radius=2)` calls become `fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator(radius=2))`. Add:

```python
def test_words_view_shares_memory_with_the_batch(aspirin, benzene):
    gen = fingerprint.MorganGenerator(radius=2, num_bits=2048)
    batch = fingerprint.Batch.from_molecules([aspirin, benzene], gen)
    view = batch.words
    assert view.shape == (2, 32) and view.dtype == np.uint64
    assert not view.flags.writeable
    assert view.ctypes.data == batch.word_data_address()

def test_morgan_keyword_defaults_match_oefp(aspirin):
    assert fingerprint.morgan(aspirin).popcount == fingerprint.MorganGenerator().fingerprint(aspirin).popcount
```

- [ ] **Step 2: Run to verify they fail**

Run: `.venv/bin/python -m pytest tests/python/fingerprint -q`
Expected: FAIL (no module `vallis.chem.fingerprint`)

- [ ] **Step 3: Write `swig/fingerprint.i` (from oefp `swig/oefp.i` at `df00397`, fingerprint parts) and the Python package (from oefp `python/oefp/api.py`, fingerprint parts, keeping only what SWIG does not express: views, keyword functions, validation messages)**

- [ ] **Step 4: Build, install, run**

Expected: the ported tests pass with their baseline outcomes.

- [ ] **Step 5: Commit**

```bash
git add swig/fingerprint.i swig/CMakeLists.txt python/vallis/chem python/pyproject.toml tests/python/fingerprint CMakeLists.txt tests/python/conftest.py
git commit -m "feat: add the vallis.chem.fingerprint Python module"
```

### Task 15: descriptor extension, Python package and the reference-data check

**Risk tier:** standard — new SWIG extension and the Python API for descriptors

**Depends on:** Task 14

**Files:**
- Modify: `tests/python/conftest.py` (remove `"descriptor"` from `collect_ignore`, added by Task 10, so its ported tests are collected)
- Create: `swig/descriptor.i`, `python/vallis/chem/descriptor/__init__.py`, `tests/python/descriptor/test_reference_schemas.py`
- Modify: `swig/CMakeLists.txt`, `tests/python/descriptor/*`

**Interfaces:**
- Consumes: Task 14's `_fingerprint` (`%import "fingerprint.i"` for `fingerprint::Spec` where descriptor APIs take it); `swig/descriptor.i` also has `%import "io.i"`.
- Produces: every Python row of the API map whose `new` starts `vallis.chem.descriptor.`; `Row.__getitem__(name)` returning `None` for a missing value; `Batch` column views (`batch.column(name)` → numpy float64 array plus `batch.validity(name)` → bool array); `descriptor.PREREQUISITE_*` constants; `Calculator([...])` accepting sources and `(source, [names])` pairs as oefp's README shows.

- [ ] **Step 1: Port the descriptor Python tests; add the reference-schema check**

```python
FIXTURE_FIELDS = ("group", "source_name", "source_type", "source_version", "parameters",
                  "units", "description", "prerequisites", "canonical_id")

@pytest.mark.parametrize("name,schema_fn", [("mordred", descriptor.mordred_schema),
                                            ("rdkit", descriptor.rdkit_schema)])
def test_cpp_schema_matches_the_reference_definitions(name, schema_fn):
    reference = json.loads((DATA / f"{name}_references.json").read_text())
    schema = schema_fn()
    assert schema.size() == len(reference["definitions"])
    for entry in reference["definitions"]:
        native = schema.definition(schema.index_of(entry["name"]))
        assert value_kind_name(native.value_kind) == entry["value_kind"]
        for field in FIXTURE_FIELDS:   # api.py's defaults when a key is absent: "" and 0
            assert getattr(native, field) == entry.get(field, 0 if field == "prerequisites" else ""), (entry["name"], field)

@pytest.mark.parametrize("key,schema_fn", [("atom_schema", descriptor.kallisto_atom_schema),
                                           ("bond_schema", descriptor.kallisto_bond_schema)])
def test_cpp_kallisto_schema_matches_the_reference(key, schema_fn):
    entries = json.loads((DATA / "kallisto_references.json").read_text())[key]
    metadata = {item["name"]: item for item in entries}
    schema = schema_fn()
    # same columns in the same order: 8 atom and 3 bond columns at df00397
    assert [schema.definition(i).name for i in range(schema.size())] == [item["name"] for item in entries]
    for index in range(schema.size()):
        native = schema.definition(index)
        assert native.description == metadata[native.name].get("description", "")
        assert native.units == metadata[native.name].get("units", "")
        # the values oefp's api.py hard-codes for every kallisto column at df00397 (api.py:4278-4319, 4459-4500)
        assert value_kind_name(native.value_kind) == "float"
        assert (native.group, native.source_name, native.source_type, native.source_version) == \
               ("kallisto", "kallisto", "geometric", "kallisto-1.0.10")
        assert native.prerequisites == descriptor.PREREQUISITE_COORDINATES_3D
```

`value_kind_name` maps `descriptor.ValueKind` to the strings oefp's fixtures use, as `api.py` does at `df00397`. `DATA` is `tests/data/descriptor/` after Step 4 moves the three reference files there from `tests/python/descriptor/`.

- [ ] **Step 2: Run to verify they fail**

Expected: FAIL (no module)

- [ ] **Step 3: Write `swig/descriptor.i` and the Python package from oefp's descriptor parts**

- [ ] **Step 4: Resolve the spec's reference-JSON assumption**

`git mv` `mordred_references.json`, `rdkit_references.json` and `kallisto_references.json` from `tests/python/descriptor/` to `tests/data/descriptor/` and point their readers (the conformance tests and the `generate_*` scripts) there. When the reference-schema tests pass, the package ships none of the JSON files. If a field is missing from the C++ schema, add it to the C++ schema (`src/descriptor/mordred_schema.cpp`, `rdkit_schema.cpp`, or the kallisto schema functions) with a C++ test, never by shipping the JSON.

- [ ] **Step 5: Build, run descriptor tests including RDKit and Mordred conformance**

Run: `.venv/bin/python -m pytest tests/python/descriptor -q`
Expected: baseline outcomes.

- [ ] **Step 6: Commit**

```bash
git add swig/descriptor.i swig/CMakeLists.txt python/vallis/chem/descriptor tests/python/descriptor tests/data/descriptor src/descriptor tests/cpp/descriptor python/pyproject.toml tests/python/conftest.py
git commit -m "feat: add the vallis.chem.descriptor Python module"
```

### Task 16: similarity extension, Python package, identity columns

**Risk tier:** standard — new extension, cross-extension types, and a storage change on every batch

**Depends on:** Task 15

**Files:**
- Modify: `tests/python/conftest.py` (remove `"similarity"` from `collect_ignore`, added by Task 10, so its ported tests are collected)
- Create: `swig/similarity.i`, `python/vallis/chem/similarity/__init__.py`, `include/vallis/chem/detail/identity.h`, `src/detail/identity.cpp`, `tests/cpp/fingerprint/test_identity.cpp`, `tests/python/test_cross_extension.py`
- Modify: `swig/CMakeLists.txt`, the six batch classes (`fingerprint::Batch`, `SparseBatch`, `CountBatch`, `descriptor::Batch`, `AtomBatch`, `BondBatch`) and their `.i` declarations, `tests/python/similarity/*`

**Interfaces:**
- Produces (similarity): every Python row of the API map whose `new` starts `vallis.chem.similarity.`; `similarity.pdist`/`cdist`/`compare` accept batches built by the fingerprint and descriptor extensions.
- Produces (identity): `class vallis::chem::detail::IdentityColumns` holding `std::vector<std::int64_t> title_offsets` (starts `{0}`), `std::string title_data`, `std::vector<std::uint64_t> record_indices`, with `void Append(std::string_view title, std::uint64_t record_index)`, `std::size_t Size() const`, `std::string_view Title(std::size_t row) const`. Each batch gains `std::vector<std::string> Titles() const`, `const std::vector<std::uint64_t>& RecordIndices() const`, and `const detail::IdentityColumns& Identity() const`; for `AtomBatch`/`BondBatch` one entry per molecule segment. Every existing way to build a batch from molecules fills identity from `mol.GetTitle()` and indices 0..n-1; batches built from fingerprints or rows without molecules get `""` titles and 0..n-1. Equality (`operator==`) compares identity too.

- [ ] **Step 1: Write the identity and cross-extension tests**

```cpp
TEST(IdentityColumns, EmptyAndRepeatedTitlesAreKept) {
    // titles "", "x", "x" -> Titles() == {"", "x", "x"}, RecordIndices() == {0, 1, 2}
}
TEST(FingerprintBatchIdentity, FromMoleculesUsesTitlesAndPositions) { ... }
TEST(AtomBatchIdentity, EmptySegmentKeepsItsTitle) {
    // batch of [ethanol, an empty OEGraphMol titled "empty", methanol]: Titles()[1] == "empty", SegmentAtomCount(1) == 0
}
```

```python
def test_pdist_accepts_batches_from_other_extensions(mols):
    fp = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator())
    calc = descriptor.Calculator([descriptor.PropertySource()])
    rows = calc.calculate_batch(mols)
    assert similarity.pdist(fp, similarity.Metric.tanimoto()).shape == (len(mols) * (len(mols) - 1) // 2,)
    assert similarity.pdist(rows, similarity.Metric.euclidean()).shape == (len(mols) * (len(mols) - 1) // 2,)
```

- [ ] **Step 2: Run to verify they fail**

- [ ] **Step 3: Implement `IdentityColumns`, add it to the six batches, write `swig/similarity.i` (`%import "fingerprint.i"`, `%import "descriptor.i"`) and the Python package**

- [ ] **Step 4: Build and run C++ and Python tests for all three modules**

Expected: pass; ported similarity tests have baseline outcomes.

- [ ] **Step 5: Commit**

```bash
git add swig python/vallis/chem/similarity include/vallis/chem src tests tests/python/conftest.py
git commit -m "feat: add vallis.chem.similarity and titles and record indices on every batch"
```

### Task 17: API map acceptance test and Stage 4 verification

**Risk tier:** low — test-only

**Depends on:** Task 16, Task 2

**Files:**
- Create: `tests/python/test_api_map.py`
- Modify: `tests/python/test_sdk.py`

**Interfaces:**
- Consumes: `scripts/migration/api_inventory.py cpp --include-root include/vallis/chem --namespace vallis::chem -I <OpenEye include dir>` (Task 2); `inventory()` in the test runs it and returns the set of `name` values.

- [ ] **Step 1: Write the tests**

```python
def test_python_destinations_exist():
    for row in api_rows(language="Python", dispositions={"renamed", "replaced"}):
        module, _, name = row["new"].rpartition(".")
        assert hasattr(importlib.import_module(module), name), row["new"]

def test_removed_and_internal_names_are_not_public():
    public = {n for m in ("fingerprint", "descriptor", "similarity")
              for n in dir(importlib.import_module(f"vallis.chem.{m}"))}
    for row in api_rows(dispositions={"removed"}):
        assert short_name(row["old"]) not in public, row["old"]
    for row in api_rows(dispositions={"internal"}):
        assert short_name(row["new"]) not in public, row["new"]

def test_cpp_destinations_exist():
    declared = inventory(include_root="include/vallis/chem", namespace="vallis::chem")
    for row in api_rows(language="C++", dispositions={"renamed", "internal"}):
        assert row["new"] in declared, row["new"]
```

`replaced` C++ rows are checked by Task 25 after Task 22 adds them. Extend `test_sdk.py`: `get_include()` contains `vallis/chem/fingerprint.h`, `get_swig_dir()` contains `similarity.i`.

- [ ] **Step 2: Run; fix any name the map says exists but the build lacks**

Run: `.venv/bin/python -m pytest tests/python/test_api_map.py tests/python/test_sdk.py -v`
Expected: PASS

- [ ] **Step 3: Clean build, manifest through stage 4, ruff, mypy, lint; count the Python layer**

Run: the Task 6 Step 3 sequence with `--through-stage 4`; `ruff check python tests scripts`; `mypy python/vallis`; `wc -l python/vallis/chem/{fingerprint,descriptor,similarity}/*.py`
Expected: all exit 0; record the line count in the commit message (spec estimate 800 to 1,200).

- [ ] **Step 4: Commit**

```bash
git add tests/python/test_api_map.py tests/python/test_sdk.py
git commit -m "test: check the built API against the oefp API map"
```

## Stage 5: Row identity and the reader pipeline

### Task 18: Record indices in io::Reader

**Risk tier:** standard — changes io's reader contract

**Depends on:** Task 9

**Files:**
- Modify: `include/vallis/chem/io/mol_range.h` (holds `Reader`), `src/io/mol_range.cpp`, `swig/io.i`, `tests/cpp/io/test_mol_range.cpp`, `tests/python/io/test_oeio.py`

**Interfaces:**
- Produces: `std::uint64_t io::Reader::RecordIndex() const` — the zero-based index of the record the reader last reported; each `ReadStatus::Ok` and each `ReadStatus::RecordError` result takes the next index; throws `std::logic_error` before the first report. `std::uint64_t io::Reader::RecordsReported() const` (0 before any). Python: `reader.record_index`, `reader.records_reported` (properties).

- [ ] **Step 1: Write the tests**

```cpp
TEST(ReaderRecordIndex, CountsReturnedRecords) { /* two_molecules.sdf: indices 0, 1; RecordsReported()==2 */ }
TEST(ReaderRecordIndex, LenientSdfCountsOnlyWhatOEChemReturns) { /* lenient fixture: indices 0, 1 for ethanol, methanol */ }
TEST(ReaderRecordIndex, RecordErrorTakesAnIndex) { /* a test Source returning Ok, RecordError(resynchronized=true), Ok: indices 0, 1, 2 */ }
TEST(ReaderRecordIndex, ThrowsBeforeTheFirstRecord) { /* EXPECT_THROW(reader.RecordIndex(), std::logic_error) */ }
```

- [ ] **Step 2: Run to verify they fail; implement; run to verify they pass**

Run: `ctest --test-dir build/debug -R ReaderRecordIndex --output-on-failure`

- [ ] **Step 3: Commit**

```bash
git add include/vallis/chem/io src/io swig/io.i tests/cpp/io tests/python/io
git commit -m "feat: number the records an io reader reports"
```

### Task 19: The build pipeline and FromReader

**Risk tier:** high — concurrency, ordering and failure semantics

**Depends on:** Task 16, Task 18

**Files:**
- Create: `include/vallis/chem/build.h` (public: `OnError`, `BuildOptions`, `BuildError`), `include/vallis/chem/detail/record_producer.h`, `include/vallis/chem/fingerprint/detail/build.h`, `include/vallis/chem/descriptor/detail/build.h`, `src/detail/build_pipeline.h`, `src/detail/build_pipeline.cpp`, `src/detail/record_producer.cpp`, `include/vallis/chem/fingerprint/generator.h`, `tests/cpp/fingerprint/test_from_reader.cpp`, `tests/cpp/descriptor/test_calculate_from_reader.cpp`
- Modify: the three generators (derive from `Generator`), `fingerprint::Batch`/`SparseBatch`/`CountBatch`, `descriptor::Calculator`, `KallistoAtomSource`, `KallistoBondSource`, the vector overloads of `CalculateBatch` (route through the pipeline)

**Interfaces:**
- Produces:
  - `enum class vallis::chem::OnError { SKIP, RAISE };`
  - `struct vallis::chem::BuildOptions { std::size_t threads = 0; std::size_t chunk_size = 256; OnError on_error = OnError::SKIP; };`
  - `class vallis::chem::BuildError : public std::runtime_error` with `std::uint64_t RecordIndex() const`.
  - `class fingerprint::Generator { public: virtual ~Generator(); virtual fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase&) const = 0; virtual SparseFingerprint Sparse(const OEChem::OEMolBase&) const = 0; virtual CountFingerprint Count(const OEChem::OEMolBase&) const = 0; virtual fingerprint::Spec BinarySpec() const = 0; virtual fingerprint::Spec SparseSpec() const = 0; virtual fingerprint::Spec CountSpec() const = 0; };` — each generator implements the three compute methods with its existing folded free functions (oefp's `MorganGenerator` has only `Fingerprint`; `Sparse` and `Count` call `morgan_sparse`/`morgan_count` with the generator's options), and the three spec methods return the spec its output of that form carries, so an empty build still yields a batch with the right spec. The return type of `Fingerprint` is written qualified, here and in every override: an unqualified `Fingerprint Fingerprint(...)` changes the meaning of the name inside the class, which GCC rejects.
  - `static fingerprint::Batch fingerprint::Batch::FromReader(io::Reader&& reader, const Generator& generator, const BuildOptions& options = {});` and the same on `SparseBatch` (calls `Sparse`) and `CountBatch` (calls `Count`).
  - `descriptor::Batch descriptor::Calculator::CalculateBatch(io::Reader&& reader, const BuildOptions& options = {}) const;`, `descriptor::AtomBatch descriptor::KallistoAtomSource::CalculateBatch(io::Reader&&, const BuildOptions& = {}) const;`, the same for `KallistoBondSource`.
  - In `include/vallis/chem/detail/record_producer.h` (detail: unstable, for the SWIG layer): `struct detail::ProducedRecord { std::uint64_t record_index; std::string title; std::unique_ptr<OEChem::OEMolBase> mol; std::string error; bool ends_input = false; };` (`mol` null means a parse failure with `error`; `ends_input` is true when the source cannot resynchronize); `class detail::RecordProducer { public: virtual ~RecordProducer(); virtual bool Next(ProducedRecord& out) = 0; };` (false at end of input; an exception thrown by `Next` is a calling error, not a record failure); `class detail::ReaderProducer : public RecordProducer { public: explicit ReaderProducer(io::Reader& reader); bool Next(ProducedRecord& out) override; };`; `using detail::Checkpoint = std::function<void()>;`.
  - In `include/vallis/chem/fingerprint/detail/build.h`: `Batch dense_batch_from_producer(chem::detail::RecordProducer&, const Generator&, const BuildOptions&, const chem::detail::Checkpoint&)`, and `sparse_batch_from_producer`, `count_batch_from_producer` returning `SparseBatch`, `CountBatch`. In `include/vallis/chem/descriptor/detail/build.h`: `Batch calculate_from_producer(const Calculator&, RecordProducer&, const BuildOptions&, const Checkpoint&)`, `AtomBatch kallisto_atoms_from_producer(const KallistoAtomSource&, ...)`, `BondBatch kallisto_bonds_from_producer(const KallistoBondSource&, ...)`. The public `FromReader`/`CalculateBatch(io::Reader&&, ...)` wrap the reader in a `ReaderProducer` and pass an empty checkpoint; Task 20's SWIG layer calls these detail functions directly.
  - Internal (`src/detail/build_pipeline.h`): `template <class Row> void detail::run_pipeline(RecordProducer& producer, const std::function<Row(const OEChem::OEMolBase&)>& compute, const std::function<void(std::vector<Row>&&, const IdentityColumns&)>& append, const BuildOptions& options, const Checkpoint& checkpoint, const char* module_name);`
- Algorithm (fixes the choice the tests do not; locked by the plan review): the build starts one reader thread and `threads` worker threads of its own, joined before it returns (`threads = 0` → `max(1, hardware_concurrency())`). The reader numbers chunks 0, 1, 2, ... of `chunk_size` records and pushes them onto a bounded queue; it waits whenever it is `2 * threads` chunks ahead of the collector, so at most `2 * threads` chunks are in memory whether queued, being computed or awaiting order. Workers pop chunks, compute every record, and put the finished chunk into a reorder buffer keyed by chunk number. The calling thread is the collector: it appends chunk k only after chunks 0 to k-1, so output does not depend on thread count, and it calls `checkpoint` after each chunk and at least every 100 ms while waiting. An exception from `checkpoint` or from `producer.Next` stops the reader, lets workers finish the chunks they hold, joins every thread and is rethrown unchanged. oefp's `ParallelFor` in `src/detail/thread_pool.h` stays for the range-parallel kernels that use it today; the pipeline's workers wait on the queue rather than being created per batch of chunks, so a slow molecule holds up only its own chunk. Multi-conformer records are read with `io::Reader`'s existing dispatch (the batch sees whatever the reader yields).
- Failures: a compute exception or a reported parse error with `can_resynchronize()` true drops that record under `SKIP`; a parse error from a source that cannot resynchronize ends the input (rows before it kept); under `RAISE` the lowest failing record index is thrown as `BuildError` after workers join. The `SKIP` summary is one `OESystem::OEThrow.Warning`: `"<module>: N of M records were skipped (first: <message> at record K)"` with `"; input ended at record K: <message>"` appended when the input ended early; nothing when no record was skipped and the input ran to its end. `<module>` is `fingerprint` or `descriptor`.

- [ ] **Step 1: Write the tests**

```cpp
TEST(FromReader, MatchesFromMoleculesOnTheSameFile)        // data, titles, indices equal
TEST(FromReader, IdenticalAtOneAndEightThreads)             // Batch equality incl. identity
TEST(FromReader, ThrowingGeneratorLeavesAGapUnderSkip)      // test Generator throws for title "bad" at index 1: indices {0,2}; one warning (capture OEThrow via OEErrorHandler subclass)
TEST(FromReader, ThrowingGeneratorRaisesWithItsIndex)       // RAISE: BuildError, RecordIndex()==1
TEST(FromReader, LowestFailingIndexWinsAtAnyThreadCount)     // failures at 7 and 3: RecordIndex()==3 at 1 and 8 threads
TEST(FromReader, NonResynchronizingParseErrorEndsTheInput)  // test Source: Ok, Ok, RecordError(false): SKIP -> 2 rows + "input ended at record 2"; RAISE -> BuildError index 2
TEST(FromReader, ResynchronizingParseErrorLeavesAGap)       // test Source: Ok, RecordError(true), Ok: indices {0,2}
TEST(FromReader, EmptyInputGivesAnEmptyBatchWithItsSpec)    // dense, sparse, count: Size()==0, Spec() equals BinarySpec()/SparseSpec()/CountSpec()
TEST(FromReader, CheckpointExceptionCancelsAndJoins)        // checkpoint throws on its 2nd call over a 10,000-record file at 8 threads: the exception propagates within 5 s
TEST(FromReader, ProducerExceptionIsRethrownUnderSkip)      // a test RecordProducer throws std::invalid_argument from Next at record 3: rethrown although on_error is SKIP
TEST(FromReader, PartlyConsumedReaderContinuesItsIndices)   // read one record first: indices {1,2,...}
TEST(FromReader, ZeroHardwareConcurrencyUsesOneThread)      // via an injectable concurrency function in build_pipeline.h
TEST(CalculateFromReader, MordredBatchMatchesVectorOverload)
TEST(CalculateFromReader, AtomBatchFromReaderKeepsEmptySegments)
TEST(CalculateFromReader, EmptyInputKeepsTheSchema)              // descriptor Batch: Size()==0, schema equals the calculator's
TEST(CalculateFromReader, EmptyInputGivesEmptyAtomAndBondBatches) // AtomBatch and BondBatch: zero molecules, schemas kept
```

- [ ] **Step 2: Run to verify they fail**

Run: `ctest --test-dir build/debug -R 'FromReader|CalculateFromReader' --output-on-failure`
Expected: FAIL (undefined `FromReader`)

- [ ] **Step 3: Implement the pipeline, `Generator`, and the `FromReader`/`CalculateBatch` overloads**

- [ ] **Step 4: Run the tests 20 times to shake out ordering bugs**

Run: `ctest --test-dir build/debug -R 'FromReader|CalculateFromReader' --repeat until-fail:20`
Expected: pass every time. Also build once with `-fsanitize=thread` (`-DCMAKE_CXX_FLAGS=-fsanitize=thread` in a separate build directory) and run these tests: no reports.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem src tests/cpp
git commit -m "feat: build fingerprint and descriptor batches from io readers in parallel"
```

### Task 20: Python from_reader and calculate_batch

**Risk tier:** high — GIL release around threaded C++ and signal handling

**Depends on:** Task 19

**Files:**
- Modify: `swig/fingerprint.i`, `swig/descriptor.i`, `python/vallis/chem/fingerprint/__init__.py`, `python/vallis/chem/descriptor/__init__.py`
- Create: `tests/python/fingerprint/test_from_reader.py`, `tests/python/descriptor/test_calculate_from_reader.py`

**Interfaces:**
- Produces: `fingerprint.Batch.from_reader(source, generator, *, threads=0, chunk_size=256, on_error="skip")` (same on `SparseBatch`, `CountBatch`), `Calculator.calculate_batch(source, *, threads=0, chunk_size=256, on_error="skip")`, and the Kallisto sources' `calculate_batch` likewise. `source` is an `io.Reader` (the C++ build runs with the GIL released) or any iterable of `OEMolBase` (the C++ `RecordProducer` takes molecules from it a chunk at a time, holding the GIL only while taking them). `on_error` accepts `"skip"`/`"raise"`; anything else is `ValueError`. `BuildError` surfaces as `vallis.chem.BuildError(RuntimeError)` with a `record_index` attribute. `from_molecules(mols, generator, ...)` calls `from_reader`.
- Consumes: Task 19's `fingerprint::detail::*_batch_from_producer`, `descriptor::detail::*_from_producer`, `chem::detail::RecordProducer`, `ReaderProducer` and `Checkpoint`.
- The `.i` files define, in wrapper code, `PyIterableProducer : chem::detail::RecordProducer`, whose `Next` takes the GIL (`PyGILState_Ensure`), takes the next item, copies it into an `OEGraphMol` (the Python object may change after the GIL is released), numbers it, and throws for a non-molecule item.
- Signals: the wrappers release the GIL around the detail call and pass a checkpoint that takes the GIL and calls `PyErr_CheckSignals()`; when it returns -1 the checkpoint throws a wrapper-private exception, the pipeline joins its threads and rethrows it, and the wrapper re-raises the pending Python exception (`KeyboardInterrupt`).
- Non-molecule items from an iterable raise `TypeError("item <i> is <type>, not an OEMolBase")` regardless of `on_error`.

- [ ] **Step 1: Write the tests**

```python
def test_reader_and_iterable_give_the_same_batch(sdf_path):
    gen = fingerprint.MorganGenerator()
    a = fingerprint.Batch.from_reader(io.read(sdf_path), gen)
    b = fingerprint.Batch.from_reader(list(io.read(sdf_path)), gen)
    assert a == b and a.titles() == b.titles() and list(a.record_indices()) == list(b.record_indices())

def test_raise_names_the_record_index(throwing_generator_mols): ...
def test_bad_on_error_value_is_value_error(): ...
def test_non_molecule_item_is_type_error_even_under_skip():
    with pytest.raises(TypeError, match="item 1 is str"):
        fingerprint.Batch.from_reader([benzene(), "CCO"], fingerprint.MorganGenerator(), on_error="skip")

def test_gil_is_released_during_reader_builds(large_sdf):
    # a Python thread increments a counter while from_reader runs on 1 thread; counter advances > 10
    ...

def test_keyboard_interrupt_stops_a_long_build(large_sdf):
    # signal.setitimer(ITIMER_REAL, 0.2) with a handler raising KeyboardInterrupt; the build raises it within 5 s
    ...
```

- [ ] **Step 2: Run to verify they fail; implement; run to verify they pass**

Run: `.venv/bin/python -m pytest tests/python/fingerprint/test_from_reader.py tests/python/descriptor/test_calculate_from_reader.py -v`

- [ ] **Step 3: Commit**

```bash
git add swig python/vallis/chem tests/python
git commit -m "feat: build batches from readers and iterables in Python with the GIL released"
```

### Task 21: Stage 5 verification

**Risk tier:** low — verification only

**Depends on:** Task 20

- [ ] **Step 1: Clean build; manifest through stage 5; lint**

Run: the Task 6 Step 3 sequence with `--through-stage 5`; `bash scripts/lint_cpp.sh`; `ruff check python tests scripts`; `mypy python/vallis`
Expected: all exit 0.

- [ ] **Step 2: Document the reader integration and its silent-skip limit in `README.md`; commit**

The README gains a "Fingerprints and descriptors from files" section with `from_reader` examples and one paragraph stating that for lenient OEChem formats such as SDF, record indices count the records OEChem returned.

```bash
git add README.md
git commit -m "docs: describe building batches from io readers"
```

## Stage 6: Arrow tables

### Task 22: io::ArrowStream and table I/O

**Risk tier:** standard — new public io API over the static Arrow

**Depends on:** Task 5, Task 11, Task 18

**Files:**
- Create: `include/vallis/chem/io/arrow_stream.h`, `include/vallis/chem/io/table.h`, `src/io/arrow_stream.cpp`, `src/io/table.cpp`, `tests/cpp/io/test_table.cpp`, `tests/python/io/test_table.py`
- Modify: `src/io/read.cpp`, `src/io/write.cpp` (table extensions raise `FormatError`), `swig/io.i`, `python/vallis/chem/io/__init__.py`, `CMakeLists.txt` (io sources)

**Interfaces:**
- Produces:
  - `class io::ArrowStream` — move-only owner of a `struct ArrowArrayStream` (from `io/detail/arrow_abi.h`): `ArrowStream() noexcept`, `explicit ArrowStream(ArrowArrayStream&& raw) noexcept` (takes ownership, leaves `raw.release == nullptr`), `ArrowStream(ArrowStream&& other) noexcept` (leaves `other` invalid), `ArrowStream& operator=(ArrowStream&& other) noexcept` (releases the stream it held first), `ArrowStream(const ArrowStream&) = delete`, `ArrowStream& operator=(const ArrowStream&) = delete`, `~ArrowStream()` (calls `release` when set), `ArrowArrayStream* Get() noexcept`, `ArrowArrayStream Release() noexcept`, `bool Valid() const noexcept`.
  - `enum class io::Compression { NONE, ZSTD, LZ4, SNAPPY };` `struct io::TableOptions { Compression compression = Compression::ZSTD; std::int64_t parquet_row_group_size = 65536; };`
  - `void io::write_table(const std::string& path, ArrowStream&& stream, const TableOptions& options = {});` `io::ArrowStream io::read_table(const std::string& path);` — extension chosen case-insensitively: `.parquet` → Parquet; `.arrow`, `.feather` → Arrow IPC file; anything else → `io::FormatError` naming the accepted extensions. Read/write failures → `io::FileError` with Arrow's message.
  - `io::read`/`io::write` given `.parquet`, `.arrow` or `.feather` → `io::FormatError("... is a table format; use read_table/write_table")`.
  - Python: `io.write_table(path, obj, *, compression="zstd", row_group_size=65536)` (obj implements `__arrow_c_stream__`; anything else `TypeError`); `io.read_table(path)` → `io.ArrowStream` implementing `__arrow_c_stream__(requested_schema=None)`; consuming it twice raises `ValueError`.

- [ ] **Step 1: Write the tests**

```cpp
TEST(Table, ParquetRoundTripKeepsValuesAndNulls)
TEST(Table, IpcRoundTripKeepsValuesAndNulls)
TEST(Table, UppercaseExtensionIsAccepted)            // ".PARQUET"
TEST(Table, UnknownExtensionIsFormatError)           // ".csv"
TEST(Table, ReadOfMissingFileIsFileError)
TEST(Table, MoleculeReadOfParquetPointsToReadTable)  // io::read("x.parquet") throws FormatError mentioning read_table
TEST(ArrowStream, ReleaseHandsOverOwnership)
TEST(ArrowStream, MoveConstructionLeavesTheSourceInvalid)
TEST(ArrowStream, MoveAssignmentReleasesThePreviousStream)   // a test stream counts release calls: exactly one for the overwritten stream
TEST(ArrowStream, IsNotCopyable)                              // static_assert(!std::is_copy_constructible_v<io::ArrowStream> && !std::is_copy_assignable_v<io::ArrowStream>)
```

```python
def test_write_table_accepts_pyarrow_and_polars(tmp_path):
    io.write_table(tmp_path / "a.parquet", pa.table({"x": [1, 2]}))
    io.write_table(tmp_path / "b.arrow", pl.DataFrame({"x": [1, 2]}))
    assert pa.table(io.read_table(tmp_path / "a.parquet")).column("x").to_pylist() == [1, 2]
    assert pl.from_arrow(pa.table(io.read_table(tmp_path / "b.arrow"))).shape == (2, 1)

def test_read_table_stream_can_be_consumed_once(tmp_path): ...
def test_write_table_rejects_objects_without_the_protocol(tmp_path): ...
```

- [ ] **Step 2: Run to verify they fail; implement; run to verify they pass; run the symbol check**

Run: `ctest --test-dir build/debug -R 'Table|ArrowStream|vallis_chem_exports_no_arrow' --output-on-failure && .venv/bin/python -m pytest tests/python/io/test_table.py -v`

- [ ] **Step 3: Commit**

```bash
git add include/vallis/chem/io src/io swig/io.i python/vallis/chem/io tests CMakeLists.txt
git commit -m "feat: read and write Arrow and Parquet tables in io"
```

### Task 23: Shared batch storage and fingerprint batch export

**Risk tier:** standard — storage ownership change and zero-copy export

**Depends on:** Task 22, Task 20

**Files:**
- Create: `src/detail/arrow_export.h`, `src/detail/arrow_export.cpp`, `tests/cpp/fingerprint/test_arrow.cpp`, `tests/python/fingerprint/test_fingerprint_arrow.py`
- Modify: `fingerprint::Batch`, `SparseBatch`, `CountBatch` (storage and `IdentityColumns` held privately by `std::shared_ptr<Storage>` and `std::shared_ptr<IdentityColumns>`, exposed only through const accessors; `Append` and `Reserve*` replace the pointer with a copy first when `use_count() > 1`, and otherwise mutate in place), `swig/fingerprint.i`, `python/vallis/chem/fingerprint/__init__.py`

**Interfaces:**
- Produces: `io::ArrowStream ToArrow() const;` and `static Batch FromArrow(io::ArrowStream&& stream);` on the three fingerprint batch types. Layouts: `record_index` uint64, `title` large_string, then `fingerprint` as `fixed_size_list<uint64, words>` (Batch), `indices` as `large_list<uint32>` (SparseBatch), `indices` and `counts` as `large_list` (CountBatch, element types as the batch stores them), the list offsets being the batch's `uint64` row offsets reinterpreted as int64. Schema metadata `vallis.format_version` = `"1"`, `vallis.fingerprint_spec_json` = the spec as JSON. The exported `ArrowArray`'s private data holds `shared_ptr`s to the storage and identity; `release` drops them. `FromArrow` copies and validates metadata (missing → `std::invalid_argument("missing vallis.fingerprint_spec_json metadata")`). Python: `__arrow_c_stream__(requested_schema=None)` and `from_arrow(obj)` on each.

- [ ] **Step 1: Write the tests**

```python
@pytest.mark.parametrize("kind", ["dense", "sparse", "count"])
def test_export_does_not_copy(kind, mols):
    batch = build(kind, mols)
    table = pa.table(batch)
    for column, address in storage_addresses(batch).items():   # words / indices / counts / offsets / record_index / title data
        assert buffer_address(table, column) == address

@pytest.mark.parametrize("kind", ["dense", "sparse", "count"])
@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_round_trip_through_a_file(kind, suffix, mols, tmp_path):
    batch = build(kind, mols)
    io.write_table(tmp_path / f"t{suffix}", batch)
    assert type(batch).from_arrow(io.read_table(tmp_path / f"t{suffix}")) == batch

def test_empty_batch_round_trips(tmp_path): ...
def test_batch_outlives_the_python_object(mols):
    table = pa.table(build("dense", mols)); gc.collect()
    assert table.num_rows == len(mols)
def test_mutating_after_export_does_not_change_the_export(mols): ...
```

C++: `TEST(FingerprintArrow, ExportedStreamStaysValidAfterBatchIsDestroyed)`, `TEST(FingerprintArrow, FromArrowWithoutMetadataThrows)`.

- [ ] **Step 2: Run to verify they fail; implement; run to verify they pass**

- [ ] **Step 3: Commit**

```bash
git add include/vallis/chem/fingerprint src tests swig/fingerprint.i python/vallis/chem/fingerprint
git commit -m "feat: export fingerprint batches to Arrow without copying"
```

### Task 24: Descriptor batch export and removal of oefp's Arrow API

**Risk tier:** standard — replaces public functions and changes the atom/bond table layout

**Depends on:** Task 23

**Files:**
- Delete: `include/vallis/chem/descriptor/arrow.h`, `include/vallis/chem/descriptor/atom_arrow.h` and their sources
- Create: `tests/cpp/descriptor/test_arrow.cpp`, `tests/python/descriptor/test_descriptor_batch_arrow.py`, `tests/data/descriptor/oefp-0.3-descriptors.arrow` (written by oefp at `df00397`)
- Modify: `descriptor::Batch`, `AtomBatch`, `BondBatch` (shared storage as Task 23), `swig/descriptor.i`, `python/vallis/chem/descriptor/__init__.py`, ported Arrow tests (`test_descriptor_arrow.*`, `test_kallisto_batch_arrow.cpp`) rewritten to the new API, `cmake/VallisChemPruneSdk.cmake` (drop the exclusion Task 11 added)

**Interfaces:**
- Produces: `ToArrow()`/`FromArrow()` on `descriptor::Batch`, `AtomBatch`, `BondBatch`, replacing every `replaced` row of the API map. `descriptor::Batch` layout: `record_index`, `title`, then one column per definition typed float64/int64/bool/large_string by value type (counted-key rows keep oefp's current layout), validity packed into bitmaps; metadata `vallis.format_version`, `vallis.schema_id`, `vallis.descriptor_schema_json`. `AtomBatch`: `record_index`, `title`, `atom_index` as `large_list<uint32>`, one `large_list<float64>` per descriptor, sharing the segment offsets; `BondBatch`: `begin`, `end` as `large_list<uint32>` instead of `atom_index`. Assumption (spec): segment offsets are a contiguous uint64 array starting at 0, validate via `test_atom_export_does_not_copy`, before Task 24 Step 3 is accepted; if not, export builds an offsets array and the test asserts only the value buffers. `FromArrow` on a table without `vallis.*` metadata → `std::invalid_argument("missing vallis.descriptor_schema_json metadata")` (Python `ValueError`).

- [ ] **Step 1: Write the tests**

```python
def test_descriptor_values_export_without_copy(mordred_batch):
    table = pa.table(mordred_batch)
    assert buffer_address(table, "MW", values=True) == mordred_batch.column_data_address("MW")

def test_atom_export_does_not_copy(kallisto_atom_batch): ...
@pytest.mark.parametrize("kind", ["descriptor", "atom", "bond"])
@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_empty_batch_round_trips_with_its_schema(kind, suffix, tmp_path, empty_sdf):
    batch = build_from_reader(kind, io.read(empty_sdf))       # zero records
    io.write_table(tmp_path / f"e{suffix}", batch)
    back = type(batch).from_arrow(io.read_table(tmp_path / f"e{suffix}"))
    assert back.size() == 0 and back.schema() == batch.schema()

def test_atom_batch_with_empty_molecule_round_trips(tmp_path):
    batch = kallisto_atom_batch_of([ethanol(), titled_empty("empty"), methanol()])
    io.write_table(tmp_path / "a.parquet", batch)
    back = descriptor.AtomBatch.from_arrow(io.read_table(tmp_path / "a.parquet"))
    assert back == batch and back.titles()[1] == "empty"

def test_oefp_era_file_reads_as_plain_table_only():
    table = pa.table(io.read_table(DATA / "oefp-0.3-descriptors.arrow"))
    assert table.num_rows > 0
    with pytest.raises(ValueError, match="missing vallis.descriptor_schema_json"):
        descriptor.Batch.from_arrow(io.read_table(DATA / "oefp-0.3-descriptors.arrow"))

@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_every_descriptor_batch_round_trips(suffix, tmp_path, batches): ...
```

- [ ] **Step 2: Run to verify they fail; implement; delete the old Arrow headers; run to verify they pass**

Run: `ctest --test-dir build/debug --output-on-failure && .venv/bin/python -m pytest tests/python/descriptor -q`
Expected: pass; `grep -rn "arrow::" include/vallis` prints nothing.

- [ ] **Step 3: Commit**

```bash
git add -A include/vallis/chem/descriptor src tests swig/descriptor.i python/vallis/chem/descriptor cmake
git commit -m "feat: export descriptor batches through io tables and drop oefp's Arrow functions"
```

### Task 25: Stage 6 verification

**Risk tier:** low — verification only

**Depends on:** Task 24, Task 17

**Files:**
- Modify: `tests/python/test_api_map.py`

**Interfaces:**
- Consumes: `api_inventory.py cpp --methods` (Task 2) over `include/vallis/chem` with namespace `vallis::chem`.

- [ ] **Step 1: Extend the API map test**

```python
QUALIFIED = re.compile(r"[A-Za-z_]\w*(?:::[A-Za-z_]\w*)+")

def test_cpp_replacement_destinations_exist():
    declared = inventory(include_root="include/vallis/chem", namespace="vallis::chem", methods=True)
    for row in api_rows(language="C++", dispositions={"replaced"}):
        # "descriptor::Batch::FromArrow(io::read_table(path))" names descriptor::Batch::FromArrow and io::read_table
        for name in QUALIFIED.findall(row["new"]):
            assert name in declared, (row["old"], name)

def test_arrow_headers_are_gone():
    assert not any(r["header"].endswith(("descriptor/arrow.h", "descriptor/atom_arrow.h"))
                   for r in inventory_rows(include_root="include/vallis/chem", namespace="vallis::chem"))
```

- [ ] **Step 2: Run the Arrow tests under pyarrow 14**

Run: `uv pip install --python .venv-pyarrow14/bin/python "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple`, then `uv pip install --python .venv-pyarrow14/bin/python --config-settings editable_mode=compat -e python/`, then `.venv-pyarrow14/bin/python -m pytest tests/python/io/test_table.py tests/python/fingerprint/test_fingerprint_arrow.py tests/python/descriptor/test_descriptor_batch_arrow.py -v`
Expected: the same outcomes as under `.venv`. A failure here means the README's "pyarrow 14 or newer" claim is wrong: surface it to your human partner, who decides between a fix and a narrower claim.

- [ ] **Step 3: Clean build; manifest through stage 6; symbol check; lint**

Run: the Task 6 Step 3 sequence with `--through-stage 6`; `bash scripts/lint_cpp.sh`; `ruff check python tests scripts`; `mypy python/vallis`
Expected: all exit 0.

- [ ] **Step 4: Commit**

```bash
git add tests/python/test_api_map.py
git commit -m "test: check the Arrow replacements in the API map"
```

## Stage 7: Benchmarks, records and release

### Task 26: Benchmarks and the results file

**Risk tier:** low — benchmark scripts and recorded numbers

**Depends on:** Task 3, Task 25

**Files:**
- Create: `benchmarks/fingerprint/bench_from_reader.py`, `benchmarks/descriptor/bench_from_reader.py`, `benchmarks/similarity/bench_kernels.py`, `benchmarks/io/bench_tables.py`
- Modify: `benchmarks/results/2026-12-fingerprint-integration.md`

**Interfaces:**
- Produces: results for every row of the spec's benchmark table, measured on Task 3's dataset and machine, median of 3 runs: Morgan-2048 from file at 1/2/4/8 threads with and without `ReaderConfig.num_threads`; parse-only ceiling; Mordred and RDKit at 1 and 8 threads; `ToArrow` of each fingerprint batch type at 100 and 100,000 rows; `ToArrow` of a 100,000-row Mordred batch against a `memcpy` of its validity bytes; Parquet write of that batch against pyarrow writing `pa.table(batch)`; `pdist`/`cdist` against the oefp baseline; wheel size before (main) and after (`python scripts/build_python.py` or the CI wheel recipe).

- [ ] **Step 1: Write and run the benchmark scripts; record results with dataset, machine, commit**

- [ ] **Step 2: Compare against the spec's targets**

For each missed target: profile with hyperpowers:profiling-performance, add the profile summary under the result, and surface the miss to your human partner, who decides between a fix now and a `BACKLOG.md` entry. If the reader is the limit for Morgan (best threaded setting below 80% of parse-only), add the parallel-parsing BACKLOG item the spec names.

- [ ] **Step 3: Commit**

```bash
git add benchmarks
git commit -m "bench: measure the fingerprint integration against oefp and the spec's targets"
```

### Task 27: Documentation, version and oefp archive note

**Risk tier:** low — documentation and version bump

**Depends on:** Task 26

**Files:**
- Modify: `README.md`, `CHANGELOG.md`, `BACKLOG.md`, `vrzn`-managed version files, `examples/fingerprint/getting_started.ipynb` (new names), `docs/hyperpowers/decisions/2026-12-17-*.md` (only if implementation changed a recorded decision, per the repository's decision-record rules)
- Modify (oefp repository, branch `master`): `README.md`

- [ ] **Step 1: README**

Rewrite the overview for five modules; carry oefp's README usage sections (`oefp/README.md` at `df00397`) with the new names; tables section (`io.read_table`/`write_table`, `pa.table(batch)`, `pl.from_arrow`); note that pyarrow is optional and any version from 14 interoperates.

- [ ] **Step 2: CHANGELOG and BACKLOG**

CHANGELOG 0.2.0 entry: every breaking rename (io, health, the oefp map summarised by module with a pointer to the API map), new features, oefp 0.3.0 named as a source. BACKLOG: oefp's Sphinx documentation site; unfolded counted fingerprint batches from readers (`CountFingerprint64` has no batch type); any items Tasks 13, 26 added.

- [ ] **Step 3: Version bump**

Run: `vrzn bump minor -y` (or `/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y`)
Expected: version 0.2.0 in every vrzn-managed file, including `VALLIS_CHEM_VERSION_MINOR 2`.

- [ ] **Step 4: Archive note in oefp**

In `/Users/johnss51/Development/cpp/oefp` on `master`: add to the top of `README.md` a short notice that oefp is archived and continues as `vallis.chem.fingerprint`, `vallis.chem.descriptor` and `vallis.chem.similarity` in vallis-chem 0.2.0, with the API map's path. Commit there (`docs: archive oefp in favour of vallis-chem`), touching nothing else and leaving its untracked files alone.

- [ ] **Step 5: Commit in vallis-chem**

```bash
git add -u
git add README.md CHANGELOG.md BACKLOG.md examples
git commit -m "docs: document the fingerprint integration and bump the version to 0.2.0"
```

### Task 28: Phase 1 acceptance

**Risk tier:** low — verification only

**Depends on:** Task 27

- [ ] **Step 1: Clean build and full acceptance**

Run: `rm -rf build/debug`, the Task 6 Step 3 sequence with `--through-stage 7`; `bash scripts/lint_cpp.sh`; `ruff check python tests scripts`; `mypy python/vallis`; `.venv/bin/python -m pytest tests/migration tests/arrow_probe -q`
Expected: every command exits 0; `check_manifest.py` reports no `missing`, `unexpected-outcome` or `unexpected-failure` lines.

- [ ] **Step 2: Walk the spec's "Phase 1 acceptance" list and name, for each item, the test or file that shows it in the task report**

## Stage 8: Phase 2

### Task 29: Checkpoint: how do fingerprint bit provenance and the annotation module fit together?

**Kind:** checkpoint

**Risk tier:** low — no code: the controller runs the brainstorm with your human partner

**Depends on:** Task 28

**Asks:** Has `structure-annotations` merged into `main`, and does it need rebasing onto phase 1's layout first?

**Asks:** Should `fingerprint::BitMapping` produce annotation records directly (one per bit, atoms as targets), or should the annotation module read a `BitMapping`?

**Asks:** Does `fingerprint::BitLabels` fold into annotation values, or stay a fingerprint type?

**Spec section:** Phase 2
