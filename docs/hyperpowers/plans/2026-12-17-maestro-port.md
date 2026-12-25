# Maestro Port Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-17-maestro-port-design.md` (with `docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv`, which is authoritative for every oemaestro name)

**Goal:** Move oemaestro 0.9.1 into vallis-chem's `vallis::chem::io` module as a built-in Maestro format with `io::MaestroReader`, `io::MaestroWriter`, `io::MaestroDesignUnitReader` and their `io::maestro` types, so oemaestro can be archived.

**Architecture:** oemaestro's code is copied unchanged, then renamed: the public readers and writer go in `io`, their config and enum types in `io::maestro`, and the maeparser-based parser layer in `io::maestro::detail` under `src/io/maestro/`. A built-in `builtin::MaestroHandler` registers `.mae`, `.mae.gz` and `.maegz` with io's format registry. maeparser is a private static library inside `libvallis_chem`; Python binds the public classes in the existing io extension through `swig/io_maestro.i`.

**Tech Stack:** C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye Toolkits (shared, from the `openeye-toolkits` wheel), maeparser v1.3.2 (static), Boost headers, GoogleTest, pytest.

## Global Constraints

- Work happens in the worktree `.worktrees/maestro-port` on branch `maestro-port`. Amended 2026-12-23: fingerprint-integration has been merged into `main` and its branch deleted, so the worktree was created from `main` at `f61033c` (which contains the fingerprint Task 9 commit `b845a11`). Task 1 alone ran before that.
- Every io name used here is the post-Stage-2 name: `io::Source`, `io::Sink`, `io::Reader`, `FormatHandler::Info`/`MakeReader`/`MakeWriter`, `Source::Next`/`TryNext`/`CanResynchronize`/`Position`, `Sink::Write`/`Close`; `read_ok`, `read_end`, `read_error`, `ReadResult`, `ReadStatus`, `FormatInfo`, `Error`, `FileError`, `FormatError` and `oechem::ReaderConfig`/`WriterConfig` keep their names. Paths are post-Stage-2: `include/vallis/chem/io/`, `src/io/`, `swig/io.i`, `python/vallis/chem/io/`, `tests/cpp/io/`, `tests/python/io/`.
- C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, cmake-openeye v1.3.0, OpenEye linked as shared libraries from the `openeye-toolkits` wheel.
- All Maestro code compiles into `libvallis_chem` and binds into the existing io extension; no new library or extension.
- Naming: C++ classes and methods PascalCase, free functions lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case. Python PEP 8 through io.i's `%rename("%(undercase)s", %$isfunction, %$ismember)`. No `OE` prefix on any vallis-chem name; OpenEye's own types keep theirs.
- oemaestro (`/Users/johnss51/Development/cpp/oemaestro`, commit `8410083`, version 0.9.1, default branch `master`) is read at `8410083` (`git -C /Users/johnss51/Development/cpp/oemaestro show 8410083:<path>` or `git archive`); its working tree has untracked files and a stale `.worktrees/` that are not imported. It is modified only by the archive note in Task 14.
- maeparser v1.3.2 links PRIVATE with hidden visibility; no public header includes maeparser or Boost; the SDK ships neither.
- Python environment: the worktree's own `.venv`; nothing is installed into a global environment.
- Tooling: ruff and mypy cover all new Python; clang-format and clang-tidy coverage stays as it is for io (Maestro files follow io's exclusion).
- Tests: GoogleTest for C++, pytest for Python. Acceptance runs use `bash scripts/migration/run_tests.sh . build/debug` judged by `python3 scripts/migration/check_manifest.py --baseline docs/migration/baseline-oemaestro.tsv --baseline docs/migration/baseline-vallis-chem-maestro-base.tsv --disposition docs/migration/disposition-maestro.tsv --repo chem --through-stage <N> --results build/debug/results`.
- Every commit passes `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` with `hits: 0` and carries no attribution lines.
- Minor review findings go to `BACKLOG.md` unless the fix is one line.
- No version bump; the CHANGELOG entry goes under the first unreleased version.
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/io/CMakeLists.txt`, `swig/io.i`, `python/vallis/chem/io/__init__.py`, `docs/migration/disposition-maestro.tsv`, `docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv`, `BACKLOG.md`

## Review Focus

- Upper-case file names (`X.MAE`, `X.MAE.GZ`, `X.MAEGZ`): io's registry matches extensions case-insensitively, so these reach the Maestro handler, but oemaestro's `is_gzip_filename` (`src/StreamAdapter.cpp:111-114` at `8410083`) compares case-sensitively and would parse a gzip file as text. They should read and write exactly as their lower-case forms (Task 6, Task 8).
- A Maestro file with a header block and no CT blocks: the reader returns false at once with no warning, `io::read` yields nothing, and writing zero molecules produces a file that reads back as empty (Task 7, Task 8).
- Abandoning a multi-threaded reader mid-file (`num_threads = 4` over a file with far more CT blocks than the 8-item queues, read one molecule, destroy the reader; in Python, `break` out of the loop and drop the reader): no hang, no crash, threads joined (Task 7, Task 10).
- A `pathlib.Path` passed to `io.MaestroReader`, `io.MaestroWriter`, `io.MaestroDesignUnitReader` or the three Python functions: accepted as `io.read` accepts it (Task 10).
- Conformer grouping where the last group ends at end of file: the final grouped molecule is returned, not dropped, through `MaestroReader`, the handler and Python iteration (Task 7, Task 8, Task 10).

## Grounding

Amended 2026-12-23: the fingerprint plan has merged, so the io paths and PascalCase methods are on `main` now and the line numbers below may have shifted. Paths below were written against the old `main`; Stage 2 of the fingerprint plan moved `MolIO` to `io` (`include/vallis/chem/MolIO/x.h` becomes `include/vallis/chem/io/x.h`, `src/MolIO/` becomes `src/io/`, `swig/MolIO.i` becomes `swig/io.i`, `tests/cpp/MolIO/` becomes `tests/cpp/io/`, `tests/python/MolIO/` becomes `tests/python/io/`) and renames methods to PascalCase. Re-locate each citation by the construct it names.

- Built-in handler with header, source class and registration: `include/vallis/chem/MolIO/mmcif_handler.h:1-80` (class shapes, doc comments), `src/MolIO/mmcif_handler.cpp:283-295` (force-link function and `VALLIS_MOLIO_REGISTER_FORMAT`).
- Force-link declarations and static initializer in the SWIG module: `swig/MolIO.i:165-177`.
- Exceptions: `include/vallis/chem/MolIO/exceptions.h:11-29`; their Python mapping: `swig/MolIO.i:99-145` (`std::invalid_argument` other than `HandoffKindError` becomes `RuntimeError`, `swig/MolIO.i:288-296`).
- Reader status: `include/vallis/chem/MolIO/read_status.h:16-40`; per-format config with `CONF_TEST_*`: `include/vallis/chem/MolIO/oechem_config.h:1-60`.
- Python `read`/`write` passing an `oechem::ReaderConfig` or nothing: `swig/MolIO.i:720-740`, `python/vallis/chem/MolIO/__init__.py:203-245`; `__all__`: `python/vallis/chem/MolIO/__init__.py:480`.
- Cross-runtime OpenEye typemaps: `swig/openeye_typemaps.i:200-210` (`DEFINE_OE_TYPE_CHECKER`), `swig/openeye_typemaps.i:299-351` (`OE_CROSS_RUNTIME_REF_TYPEMAPS`), `swig/openeye_typemaps.i:425` (its use for `OEDesignUnit`); the `OEUnaryAtomPred` typedef oemaestro needed: oemaestro `swig/oemaestro.i:36-46`.
- FetchContent of a third-party dependency: `CMakeLists.txt:44-66` (gemmi, nlohmann_json); oemaestro's maeparser and Boost setup to carry: oemaestro `CMakeLists.txt:46-69`. Module source list: `CMakeLists.txt:134-166`.
- C++ test target, private includes and data directory define: `tests/cpp/MolIO/CMakeLists.txt:1-56`; C++ handler test shape: `tests/cpp/MolIO/test_mmcif_handler.cpp:135-180`.
- Python test shape: `tests/python/MolIO/test_mmcif.py:1-70` (class-grouped tests, `from vallis.chem import MolIO`); notices test: `tests/python/MolIO/test_package_notices.py:14-30`; SDK tests: `tests/python/test_sdk.py:62-80`.
- Third-party notices format: `THIRD_PARTY_NOTICES.txt:1-16`; licence files: `LICENSES/PEGTL-MIT.txt`.
- Wheel CI dependency installs: `.github/workflows/build-wheels.yml:42-47` (Rocky Linux `dnf install`), `.github/workflows/build-wheels.yml:210-213` (macOS "Install build dependencies").
- Migration manifests and inventory (on `fingerprint-integration`): `scripts/migration/check_manifest.py:81` (`STAGES = range(1, 8)`), `docs/migration/disposition-fingerprint.tsv:1-3`, `docs/migration/baseline-oefp.tsv:1-3`, `scripts/migration/api_inventory.py:492` (Python rows labelled `oefp`), `tests/migration/test_oefp_inventory.py:19-90` (inventory-versus-map tests).
- oemaestro test harness: oemaestro `tests/cpp/CMakeLists.txt:50` (`TEST_DATA_DIR`), `tests/python/test_oemaestro.py:11-15` (data fixture).
- Archive note precedent: the fingerprint plan's Task 27 (oefp README note).

---

## Stage 0: Baseline

### Task 1: Build oemaestro at 8410083 and record its test outcomes

**Risk tier:** high — writes the oemaestro baseline, a durable record every later manifest check trusts

**Depends on:** none

**Files:**
- Create (scratch, outside both repositories): `~/.cache/hyperpowers/maestro-port/baseline-oemaestro.tsv`, `~/.cache/hyperpowers/maestro-port/build-evidence.txt`, `~/.cache/hyperpowers/maestro-port/oemaestro-8410083/` (a local clone checked out at `8410083`, and its build)

**Interfaces:**
- Produces: `baseline-oemaestro.tsv` in the manifest format `source test_id outcome` with `source` = `oemaestro`, one row per GoogleTest test and pytest node ID. Task 4 copies it into the worktree.

- [ ] **Step 1: Check out and build**

`mkdir -p ~/.cache/hyperpowers/maestro-port`, then `git clone --no-checkout /Users/johnss51/Development/cpp/oemaestro ~/.cache/hyperpowers/maestro-port/oemaestro-8410083` and `git -C ~/.cache/hyperpowers/maestro-port/oemaestro-8410083 checkout --detach 8410083` (a local clone, so oemaestro's untracked files and stale `.worktrees/` stay out). Run `git -C ~/.cache/hyperpowers/maestro-port/oemaestro-8410083 rev-parse HEAD` and write its output to `build-evidence.txt`; it must start with `8410083`. Build per its `README.md` (C++ tests with `OEMAESTRO_BUILD_TESTS=ON`; Python package into its own `uv venv` with `openeye-toolkits>=2026.1`, `pytest`, `pytest-reportlog`, and `oeio>=0.6.0` if installable). The baseline TSV itself stays in the parser's header-first format, with no comment line.
Expected: the C++ test executable and the Python extension build. If the build fails, stop: mark the task BLOCKED and report the failure to your human partner (spec: no other build stands in).

- [ ] **Step 2: Run the tests and emit the baseline**

Run `run_tests.sh` from the fingerprint-integration checkout against the Step 1 checkout (`bash <fingerprint worktree>/scripts/migration/run_tests.sh ~/.cache/hyperpowers/maestro-port/oemaestro-8410083 <build dir>`), then `python3 <fingerprint worktree>/scripts/migration/check_manifest.py --emit-baseline oemaestro --results <build dir>/results > ~/.cache/hyperpowers/maestro-port/baseline-oemaestro.tsv`.
Expected: about 160 C++ and 77 Python rows. A test that fails or errors keeps that outcome (Task 4 adds its `BACKLOG.md` line). If `oeio` could not be installed, `test_oeio_integration.py` and `test_oeio_handler.cpp` outcomes are whatever the run records; their tests are `removed` in the disposition anyway.

## Stage 1: Worktree and migration records

### Task 2: Create the worktree and record the vallis-chem baseline

**Risk tier:** high — writes the vallis-chem baseline, a durable record the manifest checks trust

**Depends on:** Task 1

**Files:**
- Create: `docs/migration/baseline-vallis-chem-maestro-base.tsv`

**Interfaces:**
- Produces: the worktree, with `main`'s docs (this plan, the spec and the API map) merged in; the vallis-chem baseline with `source` = `vallis-chem`.

- [x] **Step 1: Check the precondition** (done in Setup, 2026-12-23: `b845a11` is on `main`)

- [x] **Step 2: Create the worktree** (done in Setup, 2026-12-23: `git worktree add .worktrees/maestro-port -b maestro-port main`; `main` already contains the fingerprint branch, so no merge is needed)

- [ ] **Step 3: Set up the environment and build**

As the fingerprint plan's Task 1 Step 1: `uv venv --python 3.12`, the README installs, `pytest-reportlog`, copy `CMakeUserPresets.json` from the main checkout, `cmake --preset local`, `cmake --build --preset local`, `uv pip install --config-settings editable_mode=compat -e python/`.
Expected: `ctest --test-dir build/debug` and `.venv/bin/python -m pytest tests/python -q` pass.

- [ ] **Step 4: Emit the baseline and commit**

Run: `bash scripts/migration/run_tests.sh . build/debug && python3 scripts/migration/check_manifest.py --emit-baseline vallis-chem --results build/debug/results > docs/migration/baseline-vallis-chem-maestro-base.tsv`

```bash
git add docs/migration/baseline-vallis-chem-maestro-base.tsv
git commit -m "test: record the vallis-chem baseline at the Maestro branch point"
```

### Task 3: Inventory oemaestro's public API and complete the API map

**Risk tier:** high — changes `api_inventory.py`, whose output the inventory acceptance test trusts, and writes the inventory record

**Depends on:** Task 2

**Files:**
- Modify: `scripts/migration/api_inventory.py` (Python form gains `--package`), `tests/migration/test_oefp_inventory.py` (only if the default changes its output; it must not)
- Modify: `docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv` (rows the inventory adds)
- Create: `docs/migration/oemaestro-inventory.tsv`, `tests/migration/test_oemaestro_inventory.py`

**Interfaces:**
- Produces: `api_inventory.py python --source <file> [--package <name>]`, labelling Python rows with `<name>` in the fourth column (default `oefp`, so existing output is unchanged).
- Produces: `docs/migration/oemaestro-inventory.tsv` (columns `language kind name header`).

**Mirror:** `tests/migration/test_oefp_inventory.py:19-90` (paths, `read_tsv`, `normalize`, the two set-difference tests)

- [ ] **Step 1: Write the failing tests**

```python
def normalize(row):            # inventory row -> map "source" form
    # C++ -> "cpp:OEMaestro::" + name (names are relative to --namespace OEMaestro)
    # macro kind -> "macro:" + name;  Python -> "py:" + name

def test_every_oemaestro_public_symbol_has_a_map_row():
    mapped = {r["source"] for r in read_tsv(API_MAP)}
    assert [normalize(r) for r in read_tsv(INVENTORY) if normalize(r) not in mapped] == []

def test_inventory_has_both_languages_and_the_version_macros():
    rows = read_tsv(INVENTORY)
    assert {r["header"] for r in rows if r["language"] == "Python"} == {"oemaestro"}
    assert sum(r["language"] == "Python" for r in rows) == 32   # names in oemaestro's __all__ at 8410083
    assert {"OEMAESTRO_VERSION_MAJOR", "OEMAESTRO_VERSION_MINOR", "OEMAESTRO_VERSION_PATCH"} <= {r["name"] for r in rows}

def test_inventory_has_the_cpp_declarations():
    # guards against an AST filter that matches nothing, which would leave only macro rows
    cpp = {r["name"] for r in read_tsv(INVENTORY) if r["language"] == "C++" and r["kind"] != "macro"}
    assert {"OEMaestroReader", "OEMaestroWriter", "OEMaestroDesignUnitReader", "OEMaestroReaderConfig",
            "OEMaestroWriterConfig", "OEMaestroTagConverter", "OEReadMaestro", "OEWriteMaestro",
            "OEReadMaestroDesignUnit", "OEMaestroTag", "OEMaestroPerception", "OEMaestroWriteMode"} <= cpp

def test_python_package_label_defaults_to_oefp(tmp_path):
    # api_inventory.py python --source <tmp __init__.py with __all__ = ["a"]> prints "Python\tname\ta\toefp"
    # and with --package oemaestro prints "Python\tname\ta\toemaestro"
```

The reverse check (every map row has an inventory row) is not written: map rows for CMake options, the console script, the entry point and the three handler classes from `oeio_handler.cpp` have no header declaration.

oemaestro's `__all__` has 32 entries at `8410083` (counted with `ast` over `python/oemaestro/__init__.py`).

- [ ] **Step 2: Run them to verify they fail**

Run: `.venv/bin/python -m pytest tests/migration/test_oemaestro_inventory.py -v`
Expected: FAIL (inventory file missing; `--package` unknown)

- [ ] **Step 3: Add `--package`; generate the inventory**

Over the Task 1 checkout: `api_inventory.py cpp --include-root <checkout>/include/oemaestro --namespace OEMaestro -I <OpenEye include dir> -I <maeparser include dir if a header needs it>` (the spec's command; without `--methods`, as the spec gives it) then `api_inventory.py python --source <tree>/python/oemaestro/__init__.py --package oemaestro`, into one TSV.

- [ ] **Step 4: Run the tests; add missing map rows**

Expected: PASS once every inventory row is mapped. Expected additions include `cpp:OEMaestro::operator|`, `operator&`, `operator^` and `operator~` (one row each, covering the `Tag` and `Perception` overloads; destination `cpp:vallis::chem::io::maestro::operator|` and so on, `renamed`). A symbol with no obvious destination under the spec's rules is a plan conflict for your human partner. Also run `.venv/bin/python -m pytest tests/migration -q`: the oefp inventory tests still pass.

- [ ] **Step 5: Commit**

```bash
git add scripts/migration/api_inventory.py docs/migration/oemaestro-inventory.tsv tests/migration/test_oemaestro_inventory.py docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv
git commit -m "test: inventory oemaestro's public API independently of the API map"
```

### Task 4: Disposition manifest

**Risk tier:** high — writes the disposition and baseline records the manifest check trusts

**Depends on:** Task 3

**Files:**
- Create: `docs/migration/baseline-oemaestro.tsv` (copied from Task 1), `docs/migration/disposition-maestro.tsv`
- Modify: `BACKLOG.md` (one line per baseline test that failed or errored, if any)
- Test: `tests/migration/test_check_manifest.py`

**Interfaces:**
- Produces: `docs/migration/disposition-maestro.tsv` with columns `source old_test_id destination new_test_ids stage reason`. `vallis-chem` rows: destination `chem`, same ID, stage `3`. `oemaestro` rows: destination `chem`, stage `3` (C++) or `4` (Python), new IDs per the file and suite mapping below; or `removed` with a reason.

New test IDs follow Task 5's file mapping. GoogleTest suite names (as they are at `8410083`) drop `OE` and follow the API map: in `test_maestro_reader.cpp`, `MaestroReaderTest` becomes `CtReaderTest` and `StreamAdapterTest` becomes `StreamsTest`; `MaestroWriterTest` (CT level, `test_maestro_writer.cpp`) becomes `CtWriterTest`; `OEMaestroReaderTest` becomes `MaestroReaderTest`; `OEReadMaestroTest` becomes `ReadMaestroTest`; `OEMaestroWriterTest` becomes `MaestroWriterTest`; `OEWriteMaestroTest` becomes `WriteMaestroTest`; `OEReadMaestroDesignUnitTest` becomes `ReadMaestroDesignUnitTest`; `MolConverterTest` becomes `ConverterTest`; `MaestroMolTest` becomes `MolTest`; `MaestroTestData` keeps its name; `OEMaestroTagConverter` becomes `TagConverterTest`; `BoundedQueueTest`, `DesignUnitReaderTest`, `ReadStatus`, `ResidueClassifierTest` and `ThreadedReaderTest` keep theirs. Test names inside a suite change only where they contain an `OE` name of oemaestro's. Python node IDs move from `tests/python/test_oemaestro.py` to `tests/python/io/maestro/test_maestro.py` and from `test_oemaestro_writer.py` to `tests/python/io/maestro/test_maestro_writer.py`, with test names unchanged unless they contain an `OE` name. Removed, each with its reason: every test in `test_oeio_handler.cpp` and `test_oeio_integration.py` ("oeio plugin; replaced by test_maestro_handler.cpp"), `test_package_imports.py` ("replaced by the API map test"), Python tests of `MaestroMol`, `MaestroReader`/`MaestroWriter` (CT level) and `MolConverter` ("parser layer is internal; covered by its C++ tests"), tests of `set_conf_test` with an OpenEye object or the `num_threads=` keyword ("replaced by ReaderConfig.set_conf_test / set_num_threads; see test_maestro_config.py"), tests of oemaestro's runtime loading. `test_read_status.cpp` tests that check oemaestro's own `ReadResult` type port to io's `ReadResult` where the behavior survives.

- [ ] **Step 1: Write the failing test**

```python
def test_maestro_disposition_covers_both_baselines(tmp_path):
    # results synthesized from the disposition (every new ID with its baseline outcome) pass
    # --through-stage 4 with both baselines; nothing is undisposed, duplicate or invalid
    result = run_check(["--baseline", "docs/migration/baseline-oemaestro.tsv",
                        "--baseline", "docs/migration/baseline-vallis-chem-maestro-base.tsv",
                        "--disposition", "docs/migration/disposition-maestro.tsv",
                        "--repo", "chem", "--through-stage", "4",
                        "--results", str(synthesized_results(tmp_path))])
    assert result.returncode == 0
    for prefix in ("undisposed", "duplicate", "invalid"):
        assert prefix not in result.stdout
```

Reuse `run_check` and `synthesized_results` (`tests/migration/test_check_manifest.py:609-672`), generalizing `synthesized_results` to take the disposition and baseline paths if it hard-codes the fingerprint ones; `test_fingerprint_disposition_covers_both_baselines` must keep passing.

- [ ] **Step 2: Run to verify it fails**, then **Step 3: write the two TSVs**, then **Step 4: run** `.venv/bin/python -m pytest tests/migration/test_check_manifest.py -v` (Expected: PASS)

- [ ] **Step 5: Commit**

```bash
git add docs/migration/baseline-oemaestro.tsv docs/migration/disposition-maestro.tsv tests/migration/test_check_manifest.py BACKLOG.md
git commit -m "test: record the oemaestro baseline and the Maestro disposition"
```

## Stage 2: Import

### Task 5: Verbatim import of oemaestro's tracked files

**Risk tier:** low — file copies with unchanged content; nothing is built

**Depends on:** Task 4

**Files (all Create, content byte-identical to `8410083`):**

| oemaestro | vallis-chem |
|---|---|
| `include/oemaestro/OEMaestroReader.h`, `OEReadMaestro.h` | `include/vallis/chem/io/maestro_reader.h`, `include/vallis/chem/io/read_maestro.h` |
| `include/oemaestro/OEMaestroWriter.h`, `OEWriteMaestro.h` | `include/vallis/chem/io/maestro_writer.h`, `include/vallis/chem/io/write_maestro.h` |
| `include/oemaestro/OEMaestroDesignUnitReader.h`, `OEReadMaestroDesignUnit.h` | `include/vallis/chem/io/maestro_design_unit_reader.h`, `include/vallis/chem/io/read_maestro_design_unit.h` |
| `include/oemaestro/Enums.h`, `OEMaestroTagConverter.h` | `include/vallis/chem/io/maestro/config.h`, `include/vallis/chem/io/maestro/tag_converter.h` |
| `include/oemaestro/MaestroMol.h`, `MaestroReader.h`, `MaestroWriter.h`, `MolConverter.h`, `StreamAdapter.h`, `BoundedQueue.h`, `ResidueClassifier.h`, `Error.h`, `ReadStatus.h`, `oemaestro.h` | `src/io/maestro/mol.h`, `ct_reader.h`, `ct_writer.h`, `converter.h`, `streams.h`, `bounded_queue.h`, `residue_classifier.h`, `error.h`, `read_status.h`, `oemaestro.h` |
| `src/MaestroMol.cpp`, `MaestroReader.cpp`, `MaestroWriter.cpp`, `MolConverter.cpp`, `StreamAdapter.cpp`, `ResidueClassifier.cpp`, `OEMaestroTagConverter.cpp` | `src/io/maestro/mol.cpp`, `ct_reader.cpp`, `ct_writer.cpp`, `converter.cpp`, `streams.cpp`, `residue_classifier.cpp`, `tag_converter.cpp` |
| `src/OEMaestroReader.cpp`, `OEReadMaestro.cpp`, `OEMaestroWriter.cpp`, `OEWriteMaestro.cpp`, `OEMaestroDesignUnitReader.cpp`, `OEReadMaestroDesignUnit.cpp`, `oeio_handler.cpp` | `src/io/maestro/maestro_reader.cpp`, `read_maestro.cpp`, `maestro_writer.cpp`, `write_maestro.cpp`, `maestro_design_unit_reader.cpp`, `read_maestro_design_unit.cpp`, `maestro_handler.cpp` |
| `data/pdb_solvent_codes.txt`, `data/pdb_cofactor_codes.txt` | `src/io/maestro/data/` (same names) |
| `swig/oemaestro.i` | `swig/io_maestro.i` |
| `tests/cpp/test_maestro_mol.cpp`, `test_maestro_reader.cpp`, `test_maestro_writer.cpp`, `test_mol_converter.cpp`, `test_maestro_tag_converter.cpp`, `test_bounded_queue.cpp`, `test_residue_classifier.cpp` | `tests/cpp/io/maestro/test_mol.cpp`, `test_ct_reader.cpp`, `test_ct_writer.cpp`, `test_converter.cpp`, `test_tag_converter.cpp`, `test_bounded_queue.cpp`, `test_residue_classifier.cpp` |
| `tests/cpp/test_oemaestro_reader.cpp`, `test_oemaestro_writer.cpp`, `test_oe_write_maestro.cpp`, `test_design_unit_reader.cpp`, `test_threaded_reader.cpp`, `test_read_status.cpp` | `tests/cpp/io/maestro/test_maestro_reader.cpp`, `test_maestro_writer.cpp`, `test_write_maestro.cpp`, `test_design_unit_reader.cpp`, `test_threaded_reader.cpp`, `test_read_status.cpp` |
| `tests/python/test_oemaestro.py`, `test_oemaestro_writer.py` | `tests/python/io/maestro/test_maestro.py`, `test_maestro_writer.py` |
| `tests/data/*` | `tests/data/maestro/*` |

Not imported, because vallis-chem's own files replace them or the disposition removes their tests: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `tests/cpp/test_main.cpp`, `tests/cpp/test_oeio_handler.cpp`, `swig/CMakeLists.txt`, `python/`, `tests/python/test_oeio_integration.py`, `tests/python/test_package_imports.py`, `scripts/`, `pyproject.toml`, `vrzn.toml`, `README.md`, `CHANGELOG.md`, `LICENSE` (oemaestro is the same author's MIT code; vallis-chem's MIT `LICENSE` covers it), `CMakePresets.json`, `.github/`, `.idea/`, `issues/`.

- [ ] **Step 1: Copy the files** with `git -C /Users/johnss51/Development/cpp/oemaestro show 8410083:<path> > <dest>` (binary-safe for `8G66.maegz` and `simple.mae.gz`).

- [ ] **Step 2: Verify the copies**

Run, for every row: `cmp <(git -C /Users/johnss51/Development/cpp/oemaestro show 8410083:<path>) <dest>`
Expected: no output. Nothing is added to CMake in this task, so the build is unchanged.

- [ ] **Step 3: Commit**

```bash
git add include/vallis/chem/io/maestro_reader.h include/vallis/chem/io/read_maestro.h include/vallis/chem/io/maestro_writer.h include/vallis/chem/io/write_maestro.h include/vallis/chem/io/maestro_design_unit_reader.h include/vallis/chem/io/read_maestro_design_unit.h include/vallis/chem/io/maestro src/io/maestro swig/io_maestro.i tests/cpp/io/maestro tests/python/io/maestro tests/data/maestro
git commit -m "chore: import oemaestro@8410083 sources unchanged"
```

## Stage 3: C++

### Task 6: Build the parser layer, config and tag converter in vallis-chem

**Risk tier:** high — moves the `BoundedQueue` concurrency code and adds a third-party build dependency with visibility rules

**Depends on:** Task 5

**Files:**
- Modify: `CMakeLists.txt` (maeparser and Boost; `src/io/maestro/{mol,ct_reader,ct_writer,converter,streams,residue_classifier,tag_converter}.cpp` in io's source list)
- Modify: `include/vallis/chem/io/maestro/config.h`, `include/vallis/chem/io/maestro/tag_converter.h`
- Modify: `src/io/maestro/{mol,ct_reader,ct_writer,converter,streams,bounded_queue,residue_classifier}.h` and their `.cpp`, `src/io/maestro/tag_converter.cpp`
- Delete: `src/io/maestro/error.h`, `src/io/maestro/oemaestro.h`
- Modify: `tests/cpp/io/CMakeLists.txt`, `tests/cpp/io/maestro/{test_mol,test_ct_reader,test_ct_writer,test_converter,test_tag_converter,test_bounded_queue,test_residue_classifier}.cpp`

**Interfaces:**
- Produces (public, `vallis::chem::io::maestro`, in `config.h`): `enum Tag : unsigned int { TAG_NONE = 0x0, TAG_TYPE = 0x1, TAG_OWNER = 0x2, TAG_NAME = 0x4, TAG_ALL = 0x7 }` with `operator| & ^ ~`; `enum Perception : unsigned int { PERCEPTION_NONE = 0x0, PERCEPTION_CONNECTIVITY = 0x1, PERCEPTION_RINGS = 0x2, PERCEPTION_BOND_ORDERS = 0x4, PERCEPTION_IMPLICIT_HYDROGENS = 0x8, PERCEPTION_FORMAL_CHARGES = 0x10, PERCEPTION_ALL = 0x1F, PERCEPTION_DEFAULT = 0x1A }` with the same operators; `enum WriteMode : unsigned int { WRITE_CREATE = 0, WRITE_APPEND = 1 }`; `inline unsigned int detail::default_num_threads()` (min(2, hardware threads), 1 when unknown); `class ReaderConfig` (constructors and `Get/SetTags`, `Get/SetPerception`, `Get/SetNumThreads` as oemaestro's `OEMaestroReaderConfig`; plus `void SetConfTest(unsigned int)` throwing `std::invalid_argument` for a value above `oechem::CONF_TEST_ABS_CANONICAL`, and `unsigned int GetConfTest() const`, default `oechem::CONF_TEST_DEFAULT`); `class WriterConfig` (as `OEMaestroWriterConfig`). `config.h` includes `vallis/chem/io/oechem_config.h`.
- Produces (public, `tag_converter.h`): `class maestro::TagConverter` with oemaestro's `OEMaestroTagConverter` members, types renamed.
- Produces (internal, `vallis::chem::io::maestro::detail`): `Atom`, `Bond`, `Mol`; `CtReader(const std::string&)`, `CtReader(std::shared_ptr<std::istream>)`, `bool Read(Mol&)`; `CtWriter(const std::string&, WriteMode = WRITE_CREATE)`, `CtWriter(std::shared_ptr<std::ostream>, WriteMode = WRITE_CREATE)`, `bool Write(const Mol&)`, `void Close()`; `Converter` (`ConvertToOE`, `ConvertToMaestro` x2, tag and perception accessors); `InputStreamBuf`, `InputStreamAdapter`, `make_input_stream`, `OutputStreamBuf`, `OutputStreamAdapter`, `make_output_stream`, the gzip streams, `is_gzip_filename`, `make_gzip_istream`, `make_gzip_ostream`; `BoundedQueue<T>`; `solvent_codes()`, `cofactor_codes()`, `is_solvent_residue`, `is_cofactor_residue`.
- Errors: where oemaestro threw `MaestroParseError` because a file or stream could not be opened, throw `io::FileError`; for a malformed CT block, `io::FormatError`; `MaestroConvertError` becomes `io::FormatError`; `OEMaestroError` (closed writer, `WRITE_APPEND` with a gzip name) becomes `io::Error`.

**Mirror:** `CMakeLists.txt:44-66` for the FetchContent block; oemaestro `CMakeLists.txt:46-69` for maeparser's options, `STATIC_MAEPARSER` and the Boost include; `tests/cpp/MolIO/CMakeLists.txt:47-53` for private includes and the data-directory define.

- [ ] **Step 1: Update the imported tests to the new names and add the new ones**

Rename uses in the seven test files (namespaces, `detail::` names, `TEST_DATA_DIR` becomes the io test target's data-directory define (`VALLIS_IO_TEST_DATA_DIR`, `tests/cpp/io/CMakeLists.txt:54`) followed by `"/maestro"`, exception types per the Errors line). Add:

```cpp
TEST(StreamsTest, GzipNameIsCaseInsensitive) {
    EXPECT_TRUE(detail::is_gzip_filename("X.MAE.GZ"));
    EXPECT_TRUE(detail::is_gzip_filename("x.MaeGz"));
    EXPECT_FALSE(detail::is_gzip_filename("x.mae"));
}
TEST(CtReaderTest, UpperCaseGzipNameReadsAsGzip) {
    // copy simple.mae.gz to <tmp>/SIMPLE.MAE.GZ; CtReader reads the same atom count as simple.mae
}
TEST(CtReaderTest, MissingFileThrowsFileError) {
    EXPECT_THROW(detail::CtReader("does_not_exist.mae"), io::FileError);
}
TEST(ConverterTest, InvalidBondIndexThrowsFormatError) {
    // reading invalid_bond_index.mae through CtReader + Converter throws io::FormatError
}
TEST(ReaderConfigTest, ConfTestDefaultsAndValidates) {
    maestro::ReaderConfig cfg;
    EXPECT_EQ(cfg.GetConfTest(), oechem::CONF_TEST_DEFAULT);
    cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC);
    EXPECT_EQ(cfg.GetConfTest(), oechem::CONF_TEST_ISOMERIC);
    EXPECT_THROW(cfg.SetConfTest(5), std::invalid_argument);
}
```

- [ ] **Step 2: Add the seven test files to the io test target and run to verify the build fails**

Run: `cmake --build --preset local`
Expected: compile errors naming `detail::CtReader`, `maestro::ReaderConfig` and the other new names.

- [ ] **Step 3: Add maeparser and Boost to CMake**

FetchContent maeparser `v1.3.2` with `MAEPARSER_USE_BOOST_IOSTREAMS`, `MAEPARSER_BUILD_SHARED_LIBS`, `MAEPARSER_BUILD_TESTS` OFF; set `POSITION_INDEPENDENT_CODE ON`, `CXX_VISIBILITY_PRESET hidden`, `VISIBILITY_INLINES_HIDDEN ON` on the `maeparser` target; `target_compile_definitions(maeparser PUBLIC STATIC_MAEPARSER)`; `find_package(Boost REQUIRED)`, then `target_include_directories(maeparser PRIVATE ${Boost_INCLUDE_DIRS})` and `target_include_directories(vallis_chem PRIVATE ${Boost_INCLUDE_DIRS})` (the spec makes Boost private to both; vallis_chem needs it because its sources include maeparser headers, which include Boost); `target_link_libraries(vallis_chem PRIVATE maeparser)`. A comment states why Boost is needed with iostreams off (maeparser includes Boost algorithm, dynamic_bitset and spirit headers unconditionally). The io test target links nothing new: its tests include only `src/io/maestro/` headers, which do not include maeparser.

- [ ] **Step 4: Rename the code to make the tests pass**

Namespaces and names per the Interfaces block; headers include each other by their new paths; `is_gzip_filename` compares the suffix case-insensitively. Remove `error.h` and `oemaestro.h`; `read_status.h` stays until Task 7.

- [ ] **Step 5: Run the tests**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "MolTest|CtReaderTest|CtWriterTest|ConverterTest|TagConverterTest|BoundedQueue|ResidueClassifier|StreamsTest|ReaderConfigTest" --output-on-failure`
Expected: PASS. Also `ctest --test-dir build/debug` overall: every earlier test still passes.

- [ ] **Step 6: Commit**

```bash
git add CMakeLists.txt include/vallis/chem/io/maestro src/io/maestro tests/cpp/io
git commit -m "feat: build the Maestro parser layer on maeparser inside io"
```

### Task 7: Public readers, writer and one-call functions

**Risk tier:** high — changes the threaded reader's lifecycle (the pimpl and its worker threads) along with the public C++ API

**Depends on:** Task 6

**Files:**
- Modify: `include/vallis/chem/io/maestro_reader.h`, `maestro_writer.h`, `maestro_design_unit_reader.h`, `src/io/maestro/maestro_reader.cpp`, `maestro_writer.cpp`, `maestro_design_unit_reader.cpp`
- Delete (contents folded into the files above): `include/vallis/chem/io/read_maestro.h`, `write_maestro.h`, `read_maestro_design_unit.h`, `src/io/maestro/read_maestro.cpp`, `write_maestro.cpp`, `read_maestro_design_unit.cpp`, `src/io/maestro/read_status.h`
- Modify: `include/vallis/chem/io.h` (umbrella: the three reader/writer headers and `maestro/config.h`, `maestro/tag_converter.h`), `CMakeLists.txt` (three sources)
- Modify: `tests/cpp/io/CMakeLists.txt`, `tests/cpp/io/maestro/{test_maestro_reader,test_maestro_writer,test_write_maestro,test_design_unit_reader,test_threaded_reader,test_read_status}.cpp`

**Interfaces:**
- Consumes: Task 6's `maestro::ReaderConfig` (`GetConfTest`), `WriterConfig`, `WriteMode`, `detail::CtReader`, `CtWriter`, `Converter`.
- Produces (`vallis::chem::io`):
  - `class MaestroReader`: `explicit MaestroReader(const std::string& filename, maestro::ReaderConfig config = {})`; `explicit MaestroReader(OEPlatform::oeifstream& ifs, maestro::ReaderConfig config = {})`; `bool Read(OEChem::OEMol&)` (groups consecutive CT blocks under the config's conformer test); `bool Read(OEChem::OEMolBase&)` (one CT block); `ReadResult TryRead(OEChem::OEMol&)`; `ReadResult TryRead(OEChem::OEMolBase&)`; `bool CanResynchronize() const` (false); `maestro::Perception GetPerception() const`; `maestro::Tag GetTagFormat() const`; `maestro::ReaderConfig GetConfig() const`; move-only. No `SetConfTest`.
  - `MaestroReader read_maestro(const std::string&, maestro::ReaderConfig = {})`, `MaestroReader read_maestro(OEPlatform::oeifstream&, maestro::ReaderConfig = {})`, `bool read_maestro(const std::string&, OEChem::OEMolBase&, maestro::ReaderConfig = {})`, `bool read_maestro(OEPlatform::oeifstream&, OEChem::OEMolBase&, maestro::ReaderConfig = {})`, in `maestro_reader.h`.
  - `class MaestroWriter`: constructors `(const std::string&, maestro::WriteMode = maestro::WRITE_CREATE)`, `(const std::string&, const maestro::WriterConfig&)`, `(OEPlatform::oeofstream&, maestro::WriteMode = maestro::WRITE_CREATE)`, `(OEPlatform::oeofstream&, const maestro::WriterConfig&)`; `bool Write(const OEChem::OEMolBase&)` (one CT block per conformer); `void Close()`; move-only; pimpl, so `maestro_writer.h` includes no `src/` header.
  - `bool write_maestro(...)`, the four overloads of oemaestro's `OEWriteMaestro`, in `maestro_writer.h`.
  - `class MaestroDesignUnitReader`: oemaestro's `OEMaestroDesignUnitReader` with `maestro::ReaderConfig`; `bool Read(OEBio::OEDesignUnit&)`; `SetLigandPredicate`, `SetSolventPredicate`, `SetCofactorPredicate` taking `const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>&`; the three getters.
  - `read_maestro_design_unit(...)`, the four overloads of `OEReadMaestroDesignUnit`, in `maestro_design_unit_reader.h`.
- Invariant: public headers include only public headers (`vallis/chem/io/...`, OpenEye, the standard library).

- [ ] **Step 1: Update the imported tests and add the new ones**

Rename uses; `SetConfTest(new OEIsomericConfTest)` calls become `cfg.SetConfTest(oechem::CONF_TEST_ISOMERIC)` on the config passed to the constructor; `test_read_status.cpp` uses io's `ReadResult`. Add:

```cpp
TEST(MaestroReaderTest, GroupsConformersFromConfig) {
    // conformers.mae with CONF_TEST_ISOMERIC: same molecule count and NumConfs() per molecule
    // as oemaestro's grouping test in test_oemaestro_reader.cpp at 8410083 (copy its expected values)
}
TEST(MaestroReaderTest, LastGroupAtEndOfFileIsReturned) {
    // with grouping on, the final Read(OEMol&) returns true with the last group, then false
}
TEST(MaestroReaderTest, HeaderOnlyFileReadsNothing) {
    // write zero molecules with MaestroWriter to <tmp>/empty.mae, close; MaestroReader.Read returns false,
    // TryRead returns ReadStatus::EndOfStream
}
TEST(MaestroReaderTest, AbandonedThreadedReaderShutsDown) {
    // write 100 copies of simple.mae's molecule to <tmp>/many.mae (the queues hold 2 * num_threads = 8 items, so
    // the producer is still mid-file); num_threads 4: read one molecule, destroy the reader; the test finishes (ctest TIMEOUT 30)
}
TEST(MaestroReaderTest, EveryOneCallOverloadCompilesAndWorks) {
    // each of the four read_maestro, four write_maestro and four read_maestro_design_unit overloads is called once
    // (path and oeifstream/oeofstream, with and without config or target) and returns the expected result
}
TEST(MaestroReaderTest, MissingFileThrowsFileError) {
    EXPECT_THROW(io::MaestroReader("does_not_exist.mae"), io::FileError);
}
TEST(MaestroWriterTest, AppendToGzipNameThrowsError) {
    EXPECT_THROW(io::MaestroWriter(tmp / "x.maegz", maestro::WRITE_APPEND), io::Error);
}
TEST(MaestroWriterTest, UpperCaseGzipNameWritesGzip) {
    // write simple.mae's molecule to <tmp>/OUT.MAEGZ; the file starts with bytes 0x1f 0x8b and reads back
}
```

Set `TIMEOUT 30` on the threaded test through `gtest_discover_tests(... PROPERTIES TIMEOUT 30)` or a per-test property.

- [ ] **Step 2: Run to verify the build fails** (`cmake --build --preset local`; Expected: errors naming `io::MaestroReader`)

- [ ] **Step 3: Rename, fold the one-call headers in, add the writer's pimpl, build the conformer test from `GetConfTest()`**

The reader maps the five `CONF_TEST_*` values to `OEDefaultConfTest`, `OEOmegaConfTest`, `OEAbsoluteConfTest`, `OEIsomericConfTest`, `OEAbsCanonicalConfTest` as io's OEChem handler does (`src/MolIO/oechem_handler.cpp:160-176`).

- [ ] **Step 4: Run the tests**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure`
Expected: PASS, including every earlier test.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/io.h include/vallis/chem/io src/io/maestro CMakeLists.txt tests/cpp/io
git commit -m "feat: add io::MaestroReader, MaestroWriter and MaestroDesignUnitReader"
```

### Task 8: Built-in Maestro format handler

**Risk tier:** standard — registers a format in the process-wide registry and defines its error contract

**Depends on:** Task 7

**Files:**
- Create: `include/vallis/chem/io/maestro_handler.h`, `tests/cpp/io/maestro/test_maestro_handler.cpp`
- Modify: `src/io/maestro/maestro_handler.cpp`, `CMakeLists.txt`, `swig/io.i` (force-link declaration and call only), `include/vallis/chem/io.h`, `tests/cpp/io/CMakeLists.txt`

**Interfaces:**
- Consumes: Task 7's `MaestroReader`, `MaestroWriter`; `maestro::ReaderConfig`, `WriterConfig`; io's `FormatHandler`, `Source`, `Sink`, `ReadResult`, `read_ok`, `read_end`, `read_error`, registration macro.
- Produces (`vallis::chem::io::builtin`): `class MaestroHandler : public FormatHandler` (`Info()` returns name `"Maestro"`, extensions `{".mae.gz", ".maegz", ".mae"}`, description `"Schrodinger Maestro format"`, read and write true, threaded read and write false; `MakeReader`, `MakeWriter`); `class MaestroSource : public Source` (`Next(OEChem::OEGraphMol&)`, `Next(OEChem::OEMolBase&)`, `TryNext(OEChem::OEMolBase&)`, `CanResynchronize()` false, `Position()` `std::nullopt`); `class MaestroSink : public Sink` (`Write`, `Close` forwarding to `MaestroWriter`).
- Produces: `void vallis::chem::io::force_link_maestro_handler()` (the spec's and API map's name; the existing built-ins are named `io_force_link_<format>_handler` at `swig/io.i:176-184`), empty, defined in `maestro_handler.cpp`; `swig/io.i` declares it beside the other built-in force-link functions and calls it from the same static initializer.
- Behavior: a CT block that fails makes `Next` issue `OESystem::OEThrow.Warning("io: Maestro record %zu in %s could not be read: %s", index, path, message)` (0-based CT-block index) and return false, and false on every later call; `TryNext` returns `read_error(message, false)` and then `read_end()`. Given an `OEMCMolBase`, `Next`/`TryNext` read with grouping (`MaestroReader::Read(OEMol&)`, into the target directly when it is an `OEChem::OEMol`, otherwise into a local `OEMol` then `OECopyMol`); given any other `OEMolBase`, one CT block. Config `std::any`: `maestro::ReaderConfig`/`WriterConfig` as given; `oechem::ReaderConfig` gives `num_threads` (0 keeps the Maestro default) and `conf_test`; `oechem::WriterConfig` is ignored; empty means defaults; any other type warns `"io: Maestro reader received an unexpected config type; using defaults"` (writer: `"io: Maestro writer ..."`) and uses defaults.

Correction (2026-12-24): main removed `io::oechem::ReaderConfig::num_threads`, so `io::read` on Maestro files uses `maestro::ReaderConfig`'s default thread count; an `oechem::ReaderConfig` gives `conf_test` only (commit db26f5b).

**Mirror:** `include/vallis/chem/MolIO/mmcif_handler.h:1-80`, `src/MolIO/mmcif_handler.cpp:283-295`, `swig/MolIO.i:165-177`, `tests/cpp/MolIO/test_mmcif_handler.cpp:135-180`.

- [ ] **Step 1: Write the failing tests** in `test_maestro_handler.cpp`

```cpp
TEST(MaestroHandlerTest, RegisteredForTheThreeExtensions)       // registry lookup of a.mae, a.mae.gz, a.maegz, A.MAE.GZ names "Maestro"
TEST(MaestroHandlerTest, RoundTripsEachExtensionThroughRegistry) // io::write then io::read of simple.mae's molecules to .mae, .mae.gz, .maegz: same titles and atom counts
TEST(MaestroHandlerTest, NextStopsAtCorruptRecordWithOneWarning) // corrupt_second_ct.mae: Next true, then false with one warning containing "record 1", then false; capture with an OEErrorHandler
TEST(MaestroHandlerTest, TryNextReportsRecordErrorThenEnd)       // Ok, then RecordError with resynchronized false, then EndOfStream; CanResynchronize false; Position nullopt
TEST(MaestroHandlerTest, GroupsIntoOEMolAndNotIntoGraphMol)      // conformers.mae with an oechem::ReaderConfig conf_test CONF_TEST_ISOMERIC: io::read into OEMol gives MaestroReaderTest.GroupsConformersFromConfig's counts; into OEGraphMol, one molecule per CT block
TEST(MaestroHandlerTest, LastGroupAtEndOfFileIsReturned)
TEST(MaestroHandlerTest, HonorsMaestroReaderConfig)              // TAG_NAME: SD tag keys have no type/owner prefix
TEST(MaestroHandlerTest, HonorsOEChemNumThreads)                 // num_threads 1 and 4 give identical molecules
TEST(MaestroHandlerTest, WarnsOnUnexpectedConfigType)            // std::any(42): one warning with the exact text above; defaults used
TEST(MaestroHandlerTest, HeaderOnlyFileYieldsNothing)            // no molecules, no warning
```

- [ ] **Step 2: Run to verify they fail** (build errors naming `builtin::MaestroHandler`)

- [ ] **Step 3: Implement the handler, its header, the force-link function and the `io.i` call**

- [ ] **Step 4: Run** `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure` (Expected: PASS)

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/io/maestro_handler.h include/vallis/chem/io.h src/io/maestro/maestro_handler.cpp CMakeLists.txt swig/io.i tests/cpp/io
git commit -m "feat: register Maestro as a built-in io format"
```

### Task 9: Hidden-symbol check and Stage 3 verification

**Risk tier:** high — changes `check_exported_symbols.py`, whose verdict the acceptance checks trust

**Depends on:** Task 8

**Files:**
- Modify: `scripts/check_exported_symbols.py`
- Create: `tests/python/io/maestro/test_exported_symbols.py`

**Interfaces:**
- Consumes: `scripts/check_exported_symbols.py <library>` (fingerprint Stage 1): exit 1 listing offenders, 0 otherwise.

Resolved 2026-12-23: the classifier is `is_offender(symbol: str) -> bool` (`scripts/check_exported_symbols.py:61`), and the namespace list is the regex `_NAMESPACE` at line 25.

- [ ] **Step 1: Write the failing tests**

```python
def test_maestro_and_boost_symbols_are_flagged():
    # the script's classifier flags "schrodinger::mae::Reader::next(std::string const&)"
    # and "boost::dynamic_bitset<unsigned long>::resize(unsigned long, bool)", and not "vallis::chem::io::MaestroReader::Read(OEChem::OEMol&)"

def test_libvallis_chem_exports_no_maeparser_or_boost_symbol():
    # run the script over the built libvallis_chem in the vallis.chem package directory; returncode == 0
```

- [ ] **Step 2: Run to verify the first fails**, **Step 3: add `schrodinger::` and `boost::` to the namespace list**, **Step 4: run both** (Expected: PASS)

- [ ] **Step 5: Clean build, full run, manifest through stage 3, lint**

Run: `rm -rf build/debug && cmake --preset local && cmake --build --preset local && uv pip install --config-settings editable_mode=compat -e python/ && bash scripts/migration/run_tests.sh . build/debug && python3 scripts/migration/check_manifest.py --baseline docs/migration/baseline-oemaestro.tsv --baseline docs/migration/baseline-vallis-chem-maestro-base.tsv --disposition docs/migration/disposition-maestro.tsv --repo chem --through-stage 3 --results build/debug/results`, then `bash scripts/lint_cpp.sh`, `ruff check python tests scripts`
Expected: all exit 0. Where a new test ID differs from the disposition in a way Task 4 did not predict, correct the disposition row in this commit.

- [ ] **Step 6: Commit**

```bash
git add scripts/check_exported_symbols.py tests/python/io/maestro/test_exported_symbols.py docs/migration/disposition-maestro.tsv
git commit -m "test: check that maeparser and Boost stay hidden in libvallis_chem"
```

## Stage 4: Python

### Task 10: Python bindings for the Maestro API

**Risk tier:** high — binds the threaded reader's iteration and teardown into Python (abandoned iteration must join the worker threads), along with the public Python API

**Depends on:** Task 9

**Files:**
- Modify: `swig/io_maestro.i` (rewritten), `swig/io.i` (`%include "io_maestro.i"`), `swig/openeye_typemaps.i` (`OEUnaryAtomPred`), `swig/CMakeLists.txt` (dependency on `io_maestro.i` if the io module lists its `.i` dependencies), `CMakeLists.txt` (SDK staging copies `io_maestro.i` if `.i` files are listed one by one)
- Create: `python/vallis/chem/io/maestro.py`, `tests/python/io/maestro/test_maestro_config.py`, `tests/python/io/maestro/test_maestro_io.py`
- Modify: `python/vallis/chem/io/__init__.py`, `tests/python/io/maestro/test_maestro.py`, `tests/python/io/maestro/test_maestro_writer.py`

**Interfaces:**
- Consumes: Tasks 6 to 8's C++ API.
- Produces (Python, `vallis.chem.io`): `MaestroReader(source, config=None)`, `MaestroWriter(destination, config_or_mode=None)`, `MaestroDesignUnitReader(source, config=None)` (the SWIG classes), `read_maestro(source, mol=None, config=None)` (returns a `MaestroReader` when `mol` is `None`, else `bool`), `write_maestro(destination, mol, config=None) -> bool`, `read_maestro_design_unit(source, du=None, config=None)`; all six in `__all__`. `source` is `str`, `os.PathLike` or `oechem.oeifstream`; `destination` is `str`, `os.PathLike` or `oechem.oeofstream`.

Correction (2026-12-24): at the user's direction (Task 13 review) the writer takes oemaestro's keywords, `MaestroWriter(destination, config=None, mode=None)` (a positional second argument may be a config or a mode; both keywords together raise `TypeError`), replacing `config_or_mode=`, and `MaestroReader` gains oemaestro's idempotent `close()`, backed by a new C++ `MaestroReader::Close()`.
- Produces (Python, `vallis.chem.io.maestro`): `ReaderConfig`, `WriterConfig`, `TagConverter`, `TAG_NONE`, `TAG_TYPE`, `TAG_OWNER`, `TAG_NAME`, `TAG_ALL`, the eight `PERCEPTION_*`, `WRITE_CREATE`, `WRITE_APPEND`, and `__all__` listing exactly these.
- In `_io_ext`: `%rename(MaestroReaderConfig)`, `%rename(MaestroWriterConfig)`, `%rename(MaestroTagConverter)` for the three `maestro::` classes; none of the three in `vallis.chem.io.__all__`. `%ignore` the C++ `read_maestro`, `write_maestro`, `read_maestro_design_unit`, move constructors and move assignments.
- `%pythoncode`: `MaestroReader.__iter__`/`__next__` (each step a new `oechem.OEGraphMol`, or `oechem.OEMol` read through `read(OEMol)` when `get_config().get_conf_test() != CONF_TEST_DEFAULT`; `StopIteration` at end); `MaestroDesignUnitReader.__iter__`/`__next__` (new `oechem.OEDesignUnit` each step); `__enter__`/`__exit__` on `MaestroReader` (exit returns `False`) and `MaestroWriter` (exit calls `close()`, returns `False`). `%pythonprepend` on the three constructors converts an `os.PathLike` first argument with `os.fspath`.
- Typemap: `DEFINE_OE_TYPE_CHECKER(oeunaryatompred, "openeye.oechem", "OEUnaryAtomPred")` and `OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEUnaryPredicate<OEChem::OEAtomBase>, _vallis_is_oeunaryatompred, "Expected OEUnaryAtomPred object.")`, with the `OEChem::OEUnaryAtomPred` typedef from oemaestro `swig/oemaestro.i:36-46`.

**Mirror:** `swig/openeye_typemaps.i:200-210,425`; `python/vallis/chem/MolIO/__init__.py:1-40,480` (explicit re-exports and `__all__`); `tests/python/MolIO/test_mmcif.py:1-70`.

- [ ] **Step 1: Update the imported Python tests and write the new ones**

In `test_maestro.py` and `test_maestro_writer.py`: `from oemaestro import X` becomes the API map's destination; `OEMaestroReader(...)` becomes `io.MaestroReader(...)`; config methods snake_case; `set_conf_test(oechem.OEIsomericConfTest())` becomes `cfg.set_conf_test(io.CONF_TEST_ISOMERIC)`; the `num_threads=` keyword becomes `cfg.set_num_threads(n)`; the data fixture points at `tests/data/maestro`. New:

```python
# test_maestro_config.py
def test_maestro_module_exports_exactly_the_short_names():
    from vallis.chem.io import maestro
    assert set(maestro.__all__) == {"ReaderConfig", "WriterConfig", "TagConverter", "TAG_NONE", "TAG_TYPE",
        "TAG_OWNER", "TAG_NAME", "TAG_ALL", "PERCEPTION_NONE", "PERCEPTION_CONNECTIVITY", "PERCEPTION_RINGS",
        "PERCEPTION_BOND_ORDERS", "PERCEPTION_IMPLICIT_HYDROGENS", "PERCEPTION_FORMAL_CHARGES",
        "PERCEPTION_ALL", "PERCEPTION_DEFAULT", "WRITE_CREATE", "WRITE_APPEND"}

def test_maestro_config_does_not_shadow_oechem_config():
    from vallis.chem import io
    from vallis.chem.io import maestro
    assert io.ReaderConfig is not maestro.ReaderConfig
    assert "MaestroReaderConfig" not in io.__all__

def test_set_conf_test_rejects_unknown_value():
    from vallis.chem.io import maestro
    with pytest.raises(RuntimeError):
        maestro.ReaderConfig().set_conf_test(5)

# test_maestro_io.py
def test_iteration_groups_conformers_from_config(data_dir)        # conformers.mae, CONF_TEST_ISOMERIC: OEMol items, counts as the C++ grouping test
def test_io_read_groups_conformers_by_default_oemol(data_dir)     # io.read(path, io.ReaderConfig with conf_test ISOMERIC) gives the same counts
@pytest.mark.parametrize("suffix", [".mae", ".mae.gz", ".maegz"])
def test_io_round_trip_each_extension(data_dir, tmp_path, suffix) # io.read(simple.mae) -> io.write(tmp/out+suffix).append -> io.read: same titles and atom counts
def test_io_read_and_write_convert_maestro_to_sdf(data_dir, tmp_path)  # io.read(simple.mae) -> io.write(out.sdf).append -> same titles
def test_path_objects_are_accepted(data_dir, tmp_path)            # pathlib.Path into MaestroReader, MaestroWriter, MaestroDesignUnitReader, read_maestro, write_maestro, read_maestro_design_unit
def test_read_maestro_forms(data_dir)                             # no mol -> MaestroReader; with OEGraphMol -> True and populated
def test_write_maestro_returns_true_and_reads_back(tmp_path)
def test_missing_file_raises_file_error()                         # pytest.raises(io.FileError)
def test_invalid_bond_index_raises_format_error(data_dir)         # pytest.raises(io.FormatError)
def test_breaking_out_of_threaded_iteration_shuts_down(data_dir)  # 100-CT file written to tmp_path; num_threads 4, break after one, del reader; run in a subprocess with timeout=30, which must exit 0
def test_design_unit_predicate_from_python(data_dir)              # set_ligand_predicate(oechem.OEIsResidueName("XYZ")) then delete the predicate object; read still works
```

- [ ] **Step 2: Run to verify they fail**

Run: `.venv/bin/python -m pytest tests/python/io/maestro -v`
Expected: FAIL (`ImportError` for `MaestroReader`, `maestro`)

- [ ] **Step 3: Write `io_maestro.i`, the typemap, `maestro.py` and the `__init__.py` functions and exports; rebuild and reinstall**

- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python -q` (Expected: PASS, including every earlier Python test)

- [ ] **Step 5: Commit**

```bash
git add swig python/vallis/chem/io CMakeLists.txt tests/python/io/maestro
git commit -m "feat: bind the Maestro readers and writer in vallis.chem.io"
```

### Task 11: API map, legacy-name and SDK acceptance tests

**Risk tier:** low — test-only

**Depends on:** Task 10

**Files:**
- Create: `tests/python/io/maestro/test_api_map.py`
- Modify: `tests/python/test_sdk.py`

**Interfaces:**
- Consumes: the API map (`source destination disposition note`), `vallis.chem.get_include()`, `get_swig_dir()`, `get_cmake_dir()`.

- [ ] **Step 1: Write the tests**

```python
def test_python_destinations_exist():
    # every py: destination of a renamed, replaced or reused row resolves by import (attribute path, or a
    # method on a class for "Class.method" destinations)

def test_cpp_destinations_are_declared():
    # every cpp: destination of a renamed, replaced or reused row appears in the inventory of the built SDK headers:
    # scripts/migration/api_inventory.py cpp --include-root <get_include()>/vallis/chem/io --namespace "" --methods
    # (method destinations such as ReaderConfig::SetConfTest come from the --methods rows; internal destinations
    #  are checked under src/io/maestro with the same script)

def test_removed_and_internal_python_names_are_absent():
    # for removed and internal py: rows, the source name is not an attribute of vallis.chem.io or vallis.chem.io.maestro

def test_reused_names_point_at_the_renamed_classes():
    from vallis.chem import io
    assert io.MaestroReader.__name__ == "MaestroReader" and hasattr(io.MaestroReader, "try_read")
    assert hasattr(io.MaestroWriter, "close") and not hasattr(io.MaestroWriter, "write_ct")

def test_no_legacy_name_in_shipped_surface():
    # under get_include(), get_swig_dir(), get_cmake_dir() and python/vallis/chem/io/*.py:
    # no "OEMaestro", "oemaestro/", "OEMAESTRO_"; and no unqualified cpp: source name from renamed, replaced,
    # internal or removed rows appears as a whole identifier in the SDK headers, except names that are also an
    # unqualified destination in the map (MaestroReader, MaestroWriter, ReadResult, ReadStatus, default_num_threads, ...)
```

Correction (2026-12-23): `test_reused_names_point_at_the_renamed_classes` asserts `hasattr(io.MaestroReader, "get_config")` instead of `try_read`. oemaestro's Python API at `8410083` never had `try_read`, the API map has no Python `try_read` row, and Task 10 leaves `TryRead` unbound (`swig/io_maestro.i`, `%ignore`) because io's `ReadResult` has no Python binding; `read()` raises `FormatError` instead.

In `tests/python/test_sdk.py`:

```python
def test_sdk_has_maestro_and_no_third_party_headers():
    inc = Path(get_include())
    assert (inc / "vallis/chem/io/maestro_reader.h").is_file()
    assert (Path(get_swig_dir()) / "io_maestro.i").is_file()
    assert not list(inc.rglob("maeparser*")) and not (inc / "boost").exists() and not list(inc.rglob("*.hpp"))
```

- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/io/maestro/test_api_map.py tests/python/test_sdk.py -v`
Expected: PASS. A failure is a defect in Tasks 6 to 10 (fix it there, in this commit) or a map error (fix the row and say so in the commit message).

- [ ] **Step 3: Commit**

```bash
git add tests/python/io/maestro/test_api_map.py tests/python/test_sdk.py
git commit -m "test: check the Maestro API against the API map and the shipped SDK"
```

### Task 12: Stage 4 verification

**Risk tier:** low — verification and lint only

**Depends on:** Task 11

**Files:** none unless a check fails

- [ ] **Step 1: Clean build, full run, manifest through stage 4, lint, types**

Run: the Task 9 Step 5 sequence with `--through-stage 4`, then `mypy python/vallis`
Expected: all exit 0.

- [ ] **Step 2: Commit any disposition corrections** (`git commit -m "test: correct Maestro disposition IDs"`), or nothing.

## Stage 5: Packaging and documentation

### Task 13: CI, notices, README, CHANGELOG, BACKLOG

**Risk tier:** standard — changes the wheel CI's build dependencies on three platforms, with notices and documentation

**Depends on:** Task 12

**Files:**
- Modify: `.github/workflows/build-wheels.yml`, `THIRD_PARTY_NOTICES.txt`, `README.md`, `CHANGELOG.md`, `BACKLOG.md`, `tests/python/io/test_package_notices.py`
- Create: `LICENSES/maeparser-MIT.txt`, `LICENSES/Boost-BSL-1.0.txt`

- [ ] **Step 1: Extend the notices test**

```python
def test_notices_name_maeparser_and_boost():
    notices = (ROOT / "THIRD_PARTY_NOTICES.txt").read_text()
    assert "maeparser v1.3.2" in notices and "https://github.com/schrodinger/maeparser" in notices
    assert "Boost" in notices and "BSL-1.0" in notices
    assert (ROOT / "LICENSES/maeparser-MIT.txt").is_file() and (ROOT / "LICENSES/Boost-BSL-1.0.txt").is_file()
```

and add the two licence paths to `test_installed_distribution_carries_notices`'s suffix list.

- [ ] **Step 2: Write the notices and licence files**

maeparser's `LICENSE` from the fetched v1.3.2 source; Boost's `LICENSE_1_0.txt`. Entries follow `THIRD_PARTY_NOTICES.txt:1-16`: maeparser "compiled into libvallis_chem's Maestro reader and writer"; Boost "header-only templates (algorithm, dynamic_bitset, spirit) compiled into maeparser".

- [ ] **Step 3: CI**

Add `boost-devel` to the `dnf install` list at `.github/workflows/build-wheels.yml:46-50` (line numbers amended 2026-12-23); add `brew install boost` to the macOS "Install build dependencies" step (`:243`); in the `build-windows` job (`:385`, its own "Install build dependencies" step at `:419`), before its CMake configure, add oemaestro's "Download Boost headers" step (oemaestro `.github/workflows/build-wheels.yml` at `8410083`, lines 353-372: Boost 1.86.0 `.7z` from archives.boost.io, `BOOST_ROOT` into `$GITHUB_ENV`). Windows testing stays deferred; the step only keeps the existing Windows wheel job building.

- [ ] **Step 4: README, CHANGELOG, BACKLOG**

README io section: a "Maestro files" subsection with the spec's usage block (config, `io.MaestroReader`, `io.MaestroWriter`, conversion through `io.read`/`io.write`), the design unit reader, and a sentence that oemaestro's `oemaestro` command has no replacement command. CHANGELOG under the first unreleased version: "Added" (Maestro format, the six names and `io.maestro`), "Changed for oemaestro users" (every API map rename, the `conf_test` config field replacing `SetConfTest`, io exceptions replacing oemaestro's, the dropped `num_threads=` keyword and the dropped command), naming oemaestro 0.9.1 (`8410083`) as the source. BACKLOG: "Merge `src/io/maestro/streams.*` gzip streams with io's gunzip helpers (`src/io/structure/gunzip.h`, `src/io/gz_suffix.h`), kept separate in the Maestro port to avoid changing parser input code while moving it."

- [ ] **Step 5: Check the decision records against what was built**

Read the three Maestro records in `docs/hyperpowers/decisions/`; each still describes the built code. A mismatch is reported to your human partner, not edited silently.

- [ ] **Step 6: Run** `.venv/bin/python -m pytest tests/python/io/test_package_notices.py -v` after reinstalling (Expected: PASS)

- [ ] **Step 7: Commit**

```bash
git add .github/workflows/build-wheels.yml THIRD_PARTY_NOTICES.txt LICENSES README.md CHANGELOG.md BACKLOG.md tests/python/io/test_package_notices.py
git commit -m "docs: document the Maestro format and add maeparser and Boost notices"
```

- [ ] **Step 8: Run the wheel CI on the branch (needs your human partner's approval to push)**

The workflow runs only on `v*` tags and `workflow_dispatch` (`.github/workflows/build-wheels.yml:3-6`), so it needs `maestro-port` on `origin`. Stop and ask your human partner to approve pushing the branch. On approval: `git push -u origin maestro-port`, `gh workflow run build-wheels.yml --ref maestro-port`, then `gh run watch <run-id> --exit-status` (check `gh api user --jq .login` first, per the user's GitHub account rules). Expected: the Linux, macOS and Windows build jobs pass. A Windows failure that the latest `main` run shares is reported, not fixed here; any other failure is fixed in this task before Task 14.

## Stage 6: Merge and archive

### Task 14: Merge into main and archive oemaestro

**Risk tier:** standard — merges into the default branch and commits in a second repository

**Depends on:** Task 13

**Files:**
- Modify (conflict resolution only): the merge-expected files listed in the spec's "Branch and sequencing"
- Modify (oemaestro, branch `master`): `/Users/johnss51/Development/cpp/oemaestro/README.md`

- [ ] **Step 1: Check the preconditions**

Fingerprint phase 1 is on `main` (checked in Setup, 2026-12-23; the branch has been deleted, so the old `merge-base` command no longer applies). Task 13 Step 8's wheel CI run must have passed; if it has not run, stop here.

- [ ] **Step 2: Merge main into maestro-port and rerun acceptance**

`git merge main` in the worktree; resolve conflicts in the shared files by keeping both sides' additions. Then the Task 12 Step 1 sequence (clean build, full run, manifest through stage 4, lint, mypy) and `.venv/bin/python -m pytest tests/python/io/maestro tests/python/test_sdk.py -q`.
Expected: all exit 0.

- [ ] **Step 3: Merge into main locally**

From the main checkout: `git merge --no-ff maestro-port`. Do not push.

- [ ] **Step 4: Write and commit the oemaestro archive note**

At the top of oemaestro's `README.md`, above the existing content, a section stating each fact in the spec's "oemaestro archive note" list: archived with no further releases; code now in vallis-chem's `vallis.chem.io` (C++ `vallis::chem::io`) from the vallis-chem version whose CHANGELOG entry carries the port; the mapping in vallis-chem's `docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv` with the three inline renames (`OEMaestroReader` to `vallis.chem.io.MaestroReader`, `OEReadMaestro` to `vallis.chem.io.read_maestro`, `OEMaestroReaderConfig` to `vallis.chem.io.maestro.ReaderConfig`); the `oemaestro` command has no replacement command, and `io.read` with `io.write` converts files.

```bash
git -C /Users/johnss51/Development/cpp/oemaestro add README.md
git -C /Users/johnss51/Development/cpp/oemaestro commit -m "docs: archive oemaestro in favor of vallis-chem's io module"
```

Expected: `git -C /Users/johnss51/Development/cpp/oemaestro log -1 --format=%s -- README.md` prints that message. Not pushed; offer the push to your human partner along with vallis-chem's.
