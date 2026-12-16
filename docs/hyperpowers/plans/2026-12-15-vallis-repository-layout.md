# Vallis Repository Layout Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-15-vallis-repository-layout-design.md`

**Goal:** Move oeio and oehealth into vallis-chem and vallis-bio under the `vallis` / `Vallis::` names, with vallis-bio linking a shared vallis-chem library, both building and passing their migrated tests locally.

**Architecture:** vallis-chem builds one shared library (`libvallis_chem`) and one SWIG extension per module (`MolIO`, `MolHealth`), all written flat into `python/vallis/chem/`, plus an SDK directory (headers, `.i` files, `VallisChemConfig.cmake`). vallis-bio finds that SDK through `vallis.chem.get_cmake_dir()`, links the library, `%import`s `MolHealth.i`, and builds `libvallis_bio` and the `StructureHealth` extension into `python/vallis/bio/`. `vallis` is a PEP 420 namespace package in both.

**Tech Stack:** C++17, CMake >= 3.26, SWIG 4.5.1 (`/opt/homebrew/bin/swig`), cmake-openeye v1.3.0, OpenEye Toolkits 2026.1 (shared, from the `openeye-toolkits` wheel), GoogleTest v1.15.2, Python >= 3.11 with uv virtualenvs, pytest, click/rich-click, ruff, mypy, clang-format, clang-tidy, vrzn.

## Global Constraints

- oeio (`/Users/johnss51/Development/cpp/oeio`, commit `9bfde6c`) and oehealth (`/Users/johnss51/Development/cpp/oehealth`, commit `31aa4dc`) are never modified. Read them with `git -C <repo> show 31aa4dc:<path>` or `git archive`, never by building inside them.
- C++17, CMake >= 3.26, Python >= 3.11, SWIG >= 4.4.1; both repositories use the same SWIG (`/opt/homebrew/bin/swig`, 4.5.1).
- OpenEye is linked shared from the `openeye-toolkits` wheel (`OPENEYE_USE_SHARED`) in both repositories. vallis-bio's configure fails with a clear message when it is not.
- cmake-openeye is pinned to `v1.3.0` in both repositories.
- Project-local uv virtualenvs only (`.venv/` per repository, `uv venv --python 3.12`). Nothing is installed into the micromamba `main` environment.
- Machine paths (`OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits`, `Python3_EXECUTABLE`) live only in a gitignored `CMakeUserPresets.json` that inherits the tracked presets.
- No API restyling: oeio's snake_case methods and lowercase sub-namespaces (`structure`, `builtin`, `cube`) stay; toolkit-descriptive names (`OEChemHandler`, `OEChemMolSource`, `OEChemMolSink`) and OpenEye's own names stay; JSON `schema_version` stays 2 (superseded by the 2026-12-16 correction below: version 3 with the `health_*` keys).
- Renames follow the spec's rename table exactly. Header guards become `VALLIS_MOLIO_*`, `VALLIS_MOLHEALTH_*`, `VALLIS_STRUCTUREHEALTH_*`; CMake options `VALLIS_CHEM_*` / `VALLIS_BIO_*`; version macros `VALLIS_CHEM_VERSION_*` / `VALLIS_BIO_VERSION_*`.
- Both packages start at version `0.1.0`, managed by vrzn (`/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn`); never hand-edit version strings once `vrzn.toml` exists.
- Docstrings are reStructuredText (`:param:`, `:returns:`, `:raises:`); C++ comments are Doxygen-compatible; C++ classes and methods PascalCase, free functions snake_case, constants CAPITAL_SNAKE_CASE (new code only; moved code keeps its names).
- Commits: no `Co-Authored-By` or other attribution lines. Before every commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. In this environment, git commands that write `.git` (init, add, commit) fail inside the Bash sandbox with "Operation not permitted"; rerun that one command with the sandbox off.
- vallis-bio tasks (Stages 2 and 4) commit in `/Users/johnss51/Development/cpp/vallis-bio`; every other task commits in `/Users/johnss51/Development/cpp/vallis-chem`.
- The spec's three-commit sequence ("scaffold", "verbatim import", "rename and build fixes") holds per repository; in vallis-chem the rename commit is split into a MolIO commit (Task 3) and a MolHealth commit (Task 4) so each can be reviewed alone.
- `check_manifest` in later tasks means `python scripts/migration/check_manifest.py --baseline docs/migration/baseline-oeio.tsv --baseline docs/migration/baseline-oehealth.tsv --disposition docs/migration/disposition.tsv`, run from vallis-chem; a `...` after the script name stands for these three flags.
- Test results go to `<build-dir>/results/`: GoogleTest XML (`--gtest_output=xml:<build-dir>/results/<name>-cpp.xml`) and pytest report logs (`--report-log=<build-dir>/results/<name>-py.jsonl`, from the `pytest-reportlog` plugin installed in every `.venv`). `bash /Users/johnss51/Development/cpp/vallis-chem/scripts/migration/run_tests.sh <repo-root> <build-dir> [pytest args...]` (Task 1) clears that directory, runs every GoogleTest binary under `<build-dir>/tests/cpp/` and `pytest tests` with the extra args, writes the files, and exits 0 even when tests fail, so baseline failures do not stop it. A test run's own exit status is never the pass criterion: `check_manifest ... --results <build-dir>/results` is.
- Golden comparisons (Tasks 13 and 18) run the CLI with the current directory at the repository root and the input given as `tests/data/<file>`, as the baseline was recorded. Before comparing, the new report and the golden report are normalized identically: the root suite's name and description (`oehealth` / `Assessments chosen on the oehealth command line.` against the new program name), and any program-version field, are replaced by fixed placeholders. Everything else must be equal.
- A disposition split pair (two rows, `chem` and `bio`, for one old test) obliges two tasks: the task that moves the test's file into vallis-chem writes the chem half (C++ in Task 4, Python in Task 6, CLI in Task 13), keeping only assertions vallis-chem's code can satisfy; the vallis-bio task that moves it writes the bio half (Tasks 10, 11, 17, 18). Each half carries the new ID its row names.
- `check_manifest` fails on any failed or errored result it was not told to expect (`unexpected-failure:`) and on any incomplete result file (`invalid-results:`: a pytest collection error, a missing SessionFinish, an exit status other than 0 or 1, including 5 for no tests collected). So a stage's `run_tests.sh` call passes `--ignore=<path>` for each test file whose disposition rows all belong to a later stage and which cannot load or pass yet (for example vallis-bio's chain-break Python file at Stage 2), and names those files in the task's report.
- Correction (2026-12-15), SWIG module naming: an extension module named with a leading double underscore (`__MolIO`) is name-mangled inside class bodies, and SWIG proxies refer to it in every class, so the import fails. The user chose: every `.i` file declares `%module(package="vallis.chem") _<Module>` (vallis-bio: `package="vallis.bio"`), exactly as the spec says, so the proxy is `_<Module>.py` and a cross-repository `%import` resolves base classes to `vallis.chem._MolHealth`; the compiled extension is named `_<Module>_ext` (`_MolIO_ext`, `_MolHealth_ext`, `_StructureHealth_ext`), set with SWIG's `-interface _<Module>_ext` flag and an `OUTPUT_NAME _<Module>_ext` override on the `openeye_add_swig_module` target, next to the INSTALL_RPATH override. `prepare` and the tests name these `_<Module>_ext` modules wherever the tasks below write `__<Module>`.
- Correction (2026-12-16), decision 2 (RDKit-style module names under a `vallis` namespace): the rename table listed the JSON schema (`schema_version` 2) as unchanged. At the final review the user chose to drop the remaining OE branding from the report schema: the JSON keys and OEChem tags `oehealth_severity`, `oehealth_codes` and `oehealth_version` become `health_severity`, `health_codes` and `health_version`, and `JSON_SCHEMA_VERSION` becomes 3 so readers can tell the layouts apart. The golden files in `docs/migration/golden/` keep oehealth's output; the golden tests in both repositories map the three old keys to the new names and `schema_version` 2 to 3 before comparing, and nothing else.
- **Merge-expected files:** `BACKLOG.md`, `docs/migration/disposition.tsv`

## Review Focus

- Importing `vallis.bio.StructureHealth` before anything from `vallis.chem`: a user expects one `libvallis_chem` image and working results regardless of import order (test in Task 11).
- Rebuilding vallis-chem after a header is deleted or renamed: the SDK must not keep the stale header, or vallis-bio compiles against code that no longer exists (test in Task 7).
- Reading an mmCIF file written by oeio 0.7.x (with `_oeio_*` categories): a user expects the file to read without error, with the `_oeio_*` data ignored, as the spec's decision says (test in Task 3).
- Calling `vallis.chem.get_cmake_dir()` on a checkout that has not been built: a user expects an error naming the build step, not a path that does not exist (test in Task 7).
- Running the CLIs' default check on a small-molecule-only file and on a protein-ligand complex: a user expects the same report `oehealth check` gave, apart from the root suite's name (golden files in Task 1, tests in Tasks 13 and 18).

## Grounding

- CMake options and naming: `/Users/johnss51/Development/cpp/oeio/CMakeLists.txt:17-21`, repository-prefixed `option()` lines.
- Library target, include dirs, private deps, Windows `NOGDI`: `/Users/johnss51/Development/cpp/oehealth/CMakeLists.txt:125-153`.
- gemmi populated without `add_subdirectory`, private include: `/Users/johnss51/Development/cpp/oeio/CMakeLists.txt:45-57,128`.
- SWIG version floor and fatal message: `/Users/johnss51/Development/cpp/oeio/CMakeLists.txt:59-81`.
- SWIG module call: `/Users/johnss51/Development/cpp/oehealth/swig/CMakeLists.txt:1-26`.
- cmake-openeye target and module naming (`<NAME>_python`, `_<NAME>`), library copy, RPATH: `/Users/johnss51/Development/cpp/cmake-openeye/OpenEyeSWIG.cmake:51-52,179-260`.
- `_build_info.py` written per module into the output directory: `/Users/johnss51/Development/cpp/cmake-openeye/OpenEyeSWIG.cmake:364-416`.
- OpenEye runtime preload layer and extension import: `/Users/johnss51/Development/cpp/oehealth/python/oehealth/__init__.py:27-604`.
- Plugin discovery and its warning on failure: `/Users/johnss51/Development/cpp/oeio/python/oeio/__init__.py:522-542`; its tests `/Users/johnss51/Development/cpp/oeio/tests/python/test_plugin_discovery.py:1-30`.
- GoogleTest build and test-data define: `/Users/johnss51/Development/cpp/oehealth/tests/cpp/CMakeLists.txt:1-60`.
- Python fixtures and `importorskip`: `/Users/johnss51/Development/cpp/oehealth/tests/python/conftest.py:1-30`.
- CLI suite and assessment tables, `build_root`, rST docstrings: `/Users/johnss51/Development/cpp/oehealth/python/oehealth/cli/running.py:31-74`.
- CLI test shape (CliRunner, data paths, default leaves): `/Users/johnss51/Development/cpp/oehealth/tests/python/test_cli.py:1-44`.
- C++ error handling (`std::invalid_argument` documented with `\throws`): `/Users/johnss51/Development/cpp/oehealth/include/oehealth/assessment.h:39-46`.
- vrzn locations: `/Users/johnss51/Development/cpp/oehealth/vrzn.toml`.
- clang-format, clang-tidy (`HeaderFilterRegex` at line 20): `/Users/johnss51/Development/cpp/oehealth/.clang-format`, `/Users/johnss51/Development/cpp/oehealth/.clang-tidy:1-22`.
- ruff and mypy configuration: `/Users/johnss51/Development/cpp/oehealth/pyproject.toml:113-146`.
- Cookiecutter variables and post-generation `git init`: `/Users/johnss51/Development/cookiecutter/openeye-swig/cookiecutter.json`, `/Users/johnss51/Development/cookiecutter/openeye-swig/hooks/post_gen_project.py:20-22`.
- CMake package config for an in-package SDK: none: no existing pattern (the source repositories only use `install(EXPORT)`, `/Users/johnss51/Development/cpp/oehealth/CMakeLists.txt:166-179`).
- Loaded-image inspection from Python: none: no existing pattern.
- Test manifest reconciliation: none: no existing pattern.

---

## Stage 0: Baseline

### Task 1: Baseline test manifests, golden CLI outputs, and the reconcile script

**Risk tier:** high — its script's output is the acceptance verdict every later stage trusts, and it writes the durable baseline records.

**Depends on:** none

**Files:**
- Create: `scripts/migration/check_manifest.py`, `scripts/migration/run_tests.sh`
- Create: `tests/migration/test_check_manifest.py`
- Create: `docs/migration/baseline-oeio.tsv`, `docs/migration/baseline-oehealth.tsv`
- Create: `docs/migration/disposition.tsv`
- Create: `docs/migration/golden/` (JSON reports, listed below)

**Interfaces:**
- Produces: TSV formats. `baseline-*.tsv` columns `source  test_id  outcome` (source `oeio`|`oehealth`; outcome `passed`|`failed`|`skipped`|`error`). `disposition.tsv` columns `source  old_test_id  destination  new_test_ids  stage  reason` (destination `chem`|`bio`|`both`|`removed`; `new_test_ids` comma-separated, empty only for `removed`; `stage` 1–4 is the stage by which the new tests must pass; `reason` required for `removed` and for splits). A split across repositories (spec Part 0: one test mixing chemistry and protein cases) is written as exactly two rows for the same `old_test_id`, one with destination `chem` and one with `bio`, each with its own `new_test_ids`, `stage` and a `reason` beginning `split:`; that is the only case in which an `old_test_id` may appear twice. A split within one repository is one row with several `new_test_ids`. A pytest `test_id` is the pytest node ID exactly as pytest reports it (`tests/python/test_cli.py::TestCheck::test_x[param]`), read from the `nodeid` of `"$report_type": "TestReport"` lines in a report log; the outcome is `failed` if any phase failed, `error` if setup or teardown failed, `skipped` if skipped, else `passed`. A GoogleTest `test_id` is `<Suite>.<Test>` (parameterized: `<Prefix>/<Suite>.<Test>/<Index>`) from the `classname` and `name` of each `<testcase>` in the XML; a `<failure>` child means `failed`, `result="skipped"` or a `<skipped>` child means `skipped`.
- Produces: `python scripts/migration/check_manifest.py --baseline <tsv>... --disposition <tsv> --repo chem|bio --through-stage N --results <dir>...` (reads every `*.xml` and `*.jsonl` in each `--results` directory) exits 0 when (a) every baseline test appears in the disposition exactly once, or exactly twice as a `chem` + `bio` split pair, and (b) every `new_test_id` of a row whose destination is `--repo` or `both` and whose stage is <= N appears in the results with the expected outcome; otherwise exits 1 and prints one line per problem (`missing:`, `unexpected-outcome:`, `undisposed:`, `duplicate:`). Expected outcome: the baseline outcome for a one-to-one move; for a split, `passed` unless the old test's baseline outcome was `failed` or `error`, which carries to every replacement.

- [ ] **Step 1: Write the failing tests for the reconcile script**

In `tests/migration/test_check_manifest.py`, build small TSV, GoogleTest XML and report-log fixtures in `tmp_path` and call `main(argv) -> int`:
- `test_all_moved_and_passing_returns_zero`: one baseline row `passed`, disposition `chem`, results have the new id passing; `main([...]) == 0`.
- `test_missing_new_test_reports_missing`: results lack the id; returns 1 and stdout contains `missing: <new id>`.
- `test_baseline_failure_is_expected_to_fail`: baseline `failed`, results `failed`; returns 0. Results `passed`; returns 1 with `unexpected-outcome:`.
- `test_pytest_node_ids_are_exact`: a report log with `nodeid` `tests/python/test_a.py::TestB::test_c[x-1]` (setup passed, call failed, teardown passed) yields that exact id with outcome `failed`; a class-less `tests/python/test_a.py::test_d` yields that id.
- `test_gtest_parameterized_id`: XML `<testcase classname="Inst/Suite" name="Case/0">` yields `Inst/Suite.Case/0`.
- `test_undisposed_baseline_test`: a baseline id absent from disposition; returns 1 with `undisposed: <id>`.
- `test_duplicate_disposition_row`: same `old_test_id` twice with the same destination; returns 1 with `duplicate: <id>`.
- `test_cross_repo_split_pair`: one baseline test with a `chem` row (stage 1) and a `bio` row (stage 4), both reasons `split: ...`; under `--repo chem --through-stage 1` only the chem IDs are checked and no `duplicate:` is printed; a `chem` + `both` pair or a pair without the `split:` reason returns 1 with `duplicate: <id>`.
- `test_later_stage_rows_are_ignored`: a row with `stage` 3 is not checked under `--through-stage 1`.
- `test_both_destination_checked_in_each_repo`: a `both` row is checked under `--repo chem` and `--repo bio`.
- `test_removed_row_needs_reason`: `removed` with empty reason returns 1.

- [ ] **Step 2: Run them and see them fail**

Run: `uv run --with pytest pytest tests/migration/test_check_manifest.py -q`
Expected: FAIL (module not found).

- [ ] **Step 3: Implement `main(argv: list[str] | None = None) -> int` in `scripts/migration/check_manifest.py`**

argparse for the flags above; `xml.etree.ElementTree` for GoogleTest XML and `json` for report logs; stdlib only. Also an `--emit-baseline <source> --results <dir>` mode that prints baseline TSV rows. Write `run_tests.sh` per its Global Constraints contract (`set -u`, not `set -e`; `find <build-dir>/tests/cpp -type f -perm -u+x -name '*_tests'`).

- [ ] **Step 4: Run them and see them pass**

Run: `uv run --with pytest pytest tests/migration/test_check_manifest.py -q`
Expected: 12 passed (the 11 listed tests plus the comma-in-brackets split test).

- [ ] **Step 5: Build the baseline in a scratch directory**

`mkdir -p $TMPDIR/baseline/oeio $TMPDIR/baseline/oehealth`, then `git -C <repo> archive <commit> | tar -x -C $TMPDIR/baseline/<repo>` for both repositories; one scratch venv `$TMPDIR/baseline/.venv` (`uv venv --python 3.12`) with `openeye-toolkits`, `pytest`, `pytest-reportlog`, `click>=8.2`, `rich>=13.0`, `rich-click>=1.8.9`, `cnotebook>=4.0`, `marimo`. Assumption: openeye-toolkits 2026.1 has a wheel for Python 3.12, validate via this `uv pip install`, before Task 5. Configure each with `-DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits -DPython3_EXECUTABLE=$TMPDIR/baseline/.venv/bin/python -DSWIG_EXECUTABLE=/opt/homebrew/bin/swig`, build, `pip install --config-settings editable_mode=compat -e python/` into the scratch venv.

- [ ] **Step 6: Record the manifests**

Run `bash scripts/migration/run_tests.sh $TMPDIR/baseline/<repo> $TMPDIR/baseline/<repo>/build` for each (with the scratch venv first on `PATH`), then `python scripts/migration/check_manifest.py --emit-baseline <repo> --results $TMPDIR/baseline/<repo>/build/results > docs/migration/baseline-<repo>.tsv`. Record the counts by outcome in the commit message.

- [ ] **Step 7: Record the golden CLI outputs**

From the oehealth scratch tree, with `tests/data` files, write to `docs/migration/golden/`:
- `default-1IEP.json`: `oehealth check --format json tests/data/1IEP.pdb` (protein-ligand complex)
- `default-STI.json`: `oehealth check --format json tests/data/STI_ideal.sdf`
- `default-1crn.json`: `oehealth check --format json tests/data/1crn.pdb`
- `ligand-STI.json`: `oehealth check --suite ligand_geometry --format json tests/data/STI_ideal.sdf`
- `exit-codes.tsv`: `name  exit_code` for each of the four runs.

- [ ] **Step 8: Validate the marimo demo assumption**

Copy `/Users/johnss51/Development/cpp/oehealth/examples/oehealth_demo.py` to the scratch tree and run `python oehealth_demo.py` with the scratch venv. Record "runs" or the error in the commit message; on error, Task 19 moves it as is with a BACKLOG item.

- [ ] **Step 9: Write the disposition manifest**

One row per baseline test. Destinations follow the spec's split: oeio tests `chem`; oehealth tests for the framework, `clashes`, `valence`, `atom_integrity`, ligand checks, Allen table, context, index, json, result, suite, plane fit, small molecules, working copy, normalization and the Windows error-macro test `chem`; Engh & Huber, ProtOr, SASA reference, the nine protein checks, protein suite, expected atoms, targets, H-bond criteria, polar atoms `bio`; `test_measure` cases for `peptide_successor`/`peptide_predecessor` `bio`, the rest `chem`; CLI tests split by whether the case names a protein suite or protein check (`stage` 3 for chem, 4 for bio); a test that asserts both chemistry and protein behaviour in one function is a `chem` + `bio` split pair, its chemistry assertions going to chem and its protein assertions to bio; a test file that refers at load time to names a stage does not yet provide gets that stage or later for every case in it; the cross-repository tests are new and need no row. New IDs use the new paths (for example `tests/python/MolHealth/test_cli.py::test_x`; GoogleTest names keep their `Suite.Test` form unless a suite is renamed). `stage` is 1 for chem non-CLI rows, 2 for bio `chain_breaks` rows, 3 or 4 for the rest.

- [ ] **Step 10: Check the manifest is complete**

Run: `python scripts/migration/check_manifest.py --baseline docs/migration/baseline-oeio.tsv --baseline docs/migration/baseline-oehealth.tsv --disposition docs/migration/disposition.tsv --repo chem --through-stage 0 --results $TMPDIR/empty` (an empty directory)
Expected: exit 0 (stage 0 checks only completeness: no `undisposed:` or `duplicate:` lines).

- [ ] **Step 11: Commit**

```bash
git add scripts/migration tests/migration docs/migration
git commit -m "test: record the oeio and oehealth baseline and the test disposition"
```

---

## Stage 1: vallis-chem core

### Task 2: Scaffold vallis-chem and import the sources verbatim

**Risk tier:** low — mechanical: generated scaffold and byte-for-byte file copies.

**Depends on:** Task 1

**Files:**
- Create: the cookiecutter output, reshaped: `CMakeLists.txt`, `CMakePresets.json`, `pyproject.toml`, `python/pyproject.toml`, `vrzn.toml`, `LICENSE`, `.gitignore`, `scripts/build_python.py`, `.github/workflows/build-wheels.yml`
- Create (verbatim copies): every file listed under "Copy map" below

**Interfaces:**
- Produces: the tree in the spec's Part 1 source layout, with file contents unchanged from the sources.

Copy map (source path at its commit, to destination):
- oeio `include/oeio/**` to `include/vallis/chem/MolIO/**` (`oeio.h` to `MolIO.h`); `src/**` to `src/MolIO/**`; `swig/oeio.i` to `swig/MolIO.i`; `tests/cpp/**` to `tests/cpp/MolIO/**`; `tests/python/**` to `tests/python/MolIO/**`; `tests/data/**` to `tests/data/**`; `benchmarks/**` to `benchmarks/MolIO/**`; `python/oeio/__init__.py` to `python/vallis/chem/MolIO/__init__.py`; `examples/01-Introduction.ipynb` and `examples/assets/**` to `examples/**`; `LICENSES/**`, `THIRD_PARTY_NOTICES.txt` to the root; `scripts/test_static.sh` to `scripts/test_static.sh`.
- oehealth framework and chemistry: `include/oehealth/{assessment,context,index,json,result,suite}.h` to `include/vallis/chem/MolHealth/`; `include/oehealth/assessments/{clashes,valence,atom_integrity,ligand_bond_lengths,ligand_planarity}.h` to `include/vallis/chem/MolHealth/assessments/`; `src/common.h`, `src/geometry/{measure,neighbor_grid,sasa}.h`, `src/data/row_span.h` to `include/vallis/chem/MolHealth/detail/`; `src/{assessment,common,context,index,json,result,suite}.cpp`, `src/assessments/{clashes,valence,atom_integrity,ligand_bond_lengths,ligand_planarity}.cpp`, `src/data/allen_1987.*`, `src/data/allen_1987_organic_bonds.csv`, `src/geometry/{measure,neighbor_grid,sasa,plane_fit}.cpp`, `src/geometry/plane_fit.h`, `src/ligand/**` to `src/MolHealth/` (same sub-paths); `swig/oehealth.i` to `swig/MolHealth.i`; tests in the disposition with destination `chem` or `both` to `tests/cpp/MolHealth/` and `tests/python/MolHealth/`, plus `tests/cpp/{test_helpers.h,allen_1987_examples.h,allen_1987_other_drawings.h}`, `tests/python/conftest.py`; `tests/data/{1crn.pdb,1IEP.pdb,1A6M.pdb,STI_ideal.sdf,allen_1987_excerpt.csv}` to `tests/data/`; `python/oehealth/__init__.py` to `python/vallis/chem/MolHealth/__init__.py`; `python/oehealth/cli/**` to `python/vallis/chem/MolHealth/cli/**`; `python/oehealth/view.py` to `python/vallis/chem/MolHealth/view.py`; `scripts/{generate_allen_1987,check_allen_1987}.py` to `scripts/`; `.clang-format`, `.clang-tidy` to the root.
- The `.cpp` files of the helpers whose headers moved to `detail/` (`common.cpp`, `geometry/measure.cpp`, `geometry/neighbor_grid.cpp`, `geometry/sasa.cpp`; `row_span.h` is header-only) stay under `src/MolHealth/`; their `#include` lines, and those of every file including a moved header, are fixed in Task 4, not here.

- [ ] **Step 1: Generate the scaffold**

`uvx cookiecutter /Users/johnss51/Development/cookiecutter/openeye-swig --no-input -o $TMPDIR/scaffold project_name="Vallis Chem" author_name="Scott Johnson" github_org=scott-arne license=MIT python_min_version=3.11 openeye_version=2026.1.0 cloud_provider=gcs use_stable_abi=true initial_version=0.1.0 cmake_openeye_version=v1.3.0`. The hook's `git init` in the temporary directory is discarded.

- [ ] **Step 2: Move and reshape**

Move the output's files into the repository root (not its `.git`). Delete the sample (`src/vallischem.cpp`, `include/vallischem/`, `swig/vallischem.i`, `tests/cpp/test_vallischem.cpp`, `tests/python/test_vallischem.py`, `python/vallischem/`). Create empty module directories only as the copy needs them. Add to `.gitignore`: `python/vallis/chem/_sdk/`, `python/vallis/chem/*.so`, `python/vallis/chem/*.dylib`, `python/vallis/chem/_MolIO.py`, `python/vallis/chem/_MolHealth.py`, `python/vallis/chem/_build_info.py`, `CMakeUserPresets.json`, `.venv/`, `build*/`.

- [ ] **Step 3: Commit the scaffold**

```bash
git add -A
git commit -m "chore: scaffold vallis-chem from the openeye-swig cookiecutter"
```

- [ ] **Step 4: Copy the sources per the copy map**

Use `git -C <repo> show <commit>:<path> > <dest>` (or `git archive` plus moves) so only committed content is copied.

- [ ] **Step 5: Verify the copies are byte-identical**

For every copied file: `git -C <repo> show <commit>:<src> | cmp - <dest>`; expected no output. Every `chem`/`both` test file named in `disposition.tsv` exists at its new path.

- [ ] **Step 6: Commit the import**

```bash
git add -A
git commit -m "chore: import oeio@9bfde6c and the chemistry half of oehealth@31aa4dc"
```

### Task 3: MolIO renamed and built as part of the shared libvallis_chem

**Risk tier:** standard — multi-file rename plus the shared-library CMake every later task builds on.

**Depends on:** Task 2

**Files:**
- Modify: `CMakeLists.txt`, `tests/CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `benchmarks/MolIO/CMakeLists.txt`
- Create: `tests/cpp/MolIO/CMakeLists.txt`
- Modify: all of `include/vallis/chem/MolIO/**`, `src/MolIO/**`, `tests/cpp/MolIO/**`, `benchmarks/MolIO/**`
- Test: `tests/cpp/MolIO/structure/test_mmcif_read.cpp` (new case below)

**Interfaces:**
- Produces: CMake target `vallis_chem` (SHARED, `OUTPUT_NAME vallis_chem`, `INSTALL_NAME_DIR @rpath`, `POSITION_INDEPENDENT_CODE ON`, default symbol visibility) built from a list `VALLIS_CHEM_MODULES` initially `MolIO` (Task 4 appends `MolHealth`); each module contributes `src/<Module>/` sources through a per-module source list in the top-level `CMakeLists.txt`. Public include dir `include/`. Options `VALLIS_CHEM_BUILD_TESTS`, `VALLIS_CHEM_BUILD_PYTHON`, `VALLIS_CHEM_USE_STABLE_ABI`, `VALLIS_CHEM_UNIVERSAL2`, `VALLIS_CHEM_BUILD_BENCHMARKS`. Test executable `vallis_chem_molio_tests`.
- Produces: C++ namespace `Vallis::MolIO`; registration macro `VALLIS_MOLIO_REGISTER_FORMAT` (was `OEIO_REGISTER_FORMAT`); mmCIF categories `_vallis_*`.

**Mirror:** `/Users/johnss51/Development/cpp/oeio/CMakeLists.txt:45-147` for gemmi, SWIG floor, and link deps; keep its comments.

- [ ] **Step 1: Write the failing test for an oeio-era mmCIF file**

In `tests/cpp/MolIO/structure/test_mmcif_read.cpp` add `TEST(MmcifRead, OldPrefixCategoriesAreIgnored)`: a minimal mmCIF string with `_atom_site` for two bonded atoms plus an `_oeio_bond` loop naming a bond between them; reading through the MolIO mmCIF reader succeeds (no throw), gives 2 atoms, and gives 0 bonds from the `_oeio_bond` loop (the reader neither restores it nor fails). Use the file's existing in-memory read helper.

- [ ] **Step 2: Rename**

Apply the spec's rename table to MolIO: `namespace oeio` to `namespace Vallis::MolIO` (nested sub-namespaces unchanged), `#include "oeio/...` to `#include "vallis/chem/MolIO/...`, `OEIO_*` to `VALLIS_MOLIO_*`, `OEIO_VERSION_*` to `VALLIS_CHEM_VERSION_*` (value 0.1.0), `_oeio_` to `_vallis_` in sources and tests (the expected strings in tests change with them), prose in comments. Leave `OEChem*` names untouched.

- [ ] **Step 3: Build CMake for the shared library**

Top-level `CMakeLists.txt`: `cmake_minimum_required(VERSION 3.26)`, project `vallis_chem` version 0.1.0, cmake-openeye `v1.3.0`, gemmi `v0.7.5` and nlohmann_json `v3.11.3` as in the sources, SWIG floor 4.4.1 with the oeio fatal message renamed, `find_package(OpenEyePython REQUIRED)` and a `FATAL_ERROR` when `OPENEYE_USE_SHARED` is not ON ("vallis-chem must link the shared OpenEye libraries from the openeye-toolkits wheel; install openeye-toolkits into Python3_EXECUTABLE"). Library `INSTALL_RPATH` `@loader_path/../../openeye/libs/${OpenEyePython_PLATFORM};${OPENEYE_RUNTIME_LIB_DIR}` with `BUILD_WITH_INSTALL_RPATH TRUE` (`$ORIGIN` form on Linux). Tests: `tests/cpp/MolIO/CMakeLists.txt` defines `vallis_chem_molio_tests` from oeio's test list with its data-dir define renamed `VALLIS_MOLIO_TEST_DATA_DIR`. No `add_subdirectory(swig)` yet.

- [ ] **Step 4: Run the new test and see it fail or pass for the right reason**

Configure with a `CMakeUserPresets.json` `local` preset inheriting `debug` (`OPENEYE_ROOT`, `Python3_EXECUTABLE=.venv/bin/python`, `SWIG_EXECUTABLE=/opt/homebrew/bin/swig`, `VALLIS_CHEM_BUILD_PYTHON=OFF`) after `uv venv --python 3.12 && uv pip install openeye-toolkits`. Run: `cmake --preset local && cmake --build build/debug && build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_filter=MmcifRead.OldPrefixCategoriesAreIgnored`
Expected: PASS (the reader ignores unknown categories); if it fails, fix the reader so `_oeio_*` is ignored without error.

- [ ] **Step 5: Run all MolIO C++ tests**

Run: `build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_output=xml:build/debug/results/molio-cpp.xml`
Then: `check_manifest ... --repo chem --through-stage 1 --results build/debug/results`
Expected: no `unexpected-outcome:` lines and no `missing:` lines for MolIO C++ test IDs (MolHealth and Python IDs report `missing:` until Tasks 4–6).

- [ ] **Step 6: Verify the library is shared and benchmarks build**

Run: `otool -D build/debug/libvallis_chem.dylib`
Expected: prints `@rpath/libvallis_chem.dylib`.
Run: `cmake --preset local -DVALLIS_CHEM_BUILD_BENCHMARKS=ON && cmake --build build/debug && cmake --preset local -DVALLIS_CHEM_BUILD_BENCHMARKS=OFF`
Expected: the benchmarks build; the last command restores the default.

- [ ] **Step 7: Commit**

```bash
git add -A
git commit -m "refactor: rename oeio to Vallis::MolIO and build libvallis_chem as a shared library"
```

### Task 4: MolHealth renamed and built into libvallis_chem

**Risk tier:** standard — splits oehealth's sources and moves private helpers into installed headers.

**Depends on:** Task 3

**Files:**
- Modify: `CMakeLists.txt` (append `MolHealth` to `VALLIS_CHEM_MODULES`, its source list, `OpenEye::OEBio`/`OEQuacpac` and nlohmann_json deps, Windows `NOGDI`)
- Modify: all of `include/vallis/chem/MolHealth/**`, `src/MolHealth/**`, `tests/cpp/MolHealth/**`
- Create: `tests/cpp/MolHealth/CMakeLists.txt`
- Modify: `include/vallis/chem/MolHealth/detail/measure.h`, `src/MolHealth/geometry/measure.cpp` (remove `peptide_successor`, `peptide_predecessor`, `PEPTIDE_BOND_CUTOFF` if only those use it)
- Create: `include/vallis/chem/MolHealth/MolHealth.h` (umbrella; was `oehealth/oehealth.h` minus protein headers)

**Interfaces:**
- Consumes: target `vallis_chem`, `VALLIS_CHEM_MODULES` (Task 3).
- Produces: namespace `Vallis::MolHealth`; `std::shared_ptr<AssessmentSuite> Vallis::MolHealth::make_ligand_geometry_suite();` (only this factory stays in `suite.h`); detail headers `vallis/chem/MolHealth/detail/{common,measure,neighbor_grid,sasa,row_span}.h` declaring their functions in `namespace Vallis::MolHealth` (no new `detail` namespace); `is_standard_amino_acid(const std::string&) -> bool` stays in `common.h`. Test executable `vallis_chem_molhealth_tests` with define `VALLIS_MOLHEALTH_TEST_DATA_DIR`.

**Mirror:** `/Users/johnss51/Development/cpp/oehealth/CMakeLists.txt:125-153` for deps and `NOGDI`; `/Users/johnss51/Development/cpp/oehealth/tests/cpp/CMakeLists.txt:1-60` for the test target.

- [ ] **Step 1: Rename and fix includes**

`OEHEALTH` to `Vallis::MolHealth`, `#include "oehealth/...` to `vallis/chem/MolHealth/...`, private includes of the five moved helpers to `vallis/chem/MolHealth/detail/...`, `OEHEALTH_*` macros and guards to `VALLIS_MOLHEALTH_*`, version macros to `VALLIS_CHEM_VERSION_*`. Remove `make_protein_geometry_suite` and `make_protein_health_suite` from `suite.h`/`suite.cpp` (they move to vallis-bio). Update `.clang-tidy` `HeaderFilterRegex` to `.*/(include/vallis/chem/MolHealth|src/MolHealth|tests/cpp/MolHealth)/.*`.

- [ ] **Step 2: Build and run the MolHealth C++ tests**

Run: `cmake --build build/debug && build/debug/tests/cpp/MolHealth/vallis_chem_molhealth_tests --gtest_output=xml:build/debug/results/molhealth-cpp.xml`
Expected: builds without any vallis-bio header; every test passes except those `failed` in `baseline-oehealth.tsv`.

- [ ] **Step 3: Check against the manifest**

Run: `check_manifest ... --repo chem --through-stage 1 --results build/debug/results`
Expected: no `unexpected-outcome:` lines and no `missing:` lines for C++ test IDs; Python IDs still `missing:`.

- [ ] **Step 4: Commit**

```bash
git add -A
git commit -m "refactor: rename the oehealth framework and chemistry checks to Vallis::MolHealth"
```

### Task 5: OpenEye runtime layer and the MolIO extension

**Risk tier:** standard — replaces two copies of the import-time runtime layer with one shared by every extension.

**Depends on:** Task 3, Task 4

**Files:**
- Create: `python/vallis/chem/__init__.py`, `python/vallis/chem/_openeye_runtime.py`
- Modify: `python/vallis/chem/MolIO/__init__.py`, `swig/MolIO.i`, `python/pyproject.toml`, `pyproject.toml`
- Create: `swig/CMakeLists.txt`, `swig/openeye_typemaps.i`
- Modify: `CMakeLists.txt` (add `swig`), all of `tests/python/MolIO/**`
- Test: `tests/python/test_runtime.py`

**Interfaces:**
- Consumes: target `vallis_chem` (Task 3); the `MolHealth` module list entry (Task 4).
- Produces: `vallis.chem._openeye_runtime.prepare(package: str, package_dir: pathlib.Path, extension_modules: collections.abc.Sequence[str]) -> None` runs, in order, the oehealth layer's DLL-directory, library-compat, preload, cached-extension and OpenEye-version steps for every named extension module (`"__MolIO"`, ...), reading `<package>._build_info`; it is idempotent per `package`; warnings name the package (`"vallis.chem: ..."`); the alias cache root is `$XDG_CACHE_HOME/vallis` or `~/.cache/vallis`.
- Produces: `vallis/chem/__init__.py` sets `__version__ = "0.1.0"`, `__version_info__ = (0, 1, 0)` and calls `prepare("vallis.chem", <its dir>, ["_MolIO_ext", "_MolHealth_ext"])`, skipping names whose extension file is absent (Task 6 adds `__MolHealth`).
- Produces: SWIG modules declared `%module(package="vallis.chem") _<Module>` (extension `_<Module>_ext`, see the SWIG naming correction), built by `openeye_add_swig_module(NAME _<Module> ... LINK_LIBS vallis_chem PYTHON_OUTPUT_DIR ${CMAKE_SOURCE_DIR}/python/vallis/chem ...)` giving `_<Module>.py` and `__<Module>.*.so`; after each call, `set_target_properties(_<Module>_python PROPERTIES INSTALL_RPATH "@loader_path;@loader_path/../../openeye/libs/${OpenEyePython_PLATFORM}")` (`$ORIGIN` form on Linux). Every call passes the same, union `EXPECTED_LIB_VARS` (oeio's and oehealth's lists merged) so the shared `_build_info.py` does not depend on build order. `swig/openeye_typemaps.i` holds the cross-runtime typemaps once; `MolIO.i` and `MolHealth.i` `%include` it.
- Produces: `vallis.chem.MolIO` exposes oeio's Python API under its current names; entry-point group `vallis.chem.MolIO.plugins`.

**Mirror:** `/Users/johnss51/Development/cpp/oehealth/python/oehealth/__init__.py:27-604` for the runtime steps; `/Users/johnss51/Development/cpp/oeio/python/oeio/__init__.py:522-560` for plugin loading and the extension import.

- [ ] **Step 1: Write the failing runtime tests**

In `tests/python/test_runtime.py`:
- `test_prepare_is_idempotent`: calling `prepare("vallis.chem", <pkg dir>, ["_MolIO_ext"])` twice after import raises nothing and loads no second module object (`sys.modules["vallis.chem._MolIO_ext"]` identity unchanged).
- `test_cache_root_uses_xdg`: with `XDG_CACHE_HOME=<tmp_path>` monkeypatched, the runtime's cache-root helper returns `<tmp_path>/vallis`.
- `test_vallis_is_a_namespace_package`: `import vallis; vallis.__file__ is None` and `len(list(vallis.__path__)) >= 1`.
- `test_version`: `vallis.chem.__version__ == "0.1.0"` and `vallis.chem.__version_info__ == (0, 1, 0)`.

In `tests/python/MolIO/test_plugin_discovery.py` the expected group becomes `"vallis.chem.MolIO.plugins"` and the patched module path `vallis.chem.MolIO`.

- [ ] **Step 2: Rename the MolIO Python tests and see them fail**

Replace `import oeio` / `from oeio import` with `from vallis.chem import MolIO` / `from vallis.chem.MolIO import`, `oeio.` with `MolIO.`, expected `_oeio_` strings with `_vallis_`.
Run: `.venv/bin/python -m pytest tests/python/test_runtime.py tests/python/MolIO -q`
Expected: FAIL (no `vallis` package).

- [ ] **Step 3: Implement the runtime module, package inits, SWIG CMake and `MolIO.i` renames**

Move the layer from `MolIO/__init__.py` into `_openeye_runtime.py` behind `prepare`; `MolIO/__init__.py` keeps only the public re-exports (now `from vallis.chem._MolIO import ...`), the Python wrappers oeio defined over them, and `_load_plugins` with the new group. `python/pyproject.toml`: name `vallis-chem`, `packages = find_namespace:` style listing `vallis.chem`, `vallis.chem.MolIO`, `vallis.chem.MolHealth`, `vallis.chem.MolHealth.cli` with package data `*.so`, `*.dylib`, `_sdk/**`; no `vallis/__init__.py`; `dependencies = ["openeye-toolkits>=2026.1", "rich>=13.0", "click>=8.2", "rich-click>=1.8.9"]`; `[project.optional-dependencies] view = ["cnotebook>=4.0"]`. Dev dependencies in `.venv`: `pytest`, `click>=8.2`, `rich>=13.0`, `rich-click>=1.8.9`.

- [ ] **Step 4: Build, install editable, run**

Run: `cmake --preset local -DVALLIS_CHEM_BUILD_PYTHON=ON && cmake --build build/debug && uv pip install --config-settings editable_mode=compat -e python/ && .venv/bin/python -m pytest tests/python/test_runtime.py tests/python/MolIO -q --report-log=build/debug/results/molio-py.jsonl`
Expected: all pass except baseline `failed` rows; `python/vallis/chem/` holds exactly one `libvallis_chem.dylib`.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "feat: add the vallis.chem package, its shared OpenEye runtime layer and the MolIO extension"
```

### Task 6: The MolHealth extension and Python package

**Risk tier:** standard — second extension sharing the runtime and library; first cross-extension type use inside one repository.

**Depends on:** Task 4, Task 5

**Files:**
- Modify: `swig/MolHealth.i`, `swig/CMakeLists.txt`, `python/vallis/chem/MolHealth/__init__.py`, `python/vallis/chem/MolHealth/view.py`, `python/vallis/chem/__init__.py`
- Modify: all non-CLI files in `tests/python/MolHealth/**`, `tests/python/conftest.py`
- Test: `tests/python/MolHealth/test_extension_layout.py`

**Interfaces:**
- Consumes: `prepare(...)`, the SWIG CMake pattern and `openeye_typemaps.i` (Task 5).
- Produces: `vallis.chem.MolHealth` exposing the framework, `ClashAssessment`, `ValenceAssessment`, `AtomIntegrityAssessment`, `LigandBondLengthAssessment`, `LigandPlanarityAssessment` with their options structs, `make_ligand_geometry_suite`, `to_json`, `JSON_SCHEMA_VERSION`, the index and annotation names, severity/status/kind/role constants, under the names `oehealth` used. `vallis.chem.MolHealth.view` requires the `view` extra (`cnotebook>=4.0`). `MolHealth.i` uses `%shared_ptr` for `Assessment`, `AssessmentSuite` and the five assessments.

- [ ] **Step 1: Write the failing layout test**

`tests/python/MolHealth/test_extension_layout.py`:
- `test_one_library_copy`: `list(Path(vallis.chem.__file__).parent.glob("libvallis_chem*"))` has length 1, and no file named `libvallis_chem*` exists under `vallis/chem/MolIO/` or `vallis/chem/MolHealth/`.
- `test_suite_holds_assessment_from_same_module`: `MolHealth.AssessmentSuite("s", "", [MolHealth.ClashAssessment()]).Run(crambin)` returns a result with one child named `"clashes"`.

- [ ] **Step 2: Rename the MolHealth Python tests and see them fail**

`import oehealth` to `from vallis.chem import MolHealth`, `oehealth.` to `MolHealth.`; drop protein cases (they are `bio` rows in the disposition).
Run: `.venv/bin/python -m pytest tests/python/MolHealth -q --ignore=tests/python/MolHealth/test_cli.py`
Expected: FAIL (no `vallis.chem.MolHealth` extension).

- [ ] **Step 3: Rename `MolHealth.i`, add it to `swig/CMakeLists.txt`, write the re-exports**

Remove the nine protein checks' `%shared_ptr`, `%include` and `%template` lines from `MolHealth.i` (they move to `StructureHealth.i`), keeping `std::vector` templates the framework uses. `MolHealth/__init__.py` keeps only the re-exports from `vallis.chem._MolHealth` (oehealth's runtime layer is gone) and any `%pythoncode` helpers stay in the `.i`. Add `"__MolHealth"` to the `prepare` call.

- [ ] **Step 4: Build and run**

Run: `cmake --build build/debug && .venv/bin/python -m pytest tests/python/MolHealth -q --ignore=tests/python/MolHealth/test_cli.py --report-log=build/debug/results/molhealth-py.jsonl`
Expected: all pass except baseline `failed` rows; view tests run when `cnotebook` is installed (`uv pip install "cnotebook>=4.0"` in `.venv`).

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "feat: add the MolHealth extension and Python package"
```

### Task 7: The SDK and its path helpers

**Risk tier:** standard — the contract vallis-bio's build depends on.

**Depends on:** Task 6

**Files:**
- Create: `cmake/VallisChemConfig.cmake.in`
- Modify: `CMakeLists.txt` (SDK staging), `python/vallis/chem/__init__.py`
- Test: `tests/python/test_sdk.py`

**Interfaces:**
- Consumes: targets `vallis_chem`, `_MolIO_python`, `_MolHealth_python`.
- Produces: after every build, `python/vallis/chem/_sdk/` contains `include/vallis/chem/**` (exact mirror of `include/vallis/chem/`, stale files removed), `swig/{openeye_typemaps,MolIO,MolHealth}.i`, `cmake/VallisChemConfig.cmake` and `cmake/VallisChemConfigVersion.cmake` (`COMPATIBILITY ExactVersion`, version 0.1.0). The config defines `VallisChem::vallis_chem` as `IMPORTED SHARED` with `IMPORTED_LOCATION` `${CMAKE_CURRENT_LIST_DIR}/../../libvallis_chem.dylib` (`.so` on Linux), `IMPORTED_SONAME @rpath/libvallis_chem.dylib`, `INTERFACE_INCLUDE_DIRECTORIES ${CMAKE_CURRENT_LIST_DIR}/../include`, and sets `VallisChem_SWIG_DIR` to `${CMAKE_CURRENT_LIST_DIR}/../swig`; it uses only paths relative to itself.
- Produces: in `vallis.chem`: `get_include() -> str`, `get_swig_dir() -> str`, `get_cmake_dir() -> str`, `get_library_dir() -> str`, each an absolute path; the first three raise `FileNotFoundError("vallis-chem SDK not found at <path>; build vallis-chem (cmake --build) before using it")` when the directory is missing. `get_library_dir()` returns the directory holding `libvallis_chem`.

- [ ] **Step 1: Write the failing SDK tests**

`tests/python/test_sdk.py`:
- `test_cmake_dir_has_config`: `Path(get_cmake_dir(), "VallisChemConfig.cmake").is_file()` and `VallisChemConfigVersion.cmake` too.
- `test_paths_exist`: `get_include()`, `get_swig_dir()`, `get_library_dir()` are existing directories; `Path(get_include(), "vallis/chem/MolHealth/detail/measure.h").is_file()`; `Path(get_swig_dir(), "MolHealth.i").is_file()`.
- `test_sdk_headers_mirror_include`: the set of relative paths under `get_include()` equals the set under the repository's `include/` (Review Focus: stale headers).
- `test_missing_sdk_raises`: monkeypatch the module's SDK root to `tmp_path / "missing"`; `get_cmake_dir()` raises `FileNotFoundError` whose message contains `"build vallis-chem"` (Review Focus).
- `test_config_is_consumable` (marked `slow`): write a throwaway `CMakeLists.txt` in `tmp_path` that does `find_package(VallisChem 0.1.0 EXACT CONFIG REQUIRED PATHS <get_cmake_dir()> NO_DEFAULT_PATH)` and prints `$<TARGET_PROPERTY:VallisChem::vallis_chem,IMPORTED_LOCATION>` via `file(GENERATE)`; `cmake -S <tmp> -B <tmp>/b` exits 0 and the generated file names an existing `libvallis_chem`.

- [ ] **Step 2: Run and see them fail**

Run: `.venv/bin/python -m pytest tests/python/test_sdk.py -q`
Expected: FAIL (no helpers).

- [ ] **Step 3: Implement SDK staging and the helpers**

A custom target `vallis_chem_sdk`, created only when `VALLIS_CHEM_BUILD_PYTHON` is ON (the SDK lives inside the Python package; a C++-only build has no package and no SDK), `ALL`, depending on both `_*_python` targets, that removes `_sdk/include` and copies `include/` fresh, copies the `.i` files, and copies the configured config/version files. `configure_file` from `cmake/VallisChemConfig.cmake.in`; `write_basic_package_version_file`.

Correction (2026-12-15), SDK staging: a fresh copy resets every staged file's timestamp on every build, so vallis-bio would re-configure and recompile after any vallis-chem build, against the spec's "vallis-bio needs a rebuild only when vallis-chem's headers or `.i` files change". The target copies only changed files (`copy_directory_if_different` for `include/`, `copy_if_different` for the `.i`, config and version files) and prunes files under `_sdk/include` that no longer exist under `include/`, so a staged file keeps its timestamp until its source changes and stale headers still disappear.

- [ ] **Step 4: Build and run**

Run: `cmake --build build/debug && .venv/bin/python -m pytest tests/python/test_sdk.py -q`
Expected: 5 passed.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "feat: stage a vallis-chem SDK in the package and add its path helpers"
```

### Task 8: Stage 1 verification

**Risk tier:** low — runs checks only; no product code changes.

**Depends on:** Task 7

**Files:**
- Modify: `BACKLOG.md` (only if a baseline failure needs listing)

- [ ] **Step 1: Clean build and full test run**

Run: `rm -rf build/debug && cmake --preset local && cmake --build build/debug && bash scripts/migration/run_tests.sh . build/debug --ignore=tests/python/MolHealth/test_cli.py`
Expected: build succeeds; `build/debug/results/` holds two `*-cpp.xml` files and one `py.jsonl`.

- [ ] **Step 2: Reconcile**

Run: `check_manifest ... --repo chem --through-stage 1 --results build/debug/results`
Expected: exit 0.

- [ ] **Step 3: List baseline failures and commit if anything changed**

Each baseline `failed`/`error` test assigned to `chem` gets one line in `BACKLOG.md` ("fails since oeio 0.7.6 / oehealth 0.4.0: <test id>").

```bash
git add BACKLOG.md
git commit -m "docs: list tests that already failed before the migration"
```

---

## Stage 2: Cross-repository slice

### Task 9: Scaffold vallis-bio and import its sources verbatim

**Risk tier:** low — mechanical: generated scaffold and byte-for-byte copies.

**Depends on:** Task 8

**Files (in `/Users/johnss51/Development/cpp/vallis-bio`):**
- Create: reshaped cookiecutter output (as in Task 2) and the copies below.

Copy map (oehealth at `31aa4dc`):
- `include/oehealth/assessments/{bond_lengths,bond_angles,ramachandran,peptide_omega,cbeta_deviation,ca_chirality,chain_breaks,missing_atoms,buried_unsatisfied_hbonds}.h` to `include/vallis/bio/StructureHealth/assessments/`.
- `src/assessments/{those nine}.cpp`, `src/assessments/geometry_outliers.{h,cpp}` to `src/StructureHealth/assessments/`; `src/data/{engh_huber_2001,protor_radii}.{h,cpp}` to `src/StructureHealth/data/`; `src/geometry/{targets,expected_atoms,ideal_cbeta}.{h,cpp}` to `src/StructureHealth/geometry/`; `src/hbond/**` to `src/StructureHealth/hbond/`; `src/suite.cpp` to `src/StructureHealth/suites.cpp` (protein factories are cut down to in Task 10).
- `swig/oehealth.i` to `swig/StructureHealth.i`; `python/oehealth/cli/__init__.py` to `python/vallis/bio/StructureHealth/cli/__init__.py`.
- Tests with destination `bio` or `both` to `tests/cpp/StructureHealth/` and `tests/python/StructureHealth/`; `tests/cpp/test_helpers.h`, `tests/python/conftest.py`; `tests/data/{1crn.pdb,1crn_cbetadev.txt,1A6M.pdb,1IEP.pdb,1IGT.pdb,6LU7.pdb,STI_ideal.sdf,freesasa_protor_radii.csv,freesasa_protor_reference.csv,standard_geometry_excerpt.cif}`.
- `scripts/{generate_engh_huber,generate_freesasa_reference}.py` to `scripts/`; `.clang-format`, `.clang-tidy`.

- [ ] **Step 1: Initialize the repository**

`git init -b main /Users/johnss51/Development/cpp/vallis-bio` (sandbox off).

- [ ] **Step 2: Generate and reshape the scaffold**

As Task 2 Step 1–2 with `project_name="Vallis Bio"`; `.gitignore` entries for `python/vallis/bio/*.so`, `*.dylib`, `_StructureHealth.py`, `_build_info.py`, `CMakeUserPresets.json`, `.venv/`, `build*/`.

- [ ] **Step 3: Commit the scaffold**

```bash
git add -A
git commit -m "chore: scaffold vallis-bio from the openeye-swig cookiecutter"
```

- [ ] **Step 4: Copy and verify byte-identical**

As Task 2 Steps 4–5 for this copy map.

- [ ] **Step 5: Commit the import**

```bash
git add -A
git commit -m "chore: import the protein half of oehealth@31aa4dc"
```

### Task 10: libvallis_bio linked to vallis-chem, with chain_breaks only

**Risk tier:** standard — first consumer of the SDK; cross-repository CMake.

**Depends on:** Task 7, Task 9

**Files (vallis-bio):**
- Modify: `CMakeLists.txt`, `tests/CMakeLists.txt`
- Create: `tests/cpp/StructureHealth/CMakeLists.txt`, `include/vallis/bio/StructureHealth/StructureHealth.h`, `include/vallis/bio/StructureHealth/suites.h`, `include/vallis/bio/StructureHealth/detail/peptide.h`, `src/StructureHealth/detail/peptide.cpp`
- Modify: every file in `include/vallis/bio/**`, `src/StructureHealth/**`, `tests/cpp/StructureHealth/**`

**Interfaces:**
- Consumes: `vallis.chem.get_cmake_dir()`, `VallisChem::vallis_chem`, detail headers (Task 4, Task 7).
- Produces: CMake target `vallis_bio` (SHARED, `INSTALL_NAME_DIR @rpath`), options `VALLIS_BIO_BUILD_TESTS`, `VALLIS_BIO_BUILD_PYTHON`, `VALLIS_BIO_USE_STABLE_ABI`, `VALLIS_BIO_UNIVERSAL2`, a list `VALLIS_BIO_CHECKS` initially `chain_breaks` (Task 17 adds the other eight; sources and tests of disabled checks, and `src/StructureHealth/suites.cpp`, are renamed but not compiled until Task 17). `suites.cpp` is cut down to the two protein factories in Task 17; the `AssessmentSuite` class itself lives only in vallis-chem. Namespace `Vallis::StructureHealth`. `std::optional<std::size_t> Vallis::StructureHealth::peptide_successor(const Vallis::MolHealth::StructureContext& ctx, std::size_t i);` and `peptide_predecessor(..., std::size_t j)` in `detail/peptide.h`, moved from chem's `measure.h`. Test executable `vallis_bio_tests`.
- Configure behavior: CMake runs `${Python3_EXECUTABLE} -c "import vallis.chem as c; print(c.get_cmake_dir())"`; on failure `FATAL_ERROR` "vallis.chem is not importable from <Python3_EXECUTABLE>; install vallis-chem there (uv pip install --config-settings editable_mode=compat -e ../vallis-chem/python)". Then `find_package(VallisChem 0.1.0 EXACT CONFIG REQUIRED PATHS <dir> NO_DEFAULT_PATH)`; the shared-OpenEye `FATAL_ERROR` as in Task 3 (`find_package(OpenEyePython REQUIRED)`, `find_package(OpenEye REQUIRED)`). Link: `target_link_libraries(vallis_bio PUBLIC VallisChem::vallis_chem OpenEye::OEChem OpenEye::OEBio)` (the protein sources include `oechem.h` and `oebio.h`; `VallisChem::vallis_chem` does not carry OpenEye link dependencies), and add `$<$<PLATFORM_ID:Windows>:NOGDI>` as a PRIVATE definition as oehealth did.

- [ ] **Step 1: Rename**

`OEHEALTH` to `Vallis::StructureHealth` for the nine checks and helpers; references to framework types become `Vallis::MolHealth::` (or a `using` in the `.cpp`); includes of framework headers become `vallis/chem/MolHealth/...` and of the moved helpers `vallis/chem/MolHealth/detail/...`; `OEHEALTH_*` to `VALLIS_STRUCTUREHEALTH_*`; version macros `VALLIS_BIO_VERSION_*` = 0.1.0.

- [ ] **Step 2: Build with only chain_breaks**

Venv: `uv venv --python 3.12`, `uv pip install openeye-toolkits pytest click rich rich-click`, `uv pip install --config-settings editable_mode=compat -e ../vallis-chem/python`. `CMakeUserPresets.json` `local` preset as in Task 3 with this `.venv`.
Run: `cmake --preset local -DVALLIS_BIO_BUILD_PYTHON=OFF && cmake --build build/debug && build/debug/tests/cpp/StructureHealth/vallis_bio_tests --gtest_output=xml:build/debug/results/bio-cpp.xml`
Expected: builds; the chain-break tests (stage 2 rows) pass; `ChainBreakAssessment.MissingNitrogenIsNotABreak` (stage 4, it uses `MissingAtomAssessment`) is kept out of the stage-2 build by compiling `test_chain_breaks.cpp` with that case behind a `VALLIS_BIO_CHECKS`-derived definition until Task 17; `otool -L build/debug/libvallis_bio.dylib` lists `@rpath/libvallis_chem.dylib`.

- [ ] **Step 3: Configure fails clearly without vallis-chem**

Run: `cmake -S . -B $TMPDIR/nochem -DPython3_EXECUTABLE=$TMPDIR/baseline/.venv/bin/python -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits`
Expected: exits non-zero with "vallis.chem is not importable".

- [ ] **Step 4: Commit**

```bash
git add -A
git commit -m "refactor: rename the protein checks to Vallis::StructureHealth and link libvallis_bio to vallis-chem"
```

### Task 11: The StructureHealth extension and the cross-repository tests

**Risk tier:** standard — validates the spec's two linking assumptions.

**Depends on:** Task 10

**Files (vallis-bio):**
- Modify: `swig/StructureHealth.i`; Create: `swig/CMakeLists.txt`, `python/vallis/bio/__init__.py`, `python/vallis/bio/StructureHealth/__init__.py`
- Modify: `python/pyproject.toml`, `pyproject.toml` (the chain-break Python tests in `tests/python/StructureHealth/` load names of the other eight checks, so their disposition rows are stage 4 and Task 17 enables them)
- Test: `tests/python/test_cross_repository.py`

**Interfaces:**
- Consumes: `prepare(...)` (Task 5), `get_swig_dir()`, `get_include()`, `get_library_dir()` (Task 7).
- Produces: `%module(package="vallis.bio") _StructureHealth` (extension `_StructureHealth_ext`) with `%import "MolHealth.i"` and `%include "openeye_typemaps.i"`; `openeye_add_swig_module(NAME _StructureHealth LINK_LIBS vallis_bio VallisChem::vallis_chem PYTHON_OUTPUT_DIR ${CMAKE_SOURCE_DIR}/python/vallis/bio SWIG_FLAGS "-doxygen" "-I<get_swig_dir()>" "-I<get_include()>" "-I${CMAKE_SOURCE_DIR}/include" ...)`; `INSTALL_RPATH` on `_StructureHealth_python` and `vallis_bio` = `@loader_path;@loader_path/../chem;@loader_path/../../openeye/libs/${OpenEyePython_PLATFORM}` plus a post-build `install_name_tool -add_rpath <get_library_dir()>` on the copied extension and library (patchelf on Linux). `vallis/bio/__init__.py`: `import vallis.chem` then `prepare("vallis.bio", <dir>, ["__StructureHealth"])`, `__version__ = "0.1.0"`, `__version_info__ = (0, 1, 0)`. `vallis.bio.StructureHealth` exposes `ChainBreakAssessment`, `ChainBreakOptions` (the rest in Task 17). Distribution `vallis-bio`, dependency `vallis-chem` (unpinned).

- [ ] **Step 1: Write the failing cross-repository tests**

`tests/python/test_cross_repository.py`:
- `test_result_class_is_shared`: `isinstance(StructureHealth.ChainBreakAssessment().Run(crambin), MolHealth.AssessmentResult)` and `type(result) is MolHealth.AssessmentResult`.
- `test_mixed_suite_runs_both`: `MolHealth.AssessmentSuite("mixed", "", [StructureHealth.ChainBreakAssessment(), MolHealth.ClashAssessment()]).Run(crambin)` gives `[c.assessment for c in r.children] == ["chain_breaks", "clashes"]`.
- `test_one_libvallis_chem_image`: in a `subprocess` with `sys.executable`, import `vallis.chem.MolIO`, `vallis.chem.MolHealth`, `vallis.bio.StructureHealth`, then list loaded images (macOS: `ctypes` `_dyld_image_count()` / `_dyld_get_image_name(i)` from `libSystem`; Linux: unique paths in `/proc/self/maps`); exactly one path has basename starting `libvallis_chem`, and `os.path.realpath` of it equals the realpath of the `libvallis_chem*` file in `vallis.chem.get_library_dir()`.
  Parameterize this test over two import orders, `chem_first` (as above) and `bio_first` (`vallis.bio.StructureHealth`, then `vallis.chem.MolIO`, then `vallis.chem.MolHealth`), so the spec's one-image requirement is checked both ways (Review Focus: import order).

- [ ] **Step 2: Run and see them fail**

Run: `.venv/bin/python -m pytest tests/python/test_cross_repository.py -q`
Expected: FAIL (no `vallis.bio`).

- [ ] **Step 3: Implement the SWIG module, CMake and package**

`StructureHealth.i` keeps only the protein check declarations (`%shared_ptr` for each enabled check), the framework now coming from the `%import`.

- [ ] **Step 4: Build, install editable, run**

Run: `cmake --preset local -DVALLIS_BIO_BUILD_PYTHON=ON && cmake --build build/debug && uv pip install --config-settings editable_mode=compat -e python/ && .venv/bin/python -m pytest tests/python -q --report-log=build/debug/results/bio-py.jsonl`
Expected: the three cross-repository tests (four results, with the parameterized one-image test) pass. No baseline Python row is stage 2.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "feat: add the StructureHealth extension sharing vallis-chem's types and library"
```

### Task 12: Stage 2 verification and linking checkpoint

**Risk tier:** low — runs checks only; decides whether Stage 3 may start.

**Depends on:** Task 11

**Files:** none

- [ ] **Step 1: Clean build of vallis-bio against the editable vallis-chem**

Run (in vallis-bio): `rm -rf build/debug && cmake --preset local && cmake --build build/debug && bash /Users/johnss51/Development/cpp/vallis-chem/scripts/migration/run_tests.sh . build/debug && .venv/bin/python -m pytest tests/python/test_cross_repository.py -q`
Expected: build succeeds; the last command reports 4 passed.

- [ ] **Step 2: Reconcile stage 2 rows**

Run (in vallis-chem): `check_manifest ... --repo bio --through-stage 2 --results ../vallis-bio/build/debug/results`
Expected: exit 0.

- [ ] **Step 3: Apply the spec's checkpoint rule**

If any cross-repository test fails and the cause is the linking design (SWIG `%import` type sharing or the loader resolving two `libvallis_chem` images), stop: mark this task BLOCKED and surface the failure to the human partner as a plan conflict; Stages 3 and 4 do not start. A local bug (typo, missing flag) is fixed in Task 10 or 11 and this task reruns.

---

## Stage 3: vallis-chem remainder

### Task 13: CLI factory and the molhealth command

**Risk tier:** standard — refactors CLI code both console scripts depend on.

**Depends on:** Task 8, Task 12

**Files:**
- Modify: `python/vallis/chem/MolHealth/cli/{__init__,running,reading,writers,annotate,__main__}.py`, `python/pyproject.toml`
- Modify: `tests/python/MolHealth/test_cli.py`
- Test: `tests/python/MolHealth/test_cli_golden.py`

**Interfaces:**
- Produces: in `vallis.chem.MolHealth.cli.running`: `Factory = Callable[[int], MolHealth.Assessment]`; `SUITES: dict[str, Factory]` = `{"ligand_geometry": ...}`; `ASSESSMENTS: dict[str, Factory]` = `atom_integrity`, `clashes`, `ligand_bond_lengths`, `ligand_planarity`, `valence`; `DEFAULT_SUITES: tuple[str, ...] = ("ligand_geometry",)`; `build_root(suite_table: Mapping[str, Factory], assessment_table: Mapping[str, Factory], default_suites: Sequence[str], suites: Sequence[str], assessments: Sequence[str], completeness_severity: int, root_name: str) -> MolHealth.AssessmentSuite` (root description `f"Assessments chosen on the {root_name} command line."`).
- Produces: in `vallis.chem.MolHealth.cli`: `make_cli(prog_name: str, version: str, suite_table: Mapping[str, Factory], assessment_table: Mapping[str, Factory], default_suites: Sequence[str]) -> click.Group` returning a group with `check` and `list` and the current options unchanged; `main = make_cli("molhealth", vallis.chem.__version__, SUITES, ASSESSMENTS, DEFAULT_SUITES)`. Console script `molhealth = "vallis.chem.MolHealth.cli:main"`.

**Mirror:** `/Users/johnss51/Development/cpp/oehealth/python/oehealth/cli/running.py:31-74`.

- [ ] **Step 1: Write the failing golden tests**

`tests/python/MolHealth/test_cli_golden.py`, using `CliRunner` on `main`:
- `test_ligand_suite_matches_baseline`: `check --format json tests/data/STI_ideal.sdf` (default = `ligand_geometry`) produces JSON equal to `docs/migration/golden/ligand-STI.json` after replacing the root name `"oehealth"` with `"molhealth"` and its description accordingly; exit code equals the `ligand-STI` row in `exit-codes.tsv`.
- `test_default_on_small_molecule_runs_ligand_geometry`: the default run's root has exactly one child, `ligand_geometry`.
- `test_list_names_only_chem_entries`: `list` output contains `ligand_geometry`, `clashes` and not `protein_health`.

- [ ] **Step 2: Rename `test_cli.py` (chem cases) and see the tests fail**

Imports to `vallis.chem.MolHealth.cli`; `DEFAULT_LEAVES` becomes `["ligand_bond_lengths", "ligand_planarity"]`; protein cases removed (they are `bio` rows).
Run: `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py tests/python/MolHealth/test_cli_golden.py -q`
Expected: FAIL.

- [ ] **Step 3: Implement `make_cli` and the tables**

Move the module-level click group in `cli/__init__.py` into `make_cli`; the helper functions stay module-level.

- [ ] **Step 4: Run, plus the console script**

Run: `uv pip install --config-settings editable_mode=compat -e python/ && .venv/bin/python -m pytest tests/python/MolHealth/test_cli.py tests/python/MolHealth/test_cli_golden.py -q --report-log=build/debug/results/cli.jsonl && .venv/bin/molhealth list`
Expected: tests pass; `molhealth list` prints the chem suites and assessments.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "feat: build CLIs from suite tables and add the molhealth command"
```

### Task 14: vallis-chem tooling

**Risk tier:** standard — creates a new script (`scripts/lint_cpp.sh`) and configures tooling; lint fixes change no behavior.

**Depends on:** Task 13

**Files:**
- Modify: `pyproject.toml` (ruff, mypy), `.clang-tidy`, `BACKLOG.md`
- Create: `scripts/lint_cpp.sh`
- Modify: Python files only as ruff/mypy require

**Interfaces:**
- Produces: `bash scripts/lint_cpp.sh <build-dir>` runs clang-format `--dry-run --Werror` and clang-tidy `-p <build-dir>` over `include/vallis/chem/MolHealth`, `src/MolHealth`, `tests/cpp/MolHealth` (MolIO excluded), adding `--extra-arg=-isysroot --extra-arg=$(xcrun --show-sdk-path)` on macOS. ruff `line-length = 100`, `target-version = "py311"`, `select = ["E","F","W","I","UP","B","RUF"]`, `known-first-party = ["vallis"]`, `include` covering `python/vallis/**`, `scripts/**`, `tests/**`; mypy `python_version = "3.11"`, `mypy_path = "python"`, `namespace_packages = true`, `explicit_package_bases = true`, excluding `_MolIO.py`, `_MolHealth.py`, `_build_info.py`.

**Mirror:** `/Users/johnss51/Development/cpp/oehealth/pyproject.toml:113-146`.

- [ ] **Step 1: Configure and run**

Run: `bash scripts/lint_cpp.sh build/debug && ruff check . && mypy --python-executable .venv/bin/python`
Expected: all exit 0 after fixes. Fixes in MolIO Python are limited to annotations and imports; anything needing behavior change goes to `BACKLOG.md`.

- [ ] **Step 2: Record the MolIO formatting pass**

`BACKLOG.md`: "Run clang-format and clang-tidy over MolIO (excluded during the migration from oeio)".

- [ ] **Step 3: Commit**

```bash
git add -A
git commit -m "chore: configure clang-format, clang-tidy, ruff and mypy for vallis-chem"
```

### Task 15: vallis-chem documentation, decision records and version config

**Risk tier:** low — documentation and version configuration only.

**Depends on:** Task 13

**Files:**
- Create: `README.md` (replace the scaffold's), `CHANGELOG.md`; Modify: `BACKLOG.md`, `vrzn.toml`, `examples/01-Introduction.ipynb`
- Create: `docs/hyperpowers/decisions/<oehealth records with subject framework, generic checks or ligand checks>`

- [ ] **Step 1: README**

From the oeio and oehealth READMEs: install and build (the Local workflow section of the spec, steps 1 and 3), MolIO usage, MolHealth usage, `molhealth` usage, the SDK helpers, and a note that `_oeio_*` mmCIF categories are not read. All names per the rename table; Python examples use `from vallis.chem import MolIO, MolHealth`.

- [ ] **Step 2: CHANGELOG, BACKLOG, decision records, notebook**

`CHANGELOG.md` 0.1.0 entry naming oeio 0.7.6 and oehealth 0.4.0 as sources. Open items from both sources' `BACKLOG.md` that concern vallis-chem code. Copy the oehealth decision records (not `decisions/README.md`) whose subject is in vallis-chem, identifiers renamed, content otherwise unchanged. Notebook imports renamed.

- [ ] **Step 3: vrzn locations**

`vrzn.toml` locations: `pyproject.toml`, `python/pyproject.toml`, `python/vallis/chem/__init__.py` (dunder and info), `CMakeLists.txt`, `include/vallis/chem/MolIO/MolIO.h` and `include/vallis/chem/MolHealth/MolHealth.h` (`c-define`, prefix `VALLIS_CHEM`), `tests/python/test_runtime.py` (custom templates for the version tests), `cmake/VallisChemConfig.cmake.in` only if it embeds the version.
Run: `/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn get`
Expected: every location reports `0.1.0`.

- [ ] **Step 4: Commit**

```bash
git add -A
git commit -m "docs: add the vallis-chem README, changelog, backlog and decision records"
```

### Task 16: Stage 3 verification

**Risk tier:** low — runs checks only.

**Depends on:** Task 14, Task 15

**Files:** none

- [ ] **Step 1: Clean build, all tests, reconcile, tooling**

Run: `rm -rf build/debug && cmake --preset local && cmake --build build/debug && bash scripts/migration/run_tests.sh . build/debug`
Expected: build succeeds; results written to `build/debug/results/`.
Run: `check_manifest ... --repo chem --through-stage 3 --results build/debug/results`
Expected: exit 0.
Run: `bash scripts/lint_cpp.sh build/debug && ruff check . && mypy --python-executable .venv/bin/python`
Expected: exit 0.

---

## Stage 4: vallis-bio remainder

### Task 17: The other eight protein checks and both suites

**Risk tier:** standard — enables most of vallis-bio's code and its suites that nest chem assessments.

**Depends on:** Task 16

**Files (vallis-bio):**
- Modify: `CMakeLists.txt` (`VALLIS_BIO_CHECKS` gains `bond_lengths bond_angles ramachandran peptide_omega cbeta_deviation ca_chirality missing_atoms buried_unsatisfied_hbonds`), `tests/cpp/StructureHealth/CMakeLists.txt`, `swig/StructureHealth.i`, `python/vallis/bio/StructureHealth/__init__.py`, `src/StructureHealth/suites.cpp`, `include/vallis/bio/StructureHealth/suites.h`, `include/vallis/bio/StructureHealth/StructureHealth.h`
- Modify: the remaining Python tests in `tests/python/StructureHealth/`

**Interfaces:**
- Consumes: `VALLIS_BIO_CHECKS` (Task 10); `Vallis::MolHealth::ClashAssessment`, `ValenceAssessment`, `AtomIntegrityAssessment` (Task 4).
- Produces: `std::shared_ptr<Vallis::MolHealth::AssessmentSuite> Vallis::StructureHealth::make_protein_geometry_suite();` and `make_protein_health_suite(Vallis::MolHealth::Severity completeness_severity = Vallis::MolHealth::Severity::WARNING)` with the same children and order as oehealth (geometry: bond lengths, bond angles, clashes, valence, Ramachandran; health: geometry suite, then missing atoms, atom integrity, chain breaks, peptide omega, CA chirality, C-beta deviation, buried unsatisfied H-bonds, exactly as oehealth's `suite.cpp` at `31aa4dc`). Python exposes all nine checks with their options structs and both factories.

- [ ] **Step 1: Rename the remaining Python tests and see them fail**

`oehealth.` to `StructureHealth.` for protein names and `MolHealth.` for framework names.
Run: `.venv/bin/python -m pytest tests/python -q`
Expected: FAIL (checks not built).

- [ ] **Step 2: Enable the checks and suites**

Add the eight checks to `VALLIS_BIO_CHECKS` and their tests to the C++ test list; `%shared_ptr` and `%include` lines in `StructureHealth.i`; re-exports in `__init__.py`.

- [ ] **Step 3: Build and run everything**

Run: `cmake --build build/debug && build/debug/tests/cpp/StructureHealth/vallis_bio_tests --gtest_output=xml:build/debug/results/bio-cpp.xml && .venv/bin/python -m pytest tests/python -q --report-log=build/debug/results/bio-py.jsonl`
Expected: all pass except baseline `failed` rows.

- [ ] **Step 4: Commit**

```bash
git add -A
git commit -m "feat: enable the remaining protein checks and the protein suites"
```

### Task 18: The structurehealth command

**Risk tier:** standard — second CLI on the shared factory; default output must match the baseline.

**Depends on:** Task 13, Task 17

**Files (vallis-bio):**
- Modify: `python/vallis/bio/StructureHealth/cli/__init__.py` (replace the copied oehealth body), `python/pyproject.toml`
- Create: `python/vallis/bio/StructureHealth/cli/__main__.py`
- Create: `tests/python/StructureHealth/test_cli.py` (the protein cases of oehealth's `test_cli.py`), `tests/python/StructureHealth/test_cli_golden.py`

**Interfaces:**
- Consumes: `make_cli`, `Factory`, chem `SUITES`/`ASSESSMENTS` (Task 13); bio factories (Task 17).
- Produces: `SUITES = {**chem SUITES, "protein_health": make_protein_health_suite, "protein_geometry": lambda severity: make_protein_geometry_suite()}`; `ASSESSMENTS = {**chem ASSESSMENTS, the nine checks}` with `missing_atoms` and `chain_breaks` taking the completeness severity as oehealth's `_missing_atoms`/`_chain_breaks` do; `DEFAULT_SUITES = ("protein_health", "ligand_geometry")`; `main = make_cli("structurehealth", vallis.bio.__version__, SUITES, ASSESSMENTS, DEFAULT_SUITES)`. Console script `structurehealth = "vallis.bio.StructureHealth.cli:main"`.

**Mirror:** `/Users/johnss51/Development/cpp/oehealth/python/oehealth/cli/running.py:19-52`.

- [ ] **Step 1: Write the failing golden tests**

`tests/python/StructureHealth/test_cli_golden.py`, each comparing `check --format json <file>` with the golden file after replacing the root name `"oehealth"` with `"structurehealth"` (and its description), and the exit code with `exit-codes.tsv` (golden files read from `../vallis-chem/docs/migration/golden/`):
- `test_default_on_complex_matches_baseline`: `tests/data/1IEP.pdb` vs `default-1IEP.json`.
- `test_default_on_protein_matches_baseline`: `tests/data/1crn.pdb` vs `default-1crn.json`.
- `test_default_on_small_molecule_matches_baseline`: `tests/data/STI_ideal.sdf` vs `default-STI.json` (Review Focus).
- `test_default_leaves`: the default run's leaf assessment names, depth first, equal oehealth's `DEFAULT_LEAVES` list (14 names, `bond_lengths` through `ligand_planarity`).

- [ ] **Step 2: Move the protein CLI cases and see them fail**

Run: `.venv/bin/python -m pytest tests/python/StructureHealth/test_cli.py tests/python/StructureHealth/test_cli_golden.py -q`
Expected: FAIL.

- [ ] **Step 3: Implement the tables and `main`**

- [ ] **Step 4: Run, plus the console script**

Run: `uv pip install --config-settings editable_mode=compat -e python/ && .venv/bin/python -m pytest tests/python -q --report-log=build/debug/results/bio-py.jsonl && .venv/bin/structurehealth list`
Expected: all pass; `structurehealth list` shows protein and ligand entries.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "feat: add the structurehealth command"
```

### Task 19: vallis-bio tooling, documentation, decision records and version config

**Risk tier:** standard — creates a new script (`scripts/lint_cpp.sh`) alongside configuration and documentation.

**Depends on:** Task 14, Task 18

**Files (vallis-bio):**
- Modify: `pyproject.toml`, `.clang-tidy`, `vrzn.toml`; Create: `scripts/lint_cpp.sh`, `README.md`, `CHANGELOG.md`, `BACKLOG.md`
- Create: `docs/hyperpowers/decisions/` with copies of vallis-chem's `2026-12-15-vallis-bio-links-a-shared-vallis-chem-library.md` and `2026-12-15-rdkit-style-mol-module-names-under-a-vallis-namespace.md`, plus the oehealth records whose subject is a protein check or protein reference data (identifiers renamed); `docs/hyperpowers/.gitignore` from `scripts/docs-allowlist`
- Create: `examples/structurehealth_demo.py` (the untracked oehealth marimo demo, imports renamed)

**Interfaces:**
- Consumes: Task 14's tool settings (same values, `known-first-party = ["vallis"]`, paths under `vallis/bio`, `.clang-tidy` filter `.*/(include/vallis/bio|src/StructureHealth|tests/cpp/StructureHealth)/.*`).

- [ ] **Step 1: Tooling**

Run: `bash scripts/lint_cpp.sh build/debug && ruff check . && mypy --python-executable .venv/bin/python`
Expected: all exit 0.

- [ ] **Step 2: Documentation and demo**

README: the spec's Local workflow (steps 1–3), `StructureHealth` usage, `structurehealth` usage, and a "Design" note pointing to the governing spec in vallis-chem (`docs/hyperpowers/specs/2026-12-15-vallis-repository-layout-design.md`), which is not copied here. CHANGELOG 0.1.0 naming oehealth 0.4.0. BACKLOG: open oehealth items for protein code, baseline failures assigned to `bio`, and the demo item if Task 1 Step 8 recorded an error. Run the demo with `.venv/bin/python examples/structurehealth_demo.py` when Task 1 recorded "runs"; expected exit 0.

- [ ] **Step 3: vrzn**

Locations as Task 15 with `vallis/bio` paths and prefix `VALLIS_BIO`.
Run: `/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn get`
Expected: every location reports `0.1.0`.

- [ ] **Step 4: Commit**

```bash
git add -A
git commit -m "docs: add vallis-bio tooling, README, changelog, backlog and decision records"
```

### Task 20: Final verification across both repositories

**Risk tier:** low — runs checks only.

**Depends on:** Task 16, Task 19

**Files:** none

- [ ] **Step 1: Clean builds**

vallis-chem: `rm -rf build/debug && cmake --preset local && cmake --build build/debug && uv pip install --config-settings editable_mode=compat -e python/`. vallis-bio: the same, against the rebuilt editable vallis-chem.
Expected: both build.

- [ ] **Step 2: All tests with result files**

Run (in vallis-chem): `bash scripts/migration/run_tests.sh . build/debug`
Run (in vallis-bio): `bash /Users/johnss51/Development/cpp/vallis-chem/scripts/migration/run_tests.sh . build/debug`
Expected: each writes `build/debug/results/` in its repository.

- [ ] **Step 3: Reconcile both repositories against the baseline**

Run (in vallis-chem): `check_manifest ... --repo chem --through-stage 4 --results build/debug/results`
Run (in vallis-chem): `check_manifest ... --repo bio --through-stage 4 --results ../vallis-bio/build/debug/results`
Expected: both exit 0, which together show every non-removed baseline test accounted for.

- [ ] **Step 4: Tooling in both repositories**

Run: `bash scripts/lint_cpp.sh build/debug && ruff check . && mypy --python-executable .venv/bin/python` in each.
Expected: exit 0 in both.
