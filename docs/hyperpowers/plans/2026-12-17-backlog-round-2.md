# Backlog Round 2 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** none. The requirement list is `BACKLOG.md` at a247edf (23 entries) plus four final-review notes from round 1, quoted in the tasks below.

**Goal:** Clear every BACKLOG.md entry that this repository can resolve, leaving only the two that wait on other projects.

**Architecture:** Small independent fixes in four stages: Python (MolHealth CLI and the OpenEye runtime layer), the build and packaging scripts with CI, C++ and SWIG, then documentation and the backlog. Each task carries its own tests.

**Tech Stack:** C++17, CMake >= 3.26, GoogleTest, SWIG 4 typemaps on the Python limited API, Python 3.11+, pytest, click/rich-click, OpenEye Toolkits, GitHub Actions.

## Global Constraints

- Two entries stay in BACKLOG.md, because the work is in another project: "Draw findings on alternate conformers other than A in 3D" (cnotebook 5.2.0, the newest on PyPI as of 2026-12-17, still passes no alternate-location option) and the alias-cache entry's remaining half (exercising vallis-bio's cached `libvallis_bio` resolving `libvallis_chem`, which is vallis-bio work). Task 15 updates their wording only.
- vallis-bio is out of scope: edit no file outside this repository. `scripts/build_python.py` is byte-identical with vallis-bio's copy: do not change it. `scripts/check_wheel.py` mirrors vallis-bio's; Task 6 brings vallis-chem's manifest error handling in line with vallis-bio's commit 8927b7e.
- Build: `cmake --build --preset local -j8`. C++ tests: `ctest --test-dir build/debug -j8 --output-on-failure` (`Timing.FromOemolMedianOfFive` skips), or one binary: `build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_filter=<Suite.Test>`. Python tests: `.venv/bin/python -m pytest tests/python tests/migration -q -p no:cacheprovider -m "slow or not slow"`. C++ lint: `bash scripts/lint_cpp.sh build/debug`.
- Baseline at a247edf: ctest 1035 passed (1 skipped); pytest 613 passed, 2 skipped; ruff, mypy and lint_cpp clean.
- Python changes pass `ruff check` and `mypy --python-executable .venv/bin/python` (from the repository root). C++ changes pass clang-format and `scripts/lint_cpp.sh`; a clang-tidy suppression is `// NOLINTNEXTLINE(<check>)` with a one-line reason above it.
- Headers under `include/vallis/chem/MolIO` ship in an SDK: no change to any signature, return type or public member type there.
- Python docstrings are reStructuredText (`:param x:`, `:returns:`, `:raises E:`). C++: classes and methods PascalCase, free functions lower_snake_case, constants CAPITAL_SNAKE_CASE.
- Commits use conventional prefixes, no `Co-Authored-By` or any AI attribution line. Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- Never add `HTTP_PROXY`/`HTTPS_PROXY`/`NO_PROXY` assignments to a command.
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`

## Review Focus

1. A downstream suite (vallis-bio through `make_cli`) reports a NaN or infinite metric: the summary table shows `n/a` for it, not a traceback (Task 1, `test_null_metric_prints_na`).
2. A wheel that exists but cannot be opened (permissions): `check_wheel.py manifest` prints one `wheel:` problem and exits 1 (Task 6, `test_manifest_reports_unreadable_wheel`).
3. `PYTHON=.venv/bin/python bash scripts/migration/run_tests.sh ...` run from a directory other than the repository root uses the interpreter the caller meant (Task 8, `test_relative_python_resolves_from_the_callers_directory`).
4. After a cached-extension load, `vallis.chem._MolIO_ext` works as an attribute, as it does after a normal import (Task 4, `test_load_cached_extension_sets_the_parent_attribute`).
5. Caller code that replaces `oegrid.OEScalarGrid` with a class whose `this` is forged gets a TypeError from the grid-returning wrapper, not a crash (Task 12, `test_forged_grid_this_raises_type_error`).

## Grounding

- Python test shape for CLI writers: `tests/python/MolHealth/test_cli.py:1084-1097` (`TestMetricText`, parametrized `(value, text)`).
- C++ table tests with an `outcome` helper: `tests/cpp/MolIO/structure/test_cif_table.cpp:100-136`.
- `make_cli` validation and its test: `python/vallis/chem/MolHealth/cli/__init__.py:135-137`; `tests/python/MolHealth/test_cli.py:1154-1157`.
- Runtime-layer test with a fake package: `tests/python/test_runtime.py:35-60` (`_fake_package`, `test_load_cached_extension_loads_from_the_cache`).
- Subprocess crash test for SWIG conversion: `tests/python/MolIO/test_handoff.py`, `test_overridden_this_raises_type_error` (f-string child script, `os._exit(0)` after the conversion).
- Fake-wheel tests: `tests/python/test_check_wheel.py:47-54` (`make`), `test_forbidden_files_are_reported`, `test_corrupt_wheel_is_a_problem`.
- Wrapper-interpreter test for `build_python.py`: `tests/python/test_build_python.py:202-223` (`test_version_check_reports_unimportable_packaging`).
- Shell-script test with a fake interpreter: `tests/migration/test_run_tests.py:10-60` (`run_script`, `test_repo_venv_is_used_when_python_is_unset`).
- SWIG pointer check and its error: `swig/openeye_typemaps.i:93-155` (`_vallis_is_swig_pointer`, `_vallis_extract_swig_ptr`).
- C++ registry tests: `tests/cpp/MolIO/test_registry.cpp:1-50`; source list in `tests/cpp/MolIO/CMakeLists.txt:1-29`.
- MolIO exception types: `include/vallis/chem/MolIO/exceptions.h:11-27` (`Error`, `FormatError`, `FileError`).
- clang-tidy suppression with reason: `src/MolHealth/ligand/planar_groups.cpp:84`.
- Error handling in scripts: problems are strings appended to a list and printed by `main` (`scripts/check_wheel.py:133-172`, `352-353`).
- Naming: Python lower_snake_case functions with leading underscore for module-private helpers (`scripts/check_wheel.py:192` `_run`, `:258` `_is_editable`).

---

## Stage 1: Python

### Task 1: The summary table handles very large and non-finite metrics

**Risk tier:** standard — user-visible output change in the CLI

**Depends on:** none

**Files:**
- Modify: `python/vallis/chem/MolHealth/cli/writers.py:132-140` (`_metric_text`), `:353-357` (its caller)
- Modify: `CHANGELOG.md` (the Unreleased "whole metric values" bullet)
- Test: `tests/python/MolHealth/test_cli.py` (`TestMetricText`)

BACKLOG: "`_metric_text` prints integral floats of 1e15 and above in full, which is by design (current metrics are counts) but gives very long cells for a metric that large". Final review: `to_json` writes a NaN metric as JSON `null` (`src/MolHealth/json.cpp:77-82`), so `TableWriter.write` reaches `math.isfinite(None)` and raises TypeError.

**Interfaces:**
- Produces: `_metric_text(value: float | None) -> str`.

- [ ] **Step 1: Write failing tests** in `TestMetricText`: extend the parametrized cases with `(123456789012345.0, "123456789012345")` (just under 1e15, whole) and `(1e15, "1e+15")`, `(2.5e20, "2.5e+20")`; add `test_null_metric_prints_na`: `assert _metric_text(None) == "n/a"`; and a table-level test `test_table_prints_na_for_a_null_metric` that feeds `TableWriter` a record whose `metrics` holds `{"x": None}` (build the record the way the existing TableWriter tests do) and asserts the output line contains `n/a` and no exception is raised. Keep the existing `nan`/`inf` cases.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -q -p no:cacheprovider -k "MetricText or null_metric"`. Expected: the new cases FAIL.
- [ ] **Step 3: Implement.** `_metric_text` returns `"n/a"` for `None`; prints a finite integral value whole only when `abs(value) < 1e15`; otherwise `f"{value:g}"`. Update the docstring: `None` is how a non-finite metric arrives. `number()` in `src/MolHealth/json.cpp:80-85` turns NaN into `null`; check whether an infinite metric also arrives as `null` (the JSON library's dump of a non-finite double) by running `to_json` on one, and state what you found in the docstring.
- [ ] **Step 4:** In CHANGELOG.md's Unreleased section, amend the "prints whole metric values in full" bullet: whole values below 1e15 print in full, larger ones in exponent form, and a metric that is not a finite number prints `n/a` instead of stopping the run.
- [ ] **Step 5: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -q -p no:cacheprovider`. Expected: PASS.
- [ ] **Step 6: Commit** `fix: print n/a for a non-finite metric and exponent form from 1e15 in the summary table`.

### Task 2: `make_cli` rejects a bare string for `default_suites`

**Risk tier:** standard — public API validation

**Depends on:** Task 1

**Files:**
- Modify: `python/vallis/chem/MolHealth/cli/__init__.py:104-137`
- Test: `tests/python/MolHealth/test_cli.py` (next to `test_make_cli_rejects_an_unknown_default_suite`)

BACKLOG: "`make_cli` given a bare `str` for `default_suites` reports a single character (for example `'n'`) as the unknown suite; reject a `str` explicitly. Its test covers one unknown name only; add a case with a valid name before the unknown one".

- [ ] **Step 1: Write failing tests:** `test_make_cli_rejects_a_bare_string_for_default_suites`: `with pytest.raises(TypeError, match="default_suites must be a sequence of suite names, not a str"): make_cli("x", "0", SUITES, ASSESSMENTS, "nope")`. `test_make_cli_reports_the_unknown_suite_after_a_valid_one`: with the first name of `SUITES` followed by `"nope"`, `pytest.raises(ValueError, match="default suite 'nope' is not in the suite table")`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -q -p no:cacheprovider -k make_cli`. Expected: the bare-string test FAILS (a ValueError naming `'n'`).
- [ ] **Step 3: Implement:** at the top of the validation, `if isinstance(default_suites, str): raise TypeError("default_suites must be a sequence of suite names, not a str")`. Add `:raises TypeError:` to the docstring.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -q -p no:cacheprovider -k make_cli`. Expected: PASS.
- [ ] **Step 5: Commit** `fix: reject a bare string for make_cli's default_suites`.

### Task 3: Test tidy-ups in the runtime, SDK and viewer tests

**Risk tier:** low — test-only changes

**Depends on:** none

**Files:**
- Modify: `tests/python/test_runtime.py` (lines ~16 and ~32; ~117), `tests/python/conftest.py:20`, `tests/python/test_sdk.py:86-95`, `tests/python/MolHealth/test_view.py:576-581`
- Create: `tests/python/_openeye_modules.py`

BACKLOG: (a) the extension-identity assertion in `test_prepare_is_idempotent` is trivially true; (b) `test_runtime.py` imports four OpenEye modules in a subprocess while `conftest.py` imports five (`oegraphsim`); share one list; (c) `test_view.py`'s residue atom filter ignores the insertion code; (d) `test_sdk.py`'s skip after the `False` assertion marks the whole test skipped on an unbuilt checkout.

**Interfaces:**
- Produces: `tests/python/_openeye_modules.py` with `OPENEYE_MODULES: tuple[str, ...] = ("oechem", "oedepict", "oegrapheme", "oegraphsim", "oegrid")`.

- [ ] **Step 1:** Remove the trivially true assertion (and the `extension` local if nothing else uses it) from `test_prepare_is_idempotent`; the counting assertion stays.
- [ ] **Step 2:** Create `_openeye_modules.py`. `conftest.py` imports each name in `OPENEYE_MODULES` (keep the `importorskip` guard first); the subprocess in `test_vallis_proxies_raise_no_swigpy_deprecation` builds its `from openeye import ...` line from the same tuple. If `import _openeye_modules` does not resolve under the repository's pytest import mode, report it rather than adding a `sys.path` hack.
- [ ] **Step 3:** In `test_view.py`, the filter also requires `oechem.OEAtomGetResidue(atom).GetInsertCode().strip() == ""`, matching the `("A", 201)` residue key (no insertion code).
- [ ] **Step 4:** Split `test_installed_from_checkout_detects_both_cases` into `test_installed_from_checkout_is_false_outside_the_checkout` (the `False` half, never skips) and `test_installed_from_checkout_is_true_for_the_checkout_sdk` (the `True` half, with the skip).
- [ ] **Step 5: Run** `.venv/bin/python -m pytest tests/python/test_runtime.py tests/python/test_sdk.py tests/python/MolHealth/test_view.py -q -p no:cacheprovider -rs`. Expected: PASS; the `False`-half test passes, not skips.
- [ ] **Step 6: Commit** `test: share the OpenEye module list, split the checkout SDK test, match insertion codes`.

### Task 4: A cached extension load sets the parent package attribute

**Risk tier:** standard — runtime import machinery

**Depends on:** Task 3

**Files:**
- Modify: `python/vallis/chem/_openeye_runtime.py:470-516` (`_load_cached_extension`)
- Test: `tests/python/test_runtime.py`

BACKLOG: "`_load_cached_extension` puts the module in `sys.modules` but does not set it as an attribute of `vallis.chem`, so `vallis.chem._MolIO_ext` raises `AttributeError` after a cached load".

- [ ] **Step 1: Write the failing test** `test_load_cached_extension_sets_the_parent_attribute`, mirroring `test_load_cached_extension_loads_from_the_cache` but with the fake parent package registered in `sys.modules` (via `monkeypatch.setitem`): after the load, `getattr(sys.modules[parent_name], module_name) is sys.modules[qualified_name]`. Clean up the attribute with `monkeypatch`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/test_runtime.py -q -p no:cacheprovider -k parent_attribute`. Expected: FAIL (AttributeError or assertion).
- [ ] **Step 3: Implement:** after `exec_module` succeeds, when the parent package is in `sys.modules`, `setattr(parent, module_name, module)`, as the import system does. On the failure path nothing is set. The early return for an already-loaded module also sets the attribute when it is missing.
- [ ] **Step 4:** In the alias-cache test's `LOAD_SCRIPT` (`tests/python/test_runtime_alias_cache.py:26-37`), print the extension path through the attribute, `vallis.chem._MolIO_ext.__file__`, instead of the from-import. Then run `.venv/bin/python -m pytest tests/python/test_runtime.py tests/python/test_runtime_alias_cache.py -q -rs -p no:cacheprovider`. Expected: PASS, and the alias-cache test passes, not skips, on macOS.
- [ ] **Step 5: Commit** `fix: set the parent package attribute after a cached extension load`.

### Task 5: The alias-cache test fails on a layout change

**Risk tier:** low — test-only change

**Depends on:** Task 4

**Files:**
- Modify: `tests/python/test_runtime_alias_cache.py:9-18, 122-128, 159-163`

BACKLOG: "a change in the binary count or layout of the copied package skips the test instead of failing it; `openeye` is imported mid-function".

- [ ] **Step 1:** Replace the `len(binaries) != 3` skip with an assertion that the copied package holds exactly the expected binaries, named by stem: `_MolIO_ext`, `_MolHealth_ext` and `libvallis_chem` (one each, `.so` or `.dylib`); the failure message lists what was found. Missing tools and a static build still skip.
- [ ] **Step 2:** Move `import openeye` to the module's top-level imports.
- [ ] **Step 3: Run** `.venv/bin/python -m pytest tests/python/test_runtime_alias_cache.py -q -rs -p no:cacheprovider`. Expected: `1 passed`, no skip.
- [ ] **Step 4: Commit** `test: fail the alias-cache test when the package layout changes`.

## Stage 2: Scripts and CI

### Task 6: `check_wheel.py` manifest and linking robustness

**Risk tier:** high — CI trusts this checker's exit status to pass or fail a wheel job

**Depends on:** none

**Files:**
- Modify: `scripts/check_wheel.py:87-172` (`required_paths`, `check_manifest`), `:192-200`, `:305-327` (linking `tool:` path)
- Test: `tests/python/test_check_wheel.py`

BACKLOG: (a) "report an OSError while opening or reading the wheel as the single problem `wheel: {wheel}: {error.strerror or error}`, and append `entry-point: entry_points.txt is not UTF-8: {error}` for a non-UTF-8 `entry_points.txt`, where the other rules still run and the not-declared check is skipped. Tests: `test_manifest_reports_unreadable_wheel` (monkeypatches `zipfile.ZipFile` to raise `PermissionError(13, "Permission denied")`) and `test_manifest_reports_non_utf8_entry_points`"; (b) "it does not reject extra files under `vallis/chem/_sdk/`"; (c) "no test covers the `tool:` path (`_run` raising `RuntimeError`) or its counting rule; a configparser message that spans several lines prints one problem over several lines".

**Mirror:** vallis-bio's `scripts/check_wheel.py` at its main, lines 135-155 (`git -C ../vallis-bio show main:scripts/check_wheel.py`, read only): copy its OSError and UTF-8 handling, with vallis-chem's names.

- [ ] **Step 1: Write failing tests:**
  - `test_manifest_reports_unreadable_wheel`: create a complete wheel with `make`, monkeypatch `check.zipfile.ZipFile` to raise `PermissionError(13, "Permission denied")`; `check.main(["manifest", str(wheel)])` returns 1 and prints exactly one problem line, `wheel: <wheel>: Permission denied`.
  - `test_manifest_reports_non_utf8_entry_points`: a complete wheel whose `entry_points.txt` is the bytes `b"\xff\xfe"`; output contains a line starting `entry-point: entry_points.txt is not UTF-8: `, does not contain the not-declared message, and still runs the file rules (add a forbidden file to the same wheel and assert its problem line appears too).
  - `test_extra_sdk_file_is_a_problem`: a complete wheel plus `vallis/chem/_sdk/include/vallis/chem/stale.h`; exactly one problem, `unexpected: vallis/chem/_sdk/include/vallis/chem/stale.h`. A complete wheel still passes (existing test).
  - `test_sdk_directory_entries_are_not_problems`: a complete wheel that also holds the directory entries `vallis/chem/_sdk/` and `vallis/chem/_sdk/include/` (written with `archive.writestr(name, "")` on names ending in `/`); `check_manifest` returns `[]`.
  - `test_malformed_entry_points_prints_one_line`: the existing malformed case, asserting the problem is printed on a single line (newlines and tabs in configparser's message collapsed to single spaces).

    Correction (2026-12-17): the existing malformed case raises `DuplicateSectionError`, whose message is already one line, so it cannot show the collapse. Use an input that raises `ParsingError`, for example `"[console_scripts]\ngarbage line\n"`, whose message holds `\n\t`; the test must fail before the change and pass after it.
  - `test_linking_reports_a_tool_failure_and_counts_it`: call `_mock_linking(monkeypatch, package, "linux")`, then monkeypatch `check._run` with a function that raises `RuntimeError("readelf unavailable: x")` for `readelf -d` on `libfake.so` and otherwise returns `GOOD[tool]`; `report.problems == ["tool: libfake.so: readelf unavailable: x"]` and `report.checks == 2 + 2 + 1` (two imports, both checks of `_Mod_ext.abi3.so`, and the one invoked check of `libfake.so`).
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/test_check_wheel.py -q -p no:cacheprovider`. Expected: the new tests FAIL (traceback, no problem, multi-line output); the tool-path test may already pass, in which case say so.
- [ ] **Step 3: Implement** (a) as vallis-bio's lines 135-155 do; (b) in `check_manifest`, every file entry under `vallis/chem/_sdk/` (skip names ending in `/`, which are directory entries) that matches no pattern of `required_paths(tag)` under `fnmatch.fnmatchcase` is a problem `unexpected: <path>`; when `required_paths` raised `FileNotFoundError` (the `source:` problem), skip this rule, since there is no list to compare against; (c) the malformed message is `" ".join(str(error).split())`. Keep the module docstring's description of the manifest rules accurate.
- [ ] **Step 4: Run** the Step 2 command, then `.venv/bin/python scripts/check_wheel.py manifest /nonexistent.whl; echo $?`. Expected: PASS, then `wheel: /nonexistent.whl: not found`, `failed: 1 problems` and exit status 1.
- [ ] **Step 5: Commit** `fix: report unreadable wheels, non-UTF-8 entry points and stale SDK files in check_wheel`.

### Task 7: Test gates and an untested path in the build scripts

**Risk tier:** low — test-only changes

**Depends on:** Task 6

**Files:**
- Test: `tests/python/test_check_wheel.py:186-196`, `tests/python/test_build_python.py` (next to `test_version_check_reports_unimportable_packaging`)

BACKLOG: (a) "`test_editable_install_prints_a_note` gates on the `VALLIS_CHEM_CHECK_INSTALLED` environment variable, not on whether the install is actually editable"; (b) "`check_build_requirement_versions` has no test for ... the unparseable-reply paths" (the `packaging` import-failure path is already covered by `test_version_check_reports_unimportable_packaging`).

- [ ] **Step 1:** Replace the environment-variable `skipif` on `test_editable_install_prints_a_note` with a skip when `check._is_editable(<the installed vallis.chem package directory>)` is false (reason: "vallis.chem is not an editable install"). Keep the win32 skip.
- [ ] **Step 2:** Add `test_version_check_reports_an_unparseable_reply` (skipif win32), using the same `/bin/sh` wrapper pattern with a wrapper that prints `not json` and exits 0: `check_build_requirement_versions` returns `False` and the captured output contains `Could not check build requirement versions in`. Do not modify `scripts/build_python.py`.
- [ ] **Step 3: Run** `.venv/bin/python -m pytest tests/python/test_check_wheel.py tests/python/test_build_python.py -q -rs -p no:cacheprovider`. Expected: PASS; the editable-note test runs (this checkout is editable).
- [ ] **Step 4: Commit** `test: gate the editable-note test on editability and cover an unparseable version reply`.

### Task 8: `run_tests.sh` resolves a relative `PYTHON`

**Risk tier:** high — writes the XML and JSONL test records that `check_manifest.py` reads for its verdict

**Depends on:** none

**Files:**
- Modify: `scripts/migration/run_tests.sh:32-44`
- Test: `tests/migration/test_run_tests.py`

BACKLOG: "`run_tests.sh` checks a relative `PYTHON` from the caller's directory but runs it after `cd` to the repository root; resolve it to an absolute path first. `tests/migration/test_run_tests.py` does not cover the `.venv/Scripts/python.exe` branch, the `python3` fallback or an empty `PYTHON`".

- [ ] **Step 1: Write failing tests** (add an optional `cwd` parameter to `run_script`):
  - `test_relative_python_resolves_from_the_callers_directory`: a fake `/bin/sh` interpreter at `<tmp>/caller/bin/python` that records `$0` and its arguments to `used.txt`; run with `PYTHON=bin/python` and `cwd=<tmp>/caller`; rc 0, the recorded path is that file's absolute path, and the recorded arguments start `-m pytest tests --report-log=<build>/results/repo-py.jsonl` (the run that writes the result record).
  - `test_scripts_python_exe_is_used_when_bin_python_is_missing`: fake interpreter only at `repo/.venv/Scripts/python.exe`; rc 0 and it is the one used.
  - `test_python3_on_path_is_the_fallback`: no `.venv`; a fake `python3` first on `PATH`; it is the one used.
  - `test_empty_python_falls_back_like_unset`: `PYTHON=""` with `repo/.venv/bin/python` present; that interpreter is used.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/migration/test_run_tests.py -q -p no:cacheprovider`. Expected: the relative-path test FAILS; report which of the others already pass.
- [ ] **Step 3: Implement:** after the `command -v` check, a `PYTHON` value containing `/` is made absolute against the caller's directory (before the `cd`); a bare name still resolves through `PATH`.
- [ ] **Step 4: Run** the Step 2 command. Expected: PASS.
- [ ] **Step 5: Commit** `fix: resolve a relative PYTHON before run_tests.sh changes directory`.

### Task 9: CI verifies the OpenEye pin and runs the alias-cache test

**Risk tier:** high — changes commands whose exit status decides whether a wheel job passes

**Depends on:** Task 5

**Files:**
- Modify: `.github/workflows/build-wheels.yml` (wheel installs at ~158, ~293, ~458, ~479)

BACKLOG: "the wheel installs ... rely on the earlier exact pin to keep `openeye-toolkits` off PyPI; add `--no-deps` so the result does not depend on install order"; and "the Linux `patchelf` branch has never run, and Linux CI skips the test unless `patchelf` is installed".

Decision: `--no-deps` would leave out `rich`, `click` and `rich-click`, which the wheel needs from PyPI (`pyproject.toml` `dependencies`), so it is not used. Instead, each job checks after the wheel install that the installed `openeye-toolkits` is exactly the pinned version, which fails the job whatever the install order.

- [ ] **Step 1:** After each of the four wheel installs, add one command run with that job's test interpreter: `python -c "import importlib.metadata as m, sys; v = m.version('openeye-toolkits'); sys.exit(0 if v == sys.argv[1] else f'openeye-toolkits {v} is installed, expected {sys.argv[1]}')" "${{ vars.OPENEYE_VERSION }}"`.
    Correction (2026-12-17): compare release numbers, not strings: the validation step accepts `2026.1`, and pip's `==2026.1` installs `2026.1.0`, so a string comparison fails falsely. Compare the dot-separated integer components with trailing zeros removed (PEP 440 release equality), keeping the same error message.
- [ ] **Step 2:** In the Linux and macOS test steps, run `tests/python/test_runtime_alias_cache.py` with `-rs` before the full test run, and fail the step when its output does not contain `1 passed` (the test skipping on a missing tool fails the job). The Linux job already puts `patchelf` on `PATH` (`build-wheels.yml:56-58`); add `binutils` (for `readelf`) to the container's package install if the image lacks it, and say in the report how you established that.
- [ ] **Step 3: Validate** the workflow syntax: `.venv/bin/python -c "import yaml,sys; yaml.safe_load(open('.github/workflows/build-wheels.yml'))"` (install nothing globally; if PyYAML is missing from `.venv`, use `uv run --with pyyaml`), and `actionlint` if it is on `PATH`. The jobs themselves run only on the next push, which is the user's call: say so in the report.
- [ ] **Step 4: Commit** `ci: check the installed OpenEye version and require the alias-cache test to run`.

### Task 10: The notices test guards the zlib licence body

**Risk tier:** low — test-only change

**Depends on:** none

**Files:**
- Test: `tests/python/MolIO/test_package_notices.py:25-27`

BACKLOG: "`tests/python/MolIO/test_package_notices.py` does not guard the zlib licence body, only that zlib is listed".

- [ ] **Step 1:** Assert the zlib licence's three numbered conditions are present in `THIRD_PARTY_NOTICES.txt`: the strings `"The origin of this software must not be misrepresented"`, `"Altered source versions must be plainly marked as such"`, and `"This notice may not be removed or altered from any source distribution."`, plus the source line `https://github.com/madler/zlib (tag v1.3.1)`. Check each string against the file before writing it.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolIO/test_package_notices.py -q -p no:cacheprovider`. Expected: PASS. Then delete one condition from a scratch copy of the notices (in a temporary directory, not the checkout) and confirm the assertion logic would fail on it; describe how in the report.
- [ ] **Step 3: Commit** `test: guard the zlib licence conditions in the notices`.

### Task 11: The split disposition row says what it carries

**Risk tier:** low — documentation data

**Depends on:** none

**Files:**
- Modify: `docs/migration/disposition.tsv:1642`

Final review: the bio row for `test_missing_atom_names_and_points` reads "split: asserts only vallis-bio behaviour (...); moves whole to vallis-bio", which says both "split" and "moves whole".

- [ ] **Step 1:** Change that row's reason to `split: the protein half (MissingAtomAssessment and CbetaDeviationAssessment behaviour) moves to vallis-bio`. Keep tabs and every other column as they are.
- [ ] **Step 2: Check the row's shape:** `.venv/bin/python -c "import csv; rows=list(csv.reader(open('docs/migration/disposition.tsv'), delimiter='\t')); r=rows[1641]; assert len(r)==len(rows[0]) and r[5].startswith('split:'), r; print('ok')"` prints `ok` (`check_manifest.py` reads only the `split:` prefix, `scripts/migration/check_manifest.py:75`), and `.venv/bin/python -m pytest tests/migration -q -p no:cacheprovider` passes. No test reads the real disposition file, so this check is the evidence.
- [ ] **Step 3: Commit** `docs: describe the protein half of the split disposition row`.

## Stage 3: C++ and SWIG

### Task 12: The grid-returning wrapper checks `this` and sets its error

**Risk tier:** high — SWIG memory-safety surface (a forged pointer crashes the interpreter)

**Depends on:** none

**Files:**
- Modify: `swig/openeye_typemaps.i:227-261` (`_vallis_wrap_as_oe_grid`)
- Test: `tests/python/MolIO/test_handoff.py`

BACKLOG: "`_vallis_wrap_as_oe_grid` reads `this` from a freshly made `OEScalarGrid` without the type check". Also: its failure path clears the Python error and returns NULL, which surfaces as SystemError.

**Interfaces:**
- Consumes: `static bool _vallis_is_swig_pointer(PyObject* obj)` (`openeye_typemaps.i:93-132`).

**Mirror:** `swig/openeye_typemaps.i:139-155` (`_vallis_extract_swig_ptr`), the check and its error message.

- [ ] **Step 1: Write the failing test** `test_forged_grid_this_raises_type_error`, in a subprocess like `test_overridden_this_raises_type_error`: the child sets `openeye.oegrid.OEScalarGrid` to a plain class whose class attribute `this` is `object()`, then reads `tests/data/h2o-dens.cube` with `next(iter(MolIO.read(path).with_grids()))` (which reaches the wrapper through `next_grid_tuple`, `swig/MolIO.i:583-600`, since the wrapper looks the class up on each call), catches `TypeError` and prints it, then `os._exit(0)`. Assert return code 0 and `TypeError OpenEye object's 'this' is not a SWIG pointer` in stdout. Add `test_grid_wrapper_without_this_raises_attribute_error`: the replacement class has no `this`; the child catches `AttributeError` and prints it, and stdout shows it (today the error is cleared and the call surfaces as `SystemError`).
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolIO/test_handoff.py -q -p no:cacheprovider -k grid`. Expected: FAIL (negative return code, or no `TypeError`/`AttributeError` line).
- [ ] **Step 3: Implement:** after reading `this`, reject it with `_vallis_is_swig_pointer` exactly as `_vallis_extract_swig_ptr` does (decref, `TypeError` "OpenEye object's 'this' is not a SWIG pointer"), freeing `grid` and the new Python object on every failure path; the missing-`this` path keeps the AttributeError instead of clearing it.
- [ ] **Step 4: Rebuild** with `cmake --build --preset local -j8` (the extension is rebuilt from the `.i` file), then run the Step 2 command 20 times (`for i in $(seq 20); do .venv/bin/python -m pytest tests/python/MolIO/test_handoff.py -q -p no:cacheprovider -k grid || { echo "failed on run $i"; break; }; done`) and `.venv/bin/python -m pytest tests/python/MolIO -q -p no:cacheprovider`. Expected: PASS every time.
- [ ] **Step 5: Commit** `fix: check this and keep the error in the grid-returning SWIG wrapper`.

### Task 13: A regression test for two format registrations in one file

**Risk tier:** low — test-only change

**Depends on:** none

**Files:**
- Create: `tests/cpp/MolIO/test_registry_macro.cpp`
- Modify: `tests/cpp/MolIO/CMakeLists.txt:1-29`

BACKLOG: "No committed test invokes `VALLIS_MOLIO_REGISTER_FORMAT` twice in one translation unit, so the `__COUNTER__` expansion fix has no regression test".

- [ ] **Step 1:** In the new file define two minimal `FormatHandler` subclasses (`info()` with names `vallis-test-a`/`vallis-test-b` and extensions `.vallistesta`/`.vallistestb`; override, with `override`, exactly `FormatInfo info() const`, `std::unique_ptr<MolSource> make_reader(const std::string& path, const std::any& config) const` and `std::unique_ptr<MolSink> make_writer(const std::string& path, const std::any& config) const` (`format_handler.h:182-208`), the two factories returning `nullptr`; the stream `make_reader` has a default), register each with `VALLIS_MOLIO_REGISTER_FORMAT` at file scope, and add `TEST(RegistryMacro, TwoRegistrationsInOneFileBothRegister)`: `FormatRegistry::instance().lookup("x.vallistesta")` and `lookup("x.vallistestb")` are non-null and their `info().name` values are the two names. Add the file to the test executable's source list.
- [ ] **Step 2: Build** with `cmake --build --preset local -j8`, **then run** `build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_filter='RegistryMacro.*:FormatRegistryTest.*'`. Expected: PASS, and the `FormatRegistryTest` cases still pass with the two extra handlers present.
- [ ] **Step 3:** Confirm the test guards the fix: temporarily replace the macro's `_EXPAND` indirection with the direct `##` paste, rebuild, see the compile error (redefinition), and restore. Report the error line.
- [ ] **Step 4: Run** `bash scripts/lint_cpp.sh build/debug` and `ctest --test-dir build/debug -j8 --output-on-failure`. Expected: clean; the test count is 1036.
- [ ] **Step 5: Commit** `test: register two formats in one translation unit`.

### Task 14: mmCIF reader: a MolIO error type and no copy for plain numbers

**Risk tier:** standard — parser change that must not change results

**Depends on:** none

**Files:**
- Modify: `src/MolIO/structure/mmcif_read_meta.cpp:1260-1263`, `src/MolIO/structure/cif_table.cpp:30-37, 101-135`
- Test: the C++ test that covers `Table::num`/`Table::integer` (find it under `tests/cpp/MolIO/structure/`)

BACKLOG: "`read_partner` in MolIO throws `std::logic_error` from an unreachable guard, the only one in MolIO; `FormatError` would match the rest" and "`cell_text` in the mmCIF reader now returns by value, a short-string copy per unquoted cell; not measured".

Decision: instead of measuring, remove the copy where it was added for nothing. `Table::str` returns a `std::string`, so its copy is inherent; `Table::num` and `Table::integer` only parse, so they read an unquoted cell in place and copy only a quoted one (through `gemmi::cif::as_string`).

- [ ] **Step 1: Pin current behaviour.** `CifTable.NumberCellsParseTheTextTheyStandFor` (`tests/cpp/MolIO/structure/test_cif_table.cpp:116-136`) already covers bare and quoted numbers through `num` and a quoted `'?'` (`not a number: ?`). Add quoted integers to its `CELLS` fixture's `_w` category, one single-quoted and one double-quoted (for example `'42'` and `"7"`), and assert `integer` gives 42 and 7. These pass before the change.
- [ ] **Step 2:** In `read_partner`, throw `FormatError` with the same message instead of `std::logic_error` (include `vallis/chem/MolIO/exceptions.h` if needed). No test reaches it: the guard is unreachable while `read_metadata` builds the index, as its comment says.
- [ ] **Step 3:** In `num` and `integer`, parse from the cell itself when it does not start with `'`, `"` or `;`, and from `cell_text`'s result otherwise; error messages are unchanged. Keep clang-tidy clean (`cell_text` stays by value).
- [ ] **Step 4: Build** with `cmake --build --preset local -j8`, then run `build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_filter='CifTable.*'`, `ctest --test-dir build/debug -j8 --output-on-failure` (no new test case: 1035, or 1036 once Task 13 is in), `.venv/bin/python -m pytest tests/python/MolIO -q -p no:cacheprovider`, and `bash scripts/lint_cpp.sh build/debug`. Expected: PASS and clean.
- [ ] **Step 5: Commit** `refactor: parse plain mmCIF numbers in place and throw FormatError from read_partner`.

## Stage 4: Documentation and backlog

### Task 15: CHANGELOG, README and the backlog

**Risk tier:** low — documentation

**Depends on:** Task 1, Task 2, Task 3, Task 4, Task 5, Task 6, Task 7, Task 8, Task 9, Task 10, Task 11, Task 12, Task 13, Task 14

**Files:**
- Modify: `CHANGELOG.md` (Unreleased), `README.md:428-432`, `BACKLOG.md`

Final review notes: "`mol_doctor check --annotate dir/out.pdb` now fails ... when `dir` is not writable, even if `out.pdb` exists and is writable ... Replacing the file also breaks hard links and resets the owner"; "`VALLIS_MOLIO_REGISTER_FORMAT` can now be used twice in one translation unit".

- [ ] **Step 1: CHANGELOG.md** Unreleased: add to the `--annotate` bullet that the target's directory must be writable (the temporary file is created beside the target) and that replacing the file gives it a new inode, so hard links to the old file and its owner are not kept; add bullets for: `VALLIS_MOLIO_REGISTER_FORMAT` usable more than once per translation unit; `make_cli` rejecting a bare string; `check_wheel.py manifest` reporting an unreadable wheel, a non-UTF-8 `entry_points.txt` and unexpected `_sdk` files; the grid-returning wrapper raising TypeError for a forged `this`; a cached extension load setting the package attribute.
- [ ] **Step 2: README.md**, after the `--annotate PATH` paragraph: two sentences on the writable-directory requirement and the replaced file (new inode; on Windows the file takes the directory's ACL, so a custom per-file ACL is not kept).
- [ ] **Step 3: BACKLOG.md:** remove every entry this plan resolved, and the Windows ACL entry (now documented in the README as a known limitation). Keep exactly two entries: the alternate-conformer entry with "cnotebook 5.0.0" changed to "cnotebook 5.2.0 (the newest as of 2026-12-17)", and the alias-cache entry reduced to its vallis-bio half. If any task ended BLOCKED, keep its entry.
- [ ] **Step 4: Full verification:** build, ctest, the full pytest command with `-m "slow or not slow"`, `ruff check`, `mypy --python-executable .venv/bin/python`, `bash scripts/lint_cpp.sh build/debug`. Expected: all clean; report counts against the baseline.
- [ ] **Step 5: Commit** `docs: record backlog round 2`.
