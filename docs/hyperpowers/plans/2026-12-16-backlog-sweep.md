# Backlog Sweep Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `BACKLOG.md` as of commit 539e1fb (each item is a requirement; this plan quotes the parts it relies on)

**Goal:** Resolve 30 of the 31 vallis-chem backlog items and remove them from `BACKLOG.md`.

**Architecture:** Four stages in build order: the MolHealth Python package and its command line; test and tooling cleanups; build, packaging and CI; then C++ (the SWIG typemap, small C++ items, and the MolIO clang-format/clang-tidy pass, which is the largest piece). Every task is independent apart from the declared dependencies. The MolIO lint tasks run in order because they rewrite the same files.

**Tech Stack:** C++17, CMake >= 3.26, GoogleTest, SWIG 4.5.1, Python 3.11+ (pytest, click/rich-click), clang-format/clang-tidy, scikit-build-core, GitHub Actions.

## Global Constraints

- Item left open: "Draw findings on alternate conformers other than A in 3D". The installed cnotebook 5.0.0 still passes no alternate-location option to 3Dmol.js (checked 2026-12-16), so the item stays in `BACKLOG.md`.
- vallis-bio is out of scope: edit no file outside this repository. A separate session is fixing vallis-bio's backlog and mirrors four shared changes from here: `scripts/build_python.py` (byte-identical in both repositories), `scripts/check_wheel.py`, the golden-test float floor, and the CI/README `--index-url` change. Keep those changes self-contained, with no vallis-chem-only imports in `build_python.py` or its tests, so they can be copied.
- The build and test commands (the local preset is in the untracked `CMakeUserPresets.json`):
  - Build: `cmake --build --preset local -j8`
  - C++ tests: `ctest --test-dir build/debug -j8 --output-on-failure` (about 70 s), or one binary: `build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_filter=<Suite.Test>` / `build/debug/tests/cpp/MolHealth/vallis_chem_molhealth_tests --gtest_filter=...`
  - Python tests: `.venv/bin/python -m pytest tests/python tests/migration -q -p no:cacheprovider`
  - Baseline at 539e1fb: build clean; ctest all pass (`Timing.FromOemolMedianOfFive` skipped); pytest 537 passed, 2 skipped.
- Python changes must pass `ruff check` and `mypy` (run `mypy --python-executable .venv/bin/python` from the repository root; it reads `[tool.mypy]` in `pyproject.toml`, and plain `mypy` from the uv tool cannot see the venv's packages). A hook runs ruff on every edited Python file.
- Python docstrings are reStructuredText (`:param x:`, `:returns:`, `:raises E:`). C++ naming: classes and methods PascalCase, free functions lower_snake_case, constants CAPITAL_SNAKE_CASE, Doxygen `///` comments.
- Commits use conventional prefixes (`fix:`, `test:`, `build:`, `ci:`, `docs:`, `style:`, `refactor:`), no `Co-Authored-By` or any AI attribution line. Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `pyproject.toml`
- A task that can end BLOCKED (Task 18, and Task 20 Step 3) reports BLOCKED with its evidence and leaves its backlog item in place. The controller records that outcome. Task 26 then runs once every other task is complete and each such task is either complete or recorded as BLOCKED, and it keeps the backlog item of every BLOCKED task.
- The shell environment already carries the corporate proxy settings. Never add `HTTP_PROXY`/`HTTPS_PROXY`/`NO_PROXY` assignments to a command.

## Review Focus

- `mol_doctor check --annotate out.pdb` where `out.pdb` already exists and the run fails partway: the earlier `out.pdb` must survive unchanged, and no temporary file may be left beside it (Task 3 tests this).
- `--annotate` naming a path whose directory is read-only or missing: the run must still fail before the report with the existing "cannot be opened for writing" message, now raised while the temporary file is created (Task 3 keeps `test_missing_directory_fails_before_the_report` passing).
- A wheel build (`SKBUILD`) after an editable build in the same checkout: the checkout's editable extensions, `libvallis_chem` and `_sdk/` must be untouched, and the wheel must still contain every file `check_wheel.py manifest` requires (Task 16 checks this).
- clang-tidy fixes that change how PDB/mmCIF numbers parse: a blank, signed or trailing-garbage column must give the same value as before (`atoi` semantics). The full MolIO GoogleTest suite and the Python MolIO tests must stay green after each lint task (Tasks 22-24).
- `check_wheel.py linking` on an editable install must say that it skipped the search-path checks rather than print a bare `ok` (Task 15 tests this).

## Grounding

- Python CLI error handling: `python/vallis/chem/MolHealth/cli/__init__.py:268-345` (open both outputs, then a `try/except OSError` around the record loop; `_report_problem`, `_standard_output_failed`, `_close_quietly`).
- CLI test shape: `tests/python/MolHealth/test_cli.py:62-64` (`run()` via `CliRunner`), `:578-648` (monkeypatched failures, `"Traceback" not in result.stderr`), `:724-770` (a `-c` subprocess script that patches, then calls `main`).
- Annotation writer: `python/vallis/chem/MolHealth/cli/annotate.py:24-55`.
- Table metrics: `python/vallis/chem/MolHealth/cli/writers.py:325-340`; `make_record` at `:105-119`.
- 3D viewer names: `python/vallis/chem/MolHealth/view.py:194-213`; entry-name tests `tests/python/MolHealth/test_view.py:454-482`.
- 2D depiction: `python/vallis/chem/MolHealth/view.py:363-428`; tests `tests/python/MolHealth/test_view.py:485-517`.
- `make_cli` / `build_root`: `python/vallis/chem/MolHealth/cli/__init__.py:101-131`, `python/vallis/chem/MolHealth/cli/running.py:35-69`.
- Migration manifest script and tests: `scripts/migration/check_manifest.py:153-258`; `tests/migration/test_check_manifest.py:17-147` (writers and `make_argv`), `:395-470` (`invalid-results:` assertions).
- Runtime layer: `python/vallis/chem/_openeye_runtime.py:43-89` (`prepare`), `:470-516` (`_load_cached_extension`); tests `tests/python/test_runtime.py`, `tests/python/MolIO/test_package_imports.py:10-12` (`MISMATCH_WARNING`, which already asserts the `vallis.chem: ` prefix).
- Golden test: `tests/python/MolHealth/test_cli_golden.py:32-35` (`MAX_ULPS`), `:86-136`.
- SDK tests: `tests/python/test_sdk.py:22-33`, `:86-89`.
- Build script: `scripts/build_python.py:123-210` (`check_build_backend_available`, subprocess style and "Fix:" block), `:314-373` (`get_openeye_root_from_cmake_presets`); tests `tests/python/test_build_python.py`.
- Wheel checker: `scripts/check_wheel.py:94-300`; tests `tests/python/test_check_wheel.py`.
- SDK staging and install rules: `CMakeLists.txt:275-341`, `:370-401`; SWIG output directory `swig/CMakeLists.txt:7-11`.
- SWIG typemaps: `swig/openeye_typemaps.i:80-94`, `:211-260`.
- C++ test shape: `tests/cpp/MolHealth/test_sasa.cpp:111-134`, `tests/cpp/MolIO/structure/test_mmcif_read.cpp:232-269`.
- clang-tidy suppressions: `src/MolHealth/ligand/planar_groups.cpp:84` (the only pattern: `// NOLINTNEXTLINE(<check>)` with a reason on the line above).
- Lint script: `scripts/lint_cpp.sh`; config `.clang-tidy`.
- Shared fixed-column helpers for the PDB codec and the mmCIF adapters: `src/MolIO/structure/pdb_format.h:1-54`.
- Format registration macro: `include/vallis/chem/MolIO/format_registry.h:91-101`.
- Third-party notices test: `tests/python/MolIO/test_package_notices.py:22-32`.
- Disposition rows: `docs/migration/disposition.tsv:1642` (the row Task 6 splits).

---

## Stage 1: MolHealth Python package and command line

### Task 1: `show_3d` reserves the entry name only after the molecule is added

**Risk tier:** standard — behaviour change in a public function

**Depends on:** none

**Files:**
- Modify: `python/vallis/chem/MolHealth/view.py:205-213`
- Test: `tests/python/MolHealth/test_view.py` (class `TestEntryNames`)

BACKLOG: "the name is recorded before `add_molecule` runs, so if converting or adding the molecule raises, a retry with the same `name` on the same viewer reports that it was already added; record the name only after `add_molecule` succeeds".

- [ ] **Step 1: Write the failing test** `TestEntryNames.test_failed_add_does_not_reserve_the_name(self, crambin, monkeypatch)`: make a `C3D` viewer, monkeypatch its `add_molecule` (on the instance) to raise `RuntimeError("boom")` once and then call the original; assert `pytest.raises(RuntimeError)` on `view.show_3d(crambin, MolHealth.AssessmentResult(), viewer=viewer, name="one")`; then call it again with the same name and assert it returns the viewer and `viewer._molecules[-1].name == "one"`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_view.py -k failed_add -q -p no:cacheprovider`. Expected: FAIL with `ValueError: ... already added`.
- [ ] **Step 3: Implement.** Keep the collision check where it is (before any add, so `test_points_name_collision_raises_before_adding` still holds). Move `used |= names` to directly after the first `viewer.add_molecule(numbered, ...)` returns. Both names are reserved together at that point, because the main entry now exists in the viewer.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_view.py -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `fix: reserve a show_3d entry name only once the molecule is added`.

### Task 2: `depict_2d` tests assert which bonds and atoms are highlighted

**Risk tier:** low — test-only change

**Depends on:** Task 1

**Files:**
- Test: `tests/python/MolHealth/test_view.py` (class `TestDepict2d`)

BACKLOG: the tests "only check that the ERROR colour appears somewhere in the SVG; assert which bonds and atoms carry each colour".

- [ ] **Step 1: Add a recording fixture** in `test_view.py`: `highlights(monkeypatch) -> list[tuple[str, set[int], set[frozenset[int]]]]`. It monkeypatches `oedepict.OEAddHighlighting` with a wrapper that records `(hex colour "#rrggbb" lower case, {atom.GetIdx() for atom in set.GetAtoms()}, {frozenset((b.GetBgnIdx(), b.GetEndIdx())) for b in set.GetBonds()})` and then calls the original. Patch the name the module looks up: `view.oedepict.OEAddHighlighting`.
- [ ] **Step 2: Write** `TestDepict2d.test_stretched_bonds_carry_the_error_colour(self, highlights)`: `mol = distorted_imatinib()`, run `make_ligand_geometry_suite()`, call `view.depict_2d(mol, result)`. Collect the bonds and atoms recorded with `view.SEVERITY_COLORS[MolHealth.Severity_ERROR].lower()`. Assert the bond set is exactly `{frozenset({0, 1}), frozenset({0, 5})}` and the atoms are `{0, 1, 5}`. `depict_2d` copies the whole molecule in atom order (`view.py:342-346`), so the copy's indices equal the input's. If the suite reports other ERROR findings on this molecule, assert that these two bonds are included and that no ERROR bond leaves atom 0 except these two; record the actual set in a comment.
- [ ] **Step 3: Write** `TestDepict2d.test_residue_highlights_only_its_own_atoms(self, highlights)` on the 1IEP case from `test_residue_of_a_complex`: with `residue=("A", 201)`, every highlighted atom belongs to the depicted residue, and the moved atom C1 is in an ERROR bond. Deleting atoms from an `OEGraphMol` copy does not renumber the rest, so compare against the moved atom's `GetIdx()` in the input; if a probe shows otherwise, match by atom name instead. With `residue=("B", 202, "")`, no highlight uses the ERROR colour.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_view.py -k Depict2d -q -p no:cacheprovider`. Expected: PASS. A test that fails here is a real `depict_2d` bug: report it, don't weaken the assertion.
- [ ] **Step 5: Commit** `test: assert which bonds depict_2d highlights`.

### Task 3: Annotation output is written atomically and its errors are handled apart from the report's

**Risk tier:** high — rewrites how the CLI's annotation output file is created, replaced and removed

**Depends on:** none

**Files:**
- Modify: `python/vallis/chem/MolHealth/cli/annotate.py`
- Modify: `python/vallis/chem/MolHealth/cli/__init__.py:268-345`
- Test: `tests/python/MolHealth/test_cli.py` (classes `TestAnnotate`, `TestWriteFailures`)

Two BACKLOG items. (a) "when writing the `--annotate` file fails while the report goes to standard output, the `except OSError` block ... points standard output at the null device and report lines still in the buffer are lost ... Handle annotation write errors separately from report write errors." (b) "A failed run leaves a truncated annotation file ... Write to a temporary file beside the target (keeping the `.pdb`/`.cif`/`.oeb`/`.gz` suffix so OEChem picks the format) and rename it into place on success, which also closes the check-then-open symlink race on `--annotate`; mind Windows rename semantics."

**Interfaces:**
- Produces: `AnnotationWriter(path: str, by_residue: bool)`: creates the temporary file in `os.path.dirname(path) or "."` with `tempfile.mkstemp(prefix="." + basename + ".", suffix=<annotation suffix>)`. The annotation suffix is the extension from `ANNOTATION_EXTENSIONS` plus `.gz` when present, in the case the user typed (`out.PDB.gz` gives `.PDB.gz`). Close the descriptor and open the `oemolostream` on the temporary name. Raise `OSError(f"{path}: cannot be opened for writing")` if creating or opening it fails (the message the existing tests expect), removing the temporary file first when `mkstemp` created it but the stream did not open. `write(mol, result) -> None` is unchanged. `commit() -> None` closes the stream and `os.replace(temp, path)` (atomic, and on Windows it replaces an existing target). If the replace fails, it removes the temporary file and raises `OSError(f"{path}: {strerror}")`. `discard() -> None` closes the stream and removes the temporary file, ignoring `OSError`. `close()` is removed: every caller uses `commit` or `discard`.

- [ ] **Step 1: Write failing tests** in `test_cli.py`:
  - `TestAnnotate.test_failed_run_keeps_an_existing_annotation_file(self, tmp_path, monkeypatch)`: `existing = copy_of_crambin(tmp_path)`, save its bytes, monkeypatch `AnnotationWriter.write` to raise `OSError(f"{self.path}: could not write molecule")`, run `check CRAMBIN --format jsonl --annotate existing`. Assert exit 2, `existing.read_bytes() == before`, and `sorted(p.name for p in tmp_path.iterdir()) == [existing.name]` (no temporary left).
  - `TestAnnotate.test_successful_run_leaves_no_temporary_file(self, tmp_path)`: run with `--annotate tmp_path / "out.pdb.gz"`, assert exit 0 or 1 and that the directory holds only `out.pdb.gz`, which reads back with `read_first`.
  - `TestAnnotate.test_annotation_replaces_a_symlink_instead_of_following_it(self, tmp_path)` (skip on Windows): `target = tmp_path / "target.pdb"` with text `"keep\n"`, `link = tmp_path / "link.pdb"` symlinked to it. Run with `--annotate link`. Assert `target.read_text() == "keep\n"`, `not link.is_symlink()`, and `bfactors(link)` is non-empty.
  - `TestAnnotate.test_stream_open_failure_leaves_no_temporary_file(self, tmp_path, monkeypatch)`: monkeypatch `oechem.oemolostream.open` (as seen from `annotate.py`) to return False; run with `--annotate tmp_path / "out.pdb"`. Assert exit 2, `cannot be opened for writing` in stderr, and an empty `tmp_path`.
  - `TestAnnotate.test_replace_failure_keeps_the_target_and_leaves_no_temporary_file(self, tmp_path, monkeypatch)`: `existing = copy_of_crambin(tmp_path)` with its bytes saved; monkeypatch `os.replace` as `annotate.py` sees it to raise `OSError(errno.EACCES, "Permission denied")`. Run with `--annotate existing`. Assert exit 2, `Permission denied` in stderr, unchanged bytes, and only `existing` in the directory.
  - `TestWriteFailures.test_annotation_failure_keeps_buffered_report_lines(self, tmp_path)`: subprocess in the style of `test_full_device_on_standard_output_exits_cleanly`. The `-c` script patches `AnnotationWriter.write` so the second call raises `OSError("<path>: could not write molecule")`, then calls `main([... "check", CRAMBIN, MYOGLOBIN, "--format", "jsonl", "--annotate", <tmp>/out.pdb], prog_name="mol_doctor")`, with stdout a pipe. Assert return code 2, `"could not write molecule"` in stderr, `"Traceback" not in stderr`, and that stdout holds exactly one line whose JSON `source` is `CRAMBIN`.
  - `TestWriteFailures.test_annotation_failure_keeps_the_table_rows_so_far(self, tmp_path, monkeypatch)`: in-process (`run`), patch `AnnotationWriter.write` to raise on its second call, run `check CRAMBIN MYOGLOBIN --format table --annotate tmp_path / "out.pdb"`. `TableWriter` renders only in `close()`, so this fails today. Assert exit 2, `"1crn.pdb"` in stdout and `"1A6M.pdb"` not in stdout.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -k "Annotate or WriteFailures" -q -p no:cacheprovider`. Expected: the seven new tests FAIL.
- [ ] **Step 3: Implement `AnnotationWriter`** as in Interfaces. Update the module docstring to say the file appears only when the run finishes.
- [ ] **Step 4: Implement the CLI handling.** In `check`, annotate each molecule before writing its report record, so the report never holds a molecule the annotation file lacks: `annotator.write(mol, result)` first, then `writer.write(record)`. Wrap the annotation write in its own `try/except OSError`. On failure, report `str(error)` with `_report_problem`, stop the loop, and finish the report with the records written so far: `writer.close()` (which renders the table, and ends the JSON document), then `stream.close()` for a named output. Report-side `OSError`s from those calls take the existing report-error path (`_standard_output_failed` for `-`, otherwise report and `_close_quietly`). Call `annotator.discard()` and exit 2. On the success path, call `annotator.commit()` after `writer.close()`. A commit `OSError` is reported as a problem and exits 2. In every other exit path where `close()` ran (report open failure, truncate failure, report write failure, and the `finally`), use `discard()`. Keep the existing order: both outputs open before the report file is emptied.
- [ ] **Step 5: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py tests/python/MolHealth/test_cli_golden.py -q -p no:cacheprovider`. Expected: all pass, including `test_missing_directory_fails_before_the_report`, `test_unopenable_*` and `test_report_preparation_failure_is_reported`. Update that last test's monkeypatched `close_annotation` to patch `discard` instead, and keep its assertion that both outputs are released.
- [ ] **Step 6: Commit** `fix: write mol_doctor annotations atomically and keep report output on an annotation failure`.

### Task 4: Table metrics print integers whole; an unencodable result gets a clear message

**Risk tier:** standard — user-visible output change

**Depends on:** Task 3

**Files:**
- Modify: `python/vallis/chem/MolHealth/cli/writers.py:105-119`, `:325-340`
- Test: `tests/python/MolHealth/test_cli.py`

BACKLOG: (a) "formats metrics with `f\"{value:g}\"`, which keeps 6 significant digits and switches to exponent form at a million; print integers as integers and keep `:g` for floats". `to_json` gives every metric as a float (`n_atoms_checked: 1445.0`), so "integer" means a finite float with `value.is_integer()`. (b) "when `MolHealth.to_json` fails (for example a non-UTF-8 chain id), `mol_doctor check` reports the JSON library's raw text, such as `[json.exception.type_error.316] invalid UTF-8 byte at index 1: 0x20`; wrap it in a message that says the result holds text that is not valid UTF-8".

**Interfaces:**
- Produces: `_metric_text(value: float) -> str` in `writers.py`: `str(int(value))` when `math.isfinite(value) and value.is_integer()`, otherwise `f"{value:g}"`.

- [ ] **Step 1: Write failing tests:**
  - `TestMetricText` with `@pytest.mark.parametrize(("value", "text"), [(1445.0, "1445"), (1234567.0, "1234567"), (0.0, "0"), (1.1100680495936222, "1.11007"), (float("nan"), "nan")])` asserting `_metric_text(value) == text` (import it from `vallis.chem.MolHealth.cli.writers`).
  - `TestEncoding.test_undecodable_result_field_is_an_input_problem` (existing): add `assert "not valid UTF-8" in result.stderr` and `assert "json.exception" not in plain(result.stderr)`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -k "MetricText or undecodable_result" -q -p no:cacheprovider`. Expected: FAIL.
- [ ] **Step 3: Implement** `_metric_text` and use it in `TableWriter.write`. Update the comment there ("337", "1.14466"). In `make_record`, catch `RuntimeError` from `MolHealth.to_json(result)` whose text contains `"invalid UTF-8"`, and raise `ValueError("the result holds text that is not valid UTF-8 (a chain id, residue or atom name read from the file)")` from it. Any other `RuntimeError` propagates unchanged. The CLI already reports any exception from `make_record` as `molecule <n>: <message>`.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/MolHealth -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `fix: print whole metric values in full and explain unencodable results`.

### Task 5: `make_cli` rejects default suites missing from the suite table

**Risk tier:** standard — new validation in a public factory used by vallis-bio

**Depends on:** Task 4

**Files:**
- Modify: `python/vallis/chem/MolHealth/cli/__init__.py:101-131`
- Test: `tests/python/MolHealth/test_cli.py`

BACKLOG: "`make_cli` does not check `default_suites` against the suite table, so a downstream table author gets a KeyError on the first default run instead of a clear message".

- [ ] **Step 1: Write the failing test** `test_make_cli_rejects_an_unknown_default_suite()`: `with pytest.raises(ValueError, match=r"default suite 'nope' is not in the suite table"): make_cli("x", "0", SUITES, ASSESSMENTS, ["nope"])` (import `make_cli` from `vallis.chem.MolHealth.cli`).
- [ ] **Step 2: Run** it. Expected: FAIL (no error is raised).
- [ ] **Step 3: Implement**: at the top of `make_cli`, raise `ValueError(f"default suite {name!r} is not in the suite table")` for the first name in `default_suites` not in `suite_table`. Add `:raises ValueError:` to the docstring.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli.py -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `fix: make_cli names an unknown default suite`.

### Task 6: A chemistry half for `test_missing_atom_names_and_points`

**Risk tier:** low — test plus one manifest row

**Depends on:** none

**Files:**
- Test: `tests/python/MolHealth/test_locations.py` (class `TestDataModel`)
- Modify: `docs/migration/disposition.tsv:1642`

BACKLOG: "`test_locations.py::TestDataModel::test_missing_atom_names_and_points` went whole to vallis-bio although it also asserts chem data-model fields; consider a chem half." The chemistry data model can carry both fields without vallis-bio's assessments: setting them from Python and serializing works (checked with `Finding()` in the current build).

- [ ] **Step 1: Write** `TestDataModel.test_missing_atom_names_and_points(self)`: build `Finding()` with `missing_atom_names = ("CB", "CG")` and `points = (point,)`, where `point` is a `Point` named `ideal_cb` at `(1.0, 2.0, 3.0)`. Read back `finding.missing_atom_names == ("CB", "CG")` and `[(p.name, p.x, p.y, p.z) for p in finding.points] == [("ideal_cb", 1.0, 2.0, 3.0)]`. Put it in an `AssessmentResult` (`result.findings = (finding,)`) and assert that `json.loads(MolHealth.to_json(result))["findings"][0]` has `missing_atom_names == ["CB", "CG"]` and `points == [{"name": "ideal_cb", "x": 1.0, "y": 2.0, "z": 3.0}]`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_locations.py -q -p no:cacheprovider`. Expected: PASS (it pins existing behaviour).
- [ ] **Step 3: Make the row a split pair.** In `disposition.tsv`, change line 1642's reason to start with `split: ` followed by the protein half's description. Add a `chem` row right after it for the same `oehealth` old test id, with new id `tests/python/MolHealth/test_locations.py::TestDataModel::test_missing_atom_names_and_points`, stage 4, and reason `split: the chemistry data model carries missing atom names and points, read by value and serialized`. Keep tabs as the only separators.
- [ ] **Step 4: Verify the manifest:** `.venv/bin/python scripts/migration/check_manifest.py --baseline docs/migration/baseline-oeio.tsv --baseline docs/migration/baseline-oehealth.tsv --disposition docs/migration/disposition.tsv --repo chem --through-stage 4 --results build/debug/results` after `bash scripts/migration/run_tests.sh . build/debug -q -p no:cacheprovider` (Task 8 may have changed how that script picks its interpreter; run it from an activated `.venv`, or with `PYTHON=.venv/bin/python` once Task 8 has landed). Expected: no `invalid:`, `duplicate:` or `missing:` line for this test. Report any pre-existing problem lines without fixing them.
- [ ] **Step 5: Commit** `test: add the chemistry half of test_missing_atom_names_and_points`.

## Stage 2: Test and tooling cleanups

### Task 7: `check_manifest.py` rejects extra cells and incomplete TestReport lines

**Risk tier:** high — the migration verdict script; its output is trusted as pass/fail

**Depends on:** none

**Files:**
- Modify: `scripts/migration/check_manifest.py:153-258`
- Test: `tests/migration/test_check_manifest.py`

BACKLOG: "`zip(..., strict=False)` silently drops extra cells when a reason holds a tab, and a TestReport line without `nodeid`, `when` or `outcome` raises KeyError instead of an `invalid-results:` line".

- [ ] **Step 1: Write failing tests:**
  - `test_extra_cells_are_an_error(tmp_path)`: write a disposition with a row whose reason contains a tab (seven cells). `pytest.raises(ValueError, match=r"line 2 has 7 cells, expected 6")` around `check_manifest.read_disposition(path)`. The same applies to a baseline row with four cells through `read_baseline` (`expected 3`).
  - `test_incomplete_test_report_invalidates_results(tmp_path, capsys)`: a report log where one `TestReport` line lacks `when`. `main(argv)` returns 1 and the output contains `invalid-results: <log>: line <n> TestReport lacks when`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/migration -q -p no:cacheprovider`. Expected: the new tests FAIL (silent truncation; `KeyError`).
- [ ] **Step 3: Implement.** In `_read_tsv`, a data row with more cells than columns raises `ValueError(f"{path}: line {reader.line_num} has {len(cells)} cells, expected {len(columns)}")`, consistent with the existing header `ValueError`. Then use `zip(..., strict=True)`. In `read_report_log`, a `TestReport` line missing any of `nodeid`, `when`, `outcome` appends `f"line {number} TestReport lacks {', '.join(missing)}"` to `reasons` and is skipped. Add both to the module docstring's problem list.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/migration -q -p no:cacheprovider`. Expected: all pass. Also run the Step 4 command of Task 6 against the real manifest and confirm it raises nothing new.
- [ ] **Step 5: Commit** `fix: check_manifest rejects extra TSV cells and incomplete TestReport lines`.

### Task 8: `run_tests.sh` picks its interpreter explicitly

**Risk tier:** high — produces the result files `check_manifest.py` judges

**Depends on:** none

**Files:**
- Modify: `scripts/migration/run_tests.sh`
- Test: `tests/migration/test_run_tests.py` (create)

BACKLOG: "uses the first `python` on PATH; outside an activated venv pytest exits 127 and only `check_manifest` notices".

- [ ] **Step 1: Write failing tests** in `tests/migration/test_run_tests.py`, using `subprocess.run(["bash", SCRIPT, str(repo), str(build)], env=..., capture_output=True, text=True)` with empty `tmp_path` directories:
  - `test_missing_interpreter_is_a_usage_error`: `PYTHON=/nonexistent/python`. Expect return code 2 and `"/nonexistent/python"` in stderr.
  - `test_repo_venv_is_used_when_python_is_unset`: create `repo/.venv/bin/python` as an executable shell script that writes `$0` to `repo/used.txt` and exits 0. Run with `PYTHON` removed from the environment. Expect return code 0 and `used.txt` naming that path.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/migration/test_run_tests.py -q -p no:cacheprovider`. Expected: FAIL.
- [ ] **Step 3: Implement**: interpreter = `$PYTHON` if set; else `<repo-root>/.venv/bin/python` (or `.venv/Scripts/python.exe`) if executable; else `python3` from PATH. Before running anything, if `command -v "$python"` fails, print `error: Python interpreter not found: <value>; set PYTHON` to stderr and exit 2. Use it for `-m pytest`. Update the header comment.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/migration -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `fix: run_tests.sh uses PYTHON or the checkout's venv`.

### Task 9: Runtime tests that can fail

**Risk tier:** low — test-only change

**Depends on:** none

**Files:**
- Test: `tests/python/test_runtime.py`

BACKLOG: "`test_prepare_is_idempotent` cannot fail on idempotency (monkeypatch `_load_build_info` to count calls); the `vallis.chem: ` warning prefix is never asserted ...; the name-drift test never exercises `_load_cached_extension` with a loadable extension present". The middle part is already done: `tests/python/MolIO/test_package_imports.py:12` asserts `^vallis\.chem: OpenEye version mismatch` under `pytest.warns`. Task 26 removes it from the backlog with that note.

- [ ] **Step 1: Rewrite `test_prepare_is_idempotent`**: monkeypatch `_openeye_runtime._load_build_info` with a counting wrapper, remove `"vallis.chem.test_idempotent"` from `_PREPARED` (via `monkeypatch` on the set) and call `prepare("vallis.chem.test_idempotent", package_dir, [])` twice. Assert the counter is 1. Keep the existing extension-identity assertion.
- [ ] **Step 2: Write** `test_load_cached_extension_loads_from_the_cache(tmp_path, monkeypatch)`: a package dir holding `fake_ext.py` (`VALUE = 42`) and `libvallis_chem.dylib`/`.so` with dummy bytes. Call `_openeye_runtime._load_cached_extension("vallis_fakepkg", pkg_dir, "fake_ext", pkg_dir / "fake_ext.py", tmp_path / "cache")`. The source loader stands in for an extension, since `spec_from_file_location` picks the loader from the suffix. Assert `sys.modules["vallis_fakepkg.fake_ext"].VALUE == 42`, its `__file__` is under the cache, and the dummy library was copied beside it (read `_copy_package_shared_sidecars` for the names it copies and use one of them). Clean `sys.modules` with `monkeypatch.delitem` in teardown.
- [ ] **Step 3: Write** `test_load_cached_extension_unregisters_a_failed_module(tmp_path, monkeypatch)`: `fake_ext.py` raising `ImportError("boom")`. Assert `pytest.raises(ImportError, match="boom")` and `"vallis_fakepkg.fake_ext" not in sys.modules`.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/test_runtime.py -q -p no:cacheprovider`. Expected: PASS. Confirm the first test fails if `prepare`'s `_PREPARED` early return is commented out locally (do not commit that).
- [ ] **Step 5: Commit** `test: make the runtime idempotency and cached-load tests able to fail`.

### Task 10: Scope the SwigPy deprecation filter to OpenEye's modules

**Risk tier:** low — test configuration only

**Depends on:** Task 9

**Files:**
- Modify: `pyproject.toml` (`[tool.pytest.ini_options] filterwarnings`)
- Modify: `tests/python/conftest.py`
- Test: `tests/python/test_runtime.py`

BACKLOG: "The pytest `filterwarnings` entry for the SwigPy deprecation message would also hide the same message from vallis-chem's own SWIG proxies".

- [ ] **Step 1: Find which modules warn:** temporarily drop the `filterwarnings` entry and run `.venv/bin/python -W error::DeprecationWarning -c "import openeye.oechem"` for each OpenEye module the tests import (`grep -rhoE "from openeye import [a-z, ]+" tests python | sort -u`), and for `vallis.chem.MolIO` and `vallis.chem.MolHealth`. Record which warn. SWIG 4.5.1's proxies are expected not to.
- [ ] **Step 2: Write** `test_vallis_proxies_raise_no_swigpy_deprecation()` in `test_runtime.py`: a subprocess `[sys.executable, "-W", "error::DeprecationWarning", "-c", "<import the OpenEye modules under warnings.catch_warnings with the SwigPy message ignored>; import vallis.chem.MolIO, vallis.chem.MolHealth"]` with `PYTHONPATH` set as in `test_cli.py:604`. Assert return code 0 and no `has no __module__ attribute` in stderr.
- [ ] **Step 3: Replace the global filter**: delete the `filterwarnings` entry and its comment from `pyproject.toml`. In `tests/python/conftest.py`, import the OpenEye modules found in Step 1 once at module top, inside `warnings.catch_warnings()` with `warnings.filterwarnings("ignore", message=r"builtin type (SwigPyPacked|SwigPyObject|swigvarlink) has no __module__ attribute", category=DeprecationWarning)`. Python caches modules, so later imports do not warn again. Add a comment saying why. `tests/migration` imports no OpenEye module, so it needs nothing.
- [ ] **Step 4: Run** the full Python suite. Expected: 0 failures and no SwigPy `DeprecationWarning` in the summary. If cnotebook imports further OpenEye modules lazily and they warn, add them to the conftest import list.
- [ ] **Step 5: Commit** `test: ignore the SwigPy deprecation only for OpenEye's own modules`.

### Task 11: Ruff findings in the MolIO tests and `build_python.py`

**Risk tier:** low — mechanical lint fixes

**Depends on:** none

**Files:**
- Modify: `tests/python/MolIO/test_cube.py`, `tests/python/MolIO/test_package_imports.py`, `tests/python/MolIO/test_serialize.py`
- Modify: `pyproject.toml` (`[tool.ruff]`, `[tool.ruff.lint.per-file-ignores]`, `[tool.mypy] exclude`)

BACKLOG: "Fix the ruff findings ignored per file in `tests/python/MolIO` (E501, RUF043, RUF059)" and "ruff and mypy exclude `scripts/build_python.py` although the include covers `scripts/**`; replace the exclusion with a per-file `UP036` ignore". `build_python.py` currently has exactly 2 UP036 findings and no mypy errors. Its source does not change here (it must stay byte-identical with vallis-bio's).

- [ ] **Step 1:** Remove the three MolIO per-file-ignore lines and their comment. Run `ruff check tests/python/MolIO` and fix each finding: wrap long lines, make `pytest.raises(match=...)` patterns raw strings or escape their metacharacters (RUF043), and prefix unused unpacked names with `_` (RUF059).
- [ ] **Step 2:** Remove `scripts/build_python.py` from ruff's `extend-exclude` and mypy's `exclude`. Add `"scripts/build_python.py" = ["UP036"]` to per-file-ignores with a comment saying the script also runs under older interpreters and is kept identical across repositories. Update the comment above `[tool.ruff]` that lists exclusions.
- [ ] **Step 3: Run** `ruff check` and `mypy` (from the repository root) and `.venv/bin/python -m pytest tests/python/MolIO -q -p no:cacheprovider`. Expected: no findings, all tests pass.
- [ ] **Step 4: Commit** `style: fix the MolIO test lint findings and lint build_python.py`.

### Task 12: Golden float comparison gets an absolute floor

**Risk tier:** low — test-only change

**Depends on:** none

**Files:**
- Test: `tests/python/MolHealth/test_cli_golden.py:32-136`

BACKLOG: "The golden test's float comparison is relative-ULP only, so near-zero values ... can fail on harmless absolute drift; add an absolute floor such as `max(MAX_ULPS * math.ulp(e), 1e-12)`, in both repositories together". Agreed with the vallis-bio session: the same constant name and the same test. Also agreed: drop the dead `description` branch in `normalized_golden` (no golden root in `docs/migration/golden/*.json` has a description).

- [ ] **Step 1: Write** `test_float_tolerance_has_an_absolute_floor()`: `assert differences(1e-13, 0.0) == []`, `assert differences(1e-9, 0.0) != []`, `assert differences(1.0 + 100 * math.ulp(1.0), 1.0) == []`.
- [ ] **Step 2: Run** it. Expected: FAIL on the first assertion.
- [ ] **Step 3: Implement**: `ABS_FLOOR = 1e-12` beside `MAX_ULPS`, with a one-line comment (values near zero, such as cis-proline omega torsions, drift by more ulps than they are worth). The comparison becomes `abs(actual - expected) <= max(MAX_ULPS * math.ulp(expected), ABS_FLOOR)`. Update the `differences` docstring. Remove the `if "description" in root:` branch.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/MolHealth/test_cli_golden.py -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `test: give golden float comparisons an absolute floor`.

### Task 13: The checkout test covers both branches

**Risk tier:** low — test-only change

**Depends on:** none

**Files:**
- Test: `tests/python/test_sdk.py:86-89`

BACKLOG names `tests/python/test_build_python.py`, but the test is `tests/python/test_sdk.py::test_restaging_skips_outside_checkout`: it "checks only the False branch".

- [ ] **Step 1:** Rename it `test_installed_from_checkout_detects_both_cases`. Keep the False case and add the True case: monkeypatch `vallis.chem._SDK_ROOT` to `REPO_ROOT / "python" / "vallis" / "chem" / "_sdk"`, skipping when that directory has no `cmake/` (no build), and assert `_installed_from_checkout()`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/test_sdk.py -q -p no:cacheprovider`. Expected: PASS.
- [ ] **Step 3: Commit** `test: check both answers of the checkout detection`.

## Stage 3: Build, packaging and CI

### Task 14: `build_python.py` reads typed preset values and checks build requirement versions

**Risk tier:** standard — release build script

**Depends on:** Task 11

**Files:**
- Modify: `scripts/build_python.py:123-210`, `:314-373`, `main()`
- Test: `tests/python/test_build_python.py`

BACKLOG: "`get_openeye_root_from_cmake_presets` accepts only string values, so the `{\"type\", \"value\"}` preset form never resolves". The version check comes from vallis-bio's backlog (agreed with that session: this repository owns the shared file). Spec as agreed:

> `check_build_requirement_versions(project_dir, python_exe) -> bool`, called in `main()` right after `check_build_backend_available` passes. It checks every `[build-system] requires` entry and nothing else, skipping an entry whose environment marker is false in `python_exe`. It runs inside `python_exe` (same subprocess style as the import check), using `packaging.requirements.Requirement`, `importlib.metadata.version(req.name)` and `req.specifier.contains(version, prereleases=True)`. The requirement list goes to the subprocess as JSON on stdin or argv, never interpolated into source; the subprocess writes back JSON, a list of `{name, installed, required}`. If `packaging` fails to import, that is reported as the problem. On a mismatch it aborts: one line per problem, either `<name> <installed> is installed in <python_exe>, but the build requires <name><specifier>` or `<name> is not installed (no distribution metadata) in <python_exe>, but the build requires <name><specifier>`. Then it prints the same "Fix: pip install <requires>" block as the import check and returns False, so `main()` exits non-zero before pip runs.

- [ ] **Step 1: Write failing tests** in `test_build_python.py`. Each writes `tmp_path/"pyproject.toml"` with `[build-system]\nrequires = [...]` and calls `build_python.check_build_requirement_versions(tmp_path, sys.executable)`. Import `build_python` the way the file already does, and use no vallis-chem imports:
  - `test_version_check_rejects_an_installed_mismatch`: `["pytest==0.0.1"]` gives False; captured stdout contains `pytest`, `pytest.__version__` and `==0.0.1`.
  - `test_version_check_accepts_satisfied_requirements`: `["pytest>=1"]` gives True.
  - `test_version_check_reports_missing_distribution`: `["vallis-no-such-dist==1.0"]` gives False, with `not installed` in stdout.
  - `test_version_check_skips_false_markers`: `['pytest==0.0.1; python_version < "3"']` gives True.
  - `test_preset_typed_value_resolves(tmp_path)`: `CMakeUserPresets.json` with `"OPENEYE_ROOT": {"type": "PATH", "value": "/x/oe"}` in a preset that `inherits` a hidden preset. `get_openeye_root_from_cmake_presets(tmp_path) == "/x/oe"`. A string value still resolves, and a typed value with an empty `value` resolves to None (unset).
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/test_build_python.py -q -p no:cacheprovider`. Expected: FAIL (missing function; typed value returns None).
- [ ] **Step 3: Implement** both. In the preset resolver, accept a dict and read its `"value"`. Leave a value containing `$env{...}` or `$penv{...}` unresolved (return None for it) unless the script already expands macros; check how it treats strings today and keep the same rule for both forms.
- [ ] **Step 4: Run** the test file again, then `ruff check scripts/build_python.py` and `mypy`. Expected: PASS, no findings.
- [ ] **Step 5: Commit** `build: build_python.py reads typed preset values and checks build requirement versions`. The controller then sends the commit hash to the vallis-bio session (it copies the file verbatim and mirrors the four version-check tests).

### Task 15: `check_wheel.py` hardening

**Risk tier:** high — CI trusts this script's verdict on every wheel

**Depends on:** none

**Files:**
- Modify: `scripts/check_wheel.py`
- Test: `tests/python/test_check_wheel.py`

BACKLOG: "require `MolHealth/cli/__main__.py` in the manifest, and make `linking` assert that the search path holds a bare `$ORIGIN` / `@loader_path` entry, not only that every entry starts with one", and "the editable-install exemption in `linking` is silent ...; the platform-tag parsing is duplicated between `check_manifest` and `main`; the linking total is hard-coded to 1; a missing or corrupt wheel or a malformed `entry_points.txt` ends in a traceback ...; the non-editable linking path has no tests with mocked `readelf`/`ldd`/`otool` output; the `openeye` directory match is case-sensitive". The vallis-bio session mirrors these.

**Interfaces:**
- Produces: `_platform_tag(wheel: Path) -> str`; `rpath_problems(entries: list[str], origin: str) -> list[str]` now also returns `f"no bare {origin} entry"` when `origin not in entries` (keep the existing per-entry results); `@dataclass LinkingReport(problems: list[str], checks: int, notes: list[str])`; `check_linking(package: str) -> LinkingReport`; `check_manifest(...) -> list[str]` unchanged in signature, but a missing file, `zipfile.BadZipFile` or a `configparser.Error` in `entry_points.txt` becomes a problem line (`wheel: <path>: <reason>`, `entry-point: <reason>`) instead of an exception.

- [ ] **Step 1: Write failing tests:**
  - The manifest requires `vallis/chem/MolHealth/cli/__main__.py`: extend the complete-wheel fixture and add it to the `missing` parametrization of `test_missing_sdk_file_is_reported` (or a sibling).
  - `test_openeye_rule_is_case_insensitive`: `vallis/chem/OpenEye/x.so` is forbidden.
  - `test_missing_wheel_is_a_problem` / `test_corrupt_wheel_is_a_problem` (write non-zip bytes) / `test_malformed_entry_points_is_a_problem`: `main(["manifest", path])` returns 1 and prints the problem, with no exception.
  - `test_rpath_problems` extended: `rpath_problems(["$ORIGIN/../lib"], "$ORIGIN") == ["no bare $ORIGIN entry"]`; `["$ORIGIN", "/abs"]` gives `["/abs"]`.
  - Mocked non-editable linking on Linux and macOS: monkeypatch `sys.platform`, `check_wheel._run` (canned `readelf -d`, `ldd`, `otool -l`, `otool -L` output keyed by command), and the editable detection, against a fake package directory on `sys.path` holding an importable stub module and dummy `.so`/`.dylib` files. Assert that a good binary gives no problems, that an absolute RPATH gives `bad-rpath:`, a `not found` line gives `not-found:`, an `/opt/...` install name gives `absolute:`, and a missing bare origin gives `bad-rpath: <bin>: no bare ...`. Assert `report.checks` equals the number of imports plus the per-binary checks actually run.
  - Update the existing `test_linking_on_the_installed_package` (`test_check_wheel.py:123-125`) to the new return type: `report = check.check_linking("vallis.chem")`, `assert report.problems == []`, `assert report.checks > 1`.
  - The test module loads the script with `spec_from_file_location` (`test_check_wheel.py:12`) and does not register it. `@dataclass` under `from __future__ import annotations` looks the module up in `sys.modules`, so register it (`sys.modules[SPEC.name] = check`) before `exec_module`.
  - `test_editable_install_prints_a_note(capsys)`: `main(["linking", "vallis.chem"])` in this checkout prints a line starting `note: editable install` before `ok:`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/test_check_wheel.py -q -p no:cacheprovider`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement** per Interfaces. `checks` counts one per module import attempted and one per binary search-path check and per dependency check performed. The editable branch appends `"editable install: search-path checks skipped"` to `notes`. `main` prints each note as `note: <text>`, then problems, then `ok: <checks> checks` or `failed: ...`. `main` and `check_manifest` both use `_platform_tag`.
- [ ] **Step 4: Run** the test file, then `.venv/bin/python scripts/check_wheel.py linking vallis.chem`. Expected: tests PASS; the command prints the note and `ok: <n> checks` with n > 1.
- [ ] **Step 5: Commit** `fix: harden check_wheel.py manifest and linking checks`. The controller sends the hash and the helper names (`_platform_tag`, `LinkingReport`) to the vallis-bio session.

### Task 16: Wheel builds stage everything in the build tree

**Risk tier:** standard — CMake install layout for the wheel

**Depends on:** Task 15

**Files:**
- Modify: `CMakeLists.txt:275-341`
- Modify: `swig/CMakeLists.txt:7-11`

BACKLOG: "A local release build ships whatever sits in the source-tree `python/vallis/chem/_sdk/`, so stale `_sdk/swig`, `_sdk/cmake` or `_sdk/lib` files from an earlier build would land in the wheel ...; clear the directory before install or forbid extra `_sdk` files in the manifest check". The vallis-bio session found a related problem that applies here too: `openeye_add_swig_module` copies the extensions, proxies and `libvallis_chem` into `python/vallis/chem/` during a wheel build as well, replacing the checkout's editable debug copies with release ones.

- [ ] **Step 1: Implement.** `if(SKBUILD)`: set `VALLIS_CHEM_PYTHON_OUTPUT_DIR` to `${CMAKE_BINARY_DIR}/python/vallis/chem` in `swig/CMakeLists.txt`, and `VALLIS_CHEM_SDK_DIR` to `${CMAKE_CURRENT_BINARY_DIR}/sdk-stage` in `CMakeLists.txt`. Under `SKBUILD` only, make the `vallis_chem_sdk` target's first command `${CMAKE_COMMAND} -E rm -rf ${VALLIS_CHEM_SDK_DIR}`, because scikit-build-core reuses `build/{wheel_tag}` between local builds. Editable builds keep incremental, timestamp-preserving staging (vallis-bio relies on it, see `test_restaging_keeps_unchanged_files`). Update the comments: the "Build SDK" block, and the "Wheel contents" block that mentions editable copies.
- [ ] **Step 2: Verify the editable build is unchanged:** `cmake --build --preset local -j8`, then `.venv/bin/python -m pytest tests/python/test_sdk.py -q -p no:cacheprovider -m "slow or not slow"`. Expected: PASS.
- [ ] **Step 3: Verify a wheel build:** record `find python/vallis/chem -newer CMakeLists.txt -type f | sort > $TMPDIR/before.txt` and their `stat` mtimes. Put a sentinel at `python/vallis/chem/_sdk/swig/backlog-sweep-sentinel.i` after asserting that no file of that name exists. Remove it at the end of the step even when a command fails (run the step inside `bash -c 'trap "rm -f <sentinel>" EXIT; ...'`). Install the build backend into the project venv if `.venv/bin/python -c "import scikit_build_core"` fails (`uv pip install --python .venv/bin/python "scikit-build-core>=0.8"`), then `uv build --wheel --no-build-isolation --python .venv/bin/python --out-dir $TMPDIR/wheel -C cmake.define.OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits -C cmake.define.SWIG_EXECUTABLE=/opt/homebrew/bin/swig`. Expected: the wheel builds; `.venv/bin/python scripts/check_wheel.py manifest $TMPDIR/wheel/*.whl` prints `ok`; `unzip -l` shows no `backlog-sweep-sentinel.i`; the mtimes of the editable `_MolIO_ext*`, `_MolHealth_ext*`, `libvallis_chem*` and `_sdk/` files are unchanged. If the wheel build cannot run here (sandbox, network), say so in the report and give the exact command for the human to run. Don't mark the task verified without it.
- [ ] **Step 4: Commit** `build: keep wheel builds out of the checkout's package directory`.

### Task 17: OpenEye's index alone in CI and the README; the zlib notice

**Risk tier:** high — the CI change closes a dependency-confusion path for the release build

**Depends on:** none

**Files:**
- Modify: `.github/workflows/build-wheels.yml` (lines 115-117, 155-157, 257-259, 290-292, 402-404, 455-457, 476-478)
- Modify: `README.md:35-38`, `:61-65`
- Modify: `THIRD_PARTY_NOTICES.txt`
- Test: `tests/python/MolIO/test_package_notices.py`

BACKLOG: (a) "installs openeye-toolkits with `--extra-index-url`, so a file uploaded under the empty `openeye-toolkits` project on PyPI would compete with OpenEye's even under the exact pin; switch to `--index-url https://pypi.anaconda.org/openeye/simple`". (b) "a venv that already holds an older openeye-toolkits makes the first command a no-op ...; use `pip install --upgrade \"openeye-toolkits>=2026.1\" --index-url ...`". (c) "`THIRD_PARTY_NOTICES.txt` does not list zlib 1.3.1, which the Windows build fetches and links statically into `vallis_chem.dll` ... Add an entry with the zlib licence text, noting it applies to the Windows wheel only, and assert it".

- [ ] **Step 1:** In every workflow command that installs only `openeye-toolkits`, replace `--extra-index-url` with `--index-url`. Check each of the seven sites. Any command that installs other packages in the same line must not lose PyPI. Split such a command in two if needed.
- [ ] **Step 2:** In the README "Install from PyPI" block, make the first command `pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple`, and in "Create the environment" `uv pip install --upgrade "openeye-toolkits>=2026.1" --index-url ...`. Add one sentence saying `--upgrade` replaces an older toolkit already in the environment.
- [ ] **Step 3: Write the failing assertion** in `test_notice_and_licenses_exist_and_are_packaged`: `assert "zlib 1.3.1" in notices and "Windows" in notices and "Jean-loup Gailly and Mark Adler" in notices`. Run it. Expected: FAIL.
- [ ] **Step 4:** Add the zlib entry after nlohmann/json, in the same layout: name and version, "statically linked into vallis_chem.dll in the Windows wheel only", License: zlib License, Source: `https://github.com/madler/zlib` (tag v1.3.1), followed by the licence text from zlib 1.3.1's `LICENSE` file. If the build tree has fetched zlib (`build/*/_deps/zlib-src/LICENSE`), copy it from there; otherwise reproduce the zlib licence (the 1995-2024 copyright line by Jean-loup Gailly and Mark Adler, three numbered conditions) exactly. Run the test. Expected: PASS.
- [ ] **Step 5: Commit** `ci: install openeye-toolkits from OpenEye's index alone; list zlib in the notices`.

### Task 18: Exercise the alias-cache load path with real binaries

**Risk tier:** low — test-only: one new slow test; it modifies copies of the binaries in a temporary directory only

**Depends on:** none

**Files:**
- Test: `tests/python/test_runtime_alias_cache.py` (create)

BACKLOG: "The alias-cache load path in `python/vallis/chem/_openeye_runtime.py` ... has never loaded real binaries; the tests use stubs ... Exercise the path ... by renaming the libraries locally ... A failure needs a vallis-chem patch release." The vallis-bio half (its cached `libvallis_bio` resolving `libvallis_chem`) stays with vallis-bio. Task 26 rewrites the backlog entry to that half.

Approach: rewrite one OpenEye dependency name in copies of the built binaries, so the toolkit appears to have drifted, and let the runtime layer alias it.

- [ ] **Step 1: Read** `_ensure_library_compat`, `_extension_runtime_library_names`, `_library_family` and `_cache_key` to learn which names trigger aliasing and where the cache lives. Note in the test docstring which drift the test simulates.
- [ ] **Step 2: Write** `test_drifted_openeye_name_loads_through_the_alias_cache(tmp_path)`, marked `slow`, and skipped unless macOS (needs `install_name_tool`, `codesign`) or Linux (needs `patchelf`):
  - Copy `python/vallis/chem` (built) to `tmp_path/pkg/vallis/chem`, without `__pycache__`.
  - In the copied `libvallis_chem` and both `_*_ext` binaries, change the `liboechem` dependency to a name with a different version that the runtime directory lacks. macOS: `install_name_tool -change <old> <new>` then `codesign -f -s - <file>`. Linux: `patchelf --replace-needed`. Update the copy's `_build_info.OPENEYE_EXPECTED_LIBS` the same way, if that is what `_ensure_library_compat` reads.
  - Run a subprocess with `PYTHONPATH=tmp_path/pkg`, `XDG_CACHE_HOME=tmp_path/cache` and `cwd=tmp_path`: import `vallis.chem.MolIO` and `vallis.chem.MolHealth`, read the fixture through `MolIO.read`, its absolute path (`Path(__file__).resolve().parents[1] / "data" / "STI_ideal.sdf"`) passed as an argument, run `MolHealth.make_ligand_geometry_suite().Run(mol)`, and print `vallis.chem._MolIO_ext.__file__`.
  - Assert return code 0, the printed path under `tmp_path/cache`, and an alias with the drifted name in the cache that resolves to the real `liboechem`.
- [ ] **Step 3: Run** `.venv/bin/python -m pytest tests/python/test_runtime_alias_cache.py -q -p no:cacheprovider`. Expected: PASS, and the report must show the test ran: run it with `-rs` and quote the line showing `1 passed` with no skip. A skip (missing tool, no built binaries) does not resolve the item: report BLOCKED with the skip reason. If it fails because the runtime layer mishandles real binaries (not because of the test's own setup), stop and report BLOCKED with the subprocess stderr. That is the release bug the backlog warns about, and fixing it is a decision for the human.
- [ ] **Step 4: Commit** `test: load vallis.chem through the alias cache with real binaries`.

## Stage 4: C++

### Task 19: Check the object type before reading a SWIG pointer

**Risk tier:** high — closes an interpreter crash in every OpenEye argument conversion

**Depends on:** none

**Files:**
- Modify: `swig/openeye_typemaps.i:85-94`
- Test: `tests/python/MolIO/test_handoff.py`

BACKLOG: "it casts `.this` without checking that it is a `SwigPyObject`, so caller code that overrides `.this` on an OpenEye subclass can crash the interpreter; check `Py_TYPE(obj)->tp_name` and raise TypeError, with a subprocess test".

- [ ] **Step 1: Write the failing test** `test_overridden_this_raises_type_error()`: a subprocess (a crash must not take pytest down) running:
  `from openeye import oechem; from vallis.chem import MolHealth; class Bad(oechem.OEGraphMol): pass; m = Bad(); object.__setattr__(m, "this", 42)`, then call a vallis function that takes `const OEMolBase&` (for example `MolHealth.ClashAssessment().Run(m)`) inside `try/except TypeError as e: print("TypeError", e)`. Assert return code 0 and `TypeError` in stdout. If `object.__setattr__` cannot override `this` on the proxy, find another way (a class attribute `this = 42` on the subclass, set before instantiating, or a property). Confirm the crash first.
- [ ] **Step 2: Run** it. Expected: FAIL (non-zero return code from a segfault, or no TypeError).
- [ ] **Step 3: Implement**: in `_vallis_extract_swig_ptr`, after `PyObject_GetAttrString`, check `strcmp(Py_TYPE(thisAttr)->tp_name, "SwigPyObject") == 0`. SWIG 4.x builtin names it `SwigPyObject`. Check the generated wrapper's `SwigPyObject_TypeOnce` for the exact `tp_name` across SWIG runtimes and accept the dotted form if one is used. On a mismatch, `Py_DECREF`, set `PyErr_SetString(PyExc_TypeError, "OpenEye object's 'this' is not a SWIG pointer")` and return NULL. In the typemaps, a NULL with `PyErr_Occurred()` must fail with that TypeError (`SWIG_fail`), not the generic argument error. Adjust the four `in` typemaps accordingly.
- [ ] **Step 4: Rebuild and run** `cmake --build --preset local -j8 && .venv/bin/python -m pytest tests/python -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `fix: raise TypeError when an OpenEye object's this is not a SWIG pointer`.

### Task 20: Small C++ items: SASA comment, test name, mmCIF assertion, include scope

**Risk tier:** standard — changes compiler include resolution for the library target, plus comment and test edits

**Depends on:** Task 16

**Files:**
- Modify: `include/vallis/chem/MolHealth/detail/sasa.h:41-49`
- Test: `tests/cpp/MolHealth/test_sasa.cpp:111`, `tests/cpp/MolIO/structure/test_mmcif_read.cpp:262-269`
- Modify: `CMakeLists.txt:229-235`

BACKLOG items: (a) "one wrapped line in the alternate-locations comment of `solvent_accessible_areas` ... runs past the others" (line 48 is 96 columns; the others are at most 79). (b) "the test name `Sasa.BlankTargetUsesCodesFromAnySphere` ... no longer describes the rule (far codes add no view)". (c) "`MmcifRead.OldPrefixCategoriesAreIgnored` could also assert that `_oeio_bond` lands in `extra_categories`". (d) "`src/MolHealth` is a PRIVATE include directory for the whole `vallis_chem` target, so MolIO sources could resolve MolHealth's relative includes; scope it to the MolHealth sources".

- [ ] **Step 1:** Rewrap the paragraph in `sasa.h` lines 41-49 to at most 80 columns without changing words.
- [ ] **Step 2:** Rename the test to `Sasa.FarCodedSpheresAddNoView` and keep its comment.
- [ ] **Step 3:** In `OldPrefixCategoriesAreIgnored`, assert that exactly one `RawCategory` in `s.extra_categories` has `name == "_oeio_bond"`. Mirror the loop style at `test_mmcif_read.cpp:140`. Run `build/debug/tests/cpp/MolIO/vallis_chem_molio_tests --gtest_filter=MmcifRead.OldPrefix*` after the build. Expected: PASS. If it fails, the reader drops unknown categories: leave the reader unchanged, commit Steps 1, 2 and 4 without the assertion, and report this step BLOCKED so Task 26 keeps that backlog item.
- [ ] **Step 4:** Replace `${CMAKE_CURRENT_SOURCE_DIR}/src/MolHealth` in the target-wide `PRIVATE` include list with `set_source_files_properties(${VALLIS_CHEM_MolHealth_SOURCES} TARGET_DIRECTORY vallis_chem PROPERTIES INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/MolHealth")`, or a plain `set_property(SOURCE ... APPEND PROPERTY INCLUDE_DIRECTORIES ...)`, which the CMake 3.26 minimum supports. Update the comment above it. Reconfigure and build: `cmake --preset local && cmake --build --preset local -j8`. Expected: clean build. Confirm with `grep -c 'src/MolHealth' build/debug/compile_commands.json` that MolIO entries lack the directory and MolHealth entries have it.
- [ ] **Step 5: Run** `ctest --test-dir build/debug -j8 --output-on-failure`. Expected: all pass.
- [ ] **Step 6: Commit** `chore: tidy the SASA comment and test name, assert old mmCIF categories are kept, scope MolHealth's private includes`.

### Task 21: Format MolIO and bring it into the lint script

**Risk tier:** low — mechanical clang-format rewrite plus a lint-script change; no build output changes

**Depends on:** Task 20

**Files:**
- Modify: all `*.h`/`*.cpp` under `include/vallis/chem/MolIO`, `src/MolIO`, `tests/cpp/MolIO` (91 files, about 6,700 changed lines)
- Modify: `scripts/lint_cpp.sh`, `.clang-tidy` (`HeaderFilterRegex`)

BACKLOG: "Run clang-format and clang-tidy over MolIO (excluded during the migration from oeio)" (this task does the formatting; Tasks 22-25 do clang-tidy), and "`scripts/lint_cpp.sh` builds its file arrays through process substitution; a failing `git ls-files` or an empty match gives empty arrays and clang-format then reads stdin; add a non-empty guard".

- [ ] **Step 1:** `git ls-files -z -- include/vallis/chem/MolIO src/MolIO tests/cpp/MolIO | xargs -0 -I{} sh -c 'case "{}" in *.h|*.cpp) clang-format -i "{}";; esac'`. Check that string literals holding PDB/CIF fixture text are unchanged: `git diff -G'R"\(' --stat` should show only reflow around raw strings, and the tests in Step 4 confirm. Where clang-format reflows a table whose alignment carries meaning (column layouts in tests), wrap it in `// clang-format off` / `// clang-format on` with a reason comment.
- [ ] **Step 2:** In `lint_cpp.sh`, add the three MolIO directories to `lint_dirs`. Replace the two process-substitution loops with `listing=$(git ls-files -- "${lint_dirs[@]}") || { echo "error: git ls-files failed" >&2; exit 2; }` and build the arrays from that. Exit 2 with `error: no C++ files to lint` when `format_files` is empty. Update the header comment (MolIO is no longer left out). In `.clang-tidy`, widen `HeaderFilterRegex` to `'.*/(include/vallis/chem/(MolHealth|MolIO)|src/(MolHealth|MolIO)|tests/cpp/(MolHealth|MolIO))/.*'`.
- [ ] **Step 3: Verify the guard:** `bash scripts/lint_cpp.sh /nonexistent` exits 2 with the existing message, and `clang-format --dry-run --Werror` over the MolIO files exits 0. Don't run the full lint here: clang-tidy findings remain until Task 25.
- [ ] **Step 4: Build and test:** `cmake --build --preset local -j8 && ctest --test-dir build/debug -j8 --output-on-failure && .venv/bin/python -m pytest tests/python/MolIO -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `style: clang-format MolIO and add it to the C++ lint`.

### Task 22: clang-tidy: MolIO public headers and top-level sources

**Risk tier:** standard — code changes across the format registry and handlers

**Depends on:** Task 21

**Files:**
- Modify: `include/vallis/chem/MolIO/**` and `src/MolIO/*.cpp`, `src/MolIO/*.h` (not `structure/`)

About 65 findings at 539e1fb. These checks are judgement calls: `bugprone-throwing-static-initialization` on the format registration macro expansions (`vallis_molio_reg___COUNTER__`, in `cube_handler.cpp:45`, `fchk_handler.cpp:46`, `mmcif_handler.cpp:301`, `oechem_handler.cpp:391`), `bugprone-narrowing-conversions` (`cube_writer.cpp:69,108,166`, `oechem_handler.cpp:298-303`), and `bugprone-branch-clone` (`fchk_reader.cpp:32`). The rest are mechanical modernize/performance fixes.

Rules for all clang-tidy tasks (22-25): fix the code rather than suppress. A suppression is allowed only where the flagged construct is the design. Write it as `// NOLINTNEXTLINE(<check>)` with a one-line reason above, as at `src/MolHealth/ligand/planar_groups.cpp:84`. No behaviour change: every test must pass unchanged. Run `clang-format -i` on each changed file. The clang-tidy command for this task's files:
`git ls-files -- 'include/vallis/chem/MolIO' 'src/MolIO/*.cpp' ':!src/MolIO/structure' | grep '\.cpp$' | xargs clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)"` (headers are checked through the sources that include them).

- [ ] **Step 1:** Run the command and record the findings by check.
- [ ] **Step 2:** The registration macro (`format_registry.h:91-101`) pastes `vallis_molio_reg_##uid` with `uid` = `__COUNTER__`. The operand of `##` is not macro-expanded, so every registration gets the literal name `vallis_molio_reg___COUNTER__`. Add one more expansion level so the counter expands. Static registration is the design, so suppress `bugprone-throwing-static-initialization` inside the macro with a reason. Rebuild and run `vallis_chem_molio_tests --gtest_filter='Registry*:*Registry*'`.
- [ ] **Step 3:** Fix the narrowing conversions with explicit `static_cast` after checking the value range at each site. Merge the cloned switch branches, or suppress if the two cases are kept apart on purpose (say why).
- [ ] **Step 4:** Apply the mechanical fixes (`clang-tidy --fix` with `-checks` limited to the modernize/performance checks is acceptable; review the diff).
- [ ] **Step 5:** Rerun the command: zero findings. Build, `ctest --test-dir build/debug -j8 --output-on-failure`, `.venv/bin/python -m pytest tests/python/MolIO -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 6: Commit** `refactor: clear clang-tidy findings in MolIO's headers and handlers`.

### Task 23: clang-tidy: the PDB record codec

**Risk tier:** standard — parser changes; number parsing must not change

**Depends on:** Task 22

**Files:**
- Modify: `src/MolIO/structure/pdb_format.h`, `src/MolIO/structure/pdb_format.cpp`, `src/MolIO/structure/pdb_records*.cpp`, `src/MolIO/structure/pdb_records_internal.h`
- Test: `tests/cpp/MolIO/structure/test_structure.cpp` (or the test file that covers `pdb_format`)

Most of the 24 `bugprone-unchecked-string-to-number-conversion` findings are here (`atoi`/`atof`/`atol`/`sscanf` on fixed PDB columns), along with `throwing-static-initialization` on file-scope `static const std::string` tags (`pdb_records_annot.cpp:24-25`, `pdb_records_remark.cpp:31-45`), `nondeterministic-pointer-iteration-order` (`pdb_records_seq.cpp:261`) and `unused-local-non-trivial-variable` (`pdb_records_crystal.cpp:237`). Same rules as Task 22.

**Interfaces:**
- Produces, in `pdb_format.h` (the helpers the PDB codec shares with the mmCIF adapters): `int leading_int(const std::string& text)`, `long leading_long(const std::string& text)`, `double leading_double(const std::string& text)`. Each returns the number at the start of `text` after leading whitespace, as `atoi`/`atol`/`atof` read it (optional sign, digits, stop at the first other character; 0 when there is no number), for every value the type can represent. Out of range, `leading_int` and `leading_long` clamp to the type's limits (where the C functions have undefined behaviour); fixed PDB columns cannot hold such values. They are implemented with `std::strtol`/`std::strtod`, which clang-tidy accepts. Task 24 uses them.

- [ ] **Step 1: Write failing tests** `PdbFormat.LeadingNumbersMatchTheCLibrary`: for each of `""`, `"   "`, `"42"`, `"  -7"`, `"+3"`, `"12abc"`, `"abc"`, `" 1.5e2x"`, `"-0.25"`, assert `leading_int(s) == std::atoi(s.c_str())`, `leading_long(s) == std::atol(...)` and `leading_double(s) == std::atof(...)`. Add `PdbFormat.LeadingIntClampsOutOfRange`: `leading_int("99999999999") == INT_MAX` and `leading_int("-99999999999") == INT_MIN`. Put `// NOLINTNEXTLINE(bugprone-unchecked-string-to-number-conversion)` on the reference calls with the reason "the test compares against the C library on purpose".
- [ ] **Step 2:** Build and run `vallis_chem_molio_tests --gtest_filter=PdbFormat.Leading*`. Expected: FAIL to compile (undeclared).
- [ ] **Step 3:** Implement the helpers in `pdb_format.cpp`. Replace each `atoi`/`atol`/`atof` call in the codec with the matching helper. Replace each `sscanf` integer read in `pdb_records_remark.cpp` (`:236`, `:273`) with `std::strtol` plus an explicit check that keeps the current accept/reject result. Turn the static string tags into `constexpr std::string_view` or `constexpr const char*`, whichever keeps the call sites simplest. Sort the pointer container by a stable key (the order the elements were read in, or the residue id), unless the order provably does not reach output; if it does not, suppress with that reason.
- [ ] **Step 4:** Run this task's files through clang-tidy (adapt the Task 22 command to `src/MolIO/structure/pdb_*.cpp`): zero findings. Build, run ctest and `.venv/bin/python -m pytest tests/python/MolIO -q -p no:cacheprovider`. Expected: all pass, including the reader parity and round-trip suites.
- [ ] **Step 5: Commit** `refactor: clear clang-tidy findings in the PDB record codec`.

### Task 24: clang-tidy: the mmCIF reader/writer and the OEMol bridge

**Risk tier:** standard — parser and writer changes

**Depends on:** Task 23

**Files:**
- Modify: `src/MolIO/structure/{cif_table,mmcif_carriers,mmcif_read,mmcif_read_meta,mmcif_write,mmcif_write_meta,oemol_from,oemol_to,structure}.cpp` and their private headers

Remaining `src/MolIO/structure` findings: `unchecked-optional-access` (`mmcif_read.cpp:242-243`, `mmcif_read_meta.cpp:1229-1244`, `mmcif_write.cpp:550,574,700`, `oemol_to.cpp:297`), `signed-bitwise` (`mmcif_read.cpp:394,420`), `return-const-ref-from-parameter` (`cif_table.cpp:36`), `exception-escape` (`oemol_from.cpp:82`), `throwing-static-initialization` (`mmcif_carriers.cpp:24`), `atoi` in `mmcif_read_meta.cpp:75,1135,1430`, and many `concat-nested-namespaces` / `avoid-c-arrays` / `use-emplace` / `inefficient-vector-operation`. Same rules as Task 22.

**Interfaces:**
- Consumes: `leading_int`, `leading_long`, `leading_double` from `pdb_format.h` (Task 23).

- [ ] **Step 1:** Run clang-tidy on these files and record the findings.
- [ ] **Step 2:** For each unchecked optional access, make the guard visible to the analyser (test `has_value()` on the same object, or bind with `if (auto v = ...)`). Where an invariant guarantees the value, `.value()` with a comment naming the invariant is acceptable. Make the bitwise operands unsigned. Return by value where `cif_table.cpp:36` returns a const-reference parameter. Make `Group` in `oemol_from.cpp` honour its no-throw contract, or drop `noexcept` if nothing relies on it (check callers and say which).
- [ ] **Step 3:** Replace the three `atoi` calls with `leading_int`. Apply the mechanical fixes.
- [ ] **Step 4:** Rerun clang-tidy: zero findings in `src/MolIO`. Build, run ctest and `.venv/bin/python -m pytest tests/python -q -p no:cacheprovider`. Expected: all pass.
- [ ] **Step 5: Commit** `refactor: clear clang-tidy findings in the mmCIF code and the OEMol bridge`.

### Task 25: clang-tidy: MolIO tests, then the full lint

**Risk tier:** low — test-only code changes

**Depends on:** Task 24

**Files:**
- Modify: `tests/cpp/MolIO/**`

About 120 findings: `avoid-c-arrays`, static `const std::string` fixtures (`throwing-static-initialization` in `test_mmcif_read.cpp:14`, `test_pdb_records_*.cpp`, `test_roundtrip.cpp:538`, `test_read_status.cpp:161-162`, `test_registry.cpp:13`), `suspicious-missing-comma` (`test_mmcif_write.cpp:70`, which may be a real missing comma: check what the array is meant to hold), `narrowing-conversions`, `signed-bitwise` (`test_mmcif_handler.cpp:299,318,401`), `unchecked-optional-access`, `unused-local-non-trivial-variable` (`test_pdb_records_annot.cpp:136`). Same rules as Task 22. Test fixtures may become `constexpr std::string_view` or function-local statics.

- [ ] **Step 1:** Run clang-tidy on `tests/cpp/MolIO/**/*.cpp` and fix every finding. If `test_mmcif_write.cpp:70` is a real missing comma, fixing it may change what the test checks: say so in the report.
- [ ] **Step 2: Run the full lint:** `bash scripts/lint_cpp.sh build/debug`. Expected: exit 0 (MolHealth and MolIO both clean).
- [ ] **Step 3:** Build, run ctest. Expected: all pass, with the same test count as before Task 21 (`ctest -N | tail -1`).
- [ ] **Step 4: Commit** `test: clear clang-tidy findings in the MolIO tests`.

### Task 26: Final verification, backlog and changelog

**Risk tier:** low — documentation

**Depends on:** Task 1, Task 2, Task 3, Task 4, Task 5, Task 6, Task 7, Task 8, Task 9, Task 10, Task 11, Task 12, Task 13, Task 14, Task 15, Task 16, Task 17, Task 18, Task 19, Task 20, Task 21, Task 22, Task 23, Task 24, Task 25

Task 18 and Task 20 count as done here when complete or recorded BLOCKED (see Global Constraints).

**Files:**
- Modify: `BACKLOG.md`, `CHANGELOG.md`

- [ ] **Step 1: Full verification:** `cmake --build --preset local -j8`, `ctest --test-dir build/debug -j8 --output-on-failure`, `.venv/bin/python -m pytest tests/python tests/migration -q -p no:cacheprovider -m "slow or not slow"`, `ruff check`, `mypy`, `bash scripts/lint_cpp.sh build/debug`. Expected: all clean. Report counts against the baseline (537 passed, 2 skipped).
- [ ] **Step 2: `BACKLOG.md`:** remove every item this plan resolved. Keep the alternate-conformer item unchanged. Rewrite the alias-cache item to its remaining vallis-bio half only if Task 18's report shows the test ran and passed (not skipped). Keep the full item if Task 18 was BLOCKED, and keep the `OldPrefixCategoriesAreIgnored` item if Task 20 Step 3 was BLOCKED. Note in the commit message that the `vallis.chem: ` warning-prefix part was already covered by `test_package_imports.py`.
- [ ] **Step 3: `CHANGELOG.md`:** add an `## Unreleased` section above `## 0.1.0` listing the user-visible changes: `--annotate` writes atomically and replaces a symlink at its path instead of writing through it; an annotation failure keeps the report written so far; the summary table prints whole metric values in full; the unencodable-result message; `show_3d` accepts a retry after a failed add; `make_cli` rejects unknown default suites; SWIG argument conversion raises TypeError for a forged `this`; wheel builds no longer write into the checkout.
- [ ] **Step 4: Commit** `docs: record the backlog sweep`.
