# Backlog Sweep Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** none. The requirements are the entries of `BACKLOG.md` at commit `e59f778` (cited below as `B<line>`, the entry's line number in that file) and the numbered decisions in this plan's `## Decisions` section, which take the place of a spec's decision list. Where a decision and a backlog entry disagree, the decision wins.

**Goal:** Resolve every entry in `BACKLOG.md`: fix or test what the entry names, record a decision where the entry asks for one, release vallis-chem 0.5.0 with the breaking renames, and move the downstream repositories (cnotebook, vallis-bio, oeifd, chimerax-oeselect, orion-ternary-complex-prep, posit-bms) onto it.

**Architecture:** Stages 1 to 9 change vallis-chem on one branch, from test-only hygiene through non-breaking fixes, the breaking 0.5.0 renames, the three large engineering items and the documentation site. Stage 10 adds the alternate-location option to 3dmol-js-gui and cnotebook so vallis-chem can draw every conformer. Stage 11 adapts vallis-bio. Stage 12 is the release gate for vallis-chem 0.5.0. Stage 13 moves the four oeselect consumers onto `vallis.chem.select`.

**Tech Stack:** C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye Toolkits 2026.1 (shared), Apache Arrow (private static), GoogleTest, pytest, Sphinx with breathe and exhale, Node and vitest (3dmol-js-gui, cnotebook), GitHub Actions.

## Global Constraints

- vallis-chem work (Stages 1-9, Task 47, Task 48, Task 51) happens in the worktree `/Users/johnss51/Development/cpp/vallis-chem/.worktrees/backlog-sweep` on branch `backlog-sweep`, created from `main` at `e59f778`. Set it up as `README.md:89-160` describes: its own `.venv` (`uv venv --python 3.12`, `openeye-toolkits>=2026.1` from OpenEye's index, `numpy click rich rich-click pytest`, plus `pyarrow polars rdkit scipy scikit-learn` for the conformance tests), a gitignored `CMakeUserPresets.json` copied from the main checkout with its `Python3_EXECUTABLE` pointing at the worktree's `.venv`, then `cmake --preset local`, `cmake --build --preset local` and `uv pip install --config-settings editable_mode=compat -e python/`.
- The open `maptitude-grid` branch (worktree `.worktrees/grid-port`) is not touched, rebased or merged by this plan.
- Test commands: C++ `ctest --test-dir build/debug -R '<regex>' --output-on-failure` after `cmake --build --preset local`; Python `.venv/bin/python -m pytest <path> -q`. Full-suite runs: `ctest --test-dir build/debug --output-on-failure` and `.venv/bin/python -m pytest tests/python -q`.
- Naming: C++ classes and methods PascalCase, free functions lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case. Python is PEP 8 through each `.i` file's `%rename("%(undercase)s", %$isfunction, %$ismember) "";`. C++ comments are reStructuredText-compatible Doxygen; Python docstrings are reStructuredText (`:param:`, `:returns:`, `:raises:`).
- New Python passes `ruff` (a hook runs it) and `mypy --python-executable .venv/bin/python` on the touched files.
- Each task deletes the `BACKLOG.md` entries (or sub-items) it resolves in the same commit. An entry a task closes by decision rather than code is deleted with the decision recorded where this plan says.
- User-visible changes get a line in `CHANGELOG.md` under `## 0.5.0 (unreleased)`; the first task that needs it adds that heading above `## 0.4.0`. Breaking changes go under `### Breaking` in that section.
- Minor review findings go to `BACKLOG.md` unless the fix is one line.
- Every commit passes `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` with `hits: 0`, and carries no attribution or `Co-Authored-By` lines.
- Other repositories: each task in Stages 10, 11 and 13 works on a new branch in that repository, created from the branch named in the task, and commits there only. Before branching, run `git status --short`; if the working tree has changes to files the task must edit, stop and ask your human partner (the task says which files). Untracked files and unrelated modifications are left alone and never staged.
- Nothing is pushed, tagged or published without your human partner's approval in the conversation. Tasks 46 and 51 are the gates where that approval is asked for; Task 56 offers the final pushes.
- Python environments: each repository's own `.venv`; nothing is installed into a global environment.
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `README.md`, `tests/cpp/CMakeLists.txt`, `CMakeLists.txt`, `scripts/check_wheel.py`, `tests/python/test_check_wheel.py`, `tests/python/test_sdk.py`

## Decisions

Each decision names the backlog entry it settles. Decisions 1-6 are your human partner's answers on 2026-12-22; the rest are this plan's recommendations, open to correction before execution.

1. **mmCIF destructor drops the warning** (B20): `MmcifSource::~MmcifSource()` catches every exception from `WarnSkipped()` and discards it; the `NOLINTNEXTLINE` goes.
2. **Remove `num_threads`** (B24): `io::oechem::ReaderConfig::num_threads` and `WriterConfig::num_threads` are deleted (breaking, 0.5.0).
3. **Delete the oecluster parity benchmark** (B22).
4. **Breaking renames ship as 0.5.0** (B33, B105): `io::ReadStatus` becomes `OK`, `END_OF_STREAM`, `RECORD_ERROR`; annotation gets Python snake_case.
5. **Annotation keeps Get/Set prefixes** (B105): C++ is unchanged; Python names come from the undercase rule (`get_label`, `set_label`), as in health and select. A static factory whose undercased name equals an attribute of its class becomes `of_<name>` in Python (`Target.of_atom`, `Target.of_residue`, `Target.of_component`, `Target.of_point`); `InteractionAnnotation.For` becomes `for_target`; the raw `Find(Query)` wrapper becomes private `_find`, leaving the keyword `find`.
6. **Downstream stage and release gate** (B3, B4, B5, B12, B61, B62): all cross-repository entries are done here; oeifd moves to shared OpenEye; the Python consumers move after 0.5.0 is on PyPI.
7. **`None` is rejected everywhere in select** (B69): `select`, `count`, `Select`, `atom_bond_set` and `selector_set` raise `TypeError("selection must not be None")` for an explicit `None`. `Select(mol)` with the argument omitted still selects every atom, through a private sentinel default.
8. **Tag IDs initialise once** (B66): the select `Tagger`'s two `OEGetTag` calls run inside one `std::call_once`, so vallis-chem no longer depends on OpenEye's tag registry being thread-safe for them. A ThreadSanitizer preset covers vallis-chem's own code; races inside OpenEye's uninstrumented libraries stay invisible to it, and the README says so.
9. **`select::Selector` is not folded into `annotation::ResidueKey`** (B63): their equality differs on purpose (Selector compares the residue name, one-character chain and raw insertion code; ResidueKey ignores the name and uses the extended chain and component), and `ResidueSelector` matching depends on the name. Recorded as an addendum to `docs/hyperpowers/decisions/2026-12-17-oeselect-becomes-vallis-chem-select.md`.
10. **Native predicate proxies wait for a measurement** (B61): Task 21 measures `mol.GetAtoms(pred)` and `oechem.OECount` throughput through the adapter against an `OEIsAtomMember` snapshot and records it as an addendum to `docs/hyperpowers/decisions/2026-12-17-python-selection-predicates-are-adapter-subclasses.md`. The adapter design stands; the entry is closed by the recorded numbers.
11. **Insertion codes are upper-cased in keys** (B75): `ResidueKey` stores its insertion code upper-cased wherever a key is built (from atoms, JSON, strings), so `operator<`, `operator==` and the hash agree with `residue_order`. `residue_order` returns 0 for blank, 1-26 for letters (case-insensitive), and `27 + (c & 0x7F)` for any other character, so ranks are non-negative, never exceed 154 and keep byte order among non-letters.
12. **Named constructors validate** (B78): every named annotation constructor (`SiteAnnotation::Binding`, `InteractionAnnotation::For`, `MissingAnnotation::Residues`, and the rest in `src/annotation/kinds/`) calls `Validate()` before returning, so an invalid annotation throws `std::invalid_argument` at construction.
13. **Unknown type strings are allowed in every kind** (B79): `MissingAnnotation::Validate` accepts type strings other than `residues`/`atoms` and applies shape checks only to its known types, as `VariantAnnotation::Validate` does. This follows the spec (`docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md:102,113,115`).
14. **Empty reference sequences are rejected** (B80): `ReferenceSequence::Check` throws `std::invalid_argument` for an empty sequence.
15. **Tags get an index; `Remove` stays O(N)** (B81): a `tags_any`-only query uses a tag-to-position index. `Remove` keeps its linear cost (the serial order must stay sorted), documented in `annotation_set.h`.
16. **`write_json` uses the probe-file permission method** (B83): the fresh-file mode comes from a probe file created with mode 0666 and read back by `fstat` (the method `new_file_permissions` uses in `src/io/table.cpp`), removing the `umask(0)` read. A symlink target is resolved first so the rename replaces the file the link names, not the link. Ownership is copied with `fchown` when the process may, and silently kept as the writer's when it may not (`EPERM`).
17. **Sequence maps are bounds-checked when added** (B85): `AddSequenceMap` throws `std::invalid_argument` when a residue key's chain differs from the map's chain or a reference position is outside `[1, reference length]`.
18. **Constructs** (B86): an unobserved run gets author numbers only when the flanking observed numbers leave exactly the run's length between them, and otherwise none; `annotate_from_header` parses the header once and passes it to a `build_construct` overload; a residue whose code is `X` because it has no code is placed on a SEQRES `X` position only when its name equals the SEQRES name there; the chain F/G variant tests name their reader flavour. io's greedy same-name match and `place_by_sequence`'s O(P²×L) cost are documented at the function, not changed.
19. **Zero-anchor Missing annotations get anchors from their producer** (B88): `annotate_sequence_differences` emits anchors whenever an observed flanking residue exists; `MissingAnnotation::Validate` stays permissive, because `header.cpp` emits anchor-less runs on purpose when numbering is not monotonic.
20. **Header maps get real one-letter codes** (B96): `sequence_map_from_pairs` derives each code with `one_letter_code(name, {})`, `X` only for unknown names. Maps read from JSON keep their stored codes.
21. **The modified-residue table is the documented source** (B98): OEBio has no parent lookup; the spec line saying so is corrected and the 15-entry table stays.
22. **Typed accessors follow their storage** (B99): `ConnectionAnnotation::GetDistance` accepts an INTEGER property and returns it as `double`; `SegmentAnnotation`'s source and taxon getters return `std::int64_t` (breaking, 0.5.0).
23. **Bulk add with rollback** (B100): a private `AnnotationSet` bulk add validates every new annotation, inserts them, and on any failure restores the set; the four `annotate_*` functions use it instead of copying the set.
24. **Interval buckets by length class** (B101): `IntervalIndex` keeps one bucket per power-of-two length class under each key, each with its own scan start, so one long range no longer widens every query.
25. **Unobserved runs compare one-letter codes** (B102): a RESIDUE target that lands in an unobserved run resolves as absent only when `one_letter_code` of the target's residue name equals the construct position's code; otherwise it is unresolved.
26. **Atom queries include blank alt locs** (B103): `Find` and `Query::use_atom` for an atom key with a non-blank alt loc also return annotations on the same atom with a blank alt loc, as `ForAtom` does. `query.h` documents it.
27. **Header records on absent alt locs are skipped** (B104): `annotate_from_header` does not create an annotation for a header record whose atom target names an alt loc the molecule does not carry, and counts it in its skipped-record warning.
28. **Mirror failure injection is not added** (B92): adding a seam to `attach.cpp` only for a test is not worth its cost; the record-before-atom-data ordering is documented at `attach_atom_mirror`.
29. **Chain breaks across TER and the merged key are documented** (B89): pairing residues across TER fragments reports a real gap; the merged position key's first-variant rule is documented in `chain_breaks.h`.
30. **RAISE reports the lowest failing record** (B45): when the producer or a worker fails, the build pipeline first collects every finished chunk with lower record indices and raises the lowest record failure among them; only if none failed does it rethrow the producer or worker error.
31. **Descriptor ToArrow caches** (B23): each descriptor batch storage caches its packed validity bitmaps, packed bool bits and string offsets and characters, built on first export under a mutex and cleared by `Append`; `Schema` caches its JSON. Packing processes eight flags per step. The target is measured on repeated exports of an unchanged batch; first-export time is recorded beside it.
32. **Unfolded counts** (B26): `Generator` gains `SparseCount`/`SparseCountSpec` (Morgan, atom pair) and `SparseCount64`/`SparseCount64Spec` (topological torsion), each throwing `std::logic_error` by default. `CountBatch::FromReader` takes a `CountForm` (`FOLDED`, `UNFOLDED`); a new `CountBatch64` holds `CountFingerprint64` rows with Arrow export and count-metric similarity kernels.
33. **A descriptor that cannot finish fails its record** (B28): if the hang cannot be removed exactly, a work bound throws, so the molecule is one skipped record under `OnError::SKIP` (the backlog's wording), not a batch-wide stall.
34. **SDK withholds unreachable detail headers** (B55): the 12 `detail/` headers no public header, shipped `.i` file or vallis-bio includes are left out of the SDK (`descriptor/detail/{input_normalization,kallisto_data,rdkit_stereogenicity,stereo}.h`, `select/detail/{glob_match,spatial_index}.h`, `select/detail/predicates/*.h`); the rest stay, internal by namespace, as the README's SDK section says.
36. **SWIG type names and ownership are verified before a pointer is trusted** (B9): Python class metadata cannot decide this (OpenEye's own `__module__` values are inconsistent, `oegrid` for `OEScalarGrid` but `openeye.oechem` for `OEGraphMol`, and both `__module__` and `__name__` are assignable). Instead, after the `isinstance` check, every pointer extraction reads the SWIG type record of the object's `this` (`ty->name`) and accepts it only when it is in that checker's allowlist of OpenEye SWIG mangled names: the named class plus the OpenEye classes derived from it that the typemap accepts (for `OEMolBase`: `OEMolBase`, `OEMCMolBase`, `OEMol`, `OEGraphMol`, `OEQMol` and any other derived class the existing tests pass). A mismatch raises `TypeError`. `_vallis_is_swig_pointer` requires the type to be large enough for `ptr`, `ty` and `own`. The two pointer-swap wrappers refuse, with `TypeError` and without deleting or replacing anything, an object whose `own` flag is clear (a shared or disowned instance).
37. **Docs site lives in `docs/site/`** (B25): Sphinx with autodoc for Python (the docstrings exist; oefp's hand-written Python pages are not copied) and breathe/exhale for C++, built locally with one command. No hosting or CI workflow.

## Review Focus

- Two threads calling `ToArrow` on the same unchanged descriptor batch while its cache is empty: both streams carry identical buffers and neither crashes (Task 34, `ConcurrentExportsShareOneCache`).
- Exporting a descriptor batch, appending a row, exporting again: the second stream has the new row with correct validity, the first stream still reads the old rows (Task 34, `AppendAfterExportRebuildsTheCache`).
- `Select(mol)` with the selection omitted still selects every atom after the sentinel change, while `Select(mol, None)` raises `TypeError` (Task 17).
- Annotation JSON written before this plan (`tests/data` annotation fixtures, maps with stored `X` codes) still reads, compares `SameContent` with itself and writes back unchanged after the Python renames and code derivation (Task 25, Task 31).
- `fingerprint.CountBatch.from_reader(source, generator, unfolded=True)` with a generator that has no unfolded form (a topological-torsion generator, or a Python subclass) raises a `TypeError` that names the generator, rather than skipping every record (Task 35).

## Grounding

- Enumerator style: `include/vallis/chem/health/result.h:17` (`Severity { INFO, WARNING, ERROR }`), `include/vallis/chem/build.h:17-24` (`OnError { SKIP, RAISE }`).
- C++ test target shape: `tests/cpp/io/CMakeLists.txt` (explicit sources, `GTest::gtest_main`, `gtest_discover_tests`); shared test header include: `tests/cpp/health/CMakeLists.txt:28-32`.
- gtest test shape: `tests/cpp/fingerprint/test_sparse_batch.cpp:39-70`; exception-message check: `tests/cpp/io/test_table.cpp:500-506`.
- Warning capture in C++: `tests/cpp/fingerprint/test_from_reader.cpp:218-260` (`WarningCollector`, `ScopedWarningCapture`); in Python: `tests/python/fingerprint/test_from_reader.py:105-131` (`_WarningCapture`).
- Blocking one compute to test pipeline timing: `tests/cpp/fingerprint/test_from_reader.cpp:490-552` (`LaterChunksRunWhileAnEarlyChunkIsSlow`); hardware-concurrency hook: `src/detail/build_pipeline.h:34-42`.
- pytest shape: `tests/python/fingerprint/test_from_reader.py:283-296` (parametrized bad arguments); env-var opt-in: `VALLIS_CHEM_CHECK_INSTALLED` (`tests/python/test_check_wheel.py:247`); `slow` marker: `pyproject.toml:43-46`, used at `tests/python/test_sdk.py:129`.
- Runtime tests: `tests/python/test_runtime.py:35-95` (`_fake_package`, `test_load_cached_extension_sets_the_parent_attribute`).
- Attribute-name scans: `tests/python/select/test_imports.py:88`; vector iterator absence: `tests/python/fingerprint/test_vector_lifetime.py:20,66-69`.
- Shared private SWIG files and their include-before-import rule: `swig/build_in.i:16-18`, `swig/storage_buffer.i:12-13`; SDK copy list: `CMakeLists.txt:644-657`; wheel file list: `scripts/check_wheel.py:44-47`.
- Shared private Python module: `python/vallis/chem/_build.py` (imported by fingerprint and descriptor).
- Error mapping in Python (`std::invalid_argument` to `ValueError`): `swig/io.i:99-145`.
- Durable write with fsync: `src/annotation/json_write.cpp:398-455`; probe-file permissions: `src/io/table.cpp:166-184`.
- Operation budget precedent: `src/descriptor/mordred.cpp:4853-4863` (`kDefaultMordredDetourSearchOperations`) and its test hook `test::MakeMordredDetourDescriptorsForTesting` (`mordred.cpp:9632`, `tests/cpp/descriptor/test_mordred.cpp:2953-2965`).
- Copy-on-write storage: `src/detail/copy_on_write.h` (`detach`); Arrow export ownership: `src/detail/arrow_export.cpp:447-467` (`export_arrow_stream` owners).
- Batch type end to end: `include/vallis/chem/fingerprint/sparse_batch.h:34-198`, `src/fingerprint/sparse_batch.cpp:186-206`, `src/fingerprint/arrow.cpp:237-265`, `swig/fingerprint.i:451-476,532-559,705-740`, `src/similarity/compare.cpp:1139,1285,1389,1565,1701,1731` (count kernels).
- Decision-doc addendum: none (no existing decision doc carries an addendum); add a `## Addendum (2026-12-22)` heading at the end.
- Docs site: oefp `docs/conf.py`, `docs/Makefile`, `docs/requirements.txt` at `/Users/johnss51/Development/cpp/oefp/docs`.
- Workflow steps: `.github/workflows/build-wheels.yml:79,96,163-203,266,274,359,430,536,558`.
- cnotebook option plumbing: `cnotebook/core/moldata.py:9` (`MoleculeData.frames`), `cnotebook/core/viewer3d.py:50-60`, `tests/test_core_viewer3d.py:54`; 3dmol-js-gui: `src/viewer.js:343-357` (`loadModelData`), `src/main.js:1749-1761`, `tests/structure-loader.test.js:84`.

---

## Stage 1: Test and tooling hygiene

### Task 1: Runtime, script and test-registration fixes

**Risk tier:** standard — changes the behaviour of `run_tests.sh`, plus tests and a CMake test property

**Depends on:** none

**Resolves:** B6, B7, B68, B72 (and the mypy note of B30)

**Files:**
- Modify: `tests/python/test_runtime.py`, `scripts/migration/run_tests.sh:45-51`, `tests/migration/test_run_tests.py`, `tests/python/test_check_wheel.py:59-77`, `tests/cpp/{fingerprint,health,io,similarity,annotation,descriptor,select}/CMakeLists.txt` (each `gtest_discover_tests` call), `README.md` (section "### 2. Run the tests")

**Mirror:** `tests/python/test_runtime.py:62-78`; `tests/migration/test_run_tests.py:95-112`

- [ ] **Step 1: Write the failing tests**
  - `test_runtime.py::test_load_cached_extension_reuses_a_module_already_imported`: pre-seed `sys.modules["<fake_pkg>.fake_ext"] = sentinel` (a `types.ModuleType`), call `_load_cached_extension` with the `_fake_package` helper; assert the returned object `is sentinel`, `sys.modules[...] is sentinel`, `parent.fake_ext is sentinel`, and the cache directory holds no files.
  - `test_run_tests.py::test_drive_relative_python_is_not_anchored_to_the_callers_directory`: `PYTHON=C:foo/bar`; assert the script runs the fake found under the repo's literal `C:foo` directory path as given, not `$PWD/C:foo/bar` (same harness as the drive-absolute test).
  - `test_check_wheel.py`: add `_select.py` and `_sdk/swig/select.i` to the parametrize list at `:59-69`; rename `test_manifest_requires_select_extension` to `test_manifest_requires_the_select_extension_binary` and keep its `missing: vallis/chem/_select_ext.*` assertion (it covers the glob form the parametrized test cannot).
- [ ] **Step 2: Run the new tests**

Run: `.venv/bin/python -m pytest tests/python/test_runtime.py tests/migration/test_run_tests.py tests/python/test_check_wheel.py -q`
Expected: the drive-relative test FAILS; the runtime test may pass (it pins existing behaviour) — record which.
- [ ] **Step 3: Fix `run_tests.sh`**: in the `case` at `:49`, treat any `[A-Za-z]:*` value as already rooted (left unchanged), before the `*/*` branch.
- [ ] **Step 4: Set `DISCOVERY_TIMEOUT 60`** on all seven `gtest_discover_tests` calls; add one sentence to the README's test section that bare `mypy` needs `--python-executable .venv/bin/python` to see numpy, click, rich and pytest.
- [ ] **Step 5: Run the tests and a C++ configure**

Run: `.venv/bin/python -m pytest tests/python/test_runtime.py tests/migration/test_run_tests.py tests/python/test_check_wheel.py -q && cmake --build --preset local && ctest --test-dir build/debug -N | tail -1`
Expected: all pass; ctest lists the same test count as before the change.
- [ ] **Step 6: Commit** — `test: cover the cached-extension early return and drive-relative PYTHON`

### Task 2: Migration inventory and API-map test fixes

**Risk tier:** high — changes scripts whose output the migration tests trust

**Depends on:** none

**Resolves:** B29, B30 (except the mypy note, Task 1)

**Files:**
- Modify: `scripts/migration/api_inventory.py:72-84,426-441`, `tests/migration/test_oefp_inventory.py:41-54,144-210`, `tests/python/test_api_map.py:75-198`

**Mirror:** `tests/migration/test_oefp_inventory.py:206` (`test_cpp_resolves_includes_from_extra_directories`)

- [ ] **Step 1: Write the failing tests**
  - `test_oefp_inventory.py::test_normalize_keeps_kallisto_distinct`: `normalize("OEFP::kallisto::X") != normalize("OEFP::X")`, and `normalize("OEFP::kallisto::X") == "kallisto::X"`; `detail::` is still stripped.
  - `test_oefp_inventory.py::test_include_guard_accepts_if_not_defined`: a sample header guarded by `#if !defined(SAMPLE_GUARD)` / `#define SAMPLE_GUARD` does not list `SAMPLE_GUARD` as a public macro.
  - `test_oefp_inventory.py::test_clang_command_uses_cpp20`: `"-std=c++20" in clang_command(...)` and `"-std=c++17" not in` it.
  - `test_api_map.py::test_operator_key_keeps_argument_namespaces`: `_operator_key` of `operator==(a::Batch, a::Batch)` differs from that of `operator==(b::Batch, b::Batch)`.
  - `test_api_map.py::test_required_inventory_turns_a_skip_into_a_failure`: with `VALLIS_CHEM_REQUIRE_API_INVENTORY=1` and the OpenEye include directory made unavailable (monkeypatch the lookup), `inventory()` raises `pytest.fail.Exception` (not `Skipped`); on Windows it still skips.
- [ ] **Step 2: Run, expect the five new tests to FAIL**

Run: `.venv/bin/python -m pytest tests/migration/test_oefp_inventory.py tests/python/test_api_map.py -q`
- [ ] **Step 3: Implement**: `normalize` rewrites `OEFP::kallisto::` to `kallisto::` instead of dropping it (update the map rows the test compares only if a row changes); `include_guard` matches `#if !defined(X)` as well as `#ifndef X`; `-std=c++20`; `_operator_key` keeps each argument type's qualifiers; `inventory()` calls `pytest.fail` instead of `pytest.skip` for missing headers or `clang++` when `VALLIS_CHEM_REQUIRE_API_INVENTORY=1`, keeping the Windows skip; mark the clang-inventory tests `@pytest.mark.slow`; delete the two `.exists()` checks at `test_arrow_headers_are_gone`.
- [ ] **Step 4: Run, expect PASS** (same command, plus `VALLIS_CHEM_REQUIRE_API_INVENTORY=1 .venv/bin/python -m pytest tests/python/test_api_map.py -q` on this machine, which has the headers and `clang++`)
- [ ] **Step 5: Commit** — `test: tighten the oefp inventory and API-map checks`

### Task 3: Python test fixes in fingerprint, descriptor, similarity and health

**Risk tier:** high — edits a disposition row that `check_manifest.py` trusts, plus test-only changes

**Depends on:** none

**Resolves:** B10, B11, B43, B49, B56

**Files:**
- Modify: `tests/python/fingerprint/test_from_reader.py:426-444`, `tests/python/descriptor/test_calculate_from_reader.py:239-244`, `tests/python/fingerprint/test_fingerprint_arrow.py:134-157`, `tests/python/health/test_cli.py`, `tests/python/similarity/test_metric_sklearn_conformance.py:23-62`, `docs/migration/disposition-fingerprint.tsv:2636`

**Mirror:** `tests/python/descriptor/test_calculate_from_reader.py:197-201`; `tests/python/health/conftest.py:65-74`

- [ ] **Step 1: Change the tests**
  - `test_from_reader.py:444` (`test_keyboard_interrupt_stops_a_long_build`): replace `<= LARGE_COUNT` with `assert reader.records_reported < LARGE_COUNT`, and add `assert next(reader) is not None` (the reader was handed back mid-file and still reads). With `chunk_size=LARGE_COUNT` the build must read all 40,000 records before computing, which takes well over the 0.2 s alarm; say so in the comment.
  - `test_calculate_from_reader.py::test_build_error_is_shared_with_fingerprint`: trigger a real `RAISE` failure in a descriptor build and in a fingerprint build; assert `type(err_d) is type(err_f) is vallis.chem.BuildError`.
  - `test_fingerprint_arrow.py`: split `test_polars_consumes_the_batch_stream_directly` into `test_polars_consumes_the_dense_batch_stream` and `test_polars_consumes_the_sparse_and_count_batch_streams` (parametrized over the two), with no early return.
  - `test_cli.py::test_non_finite_metrics_reach_the_table_as_na`: build a `health.Result` with `health.Metric` values `nan`, `inf`, `-inf`; pass it through `writers.make_record` (which calls `health.to_json` then `json.loads`) into `TableWriter`; assert the three cells read `NA`, and that the JSON text holds `null` for each.
    Correction (2026-12-22), Task 3: the cells read `n/a`, not `NA`. `n/a` is the health table writer's documented marker for a missing metric (`python/vallis/chem/health/cli/writers.py:146-149`, pinned by `tests/python/health/test_cli.py:1105`); `NA` was a planning error.
  - `test_metric_sklearn_conformance.py`: parametrize the dense-binary test by metric (one test id per metric); skip a case with `pytest.skip(f"scikit-learn {sklearn.__version__} lacks {metric}")` only when scikit-learn rejects the name; compare `matching` against scikit-learn's `hamming` on the boolean matrix.
- [ ] **Step 2: Run**

Run: `.venv/bin/python -m pytest tests/python/fingerprint/test_from_reader.py tests/python/descriptor/test_calculate_from_reader.py tests/python/fingerprint/test_fingerprint_arrow.py tests/python/health/test_cli.py tests/python/similarity/test_metric_sklearn_conformance.py -q`
Expected: PASS, with `matching` passing against `hamming` (scikit-learn installed in the worktree `.venv` per Global Constraints).
- [ ] **Step 3: Update the disposition row** at `docs/migration/disposition-fingerprint.tsv:2636`: its `new_test_ids` column lists every parametrized id of the new test (in the multi-id form other rows of that file use), and its `reason` reads `parametrized by metric; matching compared against hamming because scikit-learn 1.10 dropped matching`.
Run: `.venv/bin/python -m pytest tests/migration/test_check_manifest.py -q`
Expected: PASS (it runs `check_manifest.py` over the fingerprint disposition through stage 7).
- [ ] **Step 4: Commit** — `test: parametrize the sklearn conformance metrics and pin non-finite health metrics`

### Task 4: C++ test fixes: shared Arrow helpers, moved-from batches, pipeline timing

**Risk tier:** low — test-only

**Depends on:** none

**Resolves:** B21, B42, B47

**Files:**
- Create: `tests/cpp/arrow_test_support.h` (moved from `tests/cpp/descriptor/arrow_test_support.h`, namespace `vallis::chem::test::arrow`)
- Delete: `tests/cpp/descriptor/arrow_test_support.h`
- Modify: `tests/cpp/fingerprint/test_arrow.cpp` (drop its local `SchemaHolder`, `ArrayHolder`, `decode_metadata`, `encode_metadata`, `MutatingStream`, `metadata_of`), `tests/cpp/descriptor/{test_arrow,test_descriptor_arrow,test_kallisto_batch_arrow}.cpp`, `tests/cpp/{fingerprint,descriptor}/CMakeLists.txt` (add `${CMAKE_CURRENT_SOURCE_DIR}/..` to include dirs), `tests/cpp/descriptor/test_arrow.cpp:824-834`, `tests/python/descriptor/test_descriptor_views.py:158-164,282-292`, `tests/cpp/fingerprint/test_from_reader.cpp:448-474`

**Interfaces:**
- Produces: `tests/cpp/arrow_test_support.h` with the six shared helpers above plus the descriptor-only ones (`with_metadata`, `without_metadata`, `without_batches`, `field_index`, `expect_invalid`), all `inline` in `vallis::chem::test::arrow`. Task 36 uses it.

**Mirror:** `tests/cpp/health/CMakeLists.txt:28-32`; `tests/cpp/fingerprint/test_arrow.cpp:1037-1043`; `tests/cpp/fingerprint/test_from_reader.cpp:490-552`

- [ ] **Step 1: Move the helpers** and point all four test files at the shared header. Build and run `ctest --test-dir build/debug -R 'Arrow' --output-on-failure`; expect the same pass count as before.
- [ ] **Step 2: Add the assertions and tests**
  - `DescriptorBatchStorage.MovedFromBatchesStayUsable`: after each move, `EXPECT_EQ(source.Size(), 0u)` for `Batch`, `AtomBatch` and `BondBatch` (with the `NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)` comment the fingerprint test uses).
  - Python `test_flat_delete_of_a_row_leaves_its_views_readable`, `..._of_an_atom_batch_...`, `..._of_a_bond_batch_...`: call `_descriptor_ext.delete_Row` / `delete_AtomBatch` / `delete_BondBatch` on the owner, then read a view taken before; assert its values equal the copy taken before deletion.
  - `test_kallisto_segment_views_are_snapshots`: use the `kallisto_molecules` fixture so the segment has atoms; assert the snapshot is non-empty and unchanged after an `append`.
  - `FromReader.TimedCheckpointRunsWhileTheCollectorWaits`: block the first chunk's compute (as in `LaterChunksRunWhileAnEarlyChunkIsSlow`) for 350 ms with a checkpoint that counts calls; assert the count is at least 3 before the first chunk is released.
  - `FromReader.ProducerExceptionIsRethrownUnderSkip`: also assert `what()` equals `"producer failed"`.
- [ ] **Step 3: Run**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R 'DescriptorBatchStorage|FromReader|Arrow' --output-on-failure && .venv/bin/python -m pytest tests/python/descriptor/test_descriptor_views.py -q`
Expected: PASS.
- [ ] **Step 4: Commit** — `test: share the Arrow test helpers and cover moved-from batches and timed checkpoints`

### Task 5: io Python test hygiene

**Risk tier:** low — test-only

**Depends on:** none

**Resolves:** B34, B35, B50, the untested-guard half of B54

Correction (2026-12-22), Task 5: the untested-guard half of B54 stays open. The guard at `swig/io.i:1076` runs only in `ArrowStream.__arrow_c_stream__`'s requested-schema check, and `ArrowStream` is built only by `read_table`, so no Python-built stream reaches it (`io.write_table` uses the separate guard at `src/io/table.cpp:265`, already covered by `test_write_table_rejects_a_stream_without_callbacks`). `test_from_arrow_rejects_a_stream_without_get_schema` is not written.

**Files:**
- Modify: `tests/python/io/test_table.py:355-408`, `tests/python/io/test_package_imports.py`, `tests/python/io/conftest.py`, io tests that exercise error paths on purpose (`tests/python/io/test_oeio.py` and others that print the OEChem warnings B35 lists)

**Interfaces:**
- Produces: fixture `oe_warnings` in `tests/python/io/conftest.py`, yielding a list of captured OEThrow warning strings; on static builds (`vallis.chem._io._STATIC_LINK`) it falls back to `capfd` and returns the stderr lines.

**Mirror:** `tests/python/fingerprint/test_from_reader.py:105-131`; `tests/python/select/test_imports.py:88`; `tests/python/io/test_table.py:426-453`

- [ ] **Step 1: Write the tests**
  - `test_write_table_releases_the_gil`: replace the feeder's `time.sleep(0.1)` with a `threading.Event` set by the producer when `write_table` first calls it; assert the main thread's counter advanced while the event was pending.
  - `test_unconsumed_capsule_is_released`: use a producer whose release callback increments a counter (the `_CallbacklessProducer` pattern); after `del capsule` and `gc.collect()`, assert the counter is exactly 1.
  - `test_package_imports.py::test_private_handles_expose_only_snake_case`: for `vallis.chem._io._ReaderHandle` and `_WriterHandle`, assert no public attribute name contains an upper-case letter, and that `next_oeb` and `append_oeb` exist.
  - `test_table.py::test_from_arrow_rejects_a_stream_without_get_schema`: build an `ArrowArrayStream` with ctypes (all callbacks null except `release`), wrap it with `ctypes.pythonapi.PyCapsule_New(ptr, b"arrow_array_stream", None)` in a producer's `__arrow_c_stream__`; assert `io.write_table` raises the error the guard at `swig/io.i:1076-1079` produces, and the release callback ran once.
  - Convert the error-path tests that print OEChem warnings to take `oe_warnings` and assert the expected message (for example `"Unable to open"`), so a run with `pytest -s` prints none of them.
- [ ] **Step 2: Run**

Run: `.venv/bin/python -m pytest tests/python/io -q -s 2>&1 | grep -c "Unable to"`
Expected: tests pass; the grep count is 0.
- [ ] **Step 3: Commit** — `test: capture io's expected OEChem warnings and make the table tests deterministic`

## Stage 2: io fixes

### Task 6: mmCIF destructor and leftover project names

**Risk tier:** standard — changes destructor behaviour and user-visible strings

**Depends on:** none

**Resolves:** B20, B58

**Files:**
- Modify: `src/io/mmcif_handler.cpp:70-74,250`, `src/io/cube_writer.cpp:153`, `python/vallis/chem/descriptor/__init__.py:483`, `tests/cpp/io/test_mmcif_handler.cpp`, `tests/cpp/io/test_cube_handler.cpp`

**Mirror:** `tests/cpp/io/test_mmcif_handler.cpp:268-294`; `tests/cpp/fingerprint/test_from_reader.cpp:218-260`

- [ ] **Step 1: Write the failing tests**
  - `MmcifHandlerTest.DroppingAReaderEarlyWithAThrowingHandlerDoesNotTerminate`: install an `OEErrorHandlerImplBase` subclass whose warning handler throws; open the alt-loc-only fixture, read one record, destroy the source; assert the test process continues (no `std::terminate`) and the handler was called once.
  - `MmcifHandlerTest.FormatDescriptionNamesVallisChem`: `Lookup(".cif")->Info().description == "Macromolecular CIF (vallis-chem native)"`.
  - `CubeWriter.CommentLineNamesVallisChem`: the second line of a written cube file is `"CUBE file written by vallis-chem"`.
    Correction (2026-12-22), Task 6: the first line, not the second. `src/io/cube_writer.cpp:153` has always written this comment as line 1 (line 2 is "OEScalarGrid volumetric data"); B58 asks only that the project name in it change, not its position.
- [ ] **Step 2: Run, expect FAIL** — `ctest --test-dir build/debug -R 'MmcifHandlerTest|CubeWriter' --output-on-failure`
- [ ] **Step 3: Implement**: wrap the destructor's `WarnSkipped()` in `try { ... } catch (...) {}` with a one-line comment giving decision 1's reason; drop the NOLINT and the "left open" comment; change the two strings; change the docstring to "with vallis-chem's type checks".
- [ ] **Step 4: Run, expect PASS** (same command)
- [ ] **Step 5: Commit** — `fix: drop the mmCIF skip warning instead of terminating when a handler throws`

### Task 7: `write_table` keeps a one-shot producer and wraps its stream

**Risk tier:** standard — io API behaviour

**Depends on:** Task 5

**Resolves:** B51, the `get_last_error` half of B54

Correction (2026-12-22), Task 7: reword B54 to keep only its untested-guard half (Task 5 left it open) instead of deleting the entry.

**Files:**
- Modify: `swig/io.i:554,888-894,1738-1750`, `src/io/table.cpp:56-84,249-274`, `src/io/table_internal.h:32`, `tests/python/io/test_table.py`, `tests/cpp/io/test_table.cpp:514-524`

**Interfaces:**
- Produces: SWIG helper `_check_table_path(path: str) -> None` in `vallis.chem._io`, raising the same `FormatError` as `write_table` for an unknown extension; it calls `detail::table_format`, so C++ stays the only extension list (`swig/io.i:888-891`).

**Mirror:** `swig/io.i:554,892-894` (`_reject_table_path`); `tests/python/io/test_table.py:139-143`

- [ ] **Step 1: Write the failing tests**
  - Python `test_wrong_extension_leaves_the_producer_unconsumed`: a producer counting `__arrow_c_stream__` calls; `io.write_table("x.csv", producer)` raises `FormatError` and the count is 0; a second call with `"x.parquet"` succeeds.
  - C++ `Table.WriteLeavesTheCallersStreamUnmodified`: a raw stream with `get_last_error == nullptr` that fails; after `write_table` throws `FileError`, the caller's struct still has `get_last_error == nullptr`.
    Correction (2026-12-22), Task 7: `ArrowStream(ArrowArrayStream&&)` already takes ownership and nulls the caller's `release` (`src/io/arrow_stream.cpp:13`), so the caller's own struct is moved-from and never observable afterwards. The test checks the struct the producer's `release` callback receives, which is the struct the old code wrote `get_last_error` into: it must still have `get_last_error == nullptr` when released.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: Python `write_table` calls `_check_table_path(target)` before `__arrow_c_stream__()`; `io::write_table` moves the caller's stream into a private wrapper stream that forwards every callback and supplies `get_last_error` when the original has none, instead of writing into the caller's struct.
- [ ] **Step 4: Run, expect PASS** — `ctest --test-dir build/debug -R Table --output-on-failure && .venv/bin/python -m pytest tests/python/io/test_table.py -q`
- [ ] **Step 5: Commit** — `fix: check the table extension before consuming the producer`

### Task 8: Durable table writes and the malformed-producer contract

**Risk tier:** high — durable-record writer

**Depends on:** Task 7

**Resolves:** B52, B53

**Files:**
- Modify: `src/io/table.cpp:98-155,239-303`, `src/io/table_arrow.cpp:157,203`, `include/vallis/chem/io/table.h:39-53`, `include/vallis/chem/io/arrow_stream.h:1-40`, the `FromArrow` doc comments in `include/vallis/chem/fingerprint/{batch,count_batch,sparse_batch}.h` and `include/vallis/chem/descriptor/{batch,atom_batch}.h`, `README.md` ("## Tables"), `tests/cpp/io/test_table.cpp`

**Mirror:** `src/annotation/json_write.cpp:398-455` (fsync); `tests/cpp/io/test_table.cpp:479-487,616-638`

- [ ] **Step 1: Write the failing tests**
  - `Table.TemporaryNameAddsAtMostThirteenCharacters`: during a write (observe through the existing owner-only test hook), the temporary file's name is the target name plus at most 13 characters.
  - `Table.WriteNearTheNameLimitSucceeds`: a target whose file name is 240 bytes writes and reads back.
  - `Table.TemporaryFileIsTheDescriptorArrowWrites` (POSIX only): the inode of the temporary file seen at the start of the write equals the inode of the final file.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: temporary name `<target>.<8 hex>.tmp`, retrying on `EEXIST`; on POSIX keep the descriptor from `create_owner_only` and pass it to `arrow::io::FileOutputStream::Open(int fd)` instead of reopening by name; `write_batches` (`src/io/table_arrow.cpp:68-88`) gains a `sync` step between `close()` (the Parquet or IPC writer) and `output.Close()` that calls `fsync` on the stream's `file_descriptor()` while Arrow still holds it open; `fsync` the directory after the rename (POSIX; Windows keeps `MoveFileEx` with `MOVEFILE_WRITE_THROUGH`). Correction (2026-12-22), Task 8: the code before this task replaced the target with `std::filesystem::rename` on every platform, so Windows does not keep an existing `MoveFileEx`; this task adds `MoveFileExW(MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)` and flushes data with `_commit`, Windows having no `fsync`. Document in `table.h`: the probe file, the space for a second copy, untested Windows replacement of a file another process holds open. Document in the `FromArrow` comments, `arrow_stream.h` and the README that a producer whose buffers or metadata lengths are shorter than they claim is undefined behaviour, as in Arrow's C Data Interface.
- [ ] **Step 4: Run, expect PASS** — `ctest --test-dir build/debug -R Table --output-on-failure && .venv/bin/python -m pytest tests/python/io/test_table.py -q`
- [ ] **Step 5: Commit** — `fix: write tables through one descriptor and fsync before and after the rename`

### Task 9: SWIG vector iterators and include order

**Risk tier:** standard — removes Python methods from four extensions

**Depends on:** none

**Resolves:** B37, B44

**Files:**
- Modify: `swig/io.i:10-16,156`, `swig/health.i:29`, `swig/annotation.i`, `swig/select.i`; Create: `tests/python/test_vector_iterators.py`

**Mirror:** `swig/fingerprint.i:63-72`; `tests/python/fingerprint/test_vector_lifetime.py:20,66-69`

- [ ] **Step 1: Write the failing test** `test_vector_iterators.py::test_no_extension_vector_exports_iterator_methods`, parametrized over every `%template` vector class in `vallis.chem._io`, `_health`, `_annotation` and `_select` (every class in those modules whose name ends in `Vector`): assert none has `iterator`, and `list(v)` of a two-element vector has length 2 (iteration falls back to `__getitem__`).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: `#define SWIG_NO_EXPORT_ITERATOR_METHODS` (with fingerprint.i's comment) before `std_vector.i` in the four files; move `<stdexcept>` up beside the other standard headers in `io.i`.
- [ ] **Step 4: Rebuild and run** `.venv/bin/python -m pytest tests/python/test_vector_iterators.py tests/python/io tests/python/health tests/python/annotation tests/python/select -q`; expect PASS.
- [ ] **Step 5: Commit** — `fix: stop exporting SWIG vector iterators from io, health, annotation and select`

## Stage 3: Fingerprint, descriptor and similarity

### Task 10: One shared SWIG file for exceptions, GIL release and return copies

**Risk tier:** standard — shared SWIG support code reaching three extensions and the SDK

**Depends on:** none

**Resolves:** B40

**Files:**
- Create: `swig/common_in.i`
- Modify: `swig/fingerprint.i:169-200,241-245`, `swig/descriptor.i:79-114,316-320`, `swig/similarity.i:49-80`, `CMakeLists.txt:644-657`, `scripts/check_wheel.py:44-47`, `tests/python/test_check_wheel.py:34-37`, `tests/python/test_sdk.py:103-106`

**Interfaces:**
- Produces: `swig/common_in.i` defining the generic `%exception` block, `%define VALLIS_RELEASE_GIL(function)` and `%define VALLIS_RETURN_COPY(...)` with the bodies of today's identical copies. Each of the three `.i` files `%include`s it before its `%import` lines and calls `VALLIS_RELEASE_GIL` where it called its module-named macro. Task 12 and Task 36 use these names.

**Mirror:** `swig/build_in.i:16-18,356-380` (header comment with the include-order rule; a macro in a shared file)

- [ ] **Step 1: Write the failing test**: `test_sdk.py::test_sdk_swig_has_the_storage_buffer_and_no_export_tokens` also asserts `_sdk/swig/common_in.i` exists; `test_check_wheel.py`'s expected list gains `vallis/chem/_sdk/swig/common_in.i`. Run `.venv/bin/python -m pytest tests/python/test_sdk.py tests/python/test_check_wheel.py -q`; expect FAIL.
- [ ] **Step 2: Create `common_in.i`** and replace the three copies of each block; add the file to the SDK copy list and `_NON_BINARY`.
- [ ] **Step 3: Rebuild and run** `cmake --build --preset local && .venv/bin/python -m pytest tests/python/test_sdk.py tests/python/test_check_wheel.py tests/python/fingerprint tests/python/descriptor tests/python/similarity -q`; expect PASS. Also `grep -c "RELEASE_GIL" swig/*.i` shows one `%define` in total.
- [ ] **Step 4: Commit** — `refactor: share the SWIG exception, GIL-release and return-copy macros`

Correction (2026-12-22), Task 10: the generic `%exception` block is a macro, `%define VALLIS_DEFAULT_EXCEPTION`, in `common_in.i`, not a bare block. Each module calls it after its `%import` lines, where the old block sat. `%import "io.i"` brings io's own global `%exception` with it, and a bare block included before the imports would be replaced by that one. `common_in.i` itself is still `%include`d before the `%import` lines, so its support code is emitted into each module.

### Task 11: Shared private module for fingerprint option builders

**Risk tier:** standard — moves private Python used by two packages

**Depends on:** none

**Resolves:** B36

**Files:**
- Create: `python/vallis/chem/_fingerprint_options.py`
- Modify: `python/vallis/chem/fingerprint/__init__.py:421-622,655-713,812-1201`, `python/vallis/chem/descriptor/__init__.py:101-105,181,1334-1374`; Create: `tests/python/fingerprint/test_options.py`

**Interfaces:**
- Produces in `vallis.chem._fingerprint_options`: `morgan_options(**values) -> MorganOptions`, `atom_pair_options(**values) -> AtomPairOptions`, `topological_torsion_options(**values) -> TopologicalTorsionOptions`, `normalized_morgan_values(...)`, `UINT32_MAX`, and the checkers `uint32_option`, `uint32_sequence`, `normalized_count_bounds`, `check_count_simulation` — the bodies moved unchanged from `fingerprint/__init__.py:421-622`. The module has no leading-underscore names inside it; it is private by its own name.
- The Morgan keyword functions build one `MorganOptions` through `morgan_options(...)` from their own parameters and pass that object on, instead of forwarding nine values each.

**Mirror:** `python/vallis/chem/_build.py` (a shared private module both packages import)

- [ ] **Step 1: Write the tests** in `test_options.py`: `test_option_builders_are_not_imported_from_the_fingerprint_package` — `"_morgan_options" not in vars(vallis.chem.fingerprint)` and `vallis.chem.descriptor`'s module source does not contain `from vallis.chem.fingerprint import _`; `test_morgan_keyword_functions_match_the_generator` — for `radius=3, num_bits=1024, use_chirality=True`, `fingerprint.morgan(mol, ...)` equals `fingerprint.MorganGenerator(...).fingerprint(mol)`. Run; expect the first to FAIL.
- [ ] **Step 2: Move the builders**, update both packages' imports and the cached-generator path at `fingerprint/__init__.py:812-825`, drop descriptor's own `_UINT32_MAX`.
- [ ] **Step 3: Run** `.venv/bin/python -m pytest tests/python/fingerprint tests/python/descriptor -q`; expect PASS.
- [ ] **Step 4: Commit** — `refactor: move the fingerprint option builders into a shared private module`

### Task 12: Python presentation helpers, descriptor name cache, similarity call helper

**Risk tier:** standard — refactor across three Python packages with one behaviour change (caching)

**Depends on:** Task 10, Task 11

**Resolves:** B38, B39, the Python half of B41

**Files:**
- Create: `python/vallis/chem/_presentation.py`
- Modify: `python/vallis/chem/fingerprint/__init__.py:128-139,216-288,341-382`, `python/vallis/chem/descriptor/__init__.py:210-221,614-615,1067-1129,1245-1278,1388-1402,1528,1572,1587-1667`, `python/vallis/chem/similarity/__init__.py:210-211,299-329,418-443,508-527`, `python/vallis/chem/_build.py`, `tests/python/descriptor/test_descriptor_batch_sugar.py`

**Interfaces:**
- Produces in `vallis.chem._presentation`: `storage_view(...)` (body of the two `_storage_view` copies), `arrow_c_stream(self, requested_schema=None)` and `arrow_builder(cls, ...)` (bodies of the two `from_arrow` pairs), `install_equality(classes)` (the eq/ne install loops, with descriptor's `bool()` wrapper kept), `row_is_schema_backed(row) -> bool`.
- Produces in `vallis.chem._build`: `BUILD_DOC` text shared by `fingerprint.Batch.from_reader` and `descriptor.Calculator.calculate_batch` (Task 16 extends it).
- Produces in `vallis.chem.similarity`: private `_run_kernel(kind, query, library, out_shape, call)` holding the snapshot / `np.empty` / address-call sequence used by `compare`, `cdist` and `pdist` for both batch families.
- Name cache: descriptor batches cache their column-name tuple on the proxy as `_names_cache = (schema_id, names)`; `_batch_getitem`, `_batch_rows`, `_batch_to_dict`, the kallisto accessors, `_segment_columns` and `column_names` read it, recomputing only when the batch's `schema_id` differs (the schema changes only from unset to set, `src/descriptor/batch.cpp:207-214`).

- [ ] **Step 1: Write the failing test** `test_descriptor_batch_sugar.py::test_integer_indexing_reuses_the_column_names`: monkeypatch the batch class's `_schema_ptr` to count calls; index a 50-row Mordred batch `for i in range(50): batch[i]`; assert the count is 1. Add `test_names_cache_follows_a_schema_set_by_the_first_append`: `Batch.from_descriptor_sets([])`, read `column_names` (empty), append a row, assert `column_names` now equals the row's schema names. Run; expect the first to FAIL.
- [ ] **Step 2: Move the duplicated blocks** into `_presentation.py`, `_build.py` and `_run_kernel`; delete the copies; implement the cache.
- [ ] **Step 3: Run** `.venv/bin/python -m pytest tests/python/fingerprint tests/python/descriptor tests/python/similarity tests/python/test_cross_extension.py -q`; expect PASS. Record `wc -l` of the four Python files before and after in the commit message body.
- [ ] **Step 4: Commit** — `refactor: share the batch presentation helpers and cache descriptor column names`

Correction (2026-12-22), Task 12: four interface details differ from the text above.
- `arrow_builder` takes `(build, doc)`, so each batch family keeps its own `from_arrow` docstring.
- `_build` also shares `BUILD_PARAMS` and `BUILD_RAISES`, which were duplicated the same way as `BUILD_DOC`.
- `descriptor.Batch` gains the public `column_names` property that Step 1's second test reads. The row classes and kallisto batches already had it, but `Batch` did not. It returns `()` for a batch without a schema, and the CHANGELOG lists it under Added.
- Reading a batch's `schema_id` needs `_schema_ptr()`, which copies the whole schema, and that copy is the cost the cache removes. The cache therefore relies on the invariant cited above, that a schema only goes from unset to set. An entry with a non-None `schema_id` is reused without a check. An entry taken while the batch had no schema (`schema_id` None) is checked again through the cheap `_is_schema_backed()`, and is recomputed once the schema is set.

### Task 13: One C++ helper appends built rows

**Risk tier:** standard — refactor in five build paths

**Depends on:** none

**Resolves:** the C++ half of B41

**Files:**
- Modify: `src/detail/build_pipeline.h:148-225`, `src/fingerprint/batch.cpp:181-201`, `src/fingerprint/count_batch.cpp:212-231`, `src/fingerprint/sparse_batch.cpp:186-206`, `src/descriptor/calculator.cpp:23-33,146,165`, `src/descriptor/kallisto.cpp:28-40,835,1038,1062,1073`

**Interfaces:**
- Produces: `template <class Row, class BatchT> AppendFunction<Row> chem::detail::append_rows(BatchT& batch)` in `build_pipeline.h`, returning the lambda that appends each row with `identity.Title(row)` and `identity.record_indices[row]` — kallisto's `append_segments` moved and renamed.

- [ ] **Step 1: Move and replace**: put `append_rows` in `build_pipeline.h`; replace the four other copies with calls to it.
- [ ] **Step 2: Run** `cmake --build --preset local && ctest --test-dir build/debug -R 'FromReader|Calculator|Kallisto|Batch' --output-on-failure`; expect the same pass count as before.
- [ ] **Step 3: Commit** — `refactor: share the row-append step of the batch builders`

### Task 14: Build options for vector overloads; RAISE reports the lowest record

**Risk tier:** high — concurrency in the build pipeline

**Depends on:** Task 4, Task 13

**Resolves:** B45

**Files:**
- Modify: `include/vallis/chem/descriptor/calculator.h:92`, `include/vallis/chem/descriptor/kallisto.h:223,297,319`, `src/descriptor/calculator.cpp:135-149`, `src/descriptor/kallisto.cpp:823-837,1026-1051`, `src/detail/build_pipeline.cpp:257-330,375-389`, `tests/cpp/fingerprint/test_from_reader.cpp`, `tests/cpp/descriptor/test_calculate_from_reader.cpp`

**Interfaces:**
- Produces: each vector overload gains a trailing `const BuildOptions& options = molecule_list_options(mols.size())` parameter — exact signatures: `Batch Calculator::CalculateBatch(const std::vector<const OEChem::OEMolBase*>& mols, const BuildOptions& options = ...) const`, the same for `KallistoAtomSource::CalculateBatch`, `KallistoBondSource::CalculateBatch` and `kallisto_bond_batch`. If a default argument cannot name `mols`, add an overload instead with the old signature forwarding to the new one.
- Behaviour (decision 30): when `reader_error_` or `worker_error_` is set, `NextInOrder` keeps returning finished chunks whose first record index is below the failing producer position, so `Collect` raises the lowest record `BuildError` among them; only when none failed does it rethrow the stored error.

**Mirror:** `tests/cpp/fingerprint/test_from_reader.cpp:194-216,490-552`

- [ ] **Step 1: Write the failing tests**
  - `FromReader.RaiseReportsTheLowestFailingRecordBeforeAProducerError`: a generator that throws for record 3, a `ThrowingProducer` that throws `"producer failed"` after record 50, `OnError::RAISE`, 4 threads, chunk size 2; run 50 times; every run throws `BuildError` whose record index is 3.
  - `Calculator.VectorOverloadHonoursRaise`: `CalculateBatch(mols, options)` with `on_error = RAISE` over a list containing one molecule the calculator rejects throws `BuildError` naming its index; with default options the same call skips it (row count is `mols.size() - 1`).
- [ ] **Step 2: Run, expect FAIL** — `ctest --test-dir build/debug -R 'RaiseReportsTheLowest|VectorOverloadHonoursRaise' --output-on-failure`
- [ ] **Step 3: Implement** the overload parameter and the ordering rule; update the doc comments of the overloads and of `OnError::RAISE` (`include/vallis/chem/build.h`) to say the lowest failing record is reported.
- [ ] **Step 4: Run** the two tests, then `ctest --test-dir build/debug -R 'FromReader|Calculator|Kallisto' --output-on-failure --repeat until-fail:20`; expect PASS.
- [ ] **Step 5: Commit** — `fix: report the lowest failing record under RAISE and accept build options for molecule lists`

Correction (2026-12-22), Task 14: in `FromReader.RaiseReportsTheLowestFailingRecordBeforeAProducerError` the producer throws after record 20, not 50. With 4 threads and chunk size 2 the reader runs at most 24 records ahead of the appends, so the old code always reported record 3 before the producer reached record 50, and the test as first written could never fail. Every other value stays: 4 threads, chunk size 2, the generator failing at record 3, `OnError::RAISE`, 50 runs. A default argument cannot name `mols`, so each class takes the brief's fallback: a new two-argument overload, with the old one-argument signature forwarding to it. `FromReader.RaiseReportsTheLowestFailingRecordBeforeAWorkerError` is added to cover the worker-error half of the rule. Following the Mirror, both pipeline tests drive `run_chunks` through `TypedChunkProcessor` with a compute function that throws for record 3, not through a fingerprint generator. They exercise the same ordering code in `build_pipeline.cpp`.

### Task 15: Morgan count simulation fails up front

**Risk tier:** standard — changes when a configuration error surfaces

**Depends on:** none

**Resolves:** B46

**Files:**
- Modify: `src/fingerprint/morgan.cpp:1031-1047`, `tests/cpp/fingerprint/test_morgan.cpp`, `tests/python/fingerprint/test_morgan_generator.py`

**Mirror:** `tests/cpp/fingerprint/test_morgan.cpp:70-72`

- [ ] **Step 1: Write the failing tests**
  - `MorganGenerator.CountSimulationRejectsSparseAndCountSpecs`: `EXPECT_THROW(gen.SparseSpec(), std::invalid_argument)` and `EXPECT_THROW(gen.CountSpec(), std::invalid_argument)` for a generator with `count_simulation = true`, message `"Morgan count simulation is only supported for binary fingerprints."`.
  - Python `test_count_simulation_fails_the_sparse_build_once`: `fingerprint.SparseBatch.from_reader(reader, fingerprint.MorganGenerator(count_simulation=True))` raises `ValueError` with that message before reading any record (`reader.records_reported == 0`).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: `SparseSpec` and `CountSpec` throw the same `std::invalid_argument` when `count_simulation` is set; hoist the repeated message (seven copies) into one constant.
- [ ] **Step 4: Run, expect PASS** — `ctest --test-dir build/debug -R Morgan --output-on-failure && .venv/bin/python -m pytest tests/python/fingerprint/test_morgan_generator.py -q`
- [ ] **Step 5: Commit** — `fix: reject Morgan count simulation for sparse and count batches before the build starts`

### Task 16: Python build API polish

**Risk tier:** standard — Python API signatures and validation

**Depends on:** Task 12

**Resolves:** B48

**Files:**
- Modify: `python/vallis/chem/fingerprint/__init__.py:327-401`, `python/vallis/chem/_build.py:42-78`, `tests/python/fingerprint/test_from_reader.py:283-296`, `tests/python/descriptor/test_calculate_from_reader.py`

**Interfaces:**
- `fingerprint.Batch.from_reader(source, generator, *, threads=None, chunk_size=None, on_error="skip")` (and `SparseBatch`, `CountBatch`, and `from_molecules`): `source` and `generator` become positional-or-keyword.
- `_build._count(name, value)` raises `ValueError(f"{name} must be at most {2**64 - 1}")` above `2**64 - 1`.
- `BUILD_DOC` gains: "An ``OEMol`` with several conformers passed in an iterable is copied as its active conformer only; a reader keeps every conformer."

- [ ] **Step 1: Write the failing tests**
  - `test_from_reader_accepts_keywords`: `fingerprint.Batch.from_reader(source=reader, generator=fingerprint.MorganGenerator())` returns a batch of the reader's length.
  - `test_bad_threads_or_chunk_size` gains cases `threads=2**70` and `chunk_size=2**70`, each raising `ValueError` whose message names the argument; the same cases in the descriptor test.
  - `test_wrong_call_names_the_public_method`: `fingerprint.Batch.from_reader()` raises `TypeError` whose message contains `from_reader` and no `_` -prefixed qualified name.
  - `test_build_docs_mention_the_active_conformer`: `"active conformer" in fingerprint.Batch.from_reader.__doc__` and in `descriptor.Calculator.calculate_batch.__doc__`.
  - `test_python_handler_warning_during_a_threaded_build_does_not_deadlock`: in a subprocess with a 60 s timeout, install a Python `OEThrow` handler whose `Warning` method sleeps 10 ms and calls `oechem.OEThrow.Info`, build a batch with 4 threads over an input that warns on several records; assert the subprocess exits 0 within the timeout.
- [ ] **Step 2: Run, expect FAIL** (the deadlock test may pass; it pins the behaviour B48 calls unverified)
- [ ] **Step 3: Implement** the signature, bound and docstring changes.
- [ ] **Step 4: Run, expect PASS** — `.venv/bin/python -m pytest tests/python/fingerprint/test_from_reader.py tests/python/descriptor/test_calculate_from_reader.py -q`
- [ ] **Step 5: Commit** — `fix: accept build sources by keyword and bound thread and chunk counts`

Correction (2026-12-22), Task 16: the interface line's `threads=None, chunk_size=None` was shorthand, not a request to change the defaults. The builders keep their existing defaults, `threads=0` (one per hardware thread) and `chunk_size=256`, and `_count` still rejects `None` with `TypeError`. The only signature change is that `source` and `generator` become positional-or-keyword. `descriptor.Calculator.calculate_batch` also gets a public `__name__` and `__qualname__`, so its wrong-call `TypeError` names no private function either.

## Stage 4: Select and the OpenEye typemaps

### Task 17: `None` is a `TypeError` in every select entry point

**Risk tier:** standard — Python API behaviour change

**Depends on:** none

**Resolves:** B69, B70

**Files:**
- Modify: `python/vallis/chem/select/__init__.py:115-136,227-247,335-381`, `tests/python/select/test_select.py:614,783-790`, `docs/hyperpowers/specs/2026-12-17-select-port-design.md:283-293`, `README.md` (select "### Python")

**Mirror:** `tests/python/select/test_select.py:783-790` (`test_non_molecule_raises_type_error`)

- [ ] **Step 1: Write the failing tests** (decision 7)
  - `test_none_selection_raises_type_error`, parametrized over `select.select(mol, None)`, `select.count(mol, None)`, `select.Select(mol, None)`, `select.atom_bond_set(mol, None)`, `select.selector_set(mol, None)`: each raises `TypeError` with message `"selection must not be None"`.
  - `test_select_without_a_selection_selects_every_atom`: `oechem.OECount(mol, select.Select(mol)) == mol.NumAtoms()`.
  - Delete `test_atom_bond_set_none_is_empty` (its behaviour is what changes).
- [ ] **Step 2: Run, expect FAIL** — `.venv/bin/python -m pytest tests/python/select/test_select.py -q`
- [ ] **Step 3: Implement**: a module-private sentinel default for `Select`'s selection; each entry point checks `is None` first. Update `Select`'s docstring, the spec's "anything else through `str()`" line (`:283-286`) and the `selector_set` paragraph (`:292-293`, adding that a lone string routes to `parse_selector_set`).
- [ ] **Step 4: Run, expect PASS**
- [ ] **Step 5: Commit** — `fix: reject None in every select entry point`

Correction (2026-12-22), Task 17: "every select entry point" also covers `parse`, `parse_selector_set` and `str_selector_set`, which take a selection too. They join the parametrized `None` test. The last two were raw SWIG re-exports, so they become thin Python wrappers in `select/__init__.py` that make the same `is None` check first.

### Task 18: Thread safety of select: one tag initialisation, a shared-selection test, a TSan preset

**Risk tier:** high — concurrency

**Depends on:** none

**Resolves:** B66, B71

**Files:**
- Modify: `src/select/tagger.cpp:19-30`, `tests/cpp/select/test_selection.cpp` (beside `TaggerTest.ConcurrentTaggingOfDistinctMoleculesIsConsistent`, `:1298-1366`), `CMakePresets.json`, `README.md` (select "### C++" thread-safety paragraph at about `:962-966`, and "### CMake options")

**Interfaces:**
- Produces: configure preset `tsan` (inherits `debug`, `binaryDir` `build/tsan`, `VALLIS_CHEM_BUILD_PYTHON=OFF`, `CMAKE_CXX_FLAGS` and linker flags `-fsanitize=thread -g`) and build preset `tsan`. A local run needs a user preset inheriting `tsan` that sets `OPENEYE_ROOT`, as the README's `local` example does for `debug`.

**Mirror:** `tests/cpp/select/test_selection.cpp:1298-1366`

- [ ] **Step 1: Write the test** `TaggerTest.OneParsedSelectionIsSharedAcrossThreads`: parse one `select::Selection` from `"protein and name CA"`; 8 threads each build their own `Select` over their own copy of the same protein and count matches 50 times; every count equals the single-threaded count.
- [ ] **Step 2: Run** `ctest --test-dir build/debug -R OneParsedSelection --output-on-failure`; expect PASS (it pins the README's promise).
- [ ] **Step 3: Implement** decision 8: both `OEGetTag` calls inside one `std::call_once`; add the `tsan` presets; README states that the tsan preset checks vallis-chem's code and cannot see inside OpenEye's uninstrumented libraries.
- [ ] **Step 4: Run under TSan**

Run: `cmake --preset local-tsan && cmake --build --preset local-tsan --target vallis_chem_select_tests && ctest --test-dir build/tsan -R 'Tagger' --output-on-failure` (create the gitignored `local-tsan` user preset first).
Expected: no ThreadSanitizer report from a vallis-chem frame. If reports name only OpenEye library frames, add `tests/cpp/tsan.supp` with `called_from_lib:liboe*` lines, point the preset's `TSAN_OPTIONS` note in the README at it, and rerun clean.
- [ ] **Step 5: Commit** — `fix: initialise the select tags once and add a ThreadSanitizer preset`

Correction (2026-12-22), Task 18: the local user preset that inherits `tsan` needs `Python3_EXECUTABLE` as well as `OPENEYE_ROOT`. `FindOpenEyePython` runs even when `VALLIS_CHEM_BUILD_PYTHON=OFF`. The README's tsan note says so. The TSan run was clean without a suppression file, so `tests/cpp/tsan.supp` is not added.

### Task 19: Split the select test file by language area

**Risk tier:** low — test-only move

**Depends on:** Task 18

**Resolves:** B64

**Files:**
- Create: `tests/cpp/select/select_test_support.h` (the fixture classes defined inline at `test_selection.cpp:16,400,533,618,803,2135,2740,3244`), and `tests/cpp/select/test_selection_core.cpp` (SelectionTest, XorParseTest, MacroSyntaxTest), `test_secondary_structure.cpp`, `test_atom_property.cpp` (AtomPropertyTest, AtomPropertyExtendedTest, ElemTest), `test_tagger.cpp` (every TaggerTest block), `test_component_predicate.cpp`, `test_atom_type_predicate.cpp`, `test_distance_predicate.cpp`, `test_expansion_predicate.cpp` (both blocks), `test_capping_predicate.cpp`, `test_atom_bond_set.cpp`
- Delete: `tests/cpp/select/test_selection.cpp`
- Modify: `tests/cpp/select/CMakeLists.txt:1-13`

- [ ] **Step 1: Record the test list**: `ctest --test-dir build/debug -N -R '^(Selection|XorParse|MacroSyntax|SecondaryStructure|AtomProperty|Elem|Tagger|ComponentPredicate|AtomTypePredicate|DistancePredicate|ExpansionPredicate|AtomPropertyExtended|CappingPredicate|AtomBondSet)Test' > $TMPDIR/select-before.txt`
- [ ] **Step 2: Move the suites** verbatim into the new files, fixtures into the header; update the source list and the Threads comment.
- [ ] **Step 3: Rebuild, rerun the same `ctest -N` into `select-after.txt`, `diff` the sorted lists**; expect no difference. Then run the same regex with `ctest --test-dir build/debug -R '<regex>' --output-on-failure`; expect PASS.
- [ ] **Step 4: Commit** — `test: split the select tests by selection-language area`

### Task 20: Verify OpenEye classes and ownership in the cross-runtime typemaps

**Risk tier:** high — every OpenEye object crossing into vallis-chem passes these checks; a wrong pointer crashes or frees foreign memory

**Depends on:** none

**Resolves:** B9

**Files:**
- Modify: `swig/openeye_typemaps.i:80-175,233-345`; Create: `tests/python/test_openeye_typemaps.py`

**Mirror:** `swig/openeye_typemaps.i:270-282` (the SWIG type-name check the grid wrapper already does)

- [ ] **Step 1: Write the failing tests** (decision 36), each in a subprocess (`subprocess.run([sys.executable, "-c", script], timeout=60)`) so the patch happens before the extension caches the class, asserting exit code 0 and the expected `TypeError` text printed by the script:
  - `test_wrong_swig_class_with_spoofed_metadata_is_refused`: set `openeye.oechem.OEGraphMol.__module__ = "oegrid"` and `__name__ = "OEScalarGrid"`, bind `openeye.oegrid.OEScalarGrid = openeye.oechem.OEGraphMol`, then read a cube file with `vallis.chem.io`; it raises `TypeError` naming `OEScalarGrid`, because the object's SWIG type is `_p_OEChem__OEGraphMol`.
  - `test_wrong_swig_object_passed_as_a_molecule_is_refused`: bind `openeye.oechem.OEMolBase = openeye.oegrid.OEScalarGrid` (so `isinstance` passes for a grid), then call `vallis.chem.select.count(grid, "all")`; it raises `TypeError`, not a crash.
  - `test_derived_molecule_classes_are_still_accepted`: `select.count` accepts an `OEGraphMol`, an `OEMol` and an `OEQMol` (no patching).
  - `test_shared_grid_instance_is_not_overwritten`: bind `openeye.oegrid.OEScalarGrid` to a function returning one module-level genuine `OEScalarGrid` whose `thisown` is set to `False`, with known dimensions; reading a cube raises `TypeError` mentioning ownership, and afterwards the shared grid's `this` pointer value (`int(grid.this)`) and dimensions are unchanged.
  - `test_shared_atom_bond_set_is_not_overwritten`: the same for `OEAtomBondSet` through `select.atom_bond_set`, comparing `int(abset.this)` and its atom count before and after.
- [ ] **Step 2: Run, expect FAIL (or a crash, which the subprocess reports as a non-zero exit)** — `.venv/bin/python -m pytest tests/python/test_openeye_typemaps.py -q`
- [ ] **Step 3: Implement**: extend `_SwigPyObjectCompat` with `ty` and `own` in SWIG's layout order and require `__basicsize__` to cover them; give `DEFINE_OE_TYPE_CHECKER` an allowlist argument of SWIG mangled names and check `ty->name` against it in `_vallis_extract_swig_ptr` (one shared helper, also used by the two wrappers, replacing their single-name checks at `swig/openeye_typemaps.i:270-282` and the atom-bond-set equivalent); both wrappers check `own` before deleting and refuse when it is clear. Build each allowlist from the class hierarchy in OpenEye's SWIG modules (the `_p_OEChem__*` names appear in `oechem.py`'s generated proxy code); a name missing from an allowlist shows up as a failing existing test, not a crash. Update the comments that describe the checks.
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/test_openeye_typemaps.py tests/python/select tests/python/io tests/python/test_cross_extension.py -q`; expect PASS.
- [ ] **Step 5: Commit** — `fix: verify the OpenEye class and ownership before swapping a SWIG pointer`

Correction (2026-12-22), Task 20: four details differ from the text above.
- OpenEye's concrete molecule objects carry the wrapper names `_p_OEGraphMolWrapper`, `_p_OEMolWrapper` and `_p_OEQMolWrapper`, not `_p_OEChem__OEGraphMol`. These were confirmed at runtime on real objects, and the allowlists and tests use them. The mangled names are not in `oechem.py`. They come from the generated "Proxy of C++ X class" docstrings and the class hierarchy across the OpenEye modules.
- `OE_CROSS_RUNTIME_REF_TYPEMAPS` and `OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS` now take the checker tag instead of a checker function name, so their `in` typemaps can reach each type's allowlist.
- `build_in.i`, `io.i` and `fingerprint.i` also call `_vallis_extract_swig_ptr` and move to the shared allowlisted helper. `fingerprint.i` defines its `OEFingerPrint` checker with `DEFINE_OE_TYPE_CHECKER`, which is therefore no longer `#undef`'d after use.
- The build's SWIG is 4.5.1. The `SwigPyObject` layout (`ptr`, `ty`, `own`) was confirmed against that runtime and against OpenEye's objects (`__basicsize__` 48).

### Task 21: Record the Selector and predicate-proxy decisions

**Risk tier:** standard — creates a new benchmark script and records two decisions

**Depends on:** Task 17, Task 20

**Resolves:** B61, B63

**Files:**
- Create: `benchmarks/select/bench_predicates.py`
- Modify: `docs/hyperpowers/decisions/2026-12-17-python-selection-predicates-are-adapter-subclasses.md`, `docs/hyperpowers/decisions/2026-12-17-oeselect-becomes-vallis-chem-select.md`

**Mirror:** `benchmarks/similarity/bench_kernels.py:47-73` (timing and TSV output); Task 41 later moves this script onto the shared timing helper.

- [ ] **Step 1: Write `bench_predicates.py`**: `--pdb <path> --runs N`; for the selection `"protein and name CA"` over a protein from `tests/data`, time `oechem.OECount(mol, select.Select(mol, s))`, `list(mol.GetAtoms(select.Select(mol, s)))`, and the same two through an `oechem.OEIsAtomMember` built from `select.atom_bond_set(mol, s)`; print one TSV row per measure with atoms per second.
- [ ] **Step 2: Run it** with `--runs 5` on the largest PDB in `tests/data`; keep the output.
- [ ] **Step 3: Write the addenda** (`## Addendum (2026-12-22)`): to the predicates decision, the numbers, the ratio adapter/snapshot, and that Task 20's ownership and class checks remove two of the risks the decision listed against a native proxy, so the proxy is worth building when a caller needs the throughput; to the oeselect decision, decision 9's reasons for keeping `Selector` separate from `ResidueKey`.
- [ ] **Step 4: Commit** — `docs: record the select predicate throughput and keep Selector apart from ResidueKey`

Correction (2026-12-22), Task 21: the predicates decision lists three risks against a native proxy: the SWIG layout, double frees, and missing `Select` methods. Task 20 (535d4a8) removes the double-free risk for the pointer-swap wrappers and narrows the layout risk with class and size checks. It leaves the missing-methods risk as it was. The addendum states exactly that rather than "removes two". `OEIsAtomMember` does not accept an `OEAtomBondSet`, so the snapshot measure builds it from `atom_bond_set(mol, s).GetAtoms()`.

## Stage 5: Annotation fixes

Every task in this stage edits only C++ behaviour and tests; Python method names change in Task 31. Tests go in `tests/cpp/annotation/test_<area>.cpp` (gtest) unless a Python test is named. Build and run with `cmake --build --preset local && ctest --test-dir build/debug -R '<Suite>' --output-on-failure`; the annotation suite as a whole runs with `ctest --test-dir build/debug -R 'annotation|Annotation' --output-on-failure` plus `.venv/bin/python -m pytest tests/python/annotation -q`.

### Task 22: Annotation core types

**Risk tier:** standard — validation rules and one accessor return type (breaking)

**Depends on:** none

**Resolves:** B74, B76, B77, B78, B79, B80, B99

**Files:**
- Modify: `src/annotation/kinds/kind_support.h:13-24`, `src/annotation/kinds/{site,interaction,missing,variant,connection,segment}.cpp` and the other named constructors under `src/annotation/kinds/`, `include/vallis/chem/annotation/kinds.h` (Segment getters), `src/annotation/annotation_set.cpp:49-59`, `include/vallis/chem/annotation/sequence.h:35-37`, `tests/cpp/annotation/{test_value,test_annotation,test_kinds,test_annotation_set}.cpp`, `tests/python/annotation/test_kinds.py`

**Mirror:** `tests/cpp/annotation/test_kinds.cpp:355,435`; `tests/cpp/annotation/test_value.cpp:57`; two-conformer setup `tests/cpp/annotation/test_attach.cpp:128-146`

- [ ] **Step 1: Write the failing tests**
  - `Value.TwoConformerMoleculeKeepsBothConformers`: `Value::FromMolecule` of a 2-conformer `OEMol`, then `GetMolecule`; `NumConfs() == 2`.
  - `Annotation.EqualityComparesEveryField`: starting from one annotation, a copy differing in exactly one of id, kind, type, label, tags, provenance, properties, targets compares unequal (parametrize or one `EXPECT_NE` per field).
  - `Kinds.NamedConstructorsRejectInvalidAnnotations`: `SiteAnnotation::Binding({})` throws `std::invalid_argument`; `InteractionAnnotation::For` with a non-INTERACTION target throws; `InteractionAnnotation::For` with an INTERACTION target whose role is not SUBJECT throws; `MissingAnnotation::Residues({})` throws (decision 12).
  - `Kinds.MissingAcceptsOtherTypeStrings`: a Missing annotation with type `"foo"` and residue targets validates (decision 13); `"residues"` with atom targets still fails.
  - `AnnotationSet.EmptyReferenceSequenceIsRejected`: adding a `ReferenceSequence` with an empty sequence throws `std::invalid_argument` (decision 14).
  - `Kinds.IntegerDistanceReadsAsReal`: a Connection whose JSON has `"distance": 2` returns `GetDistance() == 2.0`.
  - `Kinds.SegmentTaxonKeepsSixtyFourBits`: a Segment with taxon `5000000000` returns `5000000000` (decision 22).
- [ ] **Step 2: Run, expect FAIL** (the Value and equality tests may pass; they pin existing behaviour)
- [ ] **Step 3: Implement**: extract the `(no id)` expression into one helper in `kind_support.h` used by `describe` and `require_kind`; named constructors call `Validate()`; Missing applies shape checks only to its known types; `ReferenceSequence::Check` rejects empty; `GetDistance` accepts INTEGER; Segment source and taxon getters return `std::int64_t`. CHANGELOG `### Breaking`: the Segment getter return type.
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `fix: validate annotations at construction and widen typed accessors`

Correction (2026-12-22), decision 12 (Named constructors validate), Task 22: `SegmentAnnotation::OfResidues` is the one named constructor that does not call `Validate()`. A `reference` or `fusion_partner` segment needs a source reference and range that the caller sets after construction: `src/annotation/header.cpp` (DBREF segments) and `tests/python/annotation/test_kinds.py` both build segments that way. `AnnotationSet::Add` still validates, so an incomplete segment cannot enter a set. `MissingAnnotation::Residues` has the signature `(type, count, ...)`, so the test calls `Residues("", 3, nullptr, nullptr)`. An empty Missing type string is still rejected; decision 13 covers only non-empty unknown types. Segment setters keep their `int` parameters; only the getters widen. Three existing tests now expect the constructor to throw: the VariantMissingValidation harness, `VariantAnnotation.MissingOriginIsInvalid`, and the empty-sequence case in `AnnotationSet.ReferenceLookupAndCheck`.

### Task 23: Residue keys and alternate locations

**Risk tier:** standard — key ordering, hashing and query semantics

**Depends on:** Task 22

**Resolves:** B75, B103, B104

**Files:**
- Modify: `src/annotation/target.cpp:30-61,220`, `include/vallis/chem/annotation/target.h:31-47`, `src/annotation/set_index.cpp:123-131` (comment on the rank range), `src/annotation/annotation_set.cpp:289-300,446-543`, `include/vallis/chem/annotation/query.h:29`, `src/annotation/header.cpp:37` (and the connection-record producer), `tests/cpp/annotation/{test_target,test_query,test_header,test_resolve}.cpp`

**Mirror:** `tests/cpp/annotation/test_target.cpp:116`; `tests/cpp/annotation/test_resolve.cpp:305-330`

- [ ] **Step 1: Write the failing tests**
  - `Target.ResidueOrderIsNonNegativeForEveryInsertionCode`: for every byte 0x20-0x7E, `residue_order(c) >= 0` and `<= 154`; `residue_order('a') == residue_order('A')`; `residue_order('Z') < residue_order('0')` (decision 11).
  - `Target.LowerCaseInsertionCodeKeysEqualUpperCase`: keys built from `A:10a` and `A:10A` are equal, hash equal, and neither is `<` the other.
  - `Query.AtomKeyWithAltLocAlsoFindsBlankAltLocAnnotations`: an annotation on atom `A:12.SG` (blank alt loc) is returned by `Find` with `use_atom` for `A:12.SG[A]`, matching `ForAtom` (decision 26).
  - `Header.DisulfideOnAnAbsentAltLocIsSkipped`: `annotate_from_header` on `1aho.cif.gz` read with the default flavour creates no connection annotation naming alt loc B, and strict `resolve` of the result does not throw (decision 27).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement** decisions 11, 26 and 27; update `query.h`'s "exactly this atom key" line.
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `fix: normalise insertion codes and include blank alt locs in atom queries`

Correction (2026-12-22), decision 27 (Header records on absent alt locs are skipped), Task 23: `annotate_from_header` has no skipped-record warning to count in, so a connection record whose atom names an absent alt loc is dropped silently, as symmetry-mate records already are, and `header.h` documents it. Adding a warning channel is out of scope. Insertion codes are normalised in comparison, hashing and index text as well as where keys are produced, because `ResidueKey` is brace-initialised in `construct.cpp` and `header.cpp` and its fields are writable from SWIG. JSON written back carries the upper-case code. `Header.AnnotationsResolveAgainstTheSameMolecule` now expects no unresolved targets for `1aho.cif.gz`.

### Task 24: AnnotationSet indexes, bulk add and merge cases

**Risk tier:** standard — index structures behind every query

**Depends on:** Task 23

**Resolves:** B81, B87, B100, B101

**Files:**
- Modify: `src/annotation/annotation_set.cpp:145-194,367-370,446-491`, `include/vallis/chem/annotation/annotation_set.h`, `src/annotation/interval_index.{h,cpp}`, `src/annotation/{differences,chain_breaks,motifs,header}.cpp` (the whole-set copies at `differences.cpp:457`, `chain_breaks.cpp:204`, `motifs.cpp:263`, `header.cpp:685`), `tests/cpp/annotation/{test_query,test_merge,test_annotation_set}.cpp`

**Interfaces:**
- Produces: private `void AnnotationSet::AddAll(std::vector<Annotation> annotations)` (in the `detail` access the four producers already use, or as a `friend` function in `src/annotation/`), all-or-nothing: on any validation or id failure the set is unchanged and the exception propagates (decision 23).
- `IntervalIndex` keeps per-key buckets by power-of-two length class (decision 24); `Overlapping` results are unchanged.

**Mirror:** `tests/cpp/annotation/test_query.cpp` random oracle (about `:459-611`); `tests/cpp/annotation/test_merge.cpp:51,75`

- [ ] **Step 1: Write the failing tests**
  - `Query.TagsAnyOnlyQueryUsesTheTagIndex`: through a test-visible counter on the private index (headers are visible to tests per `tests/cpp/annotation/CMakeLists.txt`), a `tags_any`-only query over 10,000 annotations with 3 tagged visits at most 3 candidates; results equal the oracle's.
  - `IntervalIndex.OneLongRangeDoesNotWidenShortQueries`: one range spanning residues 1-10,000 plus 10,000 single-residue ranges under the same key; a query for residue 5,000 visits at most 40 candidates and returns exactly 2.
  - Extend the random oracle with ranges of mixed lengths (1 to 5,000); results equal brute force.
  - `Merge.RenumbersClashingGeneratedIds`: this `{a1, a2}` merged with other `{a1, a3}` yields four annotations with distinct generated ids, the user-visible content of each preserved.
  - `Merge.LookAlikeIdsAreUserIds`: `a0` and `a01` are accepted by `Add` as user ids, and a merge where both sides hold `a01` throws.
  - `AnnotationSet.AddAllIsAllOrNothing`: `AddAll` of three annotations where the third is invalid throws and leaves `Size()` and every index unchanged.
- [ ] **Step 2: Run, expect FAIL** (the merge tests may pass; they pin behaviour)
- [ ] **Step 3: Implement** the tag index, length-class buckets and `AddAll`; replace the four whole-set copies with `AddAll`; document `Remove`'s O(N) cost in `annotation_set.h` (decision 15).
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `perf: index annotation tags and interval length classes, and add annotations in bulk`

Correction (2026-12-22), decision 23 (bulk add), Task 24: `AddAll` returns the new ids (`std::vector<std::string>`), because the four producers return them. A second overload, `AddAll(references, maps, annotations)`, serves `annotate_from_header`: on failure it also rolls back the references and sequence maps it added. The candidate counter is a caller-owned `std::size_t*` out-parameter, not a member counter. `IntervalIndex::Overlapping` takes it, and so does a private `AnnotationSet::Search` that tests reach through `detail::AnnotationSetAccess::CandidatesVisited`. A member counter would race under concurrent const queries. `Add` now grows storage geometrically instead of calling `reserve(size() + 1)`, which made N adds O(N^2). `Merge` still copies the whole set; it was not one of the four producers.

### Task 25: Sequence maps, the aligner and residue codes

**Risk tier:** standard — input validation and derived codes

**Depends on:** Task 24

**Resolves:** B84, B85, B96, B98

**Files:**
- Modify: `src/annotation/aligner.cpp:20-48`, `include/vallis/chem/annotation/aligner.h:21-31`, `include/vallis/chem/annotation/sequence.h:67-80`, `src/annotation/sequence_map.cpp:23-235`, `src/annotation/annotation_set.cpp:622-654`, `src/annotation/differences.cpp:283`, `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md:181`, `tests/cpp/annotation/{test_aligner,test_sequence_map,test_differences}.cpp`
- Create: `tests/cpp/annotation/blosum62_fixture.h` (the 24×24 NCBI BLOSUM62 matrix as a literal, with its source URL in a comment)

**Mirror:** `tests/cpp/annotation/test_aligner.cpp:147-173`; `tests/cpp/annotation/test_sequence_map.cpp:84,213`

- [ ] **Step 1: Write the failing tests**
  - `Aligner.GlobalModeChargesReferenceEndGaps`: also assert the runs' positions and lengths, not only their count.
  - `Aligner.LeadingAndTrailingConstructGapsAreReported`: a construct with two extra residues at each end aligns with a leading and a trailing construct-only run of length 2.
  - `Aligner.Blosum62MatchesTheNcbiMatrix`: every one of the 576 pairs equals the fixture.
  - `SequenceMap.DuplicateResidueKeyThrows`; `SequenceMap.PastTheEndReferencePositionIsRejected`: `AddSequenceMap` with a position `reference length + 1` throws `std::invalid_argument`; `SequenceMap.KeyOnAnotherChainIsRejected` (decision 17); `SequenceMap.PositionNearIntMaxIsRejectedBeforeArithmetic`.
  - `SequenceMap.PairsDeriveOneLetterCodes`: `sequence_map_from_pairs` over `ALA, MSE, UNK` gives codes `A`, `M`, `X` (decision 20; `MSE` through the modified-residue table).
  - `SequenceMap.JsonMapKeepsStoredCodes`: a JSON map with stored `X` codes reads back with `X` and is `SameContent` with itself.
  - Update `UnknownResiduesAreNotSubstitutions` and `test_differences.cpp:413` to the derived codes.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: a `const` and non-`const` `At` pair instead of the `const_cast`; document the 12-bytes-per-cell memory bound in `aligner.h` and `sequence.h`; the bounds checks in `AddSequenceMap`; code derivation; correct the spec line (decision 21) and the comment at `differences.cpp:283`.
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `fix: bounds-check sequence maps and derive one-letter codes for header maps`

### Task 26: Constructs, header annotation and zero-anchor Missing runs

**Risk tier:** standard — structural inference from headers

**Depends on:** Task 25

**Resolves:** B86, B88, B95

**Files:**
- Modify: `src/annotation/construct.cpp:65-97,177-183,251-257,414-461,550-565`, `src/annotation/header.cpp:68-72,124-132,166,496-497,569-577,678`, `src/annotation/differences.cpp:401-413`, `src/io/structure/oemol_from.cpp:600-607` (comment only), `tests/cpp/annotation/{test_construct,test_header,test_differences}.cpp`

**Interfaces:**
- Produces: internal overload `build_construct(..., const <header type from_oemol returns>& header)`; the existing signature parses and forwards. `annotate_from_header` parses once (decision 18).

**Mirror:** `tests/cpp/annotation/test_construct.cpp:285-311`; `tests/cpp/annotation/test_header.cpp:478,604`

- [ ] **Step 1: Write the failing tests**
  - `Construct.NonContiguousFlanksLeaveTheRunUnnumbered`: observed residues numbered 10 and 20 around a 3-residue unobserved run; none of the three gets an author number. Observed 10 and 14 around a 3-residue run: they get 11, 12, 13.
  - `Construct.CodelessResidueTakesAnXPositionOnlyByName`: a backbone-only residue `LIG` whose code is `X` is not placed on a SEQRES `X` position whose name is `UNK`, and is placed on one whose name is `LIG`.
  - Chain F/G variant tests set their reader flavour explicitly.
  - `Header.RepeatedGapsOfLaterModelsAreNotDuplicated`: a two-model file whose missing residues and missing atoms repeat model 1's yields one annotation per gap and per atom.
  - `Header.HeaderlessMoleculeReturnsEarly`: a molecule with an empty title and no header data returns no annotations and no warning (replace the `STI_ideal.sdf` case, whose title makes it not headerless).
  - `Header.DnaEntityWithModifiedBaseWithoutModresIsNucleic`: a DNA entity whose residues are DA/DC/DG/DT plus one modified base without MODRES takes the nucleic path (its map has nucleotide codes); `Header.RnaNamesAreNucleic`: `IsNucleicAcid` is true for A, C, G, U.
  - `Differences.MissingRunBetweenObservedResiduesHasAnchors`: a Missing run produced by `annotate_sequence_differences` between two observed residues carries both anchors (decision 19).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement** decision 18 and 19; replace `contains_ignoring_case` with the shared `equals_ignoring_case` helper (one definition); nucleic detection uses the majority of the entity's residue names; document io's greedy same-name match and `place_by_sequence`'s O(P²×L) at each function.
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `fix: number unobserved runs only when the flanks agree and parse each header once`

Correction (2026-12-23), decision 18 (Constructs), Task 26: `contains_ignoring_case` stays, as a wrapper over the shared `equals_ignoring_case`, because its one call site looks for `BINDING SITE FOR` inside a longer SITE description. The name rule for code-less residues also applies to mmCIF `label_seq_id` placement, so a residue whose name differs from the entity's at its labelled position makes `build_construct` throw and leaves that chain without a map. Unobserved positions store no author number; the number only decides whether a SEQADV expression tag covers the position. Missing residues are deduplicated gap by gap across models, so a gap that differs between models is annotated for each version. SEQADV insertion codes are normalised before matching, which the brief did not list. `MissingRunBetweenObservedResiduesHasAnchors` is in the `SequenceDifferences` suite and passes at base, because the producer already emitted both anchors.

### Task 27: Chain breaks, motifs, resolution and unobserved runs

**Risk tier:** standard — query and resolution semantics

**Depends on:** Task 26

**Resolves:** B89, B90, B91, B102

**Files:**
- Modify: `src/annotation/motifs.cpp:26-116,172-181`, `include/vallis/chem/annotation/motifs.h:39-52`, `include/vallis/chem/annotation/chain_breaks.h`, `src/annotation/resolve.cpp:308-404,651-655`, `tests/cpp/annotation/{test_chain_breaks,test_motifs,test_resolve}.cpp`

**Mirror:** `tests/cpp/annotation/test_motifs.cpp:81,88,148`; `tests/cpp/annotation/test_resolve.cpp:408,861`

- [ ] **Step 1: Write the failing tests**
  - `ChainBreaks.AlternateLocationAtomsShareOneResidue`: read the fixture with a flavour that keeps every alt loc; assert the break ids are non-empty and that both alt locs' atoms map to one residue.
  - `Motifs.RepeatWithMinAboveMaxIsRejected`: `x(4,2)` throws `std::invalid_argument` naming the repeat; `Motifs.OverflowingRepeatIsRejected`: `x(99999999999)` throws the same, not "invalid regular expression".
  - `Motifs.TerminalAnchorInsideBrackets`: `[ST>]` matches a sequence ending in S, T or at the C-terminus (`"AAS"`, `"AAT"`, and the end of `"AAA"` for `A[ST>]` at the last position).
  - `Motifs.ChainSearchPrefersTheEntityMap`: with a chain map and an entity map both covering chain A, matches carry the `entity:` REFERENCE_RANGE regardless of which map was added first.
  - `Resolve.ReferenceRangeFiltersByComponent`, `Resolve.TwoMapsDeduplicateAtoms`, `Resolve.DesignUnitUsesTheMinimumConformerCount`, `Resolve.EmptyComponentMapOnADesignUnit`; rewrite `DesignUnitConformersAreCheckedPerComponent` so per-component and minimum checks give different answers on its input.
  - `Resolve.UnobservedRunComparesOneLetterCodes`: a RESIDUE target `GLY 15` landing in an unobserved run whose position 15 has code `A` is unresolved; `ALA 15` resolves as absent (decision 25).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: repeat bounds (counts fit in `int`, min ≤ max); `>` inside brackets translates to an alternation with end-of-string; chain search prefers the entity map; the unobserved-run code comparison (store each run position's code in `UnobservedRun`); document TER-fragment pairing and the first-variant merged key in `chain_breaks.h` (decision 29).
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `fix: bound motif repeats, honour terminal anchors and compare codes in unobserved runs`

Correction (2026-12-23), decision 25 (Unobserved runs compare one-letter codes), Task 27: `X` on either side agrees with any code, which covers nucleotides and unknown residues. `resolve` keeps counting unobserved positions across a numbering jump, because decision 18 covers constructs only; there the target's code may match any position of the run. By the owner's ruling of 2026-12-23 the same holds for a run at a chain end, whose numbers are only counted from one neighbour; an internal run whose flanking numbers leave exactly its length still compares the exact position. A modified residue is compared by the parent on the set's `modified_residue` site, or by the built-in table when there is none. A run at a chain end still reaches only as far as its length, so the outermost residue of a tag that skips a number stays unresolved, as before this task. `include/vallis/chem/annotation/chain_breaks.h` does not exist, so the decision 29 text is in `differences.h`, where `annotate_chain_breaks` is declared. A design unit stores one conformer per component, so the two conformer tests exercise a private function in `src/annotation/resolve_components.h` that the design-unit `resolve` also calls.

### Task 28: Atom mirror, interactions, decoding and JSON writes

**Risk tier:** high — `write_json` is a durable-record writer

**Depends on:** Task 27

**Resolves:** B82, B83, B92, B93, B94

**Files:**
- Modify: `src/annotation/json_write.cpp:398-510`, `src/annotation/attach.cpp:125-198`, `include/vallis/chem/annotation/attach.h:25,80-88`, `src/annotation/interactions.cpp:30-53`, `README.md` (annotation sections: the mirror tag is public API), `tests/cpp/annotation/{test_json,test_attach,test_interactions,test_codec}.cpp`, `tests/python/annotation/test_attach_resolve.py`

**Mirror:** `tests/cpp/annotation/test_codec.cpp:162,180`; `tests/cpp/annotation/test_json.cpp:849-879`; `tests/cpp/annotation/test_interactions.cpp:146`

- [ ] **Step 1: Write the failing tests**
  - `Codec.MutatedEncodingsThrowOrDecode`: for OEB, mmCIF and PDB encodings of one molecule, flip each of 200 seeded-random bytes; `decode_molecule` either throws a vallis-chem error or returns a molecule, never crashes.
  - `Json.WriteThroughASymlinkReplacesTheTarget` (POSIX): writing to a symlink leaves the link in place and the target holding the new content (decision 16).
  - `Json.FreshFileModeFollowsTheUmask`: with an RAII umask guard set to 027, a fresh file has mode 0640; the test goes through `write_json`. Convert the temp-mode test to go through `write_json` as well, observing the temporary file during the write.
  - `Attach.WhitespaceMirrorEntriesAreIgnored`; `Attach.RemirrorWithNothingResolvedClearsTheMirror`.
  - `Interactions.NonBlankAltLocHintTargetResolves`; `Interactions.MultiTargetPlainAnnotationResolvesEveryTarget` (a plain `Annotation` with two INTERACTION targets, since `InteractionAnnotation` allows one SUBJECT); Python `test_interaction_target_role_argument` (the role passed to `interaction_target(hint, role)` appears on the target).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement** decision 16; `check_mirror_ids` iterates the set without copying; `locate`'s callers build the hint-key map once per call and look keys up; document the mirror tag as public API in `attach.h` and the README, the record-before-atom ordering at `attach_atom_mirror` (decision 28), and the accepted forged-mirror residual at `clear_atom_mirror` (B93, user ruling 2026-12-18).
- [ ] **Step 4: Run the annotation suite, expect PASS**
- [ ] **Step 5: Commit** — `fix: write annotation JSON through symlinks without reading the umask`

Correction (2026-12-23), decision 16 (`write_json` uses the probe-file permission method), Task 28: the temporary-file, probe and directory-sync steps move from `src/io/table.cpp` to `src/detail/file_replace.{h,cpp}`, which both writers use. `write_table` still replaces a symlink, as its docs say. When the old group cannot be kept, the mode is kept exactly and applies to the new file's group. `decode_molecule` in `src/annotation/codec.cpp` also changes: OEChem's mmCIF reader segfaults on a data block that has `_struct_conn` rows and mentions `_atom_site` but yields no atoms, so the guard splits the text into blocks as OEChem does and passes on only the part before the first such block. By the owner's ruling of 2026-12-23, `fchown` failing with `EINVAL` (a group or owner that a container does not map) is ignored like `EPERM`. `Attach.WhitespaceMirrorEntriesAreIgnored` is about the recorded tag list; whitespace in `MirrorOptions.kinds` still throws. The hint-key map is built in `locate`, so annotations without interaction targets skip it. On POSIX, `write_json` looks the target up again just before the rename and fails when the path has come to lead to another place or to something other than a regular file. Another regular file at the same place, or none, is accepted, so of several concurrent writers the last one wins, as before. The mmCIF guard also covers a `_chem_comp_atom` table whose first row has a null `comp_id`, which crashes the same reader.

## Stage 6: Breaking API changes for 0.5.0

### Task 29: `io::ReadStatus` enumerators in CAPITAL_SNAKE_CASE

**Risk tier:** low — mechanical rename (66 qualified uses), no behaviour change; C++-only, Python does not expose the enum

**Depends on:** none

**Resolves:** B33

**Files:**
- Modify: `include/vallis/chem/io/read_status.h:16-40`, `include/vallis/chem/io/{mol_range,format_handler}.h` (comments), `src/io/{mmcif_handler,pipeline,mol_range,oechem_handler}.cpp`, `src/detail/record_producer.cpp:24-33`, `swig/io.i:710,826-835`, `tests/cpp/io/{test_read_status,test_mol_range,test_mmcif_handler}.cpp`, `tests/cpp/fingerprint/test_from_reader.cpp:86,103`, `CHANGELOG.md`

- [ ] **Step 1: Rename** `Ok` → `OK`, `EndOfStream` → `END_OF_STREAM`, `RecordError` → `RECORD_ERROR` in the definition and every qualified use and comment (decision 4). `grep -rnE 'ReadStatus::(Ok|EndOfStream|RecordError)\b|\b(EndOfStream|RecordError)\b' include src swig tests` returns nothing.
- [ ] **Step 2: Run** `cmake --build --preset local && ctest --test-dir build/debug -R 'ReadStatus|MolRange|Mmcif|FromReader' --output-on-failure`; expect PASS.
- [ ] **Step 3: CHANGELOG** `### Breaking`: the three enumerator names.
- [ ] **Step 4: Commit** — `refactor!: spell io::ReadStatus enumerators in CAPITAL_SNAKE_CASE`

### Task 30: Remove the unused `num_threads` fields

**Risk tier:** standard — C++ and Python API removal plus a benchmark script change

**Depends on:** none

**Resolves:** B24

**Files:**
- Modify: `include/vallis/chem/io/oechem_config.h:30-32,49-51`, `swig/io.i:240,248`, `README.md:247-249`, `benchmarks/fingerprint/bench_from_reader.py:17,25,78-84,98-102,140,153,190`, `CHANGELOG.md`; Test: `tests/python/io/test_package_imports.py`

- [ ] **Step 1: Write the failing test** `test_oechem_configs_have_no_num_threads`: `not hasattr(io.oechem.ReaderConfig(), "num_threads")` and the same for `WriterConfig` (use the module path the io package exposes). Run; expect FAIL.
- [ ] **Step 2: Remove** both fields, their SWIG lines and README text; drop the benchmark's reader-threads ("R") axis and its option (decision 2). Leave `benchmarks/results/2026-12-fingerprint-integration.md` as the historical record.
- [ ] **Step 3: Run** `cmake --build --preset local && .venv/bin/python -m pytest tests/python/io -q && .venv/bin/python benchmarks/fingerprint/bench_from_reader.py --help`; expect PASS and the help text without the removed option.
- [ ] **Step 4: CHANGELOG** `### Breaking`: the two removed fields.
- [ ] **Step 5: Commit** — `refactor!: remove the oechem reader and writer num_threads fields`

Correction (2026-12-23), decision 2 (Remove `num_threads`), Task 30: `ReaderConfig` also declares a defaulted default constructor, so in C++20 it is no longer an aggregate. Without that, old code that initializes it with four values in braces would still compile and set `conf_test` with its thread count. Its members are now set by name after construction. `WriterConfig` stays an aggregate, because its `num_threads` was last.

### Task 31: Annotation's Python API in snake_case

**Risk tier:** standard — breaking Python API across one extension, its wrappers and every annotation test

**Depends on:** Task 28

**Resolves:** B97, B105

**Files:**
- Modify: `swig/annotation.i` (add `%rename("%(undercase)s", %$isfunction, %$ismember) "";` beside the other modules' placement, plus explicit `%rename`s for decision 5's names; wrappers at `:232-353`, `__iter__` at `:387-390`), `python/vallis/chem/annotation/{__init__,_typed,_values,_views}.py`, every file in `tests/python/annotation/`, `README.md` (annotation "### Python", about `:1226-1323`), `CHANGELOG.md:45-46` and the 0.5.0 section
- Create: `tests/python/annotation/test_naming.py`

**Interfaces:**
- Produces (decision 5): Python methods are the undercased C++ names (`add`, `get`, `validate`, `get_label`, `set_label`, ...); `Target.of_atom`, `Target.of_residue`, `Target.of_component`, `Target.of_point`; `InteractionAnnotation.for_target`; `AnnotationSet.find(**criteria)` stays the keyword search and the raw query wrapper is `_find`; `for_residue`, `for_atom`, `for_interaction`, `of_kind`, `with_tag`; `AnnotationSet.annotations()` returns typed annotation objects, as iteration does.
- vallis-bio's `swig/annotation.i` `%import`s this file; Task 50 adapts to whatever the global rename applies to its classes.

**Mirror:** `swig/health.i:6` (rename placement); `tests/python/select/test_imports.py:88` (name scan)

- [ ] **Step 1: Write the failing tests** in `test_naming.py`
  - `test_public_annotation_methods_are_snake_case`: for every public class in `vallis.chem.annotation`, no public callable attribute name contains an upper-case letter.
  - `test_no_method_shadows_an_attribute`: for every class, no name is both a property or field and a method (catches the factory clashes decision 5 renames).
  - `test_annotations_returns_typed_objects`: `type(s.annotations()[0]) is type(next(iter(s)))` for a set holding a `SiteAnnotation`.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement** the renames and the typed `annotations()`; update the Python wrappers and every test to the new names (`git grep -nE '\.(Add|Get|Validate|Find|ForResidue|ForAtom|ForInteraction|OfKind|WithTag|Annotations)\(' python/vallis/chem/annotation tests/python/annotation` returns nothing); rewrite the README Python examples; replace CHANGELOG 0.4.0's "annotation keeps these names for now" note with a pointer to 0.5.0, and list the renames under 0.5.0 `### Breaking`.
- [ ] **Step 4: Rebuild and run** `.venv/bin/python -m pytest tests/python/annotation tests/python/test_cross_extension.py -q`; expect PASS. Run the README's annotation Python examples as a script; expect no error.
- [ ] **Step 5: Commit** — `refactor!: give annotation's Python API snake_case names`

## Stage 7: Large engineering items

### Task 32: Find what stalls the descriptors on CHEMBL439119

**Risk tier:** standard — test infrastructure and a diagnosis, no product change

**Depends on:** none

**Resolves:** half of B28 (Task 33 finishes it)

**Unknown:** which routine does not terminate on CHEMBL439119; validate via Step 3's stack samples; before Task 33. The leading hypothesis is `enumerate_chordless_cycles` (`src/descriptor/mordred.cpp:3107-3130`), an unbounded DFS over all simple paths reached by both sources through `detail::compute_symmetrized_sssr_rings`. If the samples point elsewhere, Task 33 fixes that routine instead under the same acceptance criteria.

**Files:**
- Create: `tests/data/descriptor/chembl439119.smi` (the SMILES of record index 244 of `/Users/johnss51/Data/benchmarks/chembl/chembl_37_first100k.sdf`, with its ChEMBL id), `tests/cpp/descriptor/test_slow_molecule.cpp`
- Modify: `tests/cpp/descriptor/CMakeLists.txt` (a separate executable `vallis_chem_descriptor_slow_molecule_tests`, registered with `add_test` and `set_tests_properties(... PROPERTIES TIMEOUT 120 LABELS slow)`), `THIRD_PARTY_NOTICES.txt` (ChEMBL attribution, CC BY-SA 3.0, unless `tests/data` already carries a ChEMBL notice to extend)

**Mirror:** `tests/cpp/descriptor/test_rdkit_descriptors.cpp:34`; `tests/cpp/descriptor/test_mordred_pruning_equivalence.cpp:35-38`

- [ ] **Step 1: Extract the molecule** with `vallis.chem.io` from the SDF (record index 244) and write its isomeric SMILES and id to the data file.
- [ ] **Step 2: Write the tests** `SlowMolecule.DISABLED_RDKitSourceFinishes` and `SlowMolecule.DISABLED_MordredSourceFinishes`: compute `ColumnRequest::All()` on the molecule and assert it finishes within 10 s (`std::chrono::steady_clock`). The `DISABLED_` prefix keeps them compiled but out of every run until Task 33 removes it. Run the binary once directly as `timeout 120 <binary> --gtest_also_run_disabled_tests --gtest_filter='SlowMolecule.*'`; expect it to be killed at the timeout.
- [ ] **Step 3: Sample the stalled process**: run the test binary directly, wait 30 s, take three samples 10 s apart with `sample <pid> 5 -file $TMPDIR/stall-<n>.txt` (macOS); identify the innermost vallis-chem frame common to all three for each source.
- [ ] **Step 4: Record the finding** as a correction line under Task 33's heading in this plan (`Finding (<date>): <function>, <file:line>, reached from <caller chain>`). The full suite stays green: the disabled tests do not run.
- [ ] **Step 5: Commit** — `test: reproduce the descriptor stall on CHEMBL439119`

### Task 33: Make the descriptors finish on CHEMBL439119

Finding (2026-12-23): `enumerate_chordless_cycles`, `src/descriptor/mordred.cpp:3107-3130` (recursing at 3125), called from `compute_component_base_ring_cycles` (3395). RDKit reaches it from `rdkit` (`rdkit.cpp:2933`) → the RingCounts group (2417) → `classify_ring_counts` (1441) → `detail::compute_symmetrized_sssr_rings` (`mordred.cpp:3858`) → `compute_global_base_ring_cycles` (3529). Mordred reaches it from `mordred` (9620) → the RingCount group (9109) → `compute_ring_count_value_sets` (3614), which does not go through `compute_symmetrized_sssr_rings`. Chord pruning alone (Step 2a) is not enough in the Debug build; also stopping at the longest cycle the ring selection can use (6 atoms here) is.

**Risk tier:** standard — descriptor algorithms whose values tests compare against references

**Depends on:** Task 32

**Resolves:** B28

**Files:**
- Modify: the routine Task 32 names (expected `src/descriptor/mordred.cpp:3107-3420`), `include/vallis/chem/descriptor/detail/mordred_intermediates.h:160-175` if the ring-set interface changes, `include/vallis/chem/descriptor/compute_context.h:136-143` (cache the symmetrized SSSR per molecule, which `rdkit.cpp` computes up to eight times), `tests/cpp/descriptor/test_slow_molecule.cpp`, `tests/cpp/descriptor/test_mordred.cpp`, `benchmarks/fingerprint/dataset.md:45-52`, `benchmarks/fingerprint/descriptor_skip.tsv`

**Mirror:** `src/descriptor/mordred.cpp:4853-4863` and `tests/cpp/descriptor/test_mordred.cpp:2953-2965` (operation budget and its test hook)

- [ ] **Step 1: Enable the failing tests**: drop the `DISABLED_` prefix from Task 32's two tests; if a bound is used, `RingSearch.BudgetExceededFailsTheRecord`: through a test hook like `MakeMordredDetourDescriptorsForTesting` with a budget of 1,000 operations, the ring search throws `vallis::chem::descriptor::ComputeError` (or the descriptor error type the sources already throw) naming the ring search, so a build skips the record (decision 33).
- [ ] **Step 2: Implement** in this order, stopping at the first that passes: (a) prune the DFS so it can only close chordless cycles (reject an extension that creates a chord as soon as it is added) and cache the result in `ComputeContext`; (b) if (a) still exceeds 10 s, bound the search with an operation budget of 5,000,000 that throws as Step 1 describes.
- [ ] **Step 3: Run**: `ctest --test-dir build/debug -R 'SlowMolecule|Mordred|RDKit|RingSearch' --output-on-failure` (including the `slow` label for `SlowMolecule`); expect PASS with every existing descriptor value test unchanged.
- [ ] **Step 4: Re-check the other 13 slow records**: run `benchmarks/fingerprint/build_skip_list.py` (its 30 s per-molecule timeout) over the records listed in `descriptor_skip.tsv` against this build; remove the rows that now finish, and update `dataset.md`'s note on the 240-record prefix to say what remains.
- [ ] **Step 5: Commit** — `fix: stop the ring search from enumerating every simple path`

Correction (2026-12-23), decision 33 (A descriptor that cannot finish fails its record), Task 33, from Task 32's diagnosis and review:
- Step 2 combines three parts instead of stopping at the first that passes. (a) Prune extensions that create a chord. (b) Stop at cycle length L, where L is the largest, over the ring bonds of one ring system, of the shortest cycle through that bond (one BFS per bond that leaves the bond itself out). This keeps every value: shortest cycles have no chord, once every ring bond is covered the selection accepts no longer cycle, and symmetry extras must match the size of a kept ring. A constant, a per-atom value or a value for the whole component is wrong or slower. (c) Keep the 5,000,000-operation budget for ring systems whose L is itself large, counted over the pruned and capped search. Pruning alone needs 75.8 million calls on this molecule, so (a) with (c) would reject it.
- The complete-graph fallback in `compute_component_base_ring_cycles` stays ahead of the cap and is not capped.
- The cache in `ComputeContext` serves every caller: `compute_symmetrized_sssr_rings`, Mordred's `compute_ring_count_value_sets` and `compute_framework_ratio`, and RDKit's `sssr_membership_by_atom` for the Fragments columns.
- `test_slow_molecule.cpp` keeps the 10 s limit in optimized builds (`NDEBUG`) and allows 30 s in Debug builds, where the Mordred row takes 6 to 7 s after the fix and a loaded machine could pass 10 s. It also asserts that RDKit's `RingCount` is 34.
- Step 3's regex gains `slow_molecule`, because the new executable is one ctest entry named `vallis_chem_descriptor_slow_molecule_tests`.
- Step 4 leaves `descriptor_skip.tsv` as it is. `oefp_baseline.py` and `bench_kernels.py` share it, oefp still hangs on these records, and removing rows would change the batch that recorded results compare. `dataset.md` instead lists which of the 14 records finish in vallis-chem now, with their times. `build_skip_list.py` runs oefp, so the check uses a scratch script on a Release build of vallis-chem.
- The steps after the ring search change too, because the budget does not cover them and they were quadratic in the number of rings: a macrocycle of 15 para-linked benzenes passes the budget with 32,783 rings and took minutes. The ring selection, Mordred's fused ring systems and `fMF`'s linker search now give the same results without comparing every pair of rings.
- The budget throws `std::runtime_error`, and the ring tests are in a new file, `tests/cpp/descriptor/test_ring_search.cpp`.

### Task 34: Cache descriptor Arrow export buffers

**Risk tier:** high — a lazily filled cache shared by concurrent exports

**Depends on:** Task 4

**Resolves:** B23

**Files:**
- Modify: `include/vallis/chem/descriptor/batch.h:241-268`, `include/vallis/chem/descriptor/atom_batch.h` (segment storage), `src/descriptor/batch.cpp:91-158,369-375`, `src/descriptor/atom_batch.cpp`, `src/descriptor/arrow.cpp:244-406,551-657`, `include/vallis/chem/descriptor/schema.h:102-105`, `src/descriptor/schema.cpp`, `tests/cpp/descriptor/test_arrow.cpp`, `benchmarks/results/2026-12-fingerprint-integration.md` (append a dated section)

**Interfaces:**
- Produces (decision 31): a private `ExportCache` held by `shared_ptr` inside each storage (`Batch::Storage`, and the atom and bond segment storages): per column the packed validity bitmap (absent when the column has no nulls), packed bool bits, string offsets and characters; guarded by a `std::mutex`; filled on first `ToArrow`; reset by `Append` (which already detaches shared storage). Exports pass the cache's `shared_ptr` as an owner to `export_arrow_stream`, so a stream outlives later appends.
- `Schema` computes its JSON once (at construction, or under `std::call_once`) and `table_metadata` reuses it.
- `pack_validity` packs eight flags per step from the byte-per-value validity.

**Mirror:** `tests/cpp/descriptor/test_arrow.cpp:179,193,255` (`ExportSharesTheBatchStorage`, `MissingValuesArePackedIntoValidityBitmaps`, `ExportOutlivesTheBatchAndIgnoresLaterAppends`)

- [ ] **Step 1: Write the failing tests**
  - `DescriptorArrow.RepeatedExportsShareTheirBitmaps`: two exports of an unchanged batch with nulls; the validity buffer pointers of column 0 are equal.
  - `DescriptorArrow.ConcurrentExportsShareOneCache`: 8 threads export the same unchanged batch at once; every stream's buffers are byte-identical and the bitmap pointers are equal.
  - `DescriptorArrow.AppendAfterExportRebuildsTheCache`: export, append a row with a missing value, export; the second stream has `n + 1` rows with the new null set, and the first stream still has `n` rows with its old bitmap.
  - `DescriptorArrow.PackedValidityMatchesBytewisePacking`: for lengths 0-17 and 1,000 with random validity, the packed bitmap equals a one-flag-at-a-time reference packing.
  - Repeat the cache tests for an atom batch.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement** the cache, schema JSON caching and eight-at-a-time packing; `BoolColumn` and `StringColumn` are no longer copied on export.
- [ ] **Step 4: Run** `ctest --test-dir build/debug -R 'Descriptor.*Arrow|Kallisto.*Arrow|DescriptorBatchStorage' --output-on-failure && .venv/bin/python -m pytest tests/python/descriptor -q`; expect PASS. Run the Arrow tests under the `tsan` preset from Task 18; expect no report from vallis-chem frames.
- [ ] **Step 5: Measure**: build a Release wheel (`scripts/build_python.py` as `benchmarks/results/2026-12-fingerprint-integration.md:118-126` describes) into a scratch venv, run `benchmarks/io/bench_tables.py --sdf /Users/johnss51/Data/benchmarks/chembl/chembl_37_first100k.sdf --runs 5`, reading the median of the five runs, of which only the first fills the cache. Append a dated section to the results file with the repeated-export ratio against the validity `memcpy` (target at most 2x) and the first-export time. If the repeated-export ratio exceeds 2x, report the numbers to your human partner rather than claiming the target.
- [ ] **Step 6: Commit** — `perf: cache descriptor Arrow export buffers and the schema JSON`

### Task 35: Unfolded count fingerprints from generators

**Risk tier:** standard — new virtual methods on a public interface and a new build form

**Depends on:** Task 15

**Resolves:** part of B26

**Files:**
- Modify: `include/vallis/chem/fingerprint/generator.h:21-48`, `src/fingerprint/{morgan,atom_pair}.cpp` (generator overrides), `include/vallis/chem/fingerprint/count_batch.h`, `src/fingerprint/count_batch.cpp:181-231`, `include/vallis/chem/fingerprint/detail/build.h`, `swig/fingerprint.i`, `python/vallis/chem/fingerprint/__init__.py:384-411`, `tests/cpp/fingerprint/{test_count_batch,test_from_reader}.cpp`, `tests/python/fingerprint/test_from_reader.py`

**Interfaces:**
- Produces (decision 32): `virtual CountFingerprint Generator::SparseCount(const OEChem::OEMolBase&) const` and `virtual Spec Generator::SparseCountSpec() const`, both throwing `std::logic_error("<generator name> has no unfolded count form")` by default; Morgan and atom pair override them with `morgan_sparse_count`/`atom_pair_sparse_count` and their specs. `enum class CountForm { FOLDED, UNFOLDED };` in `count_batch.h`; `static CountBatch CountBatch::FromReader(io::Reader&& reader, const Generator& generator, const BuildOptions& options = {}, CountForm form = CountForm::FOLDED)` (the existing consuming signature, `count_batch.h:66-67`, with `form` added last; tests pass `std::move(reader)`). Python: `CountBatch.from_reader(source, generator, *, unfolded=False, ...)` and `from_molecules(..., unfolded=False)`; a generator without the form raises `TypeError` naming the generator before reading.
- Task 36 adds `SparseCount64`/`SparseCount64Spec` beside these.

**Mirror:** `tests/cpp/fingerprint/test_from_reader.cpp:342`; `tests/python/fingerprint/test_from_reader.py:162`

- [ ] **Step 1: Write the failing tests**
  - `CountBatchFromReader.UnfoldedMorganRowsMatchTheFreeFunction`: each row of `CountBatch::FromReader(std::move(reader), MorganGenerator{}, {}, CountForm::UNFOLDED)` equals `morgan_sparse_count(mol)` for the same molecule; same for atom pair.
  - `CountBatchFromReader.GeneratorWithoutUnfoldedFormFailsBeforeReading`: a topological-torsion generator with `UNFOLDED` throws `std::logic_error` and the reader reports 0 records.
  - Python `test_unfolded_count_batch_matches_morgan_sparse_count` and `test_unfolded_without_the_form_raises_type_error` (Review Focus line 5).
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**; CHANGELOG (added): unfolded count batches.
- [ ] **Step 4: Run** `ctest --test-dir build/debug -R 'CountBatch' --output-on-failure && .venv/bin/python -m pytest tests/python/fingerprint -q`; expect PASS.
- [ ] **Step 5: Commit** — `feat: build unfolded Morgan and atom-pair count batches from readers`

### Task 36: `CountBatch64` for topological-torsion unfolded counts

**Risk tier:** standard — new public batch type across C++, Arrow, SWIG and Python

**Depends on:** Task 35, Task 10, Task 4

**Resolves:** part of B26

**Files:**
- Create: `include/vallis/chem/fingerprint/count_batch64.h`, `src/fingerprint/count_batch64.cpp`, `tests/cpp/fingerprint/test_count_batch64.cpp`, `tests/python/fingerprint/test_count_batch64.py`
- Modify: `include/vallis/chem/fingerprint.h:18`, `include/vallis/chem/fingerprint/generator.h`, `src/fingerprint/topological_torsion.cpp`, `include/vallis/chem/fingerprint/detail/build.h`, `src/fingerprint/arrow.cpp` (a `uint64` list column helper beside `uint32_list_column`), `CMakeLists.txt` (source list near `:328`), `swig/fingerprint.i`, `python/vallis/chem/fingerprint/__init__.py`, `tests/cpp/fingerprint/CMakeLists.txt`

**Interfaces:**
- Produces: `virtual CountFingerprint64 Generator::SparseCount64(const OEChem::OEMolBase&) const` and `virtual Spec Generator::SparseCount64Spec() const` (default throws `std::logic_error`, topological torsion overrides). `class CountBatch64` with the same public members as `CountBatch` (constructor from `Spec`, `FromFingerprints`, `FromReader(io::Reader&&, const Generator&, const BuildOptions& = {})`, `Append` overloads, `Spec`, `Size`, `SizeBits`, `EntryCount`, `RowOffset`, `RowEntryCount`, row and whole-batch index and count accessors with `std::uint64_t` indices, `Titles`, `RecordIndices`, `Identity`, `ToArrow`, `FromArrow`, `operator==`/`!=`), copy-on-write storage like `SparseBatch`'s (`sparse_batch.h:178-188`). Arrow layout: `indices` as large list of `uint64` (`"+L"` of `"L"`), `counts` as `CountBatch` writes them, plus the identity columns. Python: `fingerprint.CountBatch64` with `from_reader`, `from_molecules`, `from_fingerprints`, views, `__arrow_c_stream__` and `from_arrow`, presented through Task 12's helpers.

**Mirror:** `include/vallis/chem/fingerprint/sparse_batch.h:34-198`; `src/fingerprint/sparse_batch.cpp:186-206`; `src/fingerprint/arrow.cpp:237-265`; `swig/fingerprint.i:451-476,532-559,705-740`; `tests/cpp/fingerprint/test_sparse_batch.cpp:39`; `tests/python/fingerprint/test_views.py:102`

- [ ] **Step 1: Write the failing tests**
  - C++ `CountBatch64Test.BuildsRowsFromTopologicalTorsionCounts`: rows equal `topological_torsion_sparse_count(mol)` indices and counts; `CountBatch64Test.EmptyBatchKeepsSpecAndSingleZeroOffset`; `CountBatch64Test.ArrowRoundTripKeepsSixtyFourBitIndices` (an index above `2**32` survives `ToArrow`/`FromArrow`); `CountBatch64Test.FromReaderMatchesFromFingerprints`.
  - Python: `test_count_batch64_from_reader_matches_the_free_function`, `test_count_batch64_round_trips_through_pyarrow` (an index above `2**32` survives), `test_count_batch64_views_outlive_the_batch`.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**; add the new header to the SDK expectations if `tests/python/test_check_wheel.py` lists headers by name (it compares against the include tree, so a new header needs no list change); CHANGELOG (added).
- [ ] **Step 4: Run** `ctest --test-dir build/debug -R 'CountBatch64|FingerprintArrow' --output-on-failure && .venv/bin/python -m pytest tests/python/fingerprint tests/python/test_check_wheel.py tests/python/test_sdk.py -q`; expect PASS.
- [ ] **Step 5: Commit** — `feat: add CountBatch64 for unfolded topological-torsion counts`

Correction (2026-12-23), decision 32 (Unfolded counts), Task 36: `CountBatch` and `CountBatch64` hold their rows in one private template, `detail::CountRows<Index>` (`include/vallis/chem/fingerprint/detail/count_rows.h`, `src/fingerprint/count_rows.cpp`), instead of a second copy of `count_batch.cpp`; the user chose this after the task review. The public API is as written above. The errors for a missing form name the index width, because each generator has one width and not the other: `<generator name> has no 32-bit unfolded count form` from `SparseCount`/`SparseCountSpec`, and `... no 64-bit ...` from the `SparseCount64` pair. The generator name is the spec's `source_type`.

### Task 37: Similarity kernels for `CountBatch64`

**Risk tier:** standard — new kernel overloads in C++, SWIG and Python dispatch

**Depends on:** Task 36

**Resolves:** the rest of B26

**Files:**
- Modify: `include/vallis/chem/similarity/compare.h`, `src/similarity/compare.cpp` (beside the count kernels at `:1139,1285,1389,1565,1701,1731`), `swig/similarity.i:257-310`, `python/vallis/chem/similarity/__init__.py:249-259`, `tests/cpp/similarity/test_compare.cpp`, `tests/python/similarity/test_count_batch_kernels.py`

**Interfaces:**
- Produces: `compare`, `cdist` and `pdist` overloads (and their address forms) for `CountBatch64` with every count metric `CountBatch` supports, merging sorted `uint64` indices; mixing a `CountBatch64` with another batch type raises the same incompatibility error `CountBatch` mixing raises. Python's `_QUERY_LIBRARY_PAIRS` and `_FINGERPRINT_BATCHES` gain `CountBatch64`.

**Mirror:** `tests/python/similarity/test_count_batch_kernels.py`; `tests/cpp/similarity/test_compare.cpp`

- [ ] **Step 1: Write the failing tests**: for each count metric, `pdist` and `cdist` over a `CountBatch64` equal the same metric computed over a `CountBatch` holding the same rows with indices below `2**32` (C++ `CountBatch64Kernels.MatchCountBatchOnSmallIndices`, Python parametrized `test_count_batch64_kernels_match_count_batch`); `test_mixing_count_batch64_with_count_batch_raises`.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**
- [ ] **Step 4: Run** `ctest --test-dir build/debug -R 'Compare|CountBatch64' --output-on-failure && .venv/bin/python -m pytest tests/python/similarity -q`; expect PASS.
- [ ] **Step 5: Commit** — `feat: compare CountBatch64 rows with the count metrics`

Correction (2026-12-23), decision 32 (Unfolded counts), Task 37: `compare` also takes two `CountFingerprint64` objects, as it takes two of every other fingerprint type. The kernel bodies are templates private to `compare.cpp`, shared by both index widths.

## Stage 8: Build, CI, packaging and benchmarks

### Task 38: CMake hygiene and the oecluster benchmark

**Risk tier:** standard — build configuration

**Depends on:** none

**Resolves:** B22, B60, B65, the local-reuse half of B31

**Files:**
- Delete: `benchmarks/fingerprint/CMakeLists.txt`, `benchmarks/fingerprint/benchmark_cluster_fingerprint.cpp`, `benchmarks/fingerprint/benchmark_cluster_fingerprint.py`
- Modify: `CMakeLists.txt:30-31,97-111,681`, `swig/CMakeLists.txt:7-31`, `cmake/VallisArrow.cmake:53-136`, `README.md` (CMake options table, Arrow prefix paragraph about `:85`)

- [ ] **Step 1: Delete the benchmark** and its references (decision 3): the `VALLIS_CHEM_OECLUSTER_SOURCE_DIR` cache variable and `add_subdirectory(benchmarks/fingerprint)`. `VALLIS_CHEM_BUILD_BENCHMARKS` stays (benchmarks/io uses it).
- [ ] **Step 2: nanoflann**: replace the two `CACHE BOOL "" FORCE` sets with plain `CACHE BOOL "<doc>"` sets (no FORCE), so a parent project's earlier value wins; nanoflann's `option()` sees the cache entry under its CMP0077-OLD scope.
- [ ] **Step 3: `_build_info.py`**: after the cmake_openeye call that writes it, copy it into the source tree at configure time too when not under scikit-build (`file(COPY_FILE ... ONLY_IF_DIFFERENT)`), so a configure-only change refreshes it.
- [ ] **Step 4: Arrow local reuse**: when VallisArrow builds Arrow, write `vallis-arrow-options.txt` into the prefix holding the configure options it passed (a single sorted list, including compiler id and version and `CMAKE_OSX_DEPLOYMENT_TARGET`); reuse a prefix only when that file exists and equals the current list; otherwise rebuild and say why in a `message(STATUS ...)`.
- [ ] **Step 5: Verify**: (a) a scratch parent project (`$TMPDIR/parent/CMakeLists.txt` that sets `NANOFLANN_BUILD_TESTS ON` in the cache and adds this repository with `add_subdirectory`) configures with `NANOFLANN_BUILD_TESTS` still `ON` in its cache; (b) `cmake --preset local` after changing nothing but `VALLIS_CHEM_EXPECTED_LIB_VARS` order leaves `python/vallis/chem/_build_info.py` identical to the build-tree copy (`cmp` exits 0); (c) configuring with a different `VALLIS_ARROW_PREFIX` stamp content prints the rebuild message. Then `cmake --build --preset local && ctest --test-dir build/debug -LE slow --output-on-failure`; expect PASS.
- [ ] **Step 6: Commit** — `build: respect a parent's nanoflann options, refresh _build_info at configure, and stamp Arrow builds`

Correction (2026-12-24), Task 38 step 4: the options list leaves out paths (install prefix, compilers, build tree) and the CMake-dependent Boost.Locale hook, so build trees that share a prefix agree on it; the Arrow tag, system processor and OSX architectures are in it. Each install attempt removes the file, installs, and writes the file only when that install succeeded, all in ExternalProject's install step. A rejected prefix is rebuilt even when ExternalProject's own stamps in the build tree say it is done.

### Task 39: CI workflow fixes

**Risk tier:** high — a new validation script and workflow steps whose verdicts the release trusts

**Depends on:** Task 38

**Resolves:** B8, B32, the CI half of B31

**Files:**
- Create: `scripts/check_openeye_version.py`, `tests/python/test_check_openeye_version.py`
- Modify: `.github/workflows/build-wheels.yml:79,96,163-203,191,266,274,359,385-430,536,558`

**Interfaces:**
- Produces: `scripts/check_openeye_version.py pin <version>` exits 0 when `<version>` is a valid `2026.1` pin and 1 otherwise; `scripts/check_openeye_version.py installed <pin>` compares the installed `openeye-toolkits` version with the pin and exits 0 when their release tuples are equal after dropping trailing zeros and ignoring a local `+tag`. Standard library only (the abi3 smoke environment has no `packaging`).

**Mirror:** `tests/python/test_check_tag.py` (testing a script by subprocess)

- [ ] **Step 1: Write the failing tests**: `pin` accepts `2026.1`, `2026.1.0`, `2026.1.00`, `2026.1.0.0`, `2026.1.3`, `2026.1.3+local`; rejects `2026.2`, `2025.1`, `2026.1.x`, empty. `installed` treats `2026.1.0` and `2026.1` as equal, `2026.1.3+abc` and `2026.1.3` as equal, `2026.1.3` and `2026.1.4` as different (test the comparison function directly; the CLI path with a monkeypatched version lookup).
- [ ] **Step 2: Run, expect FAIL**; **Step 3: implement** the script.
- [ ] **Step 4: Edit the workflow**: replace the three `grep -Eq` validations and the four `re.sub` one-liners with calls to the script; add the compiler version (gcc-toolset major on Linux, `xcodebuild -version` on macOS, computed in a prior step into an output) and `MACOSX_DEPLOYMENT_TARGET` to both Arrow cache keys; add an Arrow cache step and `VALLIS_ARROW_PREFIX` to the Windows job with a key of the same shape; in the Linux job after "Test wheel", add "Check exported symbols": `python scripts/check_exported_symbols.py <site-packages>/vallis/chem/libvallis_chem.so` in `/opt/testenv`.
- [ ] **Step 5: Validate**: `.venv/bin/python -m pytest tests/python/test_check_openeye_version.py -q` passes; `actionlint .github/workflows/build-wheels.yml` reports nothing if `actionlint` is on `PATH`, otherwise `python -c "import yaml,sys; yaml.safe_load(open(sys.argv[1]))" .github/workflows/build-wheels.yml` succeeds and the lack of actionlint is reported. A real CI run happens at Task 51's gate.
- [ ] **Step 6: Commit** — `ci: compare OpenEye versions by release, salt the Arrow cache, cache Arrow on Windows, check exported symbols`

Correction (2026-12-24), Task 39 step 4: the Arrow cache keys hold the compiler's full version, not the gcc-toolset major, because the options file `VallisArrow.cmake` compares records the full version; `MACOSX_DEPLOYMENT_TARGET` is in the macOS key only, because the options file records it only on Apple.

### Task 40: Packaging: SDK headers, expected libraries, the PEGTL lint check

**Risk tier:** high — changes the lint gate (`lint_cpp.sh`) and the wheel's SDK contents that downstream builds trust

**Depends on:** Task 10

**Resolves:** B55, B57, B67

**Files:**
- Modify: `cmake/VallisChemPruneSdk.cmake`, `tests/python/test_sdk.py:71-74`, `tests/python/test_check_wheel.py:80-83`, `pyproject.toml:87-94`, `tests/python/test_build_python.py`, `scripts/lint_cpp.sh:84-101`, `README.md` ("## SDK for downstream libraries")

- [ ] **Step 1: Write the failing tests**
  - `test_sdk.py::test_sdk_withholds_unreachable_detail_headers`: none of decision 34's 12 headers is under `_sdk/include`; `health/detail/measure.h` and `select/detail/context.h` still are.
  - `test_check_wheel.py`: the expected SDK header set is the include tree minus those 12.
  - `test_build_python.py::test_expected_missing_libs_cover_every_expected_openeye_library`: every name in `VALLIS_CHEM_EXPECTED_LIB_VARS` (`swig/CMakeLists.txt:26-31`), mapped `OESZYBKI` → `liboeszybki` and so on, appears in `pyproject.toml`'s `[tool.oe-build] expected-missing-libs`.
- [ ] **Step 2: Run, expect FAIL**
- [ ] **Step 3: Implement**: the prune script removes the 12 headers from the staged SDK; add `liboeszybki`, `liboemmff`, `liboeff`, `liboesmirnoff`, `liboeamber`, `liboeam1bcc`, `liboeam1`, `liboemolpotential`, `liboeopt`; `lint_cpp.sh` also fails when `nm -C` of the parser object shows no `vallis_select_pegtl` symbol, with a message saying the object has no symbols to check; README lists which `detail/` headers ship and why.
- [ ] **Step 4: Run** `cmake --build --preset local && .venv/bin/python -m pytest tests/python/test_sdk.py tests/python/test_check_wheel.py tests/python/test_build_python.py -q && bash scripts/lint_cpp.sh`; expect PASS.
- [ ] **Step 5: Commit** — `build: withhold unreachable detail headers and list every expected OpenEye library`

Correction (2026-12-24), decision 34 (SDK withholds unreachable detail headers), Task 40: the headers the decision names are 14, not 12; the names were right. The list lives in one file that the prune script and `check_wheel.py` both read, and a test holds it to what the shipped headers, the `.i` files and vallis-bio reach.

### Task 41: Benchmark methodology

**Risk tier:** standard — creates a shared benchmark helper module; no product code

**Depends on:** Task 30, Task 21

**Resolves:** B27, B59

**Files:**
- Create: `benchmarks/_timing.py`
- Modify: `benchmarks/similarity/bench_kernels.py:47-73,132,152-157,195-198`, `benchmarks/fingerprint/bench_from_reader.py:49-75`, `benchmarks/descriptor/bench_from_reader.py:45-71`, `benchmarks/fingerprint/oefp_baseline.py:44-76`, `benchmarks/io/bench_tables.py`, `benchmarks/select/bench_predicates.py`, `benchmarks/fingerprint/dataset.md:54-60`, `benchmarks/fingerprint/fingerprint_vs_rdkit_benchmark.ipynb` (cell `06e07a4d`, markdown cells 0 and 3)

**Interfaces:**
- Produces in `benchmarks/_timing.py`: `cpu_seconds() -> float` (the identical body of the four copies) and `measure(func, *, runs: int, warmup: int = 1, count: int | None = None) -> tuple[float, int]` returning the median wall time of `runs` timed calls after `warmup` discarded calls, and the item count (from `count`, or from `func()`'s return when `count` is `None`). Each script imports it by path (`sys.path.insert(0, str(Path(__file__).resolve().parents[1]))`).

- [ ] **Step 1: Move** `cpu_seconds` and `measure` into `_timing.py`; the four scripts, `bench_tables.py` and `bench_predicates.py` use it.
- [ ] **Step 2: Fix the cdist rows** to record `n_query * n_library` in the molecules column, and rename the header column to `pairs_or_molecules` with a `#` metadata line explaining it.
- [ ] **Step 3: Notes**: `dataset.md` says the per-molecule descriptor table was measured with the RDKit and Mordred runs at the same time and that RDKit's threading ceiling is about 8x; the notebook reads `VALLIS_NB_RDKIT_SMI` (no default path; a clear error naming the variable when unset) and its markdown says the file is `Data/NCI/first_5K.smi` from an RDKit source checkout.
- [ ] **Step 4: Smoke-run** each script with `--help` and `bench_kernels.py --runs 1` on the 1k SDF (`/Users/johnss51/Data/benchmarks/chembl/chembl_37_first1k.sdf`); expect TSV output with the new column name. `ruff check benchmarks` passes.
- [ ] **Step 5: Commit** — `bench: share the timing helper with a warm-up run and count cdist pairs`

Correction (2026-12-24), Task 41: `measure` returns a named tuple of the median wall seconds, the median CPU seconds and the item count, because four of the scripts print a CPU column that a wall time and a count alone would have dropped. It also takes an optional `setup` callable that runs untimed before each call. `oefp_baseline.py` gets the same cdist count and column name as `bench_kernels.py`, since rows of the same name are meant to be compared. `cpu_seconds` returns `time.process_time()`, the same user plus system time, instead of the four copies' `getrusage` body: the `resource` module does not exist on Windows, where `bench_tables.py` and `bench_predicates.py` ran before they shared this helper.

## Stage 9: Documentation site

### Task 42: Sphinx scaffolding and the C++ API

**Risk tier:** standard — new build tooling

**Depends on:** Task 31, Task 37

**Resolves:** half of B25

**Files:**
- Create: `docs/site/conf.py`, `docs/site/index.rst`, `docs/site/getting-started/{installation,quickstart}.rst`, `docs/site/cpp-api/index.rst` (exhale root include only; generated files are ignored), `docs/site/requirements.txt`, `docs/site/Makefile`, `docs/site/.gitignore` (`_build/`, `_doxygen/`, generated `cpp-api/` files except `index.rst`)
- Modify: `README.md` (a "Documentation" section with the build command), `.gitignore` if the site's ignores need a root entry

**Interfaces:**
- Produces: `make -C docs/site html` and `make -C docs/site check` (`sphinx-build -W --keep-going`); Sphinx extensions `autodoc`, `napoleon`, `autosummary`, `viewcode`, `intersphinx` (only with `VALLIS_DOCS_ONLINE=1`), and `breathe` plus `exhale` when `doxygen` is on `PATH`, with exhale's Doxygen input `../../include/vallis/chem` (decision 37). Theme `sphinx_rtd_theme`. Requirements pinned as oefp's (`sphinx>=7.0`, `sphinx-rtd-theme>=2.0`, `breathe>=4.35`, `exhale>=0.3`, `sphinx-autodoc-typehints>=2.0`).

**Mirror:** oefp `/Users/johnss51/Development/cpp/oefp/docs/conf.py`, `docs/Makefile`, `docs/requirements.txt`

- [ ] **Step 1: Install the requirements** into the worktree `.venv` (`uv pip install -r docs/site/requirements.txt`); check `doxygen --version` (Homebrew); if it is missing, say so and build without the C++ pages.
- [ ] **Step 2: Write the scaffolding**: installation and quickstart pages drawn from README "## Install and build" and the first module examples (link to the README for the rest until Task 43).
- [ ] **Step 3: Build**: `make -C docs/site check`; expect exit 0 with no warnings, and `docs/site/_build/html/cpp-api/library_root.html` present when doxygen is available.
- [ ] **Step 4: Commit** — `docs: add a Sphinx site with the C++ API reference`

Correction (2026-12-24), decision 37 (Docs site lives in `docs/site/`), Task 42: the C++ pages leave out `detail/` headers, `detail` namespaces and private nested types, which are internal. A Doxygen input filter (`docs/site/doxygen_filter.py`, tested by `tests/python/test_docs_filter.py`) turns the headers' `:param:` fields into Doxygen commands, so that both comment styles render, and `conf.py` repairs two faults in the pages exhale writes. Six headers get comment corrections.

### Task 43: Python API pages for every module

**Risk tier:** low — documentation pages

**Depends on:** Task 42

**Resolves:** the rest of B25

**Files:**
- Create: `docs/site/python/index.rst` and one page per module: `io.rst`, `health.rst`, `select.rst`, `annotation.rst`, `fingerprint.rst`, `descriptor.rst`, `similarity.rst`, `build.rst` (`BuildError`, build options), `tables.rst`
- Modify: `docs/site/index.rst` (toctree)

- [ ] **Step 1: Write each page**: a short usage section adapted from the README's module section (README `## io` :178, `## health` :300, `## fingerprint` :428, `## descriptor` :553, `## similarity` :733, `## Tables` :826, `## select` :897, `## annotation` :1215), then `.. automodule:: vallis.chem.<module>` with `:members:` and `:undoc-members:` off.
- [ ] **Step 2: Build** `make -C docs/site check`; expect exit 0. Fix docstring markup that Sphinx warns about in the docstring itself (reStructuredText), not by suppressing the warning.
- [ ] **Step 3: Render check**: `grep -c 'class="py class"' docs/site/_build/html/python/*.html` shows at least one documented class on every module page whose module defines classes.
- [ ] **Step 4: Commit** — `docs: add Python API pages for every vallis.chem module`

Correction (2026-12-24), Task 43: with `:undoc-members:` off, a class without a docstring would be missing from its page, and 28 public classes had none, `descriptor.Batch` and `descriptor.Calculator` among them. The task gives them class docstrings in `swig/*.i`. Annotation's `*Vector` containers stay off the pages, and so do methods without a docstring. It also rewraps the quoted error messages in six headers that rendered as broken paragraphs in the C++ pages.

## Stage 10: Every alternate location in 3D

### Task 44: 3dmol-js-gui loads every alternate location on request

**Risk tier:** standard — viewer loading options in another repository

**Depends on:** none

**Resolves:** part of B3

**Repository:** `/Users/johnss51/Development/web/3dmol-js-gui` (default branch `master`; the checkout is on `feat/host-api`, which this task leaves alone). Precondition: `git merge-base --is-ancestor 2bb887b master` (the commit cnotebook's submodule pins); if it fails, stop and ask which base to use. Create branch `alt-loc-option` from `master` in a worktree (`git worktree add ../3dmol-js-gui-alt-loc -b alt-loc-option master`) so `feat/host-api` stays checked out.

**Files:**
- Modify: `src/viewer.js:317-357` (`fetchPDB`, `loadModelData`), `src/main.js:1749-1761` (`loadInitEntry`), `src/loading/structure-loader.js:159,176`, `tests/structure-loader.test.js`, `tests/viewer.test.js`, `CHANGELOG.md` if the repository keeps one

**Interfaces:**
- Produces: `loadModelData(data, format, { ..., allAltLocs = false })`; when true, both `addModel` and `addModelsAsFrames` receive `{ keepH: true, assignBonds: true, altLoc: '*' }`. `loadInitEntry` forwards `allAltLocs: Boolean(entry.all_alt_locs)`. Task 45 writes the `all_alt_locs` payload key.

**Mirror:** `tests/structure-loader.test.js:84` (asserting `loadModelData` call arguments); the `frames` option's plumbing

- [ ] **Step 1: Write the failing tests**: `loadModelData` with `allAltLocs: true` calls `addModel` with options containing `altLoc: '*'`; without it, the options have no `altLoc`; the same for `frames: true` with `addModelsAsFrames`; `loadInitEntry` with `all_alt_locs: true` passes `allAltLocs: true`. Run `npm test`; expect FAIL.
- [ ] **Step 2: Implement**; **Step 3: run** `npm test` and `npm run build`; expect PASS and a build.
- [ ] **Step 4: Bump** with vrzn (`vrzn bump minor -y`, 0.4.0 → 0.5.0) and commit — `feat: load every alternate location when allAltLocs is set`

Correction (2026-12-24), Task 44: the precondition fails. 2bb887b is on `feat/host-api`, 16 commits ahead of where `master` left it, and `master` has neither the `frames` option nor version 0.4.0. The human partner chose to branch `alt-loc-option` from 2bb887b, not from `master`; `feat/host-api` and `master` stay as they are.

### Task 45: cnotebook passes the alternate-location option

**Risk tier:** standard — viewer payload in another repository

**Depends on:** Task 44

**Resolves:** part of B3

**Repository:** `/Users/johnss51/Development/python/cnotebook`, branch `all-alt-locs` from `master`. Use the repository's own `.venv` (create it with `uv venv` and install the dev dependencies its `pyproject.toml` lists if absent).

**Files:**
- Modify: `vendor/3dmol-js-gui` (submodule pointer), `cnotebook/core/static/3dmol-gui.js` (rebuilt), `cnotebook/core/moldata.py:9`, `cnotebook/core/viewer3d.py:50-60`, `cnotebook/c3d/c3d.py:190-223,992`, `tests/test_core_viewer3d.py`, `tests/test_c3d.py`

**Interfaces:**
- Produces: `MoleculeData.all_alt_locs: bool = False`; the per-entry payload key `all_alt_locs`; `C3D.add_molecule(..., all_alt_locs: bool = False)` and the same keyword on `add_design_unit` and `add_conformers`. Task 47 calls `add_molecule(..., all_alt_locs=True)`.

**Mirror:** `tests/test_core_viewer3d.py:54` (`test_every_payload_molecule_carries_the_frames_flag`); `tests/test_c3d.py` frames tests near `:2355-2370`

- [ ] **Step 1: Point the submodule** at Task 44's commit: `git -C vendor/3dmol-js-gui fetch /Users/johnss51/Development/web/3dmol-js-gui-alt-loc alt-loc-option` then `invoke update-gui --ref <that sha>`.
- [ ] **Step 2: Write the failing tests**: `test_every_payload_molecule_carries_the_all_alt_locs_flag` (default `False`); `test_add_molecule_sets_all_alt_locs` (the payload entry has `all_alt_locs: True`). Run `.venv/bin/python -m pytest tests/ -q`; expect FAIL.
- [ ] **Step 3: Implement**; **Step 4: run** `invoke test` (pytest and `npm test`); expect PASS.
- [ ] **Step 5: Bump** `vrzn bump minor -y` (5.2.0 → 5.3.0), commit — `feat: draw every alternate location on request`

Correction (2026-12-24), Task 45: `add_conformers` does not get the keyword. It always writes SDF, which has no alternate locations, so the option would do nothing there. The payload key is written for every entry all the same. The repository's virtual environment is `venv/`, not `.venv`, which its `.gitignore` does not cover.

### Task 46: Gate: publish 3dmol-js-gui 0.5.0 and cnotebook 5.3.0

**Risk tier:** high — publishing to GitHub and PyPI

**Depends on:** Task 45

**Unknown:** how cnotebook releases reach PyPI (PyPI has 4.0.0-5.2.0, the newest git tag is v3.1.3); validate via asking your human partner in Step 1; before Step 3.

- [ ] **Step 1: Stop and ask** your human partner for approval, showing both branches' `git log --oneline master..` and the version numbers, and asking how cnotebook is published. Do nothing further without an explicit yes.
- [ ] **Step 2: With approval**: in 3dmol-js-gui merge `alt-loc-option` into `master` locally, push `master` and a `v0.5.0` tag; remove the `3dmol-js-gui-alt-loc` worktree. In cnotebook, merge `all-alt-locs` into `master` locally and push.
- [ ] **Step 3: Publish** cnotebook 5.3.0 the way your human partner said; confirm with `pip index versions cnotebook` (or the PyPI JSON API) that 5.3.0 is listed.

Correction (2026-12-24), Task 46: `alt-loc-option` starts from 2bb887b on `feat/host-api` (Task 44), so merging it into `master` also brings the 16 host API commits. Step 1 asks how to publish the viewer commit: merge everything into `master`, or push only the branch that cnotebook's submodule pins. `master` also has e555cb9, which the branch lacks. The changelog heading of 0.5.0 gets the publishing date. cnotebook's `master` holds other unreleased changes, which 5.3.0 would publish too; Step 1 says so.

### Task 47: Draw findings on every alternate location in `show_3d`

**Risk tier:** standard — health view behaviour

**Depends on:** Task 46

**Resolves:** B3

**Files:**
- Modify: `python/vallis/chem/health/view.py:171-296`, `pyproject.toml:33` (`view = ["cnotebook>=5.3"]`), `tests/python/health/test_view.py:178-215`, `CHANGELOG.md`

**Mirror:** `tests/python/health/test_view.py:178` (`test_alternate_locations`)

- [ ] **Step 1: Install** cnotebook 5.3.0 into the worktree `.venv` (`uv pip install "cnotebook>=5.3"`).
- [ ] **Step 2: Change the test** `test_alternate_locations` (1A6M GLU 4 CB in A and B): no warning is issued and both `("CB","A")` and `("CB","B")` are coloured; `test_alternate_location_mismatch_is_not_drawn` keeps its behaviour for an alt loc absent from the file. Run; expect FAIL.
- [ ] **Step 3: Implement**: `show_3d` passes `all_alt_locs=True` to cnotebook and drops the `ref.alt_loc not in ("", "A")` exclusion and its comment (`view.py:227-240`).
- [ ] **Step 4: Run** `.venv/bin/python -m pytest tests/python/health/test_view.py -q`; expect PASS.
- [ ] **Step 5: Commit** — `feat: draw health findings on every alternate location in 3D`

## Stage 11: Release preparation and vallis-bio

### Task 48: Prepare vallis-chem 0.5.0

**Risk tier:** standard — version bump and full verification

**Depends on:** Task 1, Task 2, Task 3, Task 4, Task 5, Task 6, Task 7, Task 8, Task 9, Task 10, Task 11, Task 12, Task 13, Task 14, Task 15, Task 16, Task 17, Task 18, Task 19, Task 20, Task 21, Task 22, Task 23, Task 24, Task 25, Task 26, Task 27, Task 28, Task 29, Task 30, Task 31, Task 32, Task 33, Task 34, Task 35, Task 36, Task 37, Task 38, Task 39, Task 40, Task 41, Task 42, Task 43, Task 47

**Resolves:** B12 (vallis-bio already made the health renames on its `main`, commits `60ef145`, `1a64d11`, `e0c31c1`)

**Files:**
- Modify: the files `vrzn.toml` lists, `CHANGELOG.md`, `BACKLOG.md`

- [ ] **Step 1: Bump** `vrzn bump minor -y` (0.4.0 → 0.5.0); retitle `## 0.5.0 (unreleased)` to `## 0.5.0` with a two-sentence introduction naming the breaking changes; delete B12.
- [ ] **Step 2: Verify everything**: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure` (including `slow`), `.venv/bin/python -m pytest tests/python -q`, `bash scripts/lint_cpp.sh`, `ruff check python tests scripts benchmarks`, `mypy --python-executable .venv/bin/python python/vallis/chem`; then a release wheel with `scripts/build_python.py` and `python scripts/check_wheel.py <wheel>`. All pass; report any failure with its output instead of continuing.
- [ ] **Step 3: Confirm** `BACKLOG.md` holds only B4, B5 and B62 (removed by Tasks 49 and 56).
- [ ] **Step 4: Commit** — `chore: bump version to 0.5.0`

Correction (2026-12-24), decision 4 (Breaking renames ship as 0.5.0), Task 48: the release is 0.7.0. While this plan ran, vallis-chem 0.5.0 was published from other work, `main` moved to 0.7.0 (bcc9f9b, 56 commits ahead of this branch, neither tagged nor published), and `main` merged this branch through Task 31 (705a6be; merge base 1678db5). The human partner chose to put the rest of this branch into 0.7.0. The task's steps are now:

- Step 0: merge `main` into `backlog-sweep` with a merge commit. `git merge-tree` reports conflicts in nine files: `.github/workflows/build-wheels.yml`, `BACKLOG.md`, `CHANGELOG.md`, `README.md`, `THIRD_PARTY_NOTICES.txt`, `include/vallis/chem/annotation/target.h`, `pyproject.toml`, `scripts/lint_cpp.sh`, `swig/CMakeLists.txt`. Both sides' changes are kept. Where `main` moved code that this branch changed after 1678db5 (`ResidueKey` and `residue_order` to `hierarchy/residue_key.h`, the aligner and residue codes to `detail/sequence/`), the branch's change is made in the new place.
- `CHANGELOG.md`: this branch's entries from Tasks 32 to 47 go into the 0.7.0 section, under its headings and its introduction; `main`'s wording stands for the entries of Tasks 1 to 31; there is no 0.5.0 (unreleased) section left.
- `BACKLOG.md`: every entry this plan resolved is gone, every entry `main` added since 1678db5 stays (they are for a later plan), and B12 is deleted. Step 3 therefore checks for B4, B5, B62, the entries this branch added, and `main`'s newer entries.
- No version bump: every file `vrzn.toml` lists says 0.7.0.
- Decision 34 (SDK withholds unreachable detail headers): the withheld list is computed again for the merged tree and for the headers vallis-bio's `main` (bf263cf) includes, which now cover `detail/sequence/*.h` and `geometry/neighbor_grid.h`. It holds 15 headers, `grid/detail/map_io_helpers.h` being the new one.
- Decision 37 (Docs site lives in `docs/site/`): the site gets Python pages for `desalt`, `geometry`, `grid` and `hierarchy`, like those of the other modules, and the new C++ headers are in the C++ API.
- Step 4 commits: the merge, then the follow-up changes. No `chore: bump version` commit.

### Task 49: vallis-bio's wheel check message and the cross-package alias cache

**Risk tier:** standard — tests and a script in another repository

**Depends on:** Task 48

**Resolves:** B4, B5

**Repository:** `/Users/johnss51/Development/cpp/vallis-bio`, branch `vallis-chem-0.5` from `main` (`e0c31c1`). Build it against the vallis-chem worktree's editable install, as vallis-bio's README describes.

**Unknown:** whether a cached `libvallis_bio` resolves `libvallis_chem` when the two packages' cache keys differ; validate via Step 2's test; before Task 50. If it fails, stop: the fix is a vallis-chem patch in `_openeye_runtime.py` (`_copy_package_shared_sidecars`, `:457`), a plan conflict to raise with your human partner before Task 51.

**Files:**
- Modify (vallis-bio): `scripts/check_wheel.py:155`, `tests/python/test_check_wheel.py:107-111`; Create: `tests/python/test_runtime_alias_cache.py`
- Modify (vallis-chem worktree): `BACKLOG.md` (delete B4 and B5 once this task passes)

**Mirror:** vallis-chem `scripts/check_wheel.py:193-195` and `tests/python/test_check_wheel.py:162-174`; vallis-chem `tests/python/test_runtime_alias_cache.py` (about `:122-134`)

- [ ] **Step 1: Wheel check**: collapse the configparser error with `" ".join(str(error).split())`; update `test_malformed_entry_points_is_one_problem` to the collapsed text and add `test_malformed_entry_points_prints_one_line`. Run `.venv/bin/python -m pytest tests/python/test_check_wheel.py -q`; expect PASS after the change.
- [ ] **Step 2: Alias-cache test** `test_drifted_openeye_names_load_bio_through_its_own_cache_key`: copy the built vallis-chem and vallis-bio extensions and libraries to a temporary tree, rename the OpenEye dependencies of `libvallis_bio` only to a drifted version (so vallis-chem's key and vallis-bio's key differ), set `XDG_CACHE_HOME`, import `vallis.bio` in a subprocess; assert the import succeeds and `vallis.bio._health_ext` loaded from `$XDG_CACHE_HOME/vallis/openeye-libs/<bio key>/`. Mark `slow`.
- [ ] **Step 3: Run** on this machine (macOS); record pass or fail in the task report.
- [ ] **Step 4: Commit** (vallis-bio) — `test: cover a cached libvallis_bio whose cache key differs from vallis-chem's`; (vallis-chem worktree) `docs: close the vallis-bio wheel-check and alias-cache entries`

Correction (2026-12-24), Task 49: vallis-bio's `main` is at bf263cf, version 0.5.0, and requires `vallis-chem==0.7.0`; another session works in its `.worktrees/protein-toolkit`. The branch is `backlog-sweep`, in a worktree `.worktrees/backlog-sweep` from `main`, built against the vallis-chem worktree. The malformed-entry-point message is at `scripts/check_wheel.py:169-170` and its test at `tests/python/test_check_wheel.py:155`.

Correction (2026-12-24), Task 49: Step 2's test fails with unmodified code when only vallis-bio's OpenEye names have drifted: its cached extensions need a `libvallis_chem` that is already loaded, and `import vallis.chem` loads none unless vallis-chem uses its own cache. The human partner chose the fix in vallis-bio: `vallis/bio/__init__.py` imports `vallis.chem._health_ext` before it calls `prepare`, so vallis-chem's own library is in the process first. vallis-chem's `_openeye_runtime.py` does not change. vallis-bio's `CHANGELOG.md` gets a line under 0.5.0.

### Task 50: vallis-bio builds against vallis-chem 0.5.0

**Risk tier:** standard — dependency pin and API adaptation in another repository

**Depends on:** Task 49

**Repository:** vallis-bio, branch `vallis-chem-0.5`

**Files:**
- Modify: `pyproject.toml:2,27` (`vallis-chem==0.5.0`), `.github/workflows/build-wheels.yml` (the 0.4.0 pins), `swig/annotation.i` and any vallis-bio Python or test that calls vallis-chem annotation names Task 31 renamed, `CHANGELOG.md`, the files `vrzn.toml` lists

- [ ] **Step 1: Pin** 0.5.0 everywhere vallis-bio names 0.4.0; rebuild against the vallis-chem worktree.
- [ ] **Step 2: Adapt**: vallis-bio's `annotation.i` `%import`s vallis-chem's, so the undercase rename may now apply to vallis-bio's own annotation classes; keep vallis-bio's Python names whatever its own convention says (its `health.i` shows it) and fix every call to a renamed vallis-chem name. `git grep -nE "\.(Find|ForResidue|ForAtom|OfKind|WithTag|Annotations)\("` in `python/` and `tests/python/` returns nothing.
- [ ] **Step 3: Run** vallis-bio's full C++ and Python suites (its README's commands); expect PASS.
- [ ] **Step 4: Bump** `vrzn bump minor -y` (0.3.0 → 0.4.0), CHANGELOG entry, commit — `build: build against vallis-chem 0.5.0`

Correction (2026-12-24), Task 50: vallis-bio's `main` already requires `vallis-chem==0.7.0`, has adapted to the renamed annotation methods and is at 0.5.0, which is not published. Steps 1, 2 and 4 are dropped: no new requirement, no version bump. The task is to build vallis-bio `backlog-sweep` against the merged vallis-chem 0.7.0 with its withheld headers left out of the SDK, run both of vallis-bio's suites, check the SWIG output for warnings 302 and 314 (a renamed name that clashes is dropped), and commit only what a failure makes necessary, with a line under 0.5.0 in vallis-bio's `CHANGELOG.md` when users see it.

Correction (2026-12-24), Task 50: `main` moved again after Task 48: 72d4be5 merges `maestro-port` (the Maestro reader and writer in `io`), still at 0.7.0. The task starts with Step 0 in the vallis-chem worktree: merge `main` into `backlog-sweep` again and bring what Task 48 covered up to date for the new files: the withheld header list, the docs site (a page or section for `vallis.chem.io.maestro`), and the lists that name modules, headers or `.i` files. vallis-bio is then built against that tree. vallis-bio's `README.md` table of moved maptitude headers says that `vallis/chem/grid/detail/map_io_helpers.h` is not in the SDK.

Correction (2026-12-24), Task 50: the review and the Codex gate found defects in the Maestro code that `main` brought in: damaged gzip input read without an error, `WriterConfig`'s default owner ignored, partial charges lost on a round trip. `maestro-port` fixes these three in commits `main` lacks. The human partner chose to merge that branch (e458927) into `backlog-sweep` for 0.7.0, and to leave three others in `BACKLOG.md`: the writer ignores the tag flags, a sink's `Close` only warns when the final flush fails, and an allocation failure in a reader thread ends the process.

## Stage 12: Release gate

### Task 51: Gate: release vallis-chem 0.5.0 and vallis-bio 0.4.0

**Risk tier:** high — pushing, tagging and publishing

**Depends on:** Task 50

**Unknown:** how vallis-chem and vallis-bio wheels reach PyPI (vallis-chem 0.1.0 was published; `build-wheels.yml` builds and uploads artifacts but has no publish step); validate via asking your human partner in Step 1; before Step 4.

- [ ] **Step 1: Stop and ask** for approval, showing `git log --oneline main..backlog-sweep | wc -l`, the CHANGELOG 0.5.0 section, Task 34's measured export ratio, and vallis-bio's branch log. Ask how the wheels are published. Do nothing further without an explicit yes.
- [ ] **Step 2: CI run**: push `backlog-sweep` and dispatch `build-wheels.yml` on it (`gh workflow run build-wheels.yml --ref backlog-sweep`, as `scott-arne`, checking `gh api user --jq .login` first); watch with `gh run watch <id> --exit-status`. On failure, stop and report the failing job's log; fixes go in new commits on the branch and the run repeats.
- [ ] **Step 3: Merge**: finish the branch with hyperpowers:finishing-a-development-branch (merge `backlog-sweep` into `main` locally), push `main`, tag `v0.5.0`, push the tag, and watch the tag's wheel run to green.
- [ ] **Step 4: Publish vallis-chem 0.5.0** as your human partner said; confirm with the PyPI JSON API that `vallis-chem` 0.5.0 is listed and `pip download vallis-chem==0.5.0 --no-deps` succeeds.
- [ ] **Step 5: vallis-bio**: only after Step 4 is confirmed, merge `vallis-chem-0.5` into its `main` locally, push `main` (which also pushes the three unpushed health-rename commits), tag `v0.4.0`, push the tag, watch its wheel run, publish as your human partner said, and confirm `vallis-bio` 0.4.0 on PyPI.

Correction (2026-12-24), decision 6 (Downstream stage and release gate), Task 51: the releases are vallis-chem 0.7.0 (tag `v0.7.0`) and vallis-bio 0.5.0 (tag `v0.5.0`, branch `backlog-sweep`). Pushing vallis-chem's `main` also pushes the commits other sessions merged into it, and pushing vallis-bio's `main` pushes 35 of theirs; Step 1 says so. Before Step 3, look again whether either `main` moved or its version was published.

Correction (2026-12-24), Task 51: the human partner approved releasing both packages once everything passes, with the wheels of each tag's workflow run uploaded by twine. The final whole-branch review and the Codex final gate over both repositories run before Step 2, not after Task 56, so that nothing is published before they pass. Stop and ask if either `main` moves again or the workflow shows a problem that cannot be fixed on the branch.

Correction (2026-12-26), Task 51: another session merged vallis-chem 0.8.0 and vallis-bio 0.6.0 into the two `main` branches before the tags. On the human partner's decision, `v0.7.0` tags vallis-chem's `4ad5b85` and `v0.5.0` tags vallis-bio's `9c1d3f2`, the branch commits whose wheel runs passed, and the branches were merged into `main` afterwards. The tag workflow publishes to PyPI itself; nothing is uploaded with twine.

## Stage 13: oeselect consumers

Each task replaces oeselect with `vallis.chem.select` (Python) or `vallis::chem::select` (C++) using the rename tables in vallis-chem's `docs/hyperpowers/specs/2026-12-17-select-port-design.md` (C++ `:127-147`, Python `:155-204`), depends on `vallis-chem>=0.5.0` from PyPI, and commits on a new branch `vallis-chem-select` in its repository. Pushing is offered at the end of each task, not done.

Correction (2026-12-24), Tasks 52 to 55: read `0.5.0` as `0.7.0` in every requirement and in `find_package(VallisChem ...)`, for the reason given at Task 48.

### Task 52: chimerax-oeselect

**Risk tier:** standard — dependency swap in a ChimeraX bundle

**Depends on:** Task 51

**Repository:** `/Users/johnss51/Development/chimera/chimerax-oeselect`, from `master`. Precondition: `pyproject.toml` has an uncommitted `[tool.pyright]` block and this task edits that file; stop and ask your human partner to commit or drop it first.

**Files:**
- Modify: `pyproject.toml` (`dependencies`: `vallis-chem>=0.5.0` instead of `oeselect`), `src/engine.py:26-29`, `src/cmd.py:77-81`, `tests/conftest.py:4`, `tests/test_engine.py`, `README.md` if it names oeselect

- [ ] **Step 1: Change the tests first**: `tests/conftest.py` skips on `importorskip("vallis.chem.select")`; `test_engine.py` imports nothing from oeselect. Run `invoke test`; expect FAIL (engine still imports oeselect).
- [ ] **Step 2: Port** `import oeselect` / `oeselect.select(...)` to `from vallis.chem import select` / `select.select(...)` (spec Python table), the import check and its message in `cmd.py`.
- [ ] **Step 3: Run** `invoke install` then `invoke test`; expect PASS. `git grep -n oeselect` returns only CHANGELOG history.
- [ ] **Step 4: Commit** — `build: use vallis.chem.select instead of oeselect`

Correction (2026-12-27), Task 52: the bundle also goes from 0.1.0 to 0.2.0. ChimeraX installs a bundle of an unchanged version with `--no-deps`, so `invoke install` over an existing 0.1.0 did not fetch vallis-chem. `oeselect` stays in the repository as the ChimeraX command and bundle name, so `git grep` still finds it.

### Task 53: orion-ternary-complex-prep

**Risk tier:** standard — dependency swap in an Orion package

**Depends on:** Task 51

**Repository:** `/Users/johnss51/Development/orion/orion-ternary-complex-prep`, from `master`.

**Unknown:** whether the Orion image's `openeye-toolkits` is at least 2026.1 (vallis-chem's floor); validate via the version `manifest.json` or `orion-requirements.txt` pins, or by asking your human partner if neither pins it; before Step 2.

**Files:**
- Modify (in `/Users/johnss51/Development/orion/orion-ternary-complex-prep/`): `orion-ternary-complex-prep/orion-requirements.txt` (`vallis-chem>=0.5.0` instead of `oeselect`), `orion_ternary_complex_prep/prepare.py:10,58`, `orion-ternary-complex-prep/README.md:216`, `orion-ternary-complex-prep/mypy.ini` (the first path segment names the repository)

- [ ] **Step 1: Write the failing test** in `tests/` (mirror the existing pytest files): `test_prepare_uses_vallis_select` — `prepare` builds its residue predicate from `vallis.chem.select.HasResidueName` and selects the expected residues of a small complex from the repository's test data. Run `python -m pytest tests -q`; expect FAIL.
- [ ] **Step 2: Port** `from oeselect import OEHasResidueName` → `from vallis.chem.select import HasResidueName`; update README and the mypy override.
- [ ] **Step 3: Run** `python -m pytest tests -q` and `python setup.py test-cubes`; expect PASS.
- [ ] **Step 4: Commit** — `build: use vallis.chem.select instead of oeselect`

Correction (2026-12-26), Task 53: the Unknown is settled. Neither file pins `openeye-toolkits`, and oeselect 1.4.1, which the unpinned requirement installs today, already requires `openeye-toolkits>=2026.1`, as vallis-chem 0.7.0 does, so the swap does not raise the floor. The same holds for Task 54.

Correction (2026-12-27), Task 53: Step 3 cannot fully pass. `tests/floe_tests/test_ternary_complex_prep.py` fails on `master` too, because the floe script has no main block and two of its input files were never committed, and `test-cubes` runs that test as well. The check is that every other test passes and that this one fails the same way before and after.

### Task 54: posit-bms

**Risk tier:** standard — dependency swap with one unmapped name

**Depends on:** Task 51

**Repository:** `/Users/johnss51/Development/orion/posit-bms`, from `master`. Its nine untracked files and directories stay untouched and unstaged.

**Unknown:** what `get_residue_selector_set` (imported at `posit_bms/cubes/optimize.py:2`, used at `:93`) was meant to return; it exists in no oeselect release. Validate via reading its call site: if it is called with a molecule and a selection string and its result is used as a set of residue selectors, it maps to `vallis.chem.select.selector_set(mol, selection)`; otherwise ask your human partner; before Step 2.

**Files:**
- Modify (in `/Users/johnss51/Development/orion/posit-bms/`): `posit-bms/orion-requirements.txt`, `posit-bms/environment.yml` (`vallis-chem>=0.5.0` instead of `oeselect`), `posit_bms/cubes/optimize.py:2,77,93` (the first path segment names the repository)

- [ ] **Step 1: Write the failing test** in `tests/` (the untracked directory is the user's; create `tests/test_optimize_selection.py` only if `tests/` is tracked, otherwise ask where tests belong): the selection step in `optimize.py` returns the expected residues for a small protein from vallis-chem's `tests/data`.
- [ ] **Step 2: Port** `OESelect` → `select.Select`, `get_residue_selector_set` per the Unknown's resolution.
- [ ] **Step 3: Run** the test and `python setup.py test-cubes`; expect PASS.
- [ ] **Step 4: Commit** — `build: use vallis.chem.select instead of oeselect`

Correction (2026-12-26), Task 54: `get_residue_selector_set` maps to `select.str_selector_set(mol, selection)`, not `selector_set`. Its results go to `OEProteinFlexOptions.SetResidueID`, which takes a string and raises `TypeError` for a `Selector`.

Correction (2026-12-27), Task 54: the selection branch of `optimize.py` also calls `du.GetComponents(du, du_mol, ...)`, which raises `TypeError`; the port corrects the call, because the branch and its test cannot run otherwise. `Select` needs a molecule, so `begin` validates the string with `select.parse` and keeps the string.

### Task 55: oeifd

**Risk tier:** high — switches the OpenEye link mode of a C++ project and ports 29 files

**Depends on:** Task 51

**Repository:** `/Users/johnss51/Development/cpp/oeifd`, from `master`. Precondition: the working tree is clean (today `feat/m4b2a-ff-fixes` has 9 modified files, two of which use oeselect); if not, stop and ask your human partner to commit or merge that work first. Never stash it.

**Files:**
- Modify: `CMakeLists.txt:47-53,100,172`, `benchmarks/probes/CMakeLists.txt:13`, `CMakePresets.json` (every preset `OPENEYE_USE_SHARED=ON`), the 29 files that use `OESel::` or oeselect headers (`src/FlexibleReceptorImpl.h`, `src/flex/ResidueGeometry.{cpp,h}`, `src/scoring/ReceptorModel.{cpp,h}`, `src/search/HydrogenRebuild.{cpp,h}`, `src/search/TrimmedReceptor.{cpp,h}`, `src/site/FlexSelection.{cpp,h}`, `src/site/SiteBox.cpp`, `src/site/Target.cpp`, `src/site/Target.h`, `benchmarks/probes/deep_clash_pairs.cpp`, and the 15 tests under `tests/cpp/` listed by `git grep -l "OESel::\|oeselect"`), `pyproject.toml` (Python dependency `vallis-chem>=0.5.0` for the SDK)

**Interfaces:**
- oeifd finds vallis-chem with `find_package(VallisChem 0.5.0 CONFIG)` from the `_sdk` of the vallis-chem wheel installed in oeifd's `.venv` (vallis-bio's `CMakeLists.txt:116` is the pattern), linking `VallisChem::vallis_chem` (use the target name vallis-bio links) instead of `$<BUILD_INTERFACE:oeselect>`.

**Mirror:** vallis-bio `CMakeLists.txt:100-130` (finding the SDK from the installed wheel)

- [ ] **Step 1: Baseline**: on `master`, build the `debug` preset and run `ctest --test-dir build-debug -LE accuracy --output-on-failure` and `ctest --test-dir build-debug -L accuracy --output-on-failure`; save both summaries.
- [ ] **Step 2: Shared OpenEye**: set `OPENEYE_USE_SHARED=ON` in every preset; rebuild; the same two runs give the same results. Commit — `build: link OpenEye as shared libraries in every preset`.
- [ ] **Step 3: Port**: replace the FetchContent dependency and the `FETCHCONTENT_SOURCE_DIR_OESELECT` user-preset note with `find_package(VallisChem ...)`; port each file through the C++ rename table (namespace `OESel::` → `vallis::chem::select::`, headers `oeselect/...` → `vallis/chem/select...`, class and function names per the table). `git grep -n "OESel::\|oeselect"` returns nothing outside history files.
- [ ] **Step 4: Run** both ctest runs and `PYTHONPATH=python .venv/bin/python -m pytest tests/python`; results equal Step 1's.
- [ ] **Step 5: Commit** — `build: use vallis::chem::select instead of oeselect`

Correction (2026-12-27), Task 55: the floor is 0.7.0, and `pyproject.toml` pins `vallis-chem==0.7.0` rather than a floor, because the module is ABI-bound to the `libvallis_chem` it was built against and vallis-chem's CMake config is ExactVersion; vallis-bio pins the same way. The task also makes the configure reject a non-shared OpenEye for every build, not only Python builds, and removes the Linux static link-order block that then becomes unreachable. The work runs in a worktree, because the oeifd checkout is on another session's branch.

### Task 56: Close the oeselect migration entry

**Risk tier:** high — merges into `main` and deletes a branch

**Depends on:** Task 52, Task 53, Task 54, Task 55

**Resolves:** B62

**Repository:** vallis-chem, branch `backlog-close` from `main` (after Task 51's merge).

- [ ] **Step 1: Delete B62** from `BACKLOG.md`, leaving the `# Backlog` heading; confirm no other entry remains.
- [ ] **Step 2: Commit** — `docs: close the oeselect migration entry`; merge `backlog-close` into `main` locally and delete the branch; offer to push `main` and the four consumer branches.
