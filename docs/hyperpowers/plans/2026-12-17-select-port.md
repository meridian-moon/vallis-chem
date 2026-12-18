# Select Port Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-17-select-port-design.md`

**Goal:** Move oeselect 1.4.1 (`9245651`) into vallis-chem as `vallis::chem::select` / `vallis.chem.select`, with OE prefixes dropped and behavior unchanged, so oeselect can be archived.

**Architecture:** The C++ compiles into `libvallis_chem` with PEGTL 3.2.7 (in its own namespace) and nanoflann 1.5.5 linked privately; evaluation internals sit in `select::detail`. A SWIG extension `_select_ext` wraps the public headers, and the Python package `vallis.chem.select` re-exports it and adds four thin adapter classes that subclass `oechem.OEUnaryAtomPred` so OpenEye functions accept them. `OEAtomBondSet` results are handed to Python through a shared pointer-swap out-typemap in `swig/openeye_typemaps.i`.

**Tech Stack:** C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye Toolkits (shared, from the `openeye-toolkits` wheel), PEGTL 3.2.7, nanoflann 1.5.5, GoogleTest, pytest.

## Global Constraints

- Work happens in the worktree `.worktrees/select-port` on branch `select-port`, created from `main` at or after the commit carrying this plan.
- C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, cmake-openeye v1.3.0, OpenEye linked as shared libraries from the `openeye-toolkits` wheel.
- `select` compiles into the one shared library `libvallis_chem`; its SWIG extension `_select_ext` and proxy `_select.py` sit in `python/vallis/chem/` beside the others.
- Python environment: the worktree's own project-local `.venv`; nothing is installed into a global environment.
- oeselect (`/Users/johnss51/Development/cpp/oeselect`, commit `9245651`, version 1.4.1) is read only from a `git archive` export of `9245651`; its checkout, including its uncommitted `pyproject.toml` change, stays untouched apart from the archive note commit in Task 9.
- Naming (spec, "Naming"): `OESel` becomes `vallis::chem::select`; `OESelection`, `OESelect`, `OEResidueSelector`, `OEHasResidueName`, `OEHasAtomNameAdvanced` become `Selection`, `Select`, `ResidueSelector`, `HasResidueName`, `HasAtomName`; `Selector`, `selector_set`, `parse_selector_set`, `mol_to_selector_set`, `str_selector_set`, `get_selector_string`, `atom_bond_set`, `SelectionError`, `Tagger`, `ComponentFlag`, `Predicate`, `PredicateType` keep their names; `Context`, `SpatialIndex`, `parse_selection`, `glob_match` and the 36 concrete predicate classes move to `select::detail`. C++ methods keep their PascalCase names. Include guards are `VALLIS_SELECT_*`. Header and source file names are snake_case.
- Python: `select.i` applies `%rename("%(undercase)s", %$isfunction, %$ismember)`; classes stay PascalCase. The adapters keep OpenEye's protocol names `__call__` and `CreateCopy`.
- `vallis.chem.select.__all__` is exactly `["Selection", "Select", "ResidueSelector", "HasResidueName", "HasAtomName", "Selector", "PredicateType", "select", "count", "parse", "selector_set", "parse_selector_set", "mol_to_selector_set", "str_selector_set", "get_selector_string", "atom_bond_set"]`.
- `PredicateType` attributes, in C++ declaration order: `AND OR NOT XOR NAME RESN RESI CHAIN ELEM INDEX ID ALT B_FACTOR FRAGMENT SECONDARY_STRUCTURE PROTEIN LIGAND WATER SOLVENT ORGANIC BACKBONE METAL CAPPING HEAVY HYDROGEN POLAR_HYDROGEN NONPOLAR_HYDROGEN BY_RES BY_CHAIN AROUND EXPAND BEYOND HELIX SHEET TURN LOOP ALL_MATCH NO_MATCH` (38).
- Parse failures reach Python as `ValueError`; other C++ exceptions as `RuntimeError`. `SelectionError` is not a Python name.
- PEGTL is fetched at tag `3.2.7`, nanoflann at tag `v1.5.5`, both shallow, both linked PRIVATE. `src/select/parser.cpp` alone is compiled with `TAO_PEGTL_NAMESPACE=vallis_select_pegtl`.
- Tooling: clang-format and clang-tidy cover `include/vallis/chem/select.h`, `include/vallis/chem/select`, `src/select`, `tests/cpp/select`; ruff and mypy cover all Python.
- A stage's tests pass when, after `bash scripts/migration/run_tests.sh . build/debug`, this exits 0: `python3 scripts/migration/check_manifest.py --baseline docs/migration/baseline-oeio.tsv --baseline docs/migration/baseline-oehealth.tsv --baseline docs/migration/baseline-oeselect.tsv --disposition docs/migration/disposition.tsv --repo chem --through-stage <N> --results build/debug/results`.
- Correction (2026-12-17): the spec's acceptance check uses `--through-stage 5`, but `check_manifest.py` accepts stages 1-4 only (`STAGES = range(1, 5)`, `scripts/migration/check_manifest.py:74`). oeselect's disposition rows use stage 3 for C++ tests and stage 4 for Python tests, and the final check uses `--through-stage 4`.
- Correction (2026-12-17): the spec moves `tests/assets/9Q03.cif` to `tests/data/`. No oeselect test reads it (no test file names it or any `.cif` path), so it is not imported.
- Every commit passes `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` with `hits: 0` and carries no attribution lines.
- Minor review findings go to `BACKLOG.md` unless the fix is one line.
- **Merge-expected files:** `CMakeLists.txt`, `pyproject.toml`, `BACKLOG.md`, `docs/migration/disposition.tsv`

## Review Focus

- A `Select` adapter used after the caller drops its last reference to the molecule (`pred = Select(mol, "all"); del mol; list(pred)`): the adapter keeps the molecule alive and iteration works (Task 6).
- An adapter combined through OpenEye's own predicate combinators (`oechem.OEAndAtom(Select(mol, "protein"), HasAtomName("CA"))`, `oechem.OENotAtom(ResidueSelector(...))`): counts match the selection language's `and`/`not` (Task 6). Correction (2026-12-18): the combinators keep references to the Python originals and never call `CreateCopy`. The copy path is `mol.GetAtoms(<adapter created inline>)`, which copies the predicate into the iterator; a test per adapter collects garbage before iterating and checks the count, so no crash when the original is gone (Task 6).
- A `Selection` taken from `Select.get_selection()` after the `Select` is collected: still valid and prints the same canonical form (Task 5).
- An empty or whitespace-only selection string: `select(mol, "")` returns every atom index and `parse("").is_empty()` is true; `select(mol, "   ")` raises `ValueError`, as oeselect does (Task 6). Correction (2026-12-18): this line first expected whitespace to select all; oeselect raises on it (`src/Parser.cpp:284,1166` at 9245651), and the spec ports behavior unchanged.
- A non-OpenEye object passed as the molecule (`select("not a mol", "all")`, `Select(None, "all")`): `TypeError`, not a crash (Task 6).

## Grounding

- Header style and namespace: `include/vallis/chem/MolHealth/assessment.h:1-12` (`#ifndef VALLIS_MOLHEALTH_*` guard, includes, `namespace Vallis::MolHealth {`); the new code uses `namespace vallis::chem::select`, as the fingerprint spec's layout does.
- C++ test shape: `tests/cpp/MolHealth/test_context.cpp:1-30` (gtest include, project headers, test namespace, `TEST(...)`); per-module test target: `tests/cpp/MolHealth/CMakeLists.txt:1-47` (executable, data-dir definition, `GTest::gtest_main`, `gtest_discover_tests`).
- Module sources and per-source properties: `CMakeLists.txt:130-200` (`VALLIS_CHEM_MODULES`, `VALLIS_CHEM_<Module>_SOURCES`), `CMakeLists.txt:236-241` (`set_property(SOURCE ... APPEND PROPERTY ...)` on one module's sources); private link deps: `CMakeLists.txt:249-262`; `FetchContent` dependencies: `CMakeLists.txt:36-66`.
- SDK staging and wheel install rules: `CMakeLists.txt:339-363` (copy list line 351, `add_dependencies` line 363), `CMakeLists.txt:407-421` (`PATTERN "_MolHealth.py" EXCLUDE` line 417).
- SWIG module per extension: `swig/CMakeLists.txt:56-104` (`openeye_add_swig_module`, `OUTPUT_NAME _<Module>_ext`, `install(TARGETS ...)` line 92, proxy `foreach` line 96).
- SWIG interface shape: `swig/MolHealth.i:1-51` (module line, typemaps include, exception mapping at 34-44, version include at 51); `%ignore` at `swig/MolHealth.i:67-69`; copy-returning typemap macro at `swig/MolHealth.i:93-106`.
- Pointer-swap return helper and its out-typemap: `swig/openeye_typemaps.i:226-289` (`_vallis_wrap_as_oe_grid`, SWIG type-name check), `swig/openeye_typemaps.i:437-441`; OpenEye forward declarations: `swig/openeye_typemaps.i:17-63`. oeselect's unchecked version: oeselect `swig/oeselect.i:210-243`.
- Rejection tests for the helper: `tests/python/MolIO/test_handoff.py:333-378` (subprocess that replaces the OpenEye class, asserts the printed exception).
- Python re-export of a SWIG proxy: `python/vallis/chem/MolHealth/__init__.py:1-45`; extension preparation: `python/vallis/chem/__init__.py:18`.
- Adapter mechanism to port: oeselect `python/oeselect/__init__.py:588-840` (`_get_lazy_openeye_predicate_type`, the four adapter classes).
- Packaging lists: `pyproject.toml:50` (`build.targets`), `pyproject.toml:117-122` (ruff `extend-exclude`), `pyproject.toml:147-165` (mypy `exclude` and generated-module override); `python/pyproject.toml:28-33` (`packages`); `.gitignore:211-213`; `.clang-tidy:20` (`HeaderFilterRegex`).
- Wheel and SDK checks: `scripts/check_wheel.py:35-44` (`_NON_BINARY`), `scripts/check_wheel.py:97` (extension patterns); `tests/python/test_check_wheel.py:25-33`; `tests/python/test_sdk.py:66-72`; lint directories `scripts/lint_cpp.sh:24-27`.
- Third-party notices: `THIRD_PARTY_NOTICES.txt:1-14`, licence files in `LICENSES/`.
- Migration manifests: `docs/migration/baseline-oeio.tsv:1-3`, `docs/migration/disposition.tsv:1-3`, `scripts/migration/check_manifest.py:51-57` (invocation), `scripts/migration/run_tests.sh:55-74` (results layout).
- Checklist for a new module: `README.md:476-505` ("Adding a module").
- `%rename("%(undercase)s", ...)`: none: no `.i` file on `main` uses it yet (the fingerprint-integration branch introduces it).

---

## Stage 1: Baseline

### Task 1: Worktree environment, oeselect baseline and disposition rows

**Risk tier:** high — writes the baseline and disposition records that `check_manifest.py`, and so every later stage check, trusts

**Depends on:** none

**Files:**
- Create: `docs/migration/baseline-oeselect.tsv`
- Modify: `docs/migration/disposition.tsv` (append rows)

**Interfaces:**
- Produces: `docs/migration/baseline-oeselect.tsv` (columns `source test_id outcome`, `source` = `oeselect`); one `disposition.tsv` row per oeselect test with `source` = `oeselect`, `destination` = `chem` or `removed`, `stage` 3 (C++) or 4 (Python).

- [ ] **Step 1: Set up the worktree**

Create the worktree with hyperpowers:using-git-worktrees (`.worktrees/select-port`, branch `select-port`). In it: `uv venv --python 3.12`; `uv pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple`; `uv pip install pytest pytest-reportlog click rich rich-click`. Copy the main checkout's gitignored `CMakeUserPresets.json` into the worktree unchanged. Then `cmake --preset local && cmake --build --preset local && uv pip install --config-settings editable_mode=compat -e python/`.
Expected: `ctest --test-dir build/debug --output-on-failure` and `.venv/bin/python -m pytest tests/python -q` pass, and `bash scripts/migration/run_tests.sh . build/debug` followed by the stage check (Global Constraints) with only the oeio and oehealth baselines and `--through-stage 4` exits 0.

- [ ] **Step 2: Build oeselect at `9245651` in a throwaway directory**

`D=$(mktemp -d)`; `git -C /Users/johnss51/Development/cpp/oeselect archive 9245651 | tar -x -C "$D"`. Python: `uv venv --python 3.12 "$D/.venv"`, install `openeye-toolkits>=2026.1` from OpenEye's index and `pytest pytest-reportlog` into it, then `uv pip install --python "$D/.venv/bin/python" "$D"`. C++: `cmake -S "$D" -B "$D/build" -DCMAKE_BUILD_TYPE=Release -DOESELECT_BUILD_PYTHON=OFF -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits` and `cmake --build "$D/build"`.
Expected: `"$D/build/tests/cpp/oeselect_tests"` exists. If configure fails, follow the export's own `README.md`; do not touch the oeselect checkout.

- [ ] **Step 3: Record the baseline**

Run: `PYTHON="$D/.venv/bin/python" bash scripts/migration/run_tests.sh "$D" "$D/build"` then `python3 scripts/migration/check_manifest.py --emit-baseline oeselect --results "$D/build/results" > docs/migration/baseline-oeselect.tsv`
Expected: 198 GoogleTest rows (182 `test_selection.cpp`, 11 `test_spatial_index.cpp`, 5 `test_glob_match.cpp`) plus one row per pytest node in `test_oeselect.py`, `test_package_imports.py` and `test_build_python.py`. Any `failed` or `error` row gets a `BACKLOG.md` line.

- [ ] **Step 4: Append the disposition rows**

One row per baseline row, columns `source old_test_id destination new_test_ids stage reason`:
- C++ (`stage` 3, `destination` `chem`): the ID is unchanged except that test names apply the C++ rename table: `SelectionTest.OESelectMatchesAllAtoms` → `SelectionTest.SelectMatchesAllAtoms`, `AtomPropertyTest.SelectorSetFromOESelect` → `AtomPropertyTest.SelectorSetFromSelect`. Suite names do not change.
- `tests/python/test_oeselect.py::<Class>::<test>` (`stage` 4, `chem`) → `tests/python/select/test_select.py::<NewClass>::<newtest>` with classes `TestOESelection`→`TestSelection`, `TestSelect`→`TestSelectFunction`, `TestOESelect`→`TestSelect`, `TestOEResidueSelector`→`TestResidueSelector`, others unchanged; and methods `test_oeselect_call`→`test_select_call`, `test_oeselect_with_getatoms`→`test_select_with_getatoms`, `test_oeselect_with_oecount`→`test_select_with_oecount`, `test_oeselect_iter`→`test_select_iter`, `test_oeselect_residue_info`→`test_select_residue_info`, `test_oeselect_sele_property`→`test_select_get_selection`, `test_oeselect_repr`→`test_select_repr`, `test_selector_set_from_oeselect`→`test_selector_set_from_select`, `test_atom_bond_set_from_oeselect`→`test_atom_bond_set_from_select`, others unchanged.
- `tests/python/test_oeselect.py::test_generated_module_version_matches_package`: `removed`, reason `the module version is vallis.chem.__version__, which the vallis-chem package tests cover`.
- `tests/python/test_package_imports.py::test_import_does_not_load_openeye_runtime_modules` (`stage` 4, `chem`) → `tests/python/select/test_imports.py::test_import_does_not_load_openeye_runtime_modules`; its four other tests: `removed`, reason `exercises oeselect's own OpenEye runtime loader; vallis-chem's tests/python/test_runtime*.py cover the loader vallis.chem uses`.
- Every `tests/python/test_build_python.py` test: `removed`, reason `tests oeselect's build script, which is not kept`.

- [ ] **Step 5: Check the rows parse**

Run the stage check with all three baselines and `--through-stage 2`.
Expected: exit 0 (stage 3 and 4 rows are not yet due; no `undisposed`, `duplicate`, `invalid` or `unknown` lines).

- [ ] **Step 6: Commit**

```bash
git add docs/migration/baseline-oeselect.tsv docs/migration/disposition.tsv BACKLOG.md
git commit -m "test: record the oeselect baseline and its disposition"
```

## Stage 2: Import

### Task 2: Copy oeselect's files to their new paths unchanged

**Risk tier:** low — mechanical copy with no content change; nothing new is compiled

**Depends on:** Task 1

**Files (source in the `$D` export → destination; contents unchanged):**
- `include/oeselect/oeselect.h` → `include/vallis/chem/select.h`
- `include/oeselect/{Selection,Selector,ResidueSelector,CustomPredicates,AtomBondSet,Predicate,Tagger,Error}.h` → `include/vallis/chem/select/{selection,select,residue_selector,custom_predicates,atom_bond_set,predicate,tagger,error}.h`
- `include/oeselect/{Context,SpatialIndex,Parser}.h` → `include/vallis/chem/select/detail/{context,spatial_index,parser}.h`; `src/glob_match.h` → `include/vallis/chem/select/detail/glob_match.h`
- `include/oeselect/predicates/<Name>.h` (8 files) → `include/vallis/chem/select/detail/predicates/<snake_case>.h` (`AtomPropertyPredicates.h` → `atom_property_predicates.h`, and so on)
- `src/<Name>.cpp` (10 files) → `src/select/<snake_case>.cpp` (`Selector.cpp` → `select.cpp`, `ResidueSelector.cpp` → `residue_selector.cpp`, `SpatialIndex.cpp` → `spatial_index.cpp`, `CustomPredicates.cpp` → `custom_predicates.cpp`, `AtomBondSet.cpp` → `atom_bond_set.cpp`, the rest lowercased)
- `swig/oeselect.i` → `swig/select.i`; `python/oeselect/__init__.py` → `python/vallis/chem/select/__init__.py`
- `tests/cpp/{test_selection,test_spatial_index,test_glob_match}.cpp` → `tests/cpp/select/`
- `tests/python/test_oeselect.py` → `tests/python/select/test_select.py`; `tests/python/test_package_imports.py` → `tests/python/select/test_imports.py`
- Create: `tests/python/select/conftest.py`
- Not imported: `tests/cpp/test_main.cpp`, `tests/python/test_build_python.py`, `tests/assets/9Q03.cif`, and everything the spec's "Out of scope" lists.

**Interfaces:**
- Produces: the file paths above, which Tasks 3-6 edit in place.

- [ ] **Step 1: Copy the files**

Copy each file with `cp` from `$D` (re-export `9245651` if `$D` is gone) to its destination.

- [ ] **Step 2: Keep pytest from collecting the unported tests**

`tests/python/select/conftest.py` sets `collect_ignore = ["test_select.py", "test_imports.py"]` with a comment that Task 6 removes it once the tests are ported.

- [ ] **Step 3: Check nothing else changed**

Run: `cmake --build --preset local && .venv/bin/python -m pytest tests/python -q`
Expected: build and tests unchanged from Task 1 (no `select` source is in any target yet).

- [ ] **Step 4: Commit**

```bash
git add include/vallis/chem/select.h include/vallis/chem/select src/select swig/select.i python/vallis/chem/select tests/cpp/select tests/python/select
git commit -m "chore: import oeselect@9245651 unchanged"
```

The commit body names `oeselect@9245651` (version 1.4.1) and says the files are unchanged copies at their new paths.

## Stage 3: C++

### Task 3: Rename the C++ into `vallis::chem::select` and build it

**Risk tier:** standard — multi-file integration: renames, a new private dependency pair, a per-source namespace define and a new test executable

**Depends on:** Task 2

**Files:**
- Modify: every file under `include/vallis/chem/select.h`, `include/vallis/chem/select/`, `src/select/`, `tests/cpp/select/`
- Modify: `CMakeLists.txt` (FetchContent for PEGTL and nanoflann beside `CMakeLists.txt:36-66`; `select` in `VALLIS_CHEM_MODULES` and a `VALLIS_CHEM_select_SOURCES` list beside `CMakeLists.txt:170-193`; per-source compile definition on `src/select/parser.cpp`; PRIVATE `taocpp::pegtl nanoflann::nanoflann` in `CMakeLists.txt:249-262`)
- Create: `tests/cpp/select/CMakeLists.txt`
- Modify: `tests/cpp/CMakeLists.txt` (`add_subdirectory(select)`)

**Interfaces:**
- Produces (public C++, namespace `vallis::chem::select`, umbrella `<vallis/chem/select.h>`):
  - `class Selection` (`selection.h`): `static Selection Parse(const std::string&)`, `std::string ToCanonical() const`, `bool ContainsPredicate(PredicateType) const`, `const Predicate& Root() const`, `bool IsEmpty() const`; copyable.
  - `class Select : public OESystem::OEUnaryPredicate<OEChem::OEAtomBase>` (`select.h`): `Select(OEChem::OEMolBase&, const Selection&)`, `Select(OEChem::OEMolBase&, const std::string&)`, `bool operator()(const OEChem::OEAtomBase&) const`, `CreateCopy() const`, `const Selection& GetSelection() const`, `const OEChem::OEMolBase& GetMol() const`.
  - `struct Selector`, `class ResidueSelector`, `parse_selector_set`, `mol_to_selector_set`, `selector_set` (three overloads), `str_selector_set`, `get_selector_string` (`residue_selector.h`); `class HasResidueName`, `class HasAtomName` (`custom_predicates.h`), constructor `(const std::string&, bool case_sensitive = false, bool whitespace = false)`; `OEChem::OEAtomBondSet atom_bond_set(...)` three overloads by value (`atom_bond_set.h`); `class Predicate`, `enum class PredicateType` (`predicate.h`); `class Tagger`, `enum class ComponentFlag` (`tagger.h`); `class SelectionError` (`error.h`).
  - `select::detail`: `Context`, `SpatialIndex`, `Predicate::Ptr parse_selection(const std::string&)`, `glob_match`, the predicate classes. `Predicate::Evaluate(detail::Context&, const OEChem::OEAtomBase&) const`.
  - Test executable `vallis_chem_select_tests`; compile definition `VALLIS_SELECT_TEST_DATA_DIR`.

**Mirror:** `tests/cpp/MolHealth/CMakeLists.txt:1-47` for the test target; `CMakeLists.txt:236-241` for a property set on one module's sources.

- [ ] **Step 1: Rename the tests first**

In `tests/cpp/select/*.cpp`: includes become `<vallis/chem/select.h>`, `<vallis/chem/select/detail/spatial_index.h>`, `<vallis/chem/select/detail/glob_match.h>`; `OESel::` becomes `vallis::chem::select::` (or a `using namespace` in the test's own namespace), detail types are qualified `detail::`; class names follow the rename table; the two test names listed in Task 1 Step 4 are renamed. Assertions do not change.

- [ ] **Step 2: Add the test target and see it fail to build**

`tests/cpp/select/CMakeLists.txt` defines `vallis_chem_select_tests` from the three files with `VALLIS_SELECT_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"`, links `vallis_chem GTest::gtest_main`, calls `gtest_discover_tests(vallis_chem_select_tests)`; `tests/cpp/CMakeLists.txt` adds `add_subdirectory(select)`.
Run: `cmake --preset local && cmake --build --preset local --target vallis_chem_select_tests`
Expected: FAIL (headers `vallis/chem/select.h` still include `oeselect/...` and declare `OESel`).

- [ ] **Step 3: Rename headers and sources**

Namespace `OESel` → `vallis::chem::select`, detail types into `namespace detail` inside it, class renames per the table, includes rewritten to the new paths, guards `OESELECT_*` → `VALLIS_SELECT_*` (for example `VALLIS_SELECT_SELECTION_H`, `VALLIS_SELECT_DETAIL_CONTEXT_H`). The umbrella drops the `OESELECT_VERSION_*` macros and includes `vallis/chem/MolIO/version.h`. Doc comments and `@code` examples use the new names. `HasAtomName`'s comment says the namespace keeps it apart from OEChem's `OEHasAtomName`. Headers declare no namespace-scope variables other than `constexpr` or `inline` ones: the Windows build exports symbols through `WINDOWS_EXPORT_ALL_SYMBOLS`, which does not export data (spec, "Windows").

- [ ] **Step 4: Add the dependencies and the PEGTL namespace**

FetchContent `pegtl` (`https://github.com/taocpp/PEGTL.git`, tag `3.2.7`) and `nanoflann` (`https://github.com/jlblancoc/nanoflann.git`, tag `v1.5.5`), both `GIT_SHALLOW TRUE`, as oeselect's `CMakeLists.txt:43-57` does; link both PRIVATE to `vallis_chem`. `set_source_files_properties(src/select/parser.cpp PROPERTIES COMPILE_DEFINITIONS TAO_PEGTL_NAMESPACE=vallis_select_pegtl)` (or `set_property(SOURCE ... APPEND PROPERTY COMPILE_DEFINITIONS ...)`), with a comment that gemmi bundles PEGTL 2.8.3 in `tao::pegtl` and reads the macro differently, so it must not be target-wide. `parser.cpp` replaces `namespace pegtl = tao::pegtl;` with `namespace pegtl = TAO_PEGTL_NAMESPACE;` and adds `static_assert(TAO_PEGTL_VERSION_MAJOR == 3, ...)`.

- [ ] **Step 5: Build and run the C++ tests**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R 'GlobMatch|SpatialIndexTest|SelectionTest|AtomProperty|AtomType|Capping|Component|Distance|ElemTest|Expansion|MacroSyntax|SecondaryStructure|TaggerTest|AtomBondSetTest' --output-on-failure`
Expected: 198 tests run, outcomes as in `baseline-oeselect.tsv`.

- [ ] **Step 6: Check PEGTL 3 stayed out of `tao::pegtl`**

Assumption: PEGTL 3.2.7 places all its declarations in `TAO_PEGTL_NAMESPACE` when defined, validate via this step, before Task 4.
Run: `nm -C "$(find build/debug -name 'parser.cpp.o' -path '*select*')" | grep -c 'tao::pegtl'`
Expected: `0`, and `grep -c vallis_select_pegtl` on the same output is non-zero. If `tao::pegtl` symbols remain, stop and report: the spec's PEGTL decision needs revisiting.

- [ ] **Step 7: Run the stage check**

Run the stage check (Global Constraints) with `--through-stage 3`.
Expected: exit 0.

- [ ] **Step 8: Commit**

```bash
git add CMakeLists.txt include/vallis/chem/select.h include/vallis/chem/select src/select tests/cpp/CMakeLists.txt tests/cpp/select
git commit -m "feat: build oeselect's C++ as vallis::chem::select"
```

### Task 4: Lint the select C++

**Risk tier:** high — changes `scripts/lint_cpp.sh`, whose exit status Task 10's acceptance trusts, and clang-tidy fixes can change behavior in ported code

**Depends on:** Task 3

**Files:**
- Modify: `scripts/lint_cpp.sh:24-27` (add `include/vallis/chem/select.h include/vallis/chem/select src/select tests/cpp/select`), `.clang-tidy:20` (add `select` to the three alternations in `HeaderFilterRegex`)
- Modify: files under the select directories, for findings only

**Interfaces:**
- Produces: `scripts/lint_cpp.sh <build-dir>` also fails when `parser.cpp`'s object file contains a `tao::pegtl` symbol.

- [ ] **Step 1: Extend the lint script and see it report**

Add the directories, and a check after clang-tidy: find the object file for `src/select/parser.cpp` under `<build-dir>`, run `nm -C`, and set `status=1` with `error: PEGTL 3 symbols in tao::pegtl (see CMakeLists.txt)` if any line contains `tao::pegtl`; exit 2 with an error if the object file is not found.
Run: `bash scripts/lint_cpp.sh build/debug`
Expected: clang-format and clang-tidy findings in the select files; the PEGTL check passes.

- [ ] **Step 2: Fix the findings**

Run `clang-format -i` over the select files; fix clang-tidy findings by hand without changing behavior. A check that conflicts with the ported code's design gets a `NOLINT(<check>)` with a reason, not a config change.

- [ ] **Step 3: Verify**

Run: `bash scripts/lint_cpp.sh build/debug && cmake --build --preset local && ctest --test-dir build/debug --output-on-failure`
Expected: lint exits 0; all tests pass with baseline outcomes.

- [ ] **Step 4: Commit**

```bash
git add scripts/lint_cpp.sh .clang-tidy include/vallis/chem/select.h include/vallis/chem/select src/select tests/cpp/select
git commit -m "style: lint the select module"
```

## Stage 4: SWIG and Python

### Task 5: SWIG extension `_select_ext` and the shared `OEAtomBondSet` helper

**Risk tier:** high — C pointer-swap code into OpenEye's SWIG objects, where a mistake double-frees or crashes the interpreter

**Depends on:** Task 3

**Files:**
- Modify: `swig/select.i` (rewrite), `swig/openeye_typemaps.i` (forward declaration in the `OEChem` block at lines 17-63; helper beside `_vallis_wrap_as_oe_grid`; out-typemap beside lines 437-441), `swig/CMakeLists.txt` (module block after `_MolHealth`'s)
- Modify: `python/vallis/chem/__init__.py:18` (`"_select_ext"` in the `_prepare` list; docstring names `vallis.chem.select`), `python/pyproject.toml:28-33` (`"vallis.chem.select"`), `pyproject.toml` (ruff `extend-exclude` and mypy `exclude`/override for `_select.py` / `vallis.chem._select`), `.gitignore` (`python/vallis/chem/_select.py` beside line 213)
- Modify: `python/vallis/chem/select/__init__.py` (temporary: a docstring-only module until Task 6, so the package imports)
- Test: `tests/python/select/test_bindings.py`

**Interfaces:**
- Consumes: Task 3's C++ API.
- Produces, in `vallis.chem._select`: classes `Selection` (`parse`, `to_canonical`, `contains_predicate`, `is_empty`, `__repr__` `Selection('<canonical>')`, `__str__`), `Select` (`__call__(atom) -> bool`, `get_selection() -> Selection` returning a copy), `ResidueSelector`, `HasResidueName`, `HasAtomName` (each `__call__(atom) -> bool`, copy constructor), `Selector` (fields `name`, `residue_number`, `chain`, `insert_code`; `from_atom`, `from_residue`, `from_string`, `to_string`, comparisons, `__repr__` `Selector('<str>')`, `__str__`, `__hash__`); templates `UnsignedIntVector`, `SelectorSet`, `StringSet`; constants `PredicateType_<NAME>` for the 38 names; functions `parse_selector_set`, `mol_to_selector_set`, `selector_set` (overloads on `(mol, Selection)`, `(mol, str)`, `(Select)`), `str_selector_set`, `get_selector_string`, `_select_indices(mol, str) -> UnsignedIntVector`, `_select_count(mol, str) -> int`, `_atom_bond_set_from_string(mol, str)`, `_atom_bond_set_from_selection(mol, Selection)`, `_atom_bond_set_from_select(Select)`, each returning `openeye.oechem.OEAtomBondSet`.
- Produces, in `swig/openeye_typemaps.i`: `static PyObject* _vallis_wrap_as_oe_atombondset(OEChem::OEAtomBondSet*)` with type name `"_p_OEChem__OEAtomBondSet"`, and `%typemap(out) OEChem::OEAtomBondSet*`.
- Produces: `Select.CreateCopy`, `Selection.Root`, `Select.GetMol`, `Predicate`, `Tagger`, `ComponentFlag`, `SelectionError`, the public `atom_bond_set` overloads and everything in `detail` are not wrapped.

**Mirror:** `swig/MolHealth.i:1-106` for module shape, exception mapping, `%ignore` and the copy-returning typemap; `swig/openeye_typemaps.i:226-289` for the helper; `tests/python/MolIO/test_handoff.py:333-378` for the rejection tests.

- [ ] **Step 1: Write the failing binding tests**

`tests/python/select/test_bindings.py`, each test importing inside its body, using a small fixture molecule built from SMILES with residue info (copy the `protein_mol` fixture from `tests/python/select/test_select.py:32-60`):

```python
def test_atom_bond_set_from_string_is_native(protein_mol):
    from openeye import oechem
    from vallis.chem import _select
    abset = _select._atom_bond_set_from_string(protein_mol, "resn ALA")
    assert isinstance(abset, oechem.OEAtomBondSet)
    assert abset.NumAtoms() == 5      # the ALA atoms in protein_mol
    assert abset.NumBonds() == 4      # bonds with both ends in ALA

def test_atom_bond_set_from_selection_and_select_agree(protein_mol): ...
    # all three helpers give the same atom and bond counts for "resn GLY"

def test_get_selection_outlives_select(protein_mol):
    import gc
    from vallis.chem import _select
    s = _select.Select(protein_mol, "name CA")
    sele = s.get_selection()
    del s; gc.collect()
    assert sele.to_canonical() == "name CA"

def test_parse_error_is_value_error():
    import pytest
    from vallis.chem import _select
    with pytest.raises(ValueError):
        _select.Selection.parse("name CA and (")

def test_unwrapped_names_absent():
    from vallis.chem import _select
    for name in ("SelectionError", "Tagger", "Predicate", "atom_bond_set"):
        assert not hasattr(_select, name)
    assert not hasattr(_select.Selection, "root")
    assert not hasattr(_select.Select, "create_copy")
```

Plus three subprocess tests shaped like `test_handoff.py:333-378`, replacing `oechem.OEAtomBondSet` in the child and calling `_select._atom_bond_set_from_string(mol, "all")`: `this = object()` prints `TypeError OpenEye object's 'this' is not a SWIG pointer`; a class without `this` prints `AttributeError` and `'this'`; `oechem.OEGraphMol` as the replacement prints `TypeError OpenEye object's 'this' is not an OEAtomBondSet`.

- [ ] **Step 2: Run to see them fail**

Run: `.venv/bin/python -m pytest tests/python/select/test_bindings.py -v`
Expected: FAIL (`vallis.chem._select` does not exist).

- [ ] **Step 3: Add the shared helper**

In `openeye_typemaps.i`: `class OEAtomBondSet;` in the `OEChem` forward-declaration block; `_VALLIS_OE_ATOM_BOND_SET_SWIG_NAME = "_p_OEChem__OEAtomBondSet"` and `_vallis_wrap_as_oe_atombondset`, following `_vallis_wrap_as_oe_grid` step for step (import `openeye.oechem`, look up `OEAtomBondSet` per call, `_vallis_is_swig_pointer` check, SWIG type-name check, delete the replaced pointer, swap) with the same error messages, `OEScalarGrid` replaced by `OEAtomBondSet`; the out-typemap calls it and `SWIG_fail`s on NULL. The comment names the test file that fails if OpenEye renames the type.

- [ ] **Step 4: Write `swig/select.i`**

`%module(package="vallis.chem") _select`; a `%{ ... %}` compilation block, as at `swig/MolHealth.i:5-13`, holding `#include "vallis/chem/select.h"`, `<oechem.h>`, `<stdexcept>`, `<string>`, `<vector>` (SWIG's `%include` only parses declarations; this block makes them visible to the compiler of the generated wrapper and of the `%inline` helpers); `%include "openeye_typemaps.i"`; std typemaps; `%exception` mapping `vallis::chem::select::SelectionError` to `SWIG_ValueError`, other `std::exception` to `SWIG_RuntimeError`; `%include "vallis/chem/MolIO/version.h"`; `%rename("%(undercase)s", %$isfunction, %$ismember);`; `%rename(__call__)` for the four classes' `operator()`; `%warnfilter(401)` for the four classes; the `%ignore`s listed in Interfaces; a copy-returning `%typemap(out) const vallis::chem::select::Selection&` (the `swig/MolHealth.i:93-97` pattern); the three templates; `%include` of `predicate.h` (for `PredicateType`), `selection.h`, `select.h`, `residue_selector.h`, `custom_predicates.h`, `atom_bond_set.h`; the five helpers from oeselect `swig/oeselect.i:246-299`, defined in one `%inline %{ ... %}` block so SWIG both compiles and wraps them (oeselect put the bodies in `%{ %}` and repeated the declarations at `swig/oeselect.i:635-657`; a body in `%{ %}` alone is not wrapped). Their exact signatures: `std::vector<unsigned int> _select_indices(OEChem::OEMolBase& mol, const std::string& selection)`, `unsigned int _select_count(OEChem::OEMolBase& mol, const std::string& selection)`, `OEChem::OEAtomBondSet* _atom_bond_set_from_string(OEChem::OEMolBase& mol, const std::string& selection)`, `OEChem::OEAtomBondSet* _atom_bond_set_from_selection(OEChem::OEMolBase& mol, const vallis::chem::select::Selection& selection)`, `OEChem::OEAtomBondSet* _atom_bond_set_from_select(const vallis::chem::select::Select& select)`. They are renamed `EvaluateSelection` → `_select_indices`, `CountSelection` → `_select_count`, `AtomBondSetFromString`/`FromSelection`/`FromSelect` → `_atom_bond_set_from_string`/`_from_selection`/`_from_select`, with their bodies on the new names; the `%extend` blocks from oeselect `swig/oeselect.i:662-698`, with `Selection` and `Select` reprs reading `Selection('...')`/`Select('...')` and calling the renamed `to_canonical()`/`get_selection()`/`to_string()` methods. oeselect's module-level `%pythoncode` (its `select`, `count` and adapters, from line 700 on) is not carried: the package in Task 6 defines those.

- [ ] **Step 5: Build the extension and the editable entries**

`swig/CMakeLists.txt`: `openeye_add_swig_module(NAME _select SWIG_FILE select.i LINK_LIBS vallis_chem ...)` with the same `PYTHON_OUTPUT_DIR`, `STABLE_ABI`, `SWIG_FLAGS` (`-interface _select_ext`) and `EXPECTED_LIB_VARS` as `_MolHealth`, then `set_target_properties(_select_python PROPERTIES OUTPUT_NAME _select_ext INSTALL_RPATH "${VALLIS_CHEM_EXTENSION_RPATH}")`. Apply the `__init__.py`, `python/pyproject.toml`, `pyproject.toml` and `.gitignore` edits listed in Files.
Run: `cmake --build --preset local && uv pip install --config-settings editable_mode=compat -e python/`

- [ ] **Step 6: Run the tests**

Run: `.venv/bin/python -m pytest tests/python/select/test_bindings.py tests/python/MolIO/test_handoff.py -v`
Expected: PASS.

- [ ] **Step 7: Commit**

```bash
git add swig/select.i swig/openeye_typemaps.i swig/CMakeLists.txt python/vallis/chem/__init__.py python/vallis/chem/select/__init__.py python/pyproject.toml pyproject.toml .gitignore tests/python/select/test_bindings.py
git commit -m "feat: wrap select in the _select_ext extension and share the OEAtomBondSet return helper"
```

### Task 6: The `vallis.chem.select` package and its ported tests

**Risk tier:** standard — new Python layer with OpenEye director subclassing and ownership handoff

**Depends on:** Task 5

**Files:**
- Modify: `python/vallis/chem/select/__init__.py` (rewrite from the imported oeselect file)
- Modify: `tests/python/select/test_select.py`, `tests/python/select/test_imports.py` (port)
- Delete: `tests/python/select/conftest.py`

**Interfaces:**
- Consumes: Task 5's `vallis.chem._select` names.
- Produces (`vallis.chem.select`, `__all__` as in Global Constraints):
  - `Select(mol, sele=None)`: `sele` is `None` (selects all), `str`, `Selection`, or anything else through `str()`; `__call__(atom) -> bool`; `CreateCopy()` returns a disowned new adapter over the same molecule and selection; `get_selection() -> Selection`; `get_mol()` returns the Python molecule passed in; `__iter__` yields `mol.GetAtoms(self)`; `__repr__` is `Select('<canonical>')`.
  - `ResidueSelector(selectors)` with a `str` or a set of `Selector`; `HasResidueName(residue_name: str, case_sensitive: bool = False, whitespace: bool = False)`; `HasAtomName(atom_name: str, case_sensitive: bool = False, whitespace: bool = False)`; each with `__call__` and `CreateCopy`.
  - `select(mol, selection: str) -> list[int]`, `count(mol, selection: str) -> int`, `parse(selection: str) -> Selection`, `selector_set(*args)`, `atom_bond_set(*args) -> oechem.OEAtomBondSet`, `PredicateType`.
  - Each adapter class is a plain class; on first instantiation it creates and caches, once, a subclass of itself and `oechem.OEUnaryAtomPred`, so importing the package imports no `openeye` module.

**Mirror:** oeselect `python/oeselect/__init__.py:588-840` (the adapter mechanism, minus its runtime loading at lines 1-580); `python/vallis/chem/MolHealth/__init__.py:1-45` (module docstring and re-export style).

- [ ] **Step 1: Port the tests and add the new ones**

`test_select.py`: imports `from vallis.chem.select import ...`; class and method renames from Task 1 Step 4; `OESelect`→`Select` etc. in bodies; `.sele` → `.get_selection()`; `ToCanonical`/`IsEmpty`/`ContainsPredicate`/`FromString`/`ToString` → snake_case; `PredicateType.Name/Protein/Chain/And` → `NAME/PROTEIN/CHAIN/AND`; drop `test_generated_module_version_matches_package`. Assertions otherwise unchanged.
`test_imports.py`: replace the stub-package machinery with a subprocess running `import sys, vallis.chem.select; print(sorted(m for m in sys.modules if m.startswith("openeye")))` and assert it prints `[]`, keeping the test name `test_import_does_not_load_openeye_runtime_modules`; add:

```python
def test_all_is_exact():
    from vallis.chem import select
    assert select.__all__ == [<the 16 names from Global Constraints, in order>]

def test_predicate_type_members():
    from vallis.chem import _select, select
    names = [<the 38 names from Global Constraints, in order>]
    assert [n for n in vars(select.PredicateType) if n.isupper()] == names
    for n in names:
        assert getattr(select.PredicateType, n) == getattr(_select, f"PredicateType_{n}")
```

New tests in `test_select.py` (`TestPortAdditions`), each from the Review Focus or spec:
- `test_selector_from_residue_matches_from_atom`: for an ALA atom of `protein_mol`, `Selector.from_residue(oechem.OEAtomGetResidue(atom)) == Selector.from_atom(atom)`.
- `test_parse_errors_raise_value_error`: `"name CA and ("` raises `ValueError` from `parse`, `select`, `count` and `Select(mol, ...)`.
- `test_select_keeps_molecule_alive`: `pred = Select(mol, "all"); n = mol.NumAtoms(); del mol; gc.collect(); assert len(list(pred)) == n`.
- `test_adapters_in_openeye_combinators`: `oechem.OECount(mol, oechem.OEAndAtom(Select(mol, "resn ALA"), HasAtomName("CA"))) == count(mol, "resn ALA and name CA")`, and `oechem.OECount(mol, oechem.OENotAtom(ResidueSelector("ALA:1: :A"))) == count(mol, "not resn ALA")` with the originals created inline so only OpenEye's copies survive (run `gc.collect()` before counting).
- `test_empty_selection_selects_all`: `select(mol, "") == list(range(mol.NumAtoms()))` for `simple_mol`, `parse("").is_empty()`, and `select(mol, "   ")` raises `ValueError` (oeselect behavior; see the Review Focus correction).
- `test_non_molecule_raises_type_error`: `select("not a mol", "all")` and `Select(None, "all")` raise `TypeError`.

- [ ] **Step 2: Remove the collect-ignore and see the tests fail**

Delete `tests/python/select/conftest.py`.
Run: `.venv/bin/python -m pytest tests/python/select -v`
Expected: FAIL (the package still holds Task 5's placeholder).

- [ ] **Step 3: Write the package**

Module docstring naming the PEGTL-free Python surface and the adapter design (cite the decision record `docs/hyperpowers/decisions/2026-12-17-python-selection-predicates-are-adapter-subclasses.md`). Re-export from `vallis.chem._select`: `Selection`, `Selector`, `parse_selector_set`, `mol_to_selector_set`, `str_selector_set`, `get_selector_string`. Define `PredicateType` (38 attributes from the `PredicateType_<NAME>` constants), `select` (list of `_select_indices`), `count` (`_select_count`), `parse` (`Selection.parse`), the four adapters, `selector_set` (unwraps a `Select` adapter to its SWIG object) and `atom_bond_set` (dispatch: one `Select` adapter → `_atom_bond_set_from_select`; `(mol, Selection)` → `_atom_bond_set_from_selection`; `(mol, other)` → `_atom_bond_set_from_string(mol, str(other))`; any other arity raises `TypeError`). reST docstrings on every public name. None of oeselect's lines 1-580 (runtime loading) are kept.

- [ ] **Step 4: Run the tests**

Run: `.venv/bin/python -m pytest tests/python/select -v && ruff check python/vallis/chem/select tests/python/select && mypy`
Expected: PASS; ruff and mypy clean.

- [ ] **Step 5: Run the stage check**

Run `bash scripts/migration/run_tests.sh . build/debug` and the stage check with `--through-stage 4`.
Expected: exit 0.

- [ ] **Step 6: Commit**

```bash
git add python/vallis/chem/select/__init__.py tests/python/select
git commit -m "feat: add the vallis.chem.select package with OpenEye predicate adapters"
```

## Stage 5: Packaging and docs

### Task 7: Wheel, SDK and licence notices

**Risk tier:** high — changes `scripts/check_wheel.py`, whose verdict the wheel CI jobs and Task 10's acceptance trust; the wheel and SDK are what vallis-bio and users install

**Depends on:** Task 5

**Files:**
- Modify: `CMakeLists.txt:351` (add `"${CMAKE_CURRENT_SOURCE_DIR}/swig/select.i"`), `CMakeLists.txt:363` (add `_select_python`), `CMakeLists.txt:417` (add `PATTERN "_select.py" EXCLUDE`)
- Modify: `swig/CMakeLists.txt:92` (add `_select_python`), `swig/CMakeLists.txt:96` (add `select` to the `foreach`)
- Modify: `pyproject.toml:50` (add `"_select_python"`)
- Modify: `scripts/check_wheel.py:35-44` (add `"select/__init__.py"`, `"_select.py"`, `"_sdk/swig/select.i"`), `scripts/check_wheel.py:97` (add `f"{_PKG_DIR}/_select_ext.*"`)
- Modify: `tests/python/test_check_wheel.py:25-33` (the fixture wheel lists `vallis/chem/select/__init__.py`, `vallis/chem/_select.py`, `vallis/chem/_select_ext.abi3.so`, `vallis/chem/_sdk/swig/select.i`), `tests/python/test_sdk.py:66-72`
- Modify: `THIRD_PARTY_NOTICES.txt`; Create: `LICENSES/nanoflann-BSD-2-Clause.txt`, and `LICENSES/PEGTL-3.2.7-MIT.txt` only if PEGTL 3.2.7's `LICENSE` differs from `LICENSES/PEGTL-MIT.txt`

**Interfaces:**
- Produces: a wheel containing `vallis/chem/select/__init__.py`, `vallis/chem/_select.py`, `vallis/chem/_select_ext.*`, `vallis/chem/_sdk/swig/select.i` and `vallis/chem/_sdk/include/vallis/chem/select.h` with the `select/` and `select/detail/` headers.

- [ ] **Step 1: Write the failing tests**

`tests/python/test_sdk.py::test_paths_exist` also asserts `Path(get_include(), "vallis/chem/select.h").is_file()`, `Path(get_include(), "vallis/chem/select/detail/context.h").is_file()` and `Path(get_swig_dir(), "select.i").is_file()`. `tests/python/test_check_wheel.py`: extend the fixture lists so the existing complete-wheel test still passes with the new required paths, and add `test_manifest_requires_select_extension` asserting that a fixture wheel without `vallis/chem/_select_ext.abi3.so` is reported missing.
Run: `.venv/bin/python -m pytest tests/python/test_sdk.py tests/python/test_check_wheel.py -v`
Expected: FAIL (`select.i` not staged; `check_wheel.py` does not require the select files).

- [ ] **Step 2: Make the build and checker changes**

Apply the CMake, `pyproject.toml` and `check_wheel.py` edits listed in Files.

- [ ] **Step 3: Add the notices**

`THIRD_PARTY_NOTICES.txt` gains two entries in the existing format: `PEGTL v3.2.7 (header-only; compiled into select's selection parser)`, MIT, source `https://github.com/taocpp/PEGTL (tag 3.2.7)`; `nanoflann v1.5.5 (header-only; compiled into select's spatial index)`, BSD-2-Clause, source `https://github.com/jlblancoc/nanoflann (tag v1.5.5)`, each pointing at its `LICENSES/` file. Licence texts are copied verbatim from each project's `LICENSE` at that tag (found under `build/debug/_deps/<name>-src/`).

- [ ] **Step 4: Verify**

Run: `cmake --build --preset local && .venv/bin/python -m pytest tests/python/test_sdk.py tests/python/test_check_wheel.py -v && uv build --wheel && python3 scripts/check_wheel.py manifest dist/vallis_chem-*.whl`
Expected: PASS; the manifest check reports no missing or forbidden files.

Correction (2026-12-18): a plain `uv build --wheel` cannot configure on a developer machine: the isolated build environment has no `openeye-toolkits` (cmake-openeye's FindOpenEyePython needs it) and `OPENEYE_ROOT` is unset. CI builds through `scripts/build_python.py --no-build-isolation` with `OPENEYE_ROOT` set. Locally, build the wheel with `uv build --wheel --config-file <plan workspace>/task-7-uv.toml -C cmake.define.OPENEYE_ROOT=<the OPENEYE_ROOT in CMakeUserPresets.json>`, where `task-7-uv.toml` adds `openeye-toolkits==2026.1.0` as an extra build dependency from OpenEye's index; run it outside the sandbox (FetchContent clones).

- [ ] **Step 5: Commit**

```bash
git add CMakeLists.txt swig/CMakeLists.txt pyproject.toml scripts/check_wheel.py tests/python/test_check_wheel.py tests/python/test_sdk.py THIRD_PARTY_NOTICES.txt LICENSES
git commit -m "build: ship select in the wheel and SDK with its licence notices"
```

### Task 8: README, CHANGELOG and BACKLOG

**Risk tier:** low — documentation only

**Depends on:** Task 6, Task 7

**Files:**
- Modify: `README.md` (new `## select` section before `## Command line` at line 388; the SDK table's `%import` example; `## Project layout` at 465 and `## Adding a module` at 476 name `select`), `CHANGELOG.md` (`## Unreleased`), `BACKLOG.md`

- [ ] **Step 1: README**

The `select` section: a short introduction; Python usage (`from vallis.chem import select`; `select.Select(mol, "ligand around 5")` with `mol.GetAtoms(pred)` and `oechem.OECount`; `select.select`, `select.count`, `select.parse`; residue selectors; `select.atom_bond_set`); C++ usage (`#include <vallis/chem/select.h>`, `vallis::chem::select::Selection::Parse`, `Select`, `selector_set`, `atom_bond_set`); a note that a `Selection` is immutable and shareable across threads while each thread creates its own `Select`; and oeselect's "Selection Language Reference" (oeselect `README.md`, from that heading to "License") with names updated. The examples must run against the built package: check each Python example in `.venv`.

- [ ] **Step 2: CHANGELOG**

One `## Unreleased` entry: the new `select` module (C++ `vallis::chem::select`, Python `vallis.chem.select`), ported from oeselect 1.4.1 with OE prefixes dropped; `PredicateType` members spelled as in C++ and now including `CAPPING`; `EvaluateSelection`/`CountSelection` removed; the shared `OEAtomBondSet` return helper checks the SWIG type.

- [ ] **Step 3: BACKLOG**

Add the five spec items (spec, "Documentation"): native-proxy predicates if throughput matters, citing the adapter decision record; migrate oeifd, chimerax-oeselect, orion-ternary-complex-prep and posit-bms using the spec's rename tables; consider folding `select::Selector` into `ResidueKey` after `structure-annotations` merges; split `tests/cpp/select/test_selection.cpp`; and extend the existing "Cross-runtime SWIG typemaps" item so it names `_vallis_wrap_as_oe_atombondset` beside the grid wrapper for the `own`-flag and module-class defects.

- [ ] **Step 4: Commit**

```bash
git add README.md CHANGELOG.md BACKLOG.md
git commit -m "docs: document the select module"
```

### Task 9: Archive note in oeselect

**Risk tier:** low — documentation in another repository

**Depends on:** Task 8

**Files:**
- Modify: `/Users/johnss51/Development/cpp/oeselect/README.md` (on its `master` branch)

- [ ] **Step 1: Write the note**

At the top of oeselect's README: oeselect is archived; it continues as `vallis.chem.select` (Python) and `vallis::chem::select` (C++) in vallis-chem; then the spec's C++ and Python rename tables ("Naming"). Nothing else in the file changes.

- [ ] **Step 2: Commit only the README**

```bash
git -C /Users/johnss51/Development/cpp/oeselect add README.md
git -C /Users/johnss51/Development/cpp/oeselect diff --cached | python3 ~/.claude/scripts/realval-scan.py
git -C /Users/johnss51/Development/cpp/oeselect commit -m "docs: archive oeselect in favour of vallis.chem.select"
```

Expected: the scan prints `hits: 0`; `git -C ... status --short` afterwards still shows ` M pyproject.toml` (the owner's uncommitted change, untouched). Do not push.

### Task 10: Stage verification and the Windows checkpoint

**Risk tier:** standard — final acceptance; pushes the branch only with the owner's go-ahead

**Depends on:** Task 4, Task 6, Task 7, Task 8, Task 9

**Files:** none (fixes found here go back to the owning task's files)

- [ ] **Step 1: Merge-order step, when fingerprint-integration is already on `main`**

Runs first so that Steps 2-4 verify the final branch head. If `git merge-base --is-ancestor fingerprint-integration main` succeeds: merge `main` into `select-port`, change `swig/select.i` and `include/vallis/chem/select.h` to include the renamed version header, apply that branch's renames to the shared files, and confirm `rg -n 'MolIO|MolHealth|Vallis::' include/vallis/chem/select.h include/vallis/chem/select src/select swig/select.i python/vallis/chem/select tests/cpp/select tests/python/select` prints nothing. Otherwise record in the hand-back that whichever branch merges second runs this step, followed by Steps 2-4 again.

- [ ] **Step 2: Clean build and stage check**

Run: `rm -rf build/debug && cmake --preset local && cmake --build --preset local && uv pip install --config-settings editable_mode=compat -e python/ && bash scripts/migration/run_tests.sh . build/debug` then the stage check with `--through-stage 4`.
Expected: exit 0.

- [ ] **Step 3: Wheel, installed-wheel check and lint**

Run: `rm -rf dist && uv build --wheel && python3 scripts/check_wheel.py manifest dist/vallis_chem-*.whl`
Then, in a fresh environment outside the repository's `.venv`:
`W=$(mktemp -d)`; `uv venv --python 3.12 "$W/venv"`; `uv pip install --python "$W/venv/bin/python" "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple`; `uv pip install --python "$W/venv/bin/python" dist/vallis_chem-*.whl`; `"$W/venv/bin/python" scripts/check_wheel.py linking vallis.chem`; `"$W/venv/bin/python" -c 'from openeye import oechem; from vallis.chem import select; m = oechem.OEGraphMol(); oechem.OESmilesToMol(m, "CCO"); n = select.count(m, "all"); assert n == 3, n; print(n)'`
Then: `bash scripts/lint_cpp.sh build/debug && ruff check && mypy`
Expected: every command exits 0; the one-liner prints `3`.

Correction (2026-12-18): a plain `uv build --wheel` cannot configure on a developer machine: the isolated build environment has no `openeye-toolkits` (cmake-openeye's FindOpenEyePython needs it) and `OPENEYE_ROOT` is unset. CI builds through `scripts/build_python.py --no-build-isolation` with `OPENEYE_ROOT` set. Locally, build the wheel with `uv build --wheel --config-file <plan workspace>/task-7-uv.toml -C cmake.define.OPENEYE_ROOT=<the OPENEYE_ROOT in CMakeUserPresets.json>`, where `task-7-uv.toml` adds `openeye-toolkits==2026.1.0` as an extra build dependency from OpenEye's index; run it outside the sandbox (FetchContent clones).

- [ ] **Step 4: CI on all four platforms**

Ask the owner whether to push `select-port` to `origin` and run `build-wheels.yml` on it. Only after a yes: check `gh api user --jq .login` is `scott-arne` (switch with `gh auth switch -h github.com -u scott-arne` if not), `git push -u origin select-port`, `gh workflow run build-wheels.yml --ref select-port`, find the run with `gh run list --workflow build-wheels.yml --branch select-port --limit 1 --json databaseId`, then `gh run watch <run-id> --exit-status`.
Expected: Linux x86_64 and aarch64, macOS arm64 and Windows x86_64 jobs pass for the branch head. A Windows failure the spec did not foresee stops work for a decision with the owner. Any commit made after this run (a fix, or Step 1 run late) needs Steps 2-4 again.

- [ ] **Step 5: Version at merge**

When the branch is merged into `main` (finishing step), run `vrzn bump minor -y` on `main` and commit the files it changed, so this branch and fingerprint-integration do not both claim 0.2.0.
