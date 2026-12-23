# Desalt Port Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-12-23-desalt-port-design.md

**Goal:** Move oedesalt 0.1.3 into vallis-chem as `vallis::chem::desalt` / `vallis.chem.desalt`, fix its repeated molecule data, release-prepare vallis-chem 0.6.0, and prepare oedesalt 0.2.0 as a release that warns.

**Architecture:** The C++ compiles into the shared `libvallis_chem`, with the salt and solvent patterns embedded from a generated, committed source file. One SWIG extension, `_desalt_ext`, exposes `Desalter` directly; its Python constructor and `desalt` method are written in the interface file. The port keeps behavior, and the data fix follows in its own commit.

**Tech Stack:** C++20, OpenEye Toolkits 2026.1, SWIG 4.5.1, CMake, GoogleTest, pytest, scikit-build-core.

## Global Constraints

- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11; OpenEye is linked as shared libraries from the `openeye-toolkits` wheel.
- Tasks 1 to 6 work in `/Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port` (branch `desalt-port`), called the worktree below. Paths are relative to it. Task 7 works in the oedesalt repository.
- Never touch the main checkout, including its untracked `python/vallis/chem/_MolHealth.py` and `_MolIO.py`, or `.worktrees/backlog-sweep`.
- Install Python packages only into the worktree's own `.venv` or a temporary one, never a global environment. Do not re-export proxy variables.
- Names: C++ classes and methods PascalCase, free functions and variables lower_snake_case, constants CAPITAL_SNAKE_CASE. Python follows PEP 8 with reStructuredText docstrings. No emojis.
- Comments explain why. No line, comment or commit message mentions AI assistance, and there is no `Co-Authored-By` line.
- Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Stage files by name.
- The Bash sandbox blocks git's index in this worktree. Run `git add` and `git commit` outside it, each as its own command.
- Do not push, tag, publish or upload anything.
- The non-comment lines of both `.smarts` files stay identical to oedesalt's.
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `CMakeLists.txt`

### Commands

Tasks name these blocks. Run them from the worktree root unless a block says otherwise. `/private/tmp/desalt-port` is the scratch directory for the whole plan. Start full builds, wheel builds and full test suites as background jobs, and run independent ones at the same time.

BUILD (expected: exit 0):

```bash
cmake --preset local
cmake --build --preset local -j 8
```

LINT (expected: no output from clang-format, exit 0 from both):

```bash
clang-format --dry-run --Werror include/vallis/chem/desalt.h include/vallis/chem/desalt/*.h src/desalt/*.h src/desalt/*.cpp tests/cpp/desalt/*.cpp
clang-tidy -p build/debug --quiet --warnings-as-errors='*' --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/desalt/*.cpp tests/cpp/desalt/*.cpp
```

PYLINT (expected: `All checks passed!`, then no line starting with `>` from `diff`). mypy already reports about 45 errors at `f61033c`, none in a file this plan changes, so its errors are compared with the baseline Task 1 records:

```bash
ruff check
mypy --python-executable .venv/bin/python | grep ': error:' | sed -E 's/:[0-9]+:/:/' | sort > /private/tmp/desalt-port/mypy-now.txt
diff /private/tmp/desalt-port/mypy-baseline.txt /private/tmp/desalt-port/mypy-now.txt
```

WHEEL (expected: exit 0 from every command, no `.smarts` line, last line `['Halides']`):

```bash
.venv/bin/python scripts/build_python.py --python .venv/bin/python --openeye-root /Users/johnss51/Support/openeye/openeye/toolkits --clean
.venv/bin/python scripts/check_wheel.py manifest dist/vallis_chem-*.whl
unzip -l dist/vallis_chem-*.whl | grep -c smarts || true          # prints 0
uv venv --clear --python 3.12 /private/tmp/desalt-port/wheel-env
uv pip install --python /private/tmp/desalt-port/wheel-env/bin/python --extra-index-url https://pypi.anaconda.org/openeye/simple openeye-toolkits==2026.1.0 dist/vallis_chem-*.whl
/private/tmp/desalt-port/wheel-env/bin/python scripts/check_wheel.py linking vallis.chem
/private/tmp/desalt-port/wheel-env/bin/python -P -c "from openeye import oechem; from vallis.chem import desalt; m = oechem.OEGraphMol(); oechem.OESmilesToMol(m, 'CC(=O)Oc1ccccc1C(=O)O.Cl'); print(desalt.Desalter().desalt(m).stripped_names)"
```

## Review Focus

The expected values below are what oedesalt 0.1.3 returned for these inputs on 2026-12-23.

- A molecule with no atoms: the result is empty with no stripped names, aggressive or not. Tested in Task 2.
- Explicit hydrogens: `[H]Cl` and an input after `OEAddExplicitHydrogens` still lose their chloride, and a lone `[H+]` is kept. Tested in Task 2.
- `None` or a non-molecule passed to `desalt`: `TypeError`, no crash. Tested in Task 3.
- A multi-conformer `OEMol`: desalts normally and returns an `OEGraphMol`. Tested in Task 3.
- A pattern file with CRLF line endings, or a pattern without a name: names carry no `\r`, and the unnamed pattern reports `""`. Tested in Task 2.

## Grounding

- Where a module is registered: `README.md:1580-1611`, the "Adding a module" checklist. Work through every item.
- Umbrella and error headers: `include/vallis/chem/grid.h:1-46`, `include/vallis/chem/grid/error.h:1-46`.
- Module sources and the SDK in CMake: `CMakeLists.txt:254`, `:429-435`, `:671`, `:689`, `:750`.
- SWIG module block: `swig/CMakeLists.txt:160-176` (`_annotation`, which passes `VALLIS_CHEM_SWIG_PLATFORM_FLAGS`) and `:194-206`.
- Exceptions created in the extension's init: `swig/grid.i:16-131`.
- Molecule arguments across SWIG runtimes: `swig/openeye_typemaps.i:562-613`; the fill-in-place idiom: `/Users/johnss51/Development/cpp/oedesalt/swig/oedesalt.i`, `DesaltInto`.
- Python subpackage: `python/vallis/chem/grid/__init__.py:1-50`.
- Generated, committed C++ data: `scripts/generate_allen_1987.py:237-275`, tested by `tests/python/health/test_generate_allen_1987.py:20-37`.
- C++ test target: `tests/cpp/grid/CMakeLists.txt:1-24` and `:36-38`.
- Exception tests, including a repeated import: `tests/python/grid/test_exceptions.py:23-150`. Import and `__all__` tests: `tests/python/select/test_imports.py:7-41`.
- Retirement release: commits `dc7454f` and `b213b39` in `/Users/johnss51/Development/cpp/maptitude`.
- `%pythonnondynamic` with a replaced `__init__`: `none: no existing pattern for this`. Task 3 gives the shape, which a compiled prototype confirmed.

---

## Stage 1: Import

### Task 1: Build environment, baseline and unchanged import

**Risk tier:** low — copies files unchanged and sets up a local environment

**Depends on:** none

**Files:**
- Create, copied unchanged from oedesalt `2cd4f51`:

| oedesalt | vallis-chem |
|---|---|
| `include/oedesalt/oedesalt.h` | `include/vallis/chem/desalt.h` |
| `include/oedesalt/Desalter.h` | `include/vallis/chem/desalt/desalter.h` |
| `include/oedesalt/Error.h` | `include/vallis/chem/desalt/error.h` |
| `include/oedesalt/BundledPatterns.h` | `src/desalt/bundled_patterns.h` |
| `src/Desalter.cpp` | `src/desalt/desalter.cpp` |
| `python/oedesalt/data/salts.smarts`, `solvents.smarts` | `src/desalt/data/` |
| `scripts/generate_bundled_patterns.py` | `scripts/generate_desalt_patterns.py` |
| `swig/oedesalt.i` | `swig/desalt.i` |
| `python/oedesalt/__init__.py` | `python/vallis/chem/desalt/__init__.py` |
| `tests/cpp/test_desalter.cpp` | `tests/cpp/desalt/test_desalter.cpp` |
| `tests/python/conftest.py`, `test_oedesalt.py` | `tests/python/desalt/conftest.py`, `test_desalt.py` |

**Interfaces:**
- Consumes: nothing.
- Produces: the worktree's `.venv`, the CMake preset `local` writing to `build/debug`, the export `/private/tmp/desalt-port/oedesalt-0.1.3`, the type-check baseline `/private/tmp/desalt-port/mypy-baseline.txt`, and the imported files.

- [ ] **Step 1: Create the worktree's environment.**

```bash
mkdir -p /private/tmp/desalt-port/oedesalt-0.1.3
uv venv --python 3.12 .venv
uv pip freeze --exclude-editable --python /Users/johnss51/Development/cpp/vallis-chem/.venv/bin/python > /private/tmp/desalt-port/requirements.txt
uv pip install --python .venv/bin/python --extra-index-url https://pypi.anaconda.org/openeye/simple -r /private/tmp/desalt-port/requirements.txt 'gemmi>=0.7.5'
uv pip show --python .venv/bin/python openeye-toolkits
```

  Expected: the last command shows version 2026.1.0.

- [ ] **Step 2: Write `CMakeUserPresets.json`** (git ignores it). Copy `/Users/johnss51/Development/cpp/vallis-chem/CMakeUserPresets.json` and add to `cacheVariables` the entry `"VALLIS_ARROW_PREFIX": {"type": "PATH", "value": "/Users/johnss51/Development/cpp/vallis-chem/build/debug/_deps/arrow-install"}`, so that Arrow is not rebuilt.

- [ ] **Step 3: Build the unmodified branch.** Run BUILD, then:

```bash
uv pip install --python .venv/bin/python --config-settings editable_mode=compat -e python/
.venv/bin/python -c "import vallis.chem.grid"
```

  Expected: exit 0 from both. Then record the type-check baseline that PYLINT compares with:

```bash
mypy --python-executable .venv/bin/python | grep ': error:' | sed -E 's/:[0-9]+:/:/' | sort > /private/tmp/desalt-port/mypy-baseline.txt
wc -l /private/tmp/desalt-port/mypy-baseline.txt
```

  Expected: about 45 lines, none naming a desalt file.

- [ ] **Step 4: Run oedesalt's baseline.**

```bash
git -C /Users/johnss51/Development/cpp/oedesalt archive 2cd4f51 | tar -x -C /private/tmp/desalt-port/oedesalt-0.1.3
cmake -S /private/tmp/desalt-port/oedesalt-0.1.3 -B /private/tmp/desalt-port/oedesalt-0.1.3/build -DCMAKE_BUILD_TYPE=Debug -DOEDESALT_BUILD_TESTS=ON -DOEDESALT_BUILD_PYTHON=ON -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/.venv/bin/python -DSWIG_EXECUTABLE=/opt/homebrew/bin/swig
cmake --build /private/tmp/desalt-port/oedesalt-0.1.3/build -j 8
ctest --test-dir /private/tmp/desalt-port/oedesalt-0.1.3/build --output-on-failure
env PYTHONPATH=/private/tmp/desalt-port/oedesalt-0.1.3/python .venv/bin/python -m pytest -c /private/tmp/desalt-port/oedesalt-0.1.3/pyproject.toml /private/tmp/desalt-port/oedesalt-0.1.3/tests/python
```

  Expected: 21 C++ tests and 15 Python tests pass. Any failure goes in the commit message and in `BACKLOG.md`, and is expected to fail the same way after the port.

- [ ] **Step 5: Copy the files** in the table from `/private/tmp/desalt-port/oedesalt-0.1.3`. Run `cmp` on each pair. Expected: no output.

- [ ] **Step 6: Commit** as `chore: import oedesalt from oedesalt@2cd4f51 (0.1.3)`. The body gives the baseline counts, the OpenEye version and any failing test's name.

---

## Stage 2: Port

### Task 2: C++ library, embedded patterns and C++ tests

**Risk tier:** standard — new module in the shared library, plus a generator

**Depends on:** Task 1

**Files:**
- Modify: `include/vallis/chem/desalt.h`, `include/vallis/chem/desalt/desalter.h`, `include/vallis/chem/desalt/error.h`, `src/desalt/desalter.cpp`, `src/desalt/bundled_patterns.h`, `src/desalt/data/salts.smarts`, `scripts/generate_desalt_patterns.py`, `tests/cpp/desalt/test_desalter.cpp`
- Create: `src/desalt/bundled_patterns.cpp` (generated), `tests/cpp/desalt/CMakeLists.txt`, `tests/python/desalt/test_generate_desalt_patterns.py`
- Modify: `CMakeLists.txt:254` and beside `:429`, `tests/cpp/CMakeLists.txt:13-20`, `scripts/lint_cpp.sh:2-3` and `:39`, `.clang-tidy:32`

**Interfaces:**
- Consumes: the imported files.
- Produces, in namespace `vallis::chem::desalt`:

```cpp
class DesaltError : public std::runtime_error;        // explicit DesaltError(const std::string& message)
class PatternFileError : public DesaltError;
class InvalidPatternError : public DesaltError;
struct SaltPattern { OEChem::OESubSearch search; std::string name; };
struct DesaltResult { OEChem::OEGraphMol mol; std::vector<std::string> stripped_names; };
std::vector<SaltPattern> load_salt_patterns(const std::string& path);
std::vector<SaltPattern> bundled_salt_patterns();
std::vector<SaltPattern> bundled_solvent_patterns();
class Desalter {
public:
    explicit Desalter(std::vector<SaltPattern> patterns, bool aggressive = false);
    static Desalter FromFiles(const std::string& salt_path, const std::string& solvent_path = "",
                              bool aggressive = false);
    static Desalter WithBundledPatterns(bool strip_solvents = false, bool aggressive = false);
    DesaltResult Desalt(const OEChem::OEMolBase& mol) const;
    std::size_t PatternCount() const;
    bool IsAggressive() const;
};
```

- Produces, private to `src/desalt/bundled_patterns.h`: `std::string_view detail::bundled_salts_text()` and `std::string_view detail::bundled_solvents_text()`.

**Mirror:** `scripts/generate_allen_1987.py:237-275` for the generator's shape; `tests/cpp/grid/CMakeLists.txt:1-24` for the test target.

- [ ] **Step 1: Adapt the C++ tests.** Move them to namespace `vallis::chem::desalt::test` with the new includes, delete `Version.MacrosDefined`, and rename the temporary file prefix `oedesalt_test_` to `vallis_desalt_test_`. Keep the other 20 tests' names and assertions. Then add:

```cpp
TEST(BundledPatterns, CountsMatchThePatternFiles) {
    EXPECT_EQ(bundled_salt_patterns().size(), 103U);
    EXPECT_EQ(bundled_solvent_patterns().size(), 45U);
    EXPECT_EQ(Desalter::WithBundledPatterns(true).PatternCount(), 148U);
}
TEST(BundledPatterns, CombineWithACustomSaltFile) {
    std::vector<SaltPattern> patterns = load_salt_patterns(WriteTempSaltFile("[Cl] Chloride\n"));
    for (SaltPattern& solvent : bundled_solvent_patterns()) { patterns.push_back(std::move(solvent)); }
    const auto result = Desalter(std::move(patterns)).Desalt(MolFromSmiles("c1ccncc1C(=O)NC.O.Cl"));
    EXPECT_EQ(result.stripped_names,
              (std::vector<std::string>{"Water / hydroxide / oxide / ammonia (lone O,N)", "Chloride"}));
}
TEST(Desalter, EmptyMoleculeGivesAnEmptyResult) {  // for aggressive false and true
    EXPECT_EQ(result.mol.NumAtoms(), 0U);
    EXPECT_TRUE(result.stripped_names.empty());
}
TEST(Desalter, ExplicitHydrogensDoNotHideACounterion) {
    // "c1ccncc1C(=O)NC.[H]Cl", and "c1ccncc1C(=O)NC.Cl" after OEAddExplicitHydrogens
    EXPECT_EQ(result.stripped_names, std::vector<std::string>{"Halides"});
}
TEST(Desalter, LoneProtonIsKept) {  // "c1ccncc1C(=O)NC.[H+]"
    EXPECT_TRUE(result.stripped_names.empty());
    EXPECT_EQ(result.mol.NumAtoms(), 11U);
}
TEST(Desalter, ReadsCrlfPatternFiles) {  // file "// x\r\n[Cl]  Halide\r\n", written in binary mode
    EXPECT_EQ(patterns.at(0).name, "Halide");
}
TEST(Desalter, UnnamedPatternReportsAnEmptyName) {  // file "[Cl]\n"
    EXPECT_EQ(result.stripped_names, std::vector<std::string>{""});
}
```

- [ ] **Step 2: Write the generator tests** in `tests/python/desalt/test_generate_desalt_patterns.py`, running the script as a separate process:
  - `test_reproduces_the_committed_file`: output for the two committed `.smarts` files equals `src/desalt/bundled_patterns.cpp`, both read as text.
  - `test_crlf_sources_give_the_same_output`: copies of the sources with CRLF endings and the same file names give identical bytes.
  - `test_rejects_the_raw_string_delimiter`, `test_rejects_text_that_is_not_utf8` and `test_rejects_text_over_16380_bytes`: exit status 1, a message on stderr that names the source file, and no output file.

- [ ] **Step 3: Run both and see them fail.** `.venv/bin/python -m pytest tests/python/desalt/test_generate_desalt_patterns.py` fails because the script still has oedesalt's interface. The C++ target does not exist yet.

- [ ] **Step 4: Rewrite the generator.** Its command line is `python3 scripts/generate_desalt_patterns.py <salts> <solvents> <output>`. It reads with universal newlines, and hashes and embeds the LF text. The output has a "Generated by ... Do not edit by hand." header, a `// Source: <name>` and `// Source SHA-256: <hash>` pair per file, the command line, and the two `detail::` functions returning raw string literals inside a `clang-format off` region, written with `newline="\n"`. The delimiter is `VALLIS_DESALT`. The 16380-byte limit is MSVC's for one string literal; say so in a comment.

- [ ] **Step 5: Rename the C++.** Apply the spec's "Naming" table, with include guards `VALLIS_DESALT_H`, `VALLIS_DESALT_DESALTER_H` and `VALLIS_DESALT_ERROR_H`. `desalt.h` includes `vallis/chem/io/version.h` in place of the `OEDESALT_VERSION_*` macros. Add the two `bundled_*` functions with the parse labels `<bundled salts>` and `<bundled solvents>`, and implement `WithBundledPatterns` with them. In `salts.smarts`, reword the two comments that name oedesalt. Then generate `bundled_patterns.cpp`. Leave the matching code and `Desalt` as they are; Task 5 changes the data handling.

- [ ] **Step 6: Register the C++.** Add `desalt` to `VALLIS_CHEM_MODULES`, a `VALLIS_CHEM_desalt_SOURCES` list with both `.cpp` files, `add_subdirectory(desalt)`, and the target `vallis_chem_desalt_tests` with the same `NOGDI` definition and 60-second test timeout as grid's. Add the module to `lint_cpp.sh` (comment and `lint_dirs`) and to all three module lists in `.clang-tidy`'s `HeaderFilterRegex`.

- [ ] **Step 7: Build and test.**

```bash
cmake --preset local
cmake --build --preset local -j 8 --target vallis_chem_desalt_tests
ctest --test-dir build/debug -R '^(Desalter|BundledPatterns)\.' --output-on-failure
.venv/bin/python -m pytest tests/python/desalt/test_generate_desalt_patterns.py
```

  Expected: 27 C++ tests pass (20 ported, 7 new), and 5 generator tests pass.

- [ ] **Step 8: Check the pattern lines.**

```bash
diff <(grep -vE '^(//|#|$)' /private/tmp/desalt-port/oedesalt-0.1.3/python/oedesalt/data/salts.smarts) <(grep -vE '^(//|#|$)' src/desalt/data/salts.smarts)
diff <(grep -vE '^(//|#|$)' /private/tmp/desalt-port/oedesalt-0.1.3/python/oedesalt/data/solvents.smarts) <(grep -vE '^(//|#|$)' src/desalt/data/solvents.smarts)
```

  Expected: no output.

- [ ] **Step 9: Run LINT and `ruff check scripts/generate_desalt_patterns.py tests/python/desalt/test_generate_desalt_patterns.py`.** Fix findings without changing behavior. The other imported Python files are linted in Task 3, which ports them.

- [ ] **Step 10: Commit** as `feat: build vallis::chem::desalt and its C++ tests`.

### Task 3: SWIG extension and Python package

**Risk tier:** standard — new binding with a hand-written constructor

**Depends on:** Task 2

**Files:**
- Modify: `swig/desalt.i`, `python/vallis/chem/desalt/__init__.py`, `tests/python/desalt/conftest.py`, `tests/python/desalt/test_desalt.py`
- Create: `tests/python/desalt/test_desalt_construction.py`, `tests/python/desalt/test_desalt_imports.py`
- Modify: `CMakeLists.txt:671`, `:689`, `:750`; `swig/CMakeLists.txt:176-206`; `pyproject.toml:60`, `:138`, `:174`, `:191`; `python/pyproject.toml` packages; `.gitignore:219`; `python/vallis/chem/__init__.py:1-34`

**Interfaces:**
- Consumes: Task 2's C++ API.
- Produces: the module `vallis.chem.desalt` with `Desalter`, `DesaltResult`, `DesaltError`, `PatternFileError`, `InvalidPatternError`; the proxy `vallis.chem._desalt`; the extension `vallis.chem._desalt_ext`.

```python
class Desalter:
    def __init__(self, salt_file=None, solvent_file=None, strip_solvents=False, aggressive=False) -> None
    def desalt(self, mol) -> DesaltResult
    pattern_count: int      # read-only property
    aggressive: bool        # read-only property
class DesaltResult:         # __slots__ = ("mol", "stripped_names")
    def __init__(self, mol, stripped_names) -> None
```

**Mirror:** `swig/grid.i:16-131` for the exceptions; `tests/python/grid/test_exceptions.py:23-150`.

- [ ] **Step 1: Adapt oedesalt's Python tests.** In `test_desalt.py`, replace `oedesalt` with `desalt` from `vallis.chem`, rename `OEDesaltError` to `DesaltError`, and delete `test_version_available` and `test_macos_skips_openeye_preload_without_version_drift`. 13 tests remain. Add:

```python
@pytest.mark.parametrize("value", [None, "CCO", 3])
def test_non_molecule_raises_type_error(value):
    with pytest.raises(TypeError):
        desalt.Desalter().desalt(value)

def test_multi_conformer_molecule():  # an OEMol of "c1ccncc1C(=O)NC.Cl" with two conformers
    assert result.stripped_names == ["Halides"]
    assert isinstance(result.mol, oechem.OEGraphMol)

def test_result_repr(aspirin_hcl_mol):
    assert repr(result) == "DesaltResult(stripped_names=['Halides'], mol=<OEGraphMol>)"
```

- [ ] **Step 2: Write `test_desalt_construction.py`.**

```python
def test_pattern_counts():
    assert desalt.Desalter().pattern_count == 103
    assert desalt.Desalter(strip_solvents=True).pattern_count == 148
    assert desalt.Desalter(solvent_file=one_pattern_file).pattern_count == 104   # salts stay bundled
    assert desalt.Desalter(solvent_file="").pattern_count == 103
    assert desalt.Desalter(strip_solvents=True, solvent_file="").pattern_count == 103

def test_positional_arguments_match_keywords():   # Desalter(salts, solvents, False, True)
    assert (d.pattern_count, d.aggressive) == (2, True)      # one pattern in each file

def test_path_types(convert):    # str, os.fsencode, pathlib.Path, a class with only __fspath__
    assert desalt.Desalter(convert(one_pattern_file)).pattern_count == 1

@pytest.mark.parametrize("argument", ["salt_file", "solvent_file"])
def test_non_path_raises_type_error(argument):
    with pytest.raises(TypeError):
        desalt.Desalter(**{argument: 3})

def test_empty_salt_path_raises_pattern_file_error():
    with pytest.raises(desalt.PatternFileError):
        desalt.Desalter(salt_file="")

def test_flags_take_truthy_values():
    d = desalt.Desalter(strip_solvents=1, aggressive="yes")
    assert (d.pattern_count, d.aggressive) == (148, True)

@pytest.mark.parametrize("name", ["aggressive", "pattern_count", "new_attribute"])
def test_attributes_cannot_be_set(name):
    with pytest.raises(AttributeError):
        setattr(desalt.Desalter(), name, 1)

def test_proxy_owns_its_object():
    assert desalt.Desalter().thisown is True

def test_many_constructions_and_failures(aspirin_hcl_mol):
    for _ in range(200):
        desalt.Desalter()
        with pytest.raises(desalt.PatternFileError):
            desalt.Desalter("/no/such/file")
    gc.collect()
    assert desalt.Desalter().desalt(aspirin_hcl_mol).stripped_names == ["Halides"]
```

- [ ] **Step 3: Write `test_desalt_imports.py`:** `test_import_does_not_load_openeye_runtime_modules` and `test_all_is_exact` as in `tests/python/select/test_imports.py`, with the list `["Desalter", "DesaltResult", "DesaltError", "PatternFileError", "InvalidPatternError"]`. For the exceptions, assert that `DesaltError.__base__ is Exception`, that the other two have `DesaltError` as `__base__`, that `__module__ == "vallis.chem.desalt"` for all three and for `DesaltResult`, that the extension, proxy and package expose the same objects, and that they survive a second import as in grid's `test_exception_classes_survive_a_re_import`.

- [ ] **Step 4: Run them and see them fail:** `.venv/bin/python -m pytest tests/python/desalt`. Expected: import errors, because `_desalt_ext` does not exist.

- [ ] **Step 5: Write `swig/desalt.i`,** replacing oedesalt's copied typemaps with `%include "openeye_typemaps.i"`. Create the exceptions as `grid.i` does. Map `PatternFileError`, `InvalidPatternError` and `DesaltError` in that order, then `std::exception` to `RuntimeError`. Include `vallis/chem/io/version.h` and the undercase `%rename`. Ignore the names the spec lists, and the C++ constructor by its exact signature. The construction shape, confirmed by the prototype, is:

```
%pythonnondynamic vallis::chem::desalt::Desalter;
%extend vallis::chem::desalt::Desalter {
    Desalter(bool custom_salts, const std::string& salt_path, bool strip_solvents,
             bool custom_solvents, const std::string& solvent_path, bool aggressive);
    std::vector<std::string> _desalt_into(const OEChem::OEMolBase& mol, OEChem::OEMolBase& out) const;
    std::size_t _pattern_count() const;
    bool _is_aggressive() const;
    %pythoncode %{
    def __init__(self, salt_file=None, solvent_file=None, strip_solvents=False, aggressive=False):
        custom_salts = salt_file is not None
        custom_solvents = solvent_file is not None
        _desalt_ext.Desalter_swiginit(self, _desalt_ext.new_Desalter(
            custom_salts,
            os.fsdecode(salt_file) if custom_salts else "",
            bool(strip_solvents) or custom_solvents,
            custom_solvents,
            os.fsdecode(solvent_file) if custom_solvents else "",
            bool(aggressive),
        ))
    %}
}
```

  Rules the C++ constructor keeps: a custom solvent path of `""` adds no patterns; a custom salt path always goes to `load_salt_patterns`, so `""` raises `PatternFileError`. `desalt(mol)` imports `oechem` inside the method, creates the `OEGraphMol` and calls `_desalt_into`, whose body is oedesalt's `DesaltInto`. `DesaltResult` is defined in the module's `%pythoncode` with oedesalt's `__slots__` and `__repr__`. Give `Desalter` a class docstring covering the constructor arguments and the two exceptions it raises.

- [ ] **Step 6: Write the package.** `python/vallis/chem/desalt/__init__.py` is a module docstring with an example, the re-exports from `vallis.chem._desalt`, and `__all__`. All of oedesalt's runtime loading goes.

- [ ] **Step 7: Register the extension** at the lines under Files: the SDK copy list and `add_dependencies`, the `_desalt.py` install exclusion, the SWIG block and both install lists, the build target, ruff, mypy, packages, `.gitignore`, the `_prepare` list and the `vallis.chem` docstring.

- [ ] **Step 8: Build and test.** Run BUILD, then `.venv/bin/python -m pytest tests/python/desalt`. Expected: 0 failed, with the 13 ported tests among those that pass.

- [ ] **Step 9: Run PYLINT.** Fix every new finding.

- [ ] **Step 10: Commit** as `feat: wrap vallis.chem.desalt with a SWIG Desalter and module exceptions`.

### Task 4: Packaging, alias cache and CI

**Risk tier:** high — changes the wheel manifest check whose result release jobs trust

**Depends on:** Task 3

**Files:**
- Modify: `scripts/check_wheel.py:36-38`, `tests/python/test_check_wheel.py:23-25` and after `:98`, `tests/python/test_runtime_alias_cache.py:30-67` and `:221-223`, `tests/python/test_sdk.py:67-80`, `.github/workflows/build-wheels.yml:559`, `BACKLOG.md:112`, `pyproject.toml:8`

**Interfaces:**
- Consumes: the module `vallis.chem.desalt`, the extension `vallis.chem._desalt_ext` and the SDK file `desalt.i` from Task 3.
- Produces: `check_wheel.py` with `"desalt"` in `_MODULES: list[str]`, so the WHEEL block passes for a wheel that ships the module.

- [ ] **Step 1: Extend the tests.**
  - `test_check_wheel.py`: add `desalt` to the module list, and `test_manifest_requires_desalt_files`, parametrized like grid's over `desalt/__init__.py`, `_desalt.py`, `_desalt_ext.abi3.so` (pattern `_desalt_ext.*`), `_sdk/swig/desalt.i` and `_sdk/include/vallis/chem/desalt/desalter.h`.
  - `test_runtime_alias_cache.py`: add `_desalt_ext` to `EXPECTED_BINARY_STEMS`. The load script desalts `c1ccncc1C(=O)NC.Cl` and prints `desalt_stripped=` and `desalt_extension=`; assert `Halides`, and that the extension path is under the cache.
  - `test_sdk.py`: `vallis/chem/desalt.h` and `desalt.i` are in the SDK.

- [ ] **Step 2: Run** `.venv/bin/python -m pytest tests/python/test_check_wheel.py tests/python/test_runtime_alias_cache.py tests/python/test_sdk.py`. Expected: the manifest tests fail because the checker does not know `desalt`. The alias and SDK tests pass, since Task 3 registered the extension.

- [ ] **Step 3: Add `desalt` to `_MODULES`** in `check_wheel.py` and run Step 2's command again. Expected: 0 failed.

- [ ] **Step 4: Update CI and the description.** The Windows smoke import at `build-wheels.yml:559` gains `vallis.chem.grid` and `vallis.chem.desalt`; delete the `BACKLOG.md:112` item about grid. The package description gains "desalting".

- [ ] **Step 5: Run WHEEL and PYLINT.** Never pass `--upload` or `--test-upload`.

- [ ] **Step 6: Commit** as `build: require vallis.chem.desalt in the wheel, SDK and CI checks`.

---

## Stage 3: Data fix

### Task 5: Keep each molecule data entry once

**Risk tier:** standard — changes the result of a ported function

**Depends on:** Task 4

**Files:**
- Modify: `src/desalt/desalter.cpp` (`Desalter::Desalt`), `include/vallis/chem/desalt/desalter.h` (its comment)
- Test: `tests/cpp/desalt/test_desalter.cpp`, `tests/python/desalt/test_desalt.py`

**Interfaces:**
- Consumes: `DesaltResult Desalter::Desalt(const OEChem::OEMolBase& mol) const` from Task 2, and `Desalter.desalt(mol) -> DesaltResult` from Task 3.
- Produces: the same signatures. `result.mol` holds each SD and generic data entry as often as the input does.

- [ ] **Step 1: Record the atom order before the fix.** For `c1ccccc1CCN.Cl.c1ccccc1CCO`, record the atomic numbers of the result in order, and use them as the expected values in Step 2's order test.

- [ ] **Step 2: Write the tests.** The input is that molecule titled `t`, with SD data added by `OEAddSDData` as `ID`=`42` and `ID`=`43`, and generic data added by `AddData` as `multi`=1 and `multi`=2.
  - C++ `Desalter.KeepsEachDataEntryOnce`: the result's SD pairs are exactly `{ID,42},{ID,43}` in that order, and it has exactly two `multi` entries with the values 1 and 2.
  - C++ `Desalter.DataFixKeepsAtomOrderAndTitle`: atomic numbers equal Step 1's, the title is `t`, and the canonical SMILES equals that of `c1ccccc1CCN.c1ccccc1CCO`.
  - C++ `Desalter.SingleSurvivorKeepsItsData`: with `c1ccccc1CCN.Cl`, the same data assertions hold.
  - C++ `Desalter.AllSaltResultHasOnlyTheTitle`: with `[Na].Cl`, there is no SD data and no `multi` entry, and the title is `t`.
  - Python `test_sd_data_is_not_repeated`: `[(p.GetTag(), p.GetValue()) for p in oechem.OEGetSDDataPairs(result.mol)] == [("ID", "42"), ("ID", "43")]`.

- [ ] **Step 3: Run them.** Run BUILD, then:

```bash
ctest --test-dir build/debug -R '^(Desalter|BundledPatterns)\.' --output-on-failure
.venv/bin/python -m pytest tests/python/desalt
```

  Expected: `KeepsEachDataEntryOnce` and the Python test fail with each entry twice. The other three pass.

- [ ] **Step 4: Implement.** In the multi-component path, before adding any surviving component after the first, delete all of its generic data: collect the distinct tags from `GetDataIter()` first, then call `DeleteData(tag)` for each. SD data is stored under a generic data tag, so this covers it. A comment says why: `OESubsetMol` gives every component a copy of the input's data and `OEAddMols` appends it again. Do not replace the loop with one subset of all survivors, which can reorder atoms.

- [ ] **Step 5: Run BUILD, Step 3's two test commands and LINT.** Expected: 32 C++ tests pass (28 after Task 3, whose review added one, and 4 new), 0 Python tests fail, and LINT is clean.

- [ ] **Step 6: Commit** as `fix: keep a desalted molecule's data once when several components survive`.

---

## Stage 4: Documentation, version and retirement

### Task 6: Documentation, version 0.6.0 and full acceptance

**Risk tier:** low — documentation and version strings; the rest is verification

**Depends on:** Task 5

**Files:**
- Modify: `README.md:1-57`, `:139-141`, before `:1485`, `:1551`, `:1567`, `:1582-1583`; `CHANGELOG.md`; `BACKLOG.md`; the version locations in `vrzn.toml`

**Interfaces:**
- Consumes: the Python API of Task 3, the C++ API below, and the WHEEL block, which passes since Task 4.

```cpp
// vallis::chem::desalt
static Desalter Desalter::WithBundledPatterns(bool strip_solvents = false, bool aggressive = false);
static Desalter Desalter::FromFiles(const std::string& salt_path, const std::string& solvent_path = "",
                                    bool aggressive = false);
DesaltResult Desalter::Desalt(const OEChem::OEMolBase& mol) const;    // .mol, .stripped_names
std::vector<SaltPattern> load_salt_patterns(const std::string& path);
std::vector<SaltPattern> bundled_salt_patterns();
std::vector<SaltPattern> bundled_solvent_patterns();
```

- Produces: vallis-chem 0.6.0 in the worktree, which oedesalt's notice names.

- [ ] **Step 1: README.** "Eight modules" becomes nine, with a `desalt` bullet. Add the module to every list named under Files, and add oedesalt 0.1.3 to the sources vallis-chem is built from. Add a `## desalt` section after `grid`, shaped like it: the matching rules from oedesalt's README (whole fragment, charge-agnostic, solvents opt-in, single components left alone, pure removal), Python and C++ examples, the constructor options, the errors, and the pattern-file format.

- [ ] **Step 2: Run the README examples.** Save them as `/private/tmp/desalt-port/example.py` and, wrapped in a `main` that prints the SMILES and the names, `/private/tmp/desalt-port/example.cpp`. Then:

```bash
.venv/bin/python /private/tmp/desalt-port/example.py
c++ -std=c++20 -Iinclude -I/Users/johnss51/Support/openeye/openeye/toolkits/include /private/tmp/desalt-port/example.cpp -o /private/tmp/desalt-port/example python/vallis/chem/libvallis_chem.dylib .venv/lib/python3.12/site-packages/openeye/libs/python3-osx-universal-clang++/liboe{chem,system,platform,math}-5.0.0.0.dylib -Wl,-rpath,"$PWD/python/vallis/chem" -Wl,-rpath,"$PWD/.venv/lib/python3.12/site-packages/openeye/libs/python3-osx-universal-clang++"
/private/tmp/desalt-port/example
```

  Expected: for aspirin.HCl, both report the canonical SMILES of aspirin and the single name `Halides`.

- [ ] **Step 3: Bump the version:** `vrzn bump minor -y`, then `git grep -n '0\.5\.0'`. Expected: every location in `vrzn.toml` holds 0.6.0, and the remaining matches are history or dependency text (the CHANGELOG's 0.5.0 entry). Update the README's "vallis-chem 0.5.0 is built from" sentence.

- [ ] **Step 4: CHANGELOG 0.6.0,** shaped like the 0.5.0 entry: the source (oedesalt 0.1.3, commit `2cd4f51`), the module, what a caller of oedesalt must change (import, `OEDesaltError` to `DesaltError`, no `__version__`), the two new C++ functions, and the data fix.

- [ ] **Step 5: BACKLOG.** Add four items: migrate oemmpa (it wraps `Desalter` in its own SWIG module, and moves from a static to the shared library); migrate oemlflow's `pre_steps/desalt.py`; and a directory given as a pattern file loads no patterns without an error on macOS, as in oedesalt; and a pattern file whose name is not valid UTF-8 raises `TypeError`, as `io.read` and `grid.read_map` do, because the path reaches C++ as a UTF-8 `std::string`.

- [ ] **Step 6: Run the full acceptance from a clean build.** Remove the worktree's `build/debug` with `rm -rf build/debug` and run BUILD. Then run these, plus PYLINT and WHEEL, as separate background jobs:

```bash
ctest --test-dir build/debug --output-on-failure -j 4
.venv/bin/python -m pytest tests
bash scripts/lint_cpp.sh build/debug
rg -i oedesalt include src swig python scripts tests
```

  Expected: 0 failed from `ctest` and pytest, exit 0 from the lint script, and no output from `rg`. If anything fails, check whether it also fails at commit `f61033c` before treating it as part of this work, and report it either way.

- [ ] **Step 7: Commit** as `docs: document vallis.chem.desalt and release it as a minor version`.

The CI run on all platforms needs a push. Report it as waiting for approval.

### Task 7: oedesalt 0.2.0, the release that warns

**Risk tier:** standard — changes a published package's import behavior

**Depends on:** Task 6

**Files, all in `/Users/johnss51/Development/cpp/oedesalt`:**
- Modify: `python/oedesalt/__init__.py:1-20`, `README.md:1`, the version locations in `vrzn.toml`, `swig/oedesalt.i` (its `%pythoncode` `__version__`, still `0.1.0`)
- Create: `tests/python/test_deprecation.py`

**Interfaces:**
- Consumes: the rename table under "Naming" in `/Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/docs/hyperpowers/specs/2026-12-23-desalt-port-design.md`, and the worktree's `.venv`.
- Produces: oedesalt 0.2.0 on the local branch `retire-oedesalt`, unpublished.

**Mirror:** maptitude commits `dc7454f` and `b213b39`.

- [ ] **Step 1: Create the branch.** `git -C /Users/johnss51/Development/cpp/oedesalt status --short --branch` shows `master` and no changes; if not, stop and report. Then run `git -C /Users/johnss51/Development/cpp/oedesalt switch -c retire-oedesalt`. Run the remaining steps from `/Users/johnss51/Development/cpp/oedesalt`.

- [ ] **Step 2: Write `test_deprecation.py`.** Each test runs a new interpreter.
  - `test_import_warns_once_and_names_the_replacement`: importing under `warnings.catch_warnings(record=True)` with the filter `always` records exactly one `DeprecationWarning` that mentions `oedesalt`, and its text contains `vallis.chem.desalt` and `pip install vallis-chem`.
  - `test_warning_points_at_the_importer`: for a script file that imports oedesalt, the warning's `filename` is that script.
  - `test_public_names_still_work`: every name in `oedesalt.__all__` resolves, and `Desalter().desalt` on aspirin.HCl gives `["Halides"]`.

- [ ] **Step 3: Build, run it and see the first two fail.**

```bash
cmake -S . -B /private/tmp/desalt-port/oedesalt-0.2.0-build -DCMAKE_BUILD_TYPE=Debug -DOEDESALT_BUILD_TESTS=ON -DOEDESALT_BUILD_PYTHON=ON -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/.venv/bin/python -DSWIG_EXECUTABLE=/opt/homebrew/bin/swig
cmake --build /private/tmp/desalt-port/oedesalt-0.2.0-build -j 8
env PYTHONPATH=python /Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/.venv/bin/python -m pytest tests/python/test_deprecation.py
```

  Expected: 2 failed, 1 passed. The build writes its extension into `python/oedesalt/`, where git ignores it.

- [ ] **Step 4: Add the warning** before the runtime loading, with `stacklevel=2` and the text `oedesalt is retired; use vallis.chem.desalt (pip install vallis-chem)`.

- [ ] **Step 5: Add the README notice** at the top, as maptitude's does: retired, use `vallis.chem.desalt`, the import "emits" a `DeprecationWarning` from 0.2.0, nothing else changed from 0.1.3, then the spec's rename table without its private row.

- [ ] **Step 6: Bump with `vrzn bump minor -y`** and set the stale `%pythoncode` version to `0.2.0`. Expected: 0.2.0 in every location.

- [ ] **Step 7: Verify.**

```bash
cmake --build /private/tmp/desalt-port/oedesalt-0.2.0-build -j 8
ctest --test-dir /private/tmp/desalt-port/oedesalt-0.2.0-build --output-on-failure
env PYTHONPATH=python /Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/.venv/bin/python -m pytest tests/python
/Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/.venv/bin/python scripts/build_python.py --python /Users/johnss51/Development/cpp/vallis-chem/.worktrees/desalt-port/.venv/bin/python --openeye-root /Users/johnss51/Support/openeye/openeye/toolkits
uv venv --clear --python 3.12 /private/tmp/desalt-port/oedesalt-env
uv pip install --python /private/tmp/desalt-port/oedesalt-env/bin/python --extra-index-url https://pypi.anaconda.org/openeye/simple openeye-toolkits==2026.1.0 dist/oedesalt-0.2.0-*.whl
/private/tmp/desalt-port/oedesalt-env/bin/python -P -W always::DeprecationWarning -c "import oedesalt; from openeye import oechem; m = oechem.OEGraphMol(); oechem.OESmilesToMol(m, 'CC(=O)Oc1ccccc1C(=O)O.Cl'); print(oedesalt.__version__, oedesalt.Desalter().desalt(m).stripped_names)"
```

  Expected: 21 C++ tests and 18 Python tests pass. The last command prints one `DeprecationWarning` naming `vallis.chem.desalt` on stderr, then `0.2.0 ['Halides']`.

- [ ] **Step 8: Commit** as `chore: deprecate oedesalt in favor of vallis.chem.desalt and release 0.2.0`. Do not push, tag or publish. Publishing waits for vallis-chem 0.6.0 to be installable and for the user's approval.
