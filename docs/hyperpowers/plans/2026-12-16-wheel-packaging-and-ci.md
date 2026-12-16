# Wheel Packaging and CI Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-12-16-wheel-packaging-and-ci-design.md

**Goal:** vallis-chem and vallis-bio build, test and publish complete, loadable cp311-abi3 wheels from GitHub Actions on Linux, macOS arm64 and Windows, vallis-chem first.

**Architecture:** Each repository installs its wheel contents with its own CMake `install()` rules in a `python` component, which scikit-build-core packages alone; binaries carry only relative search paths. A `scripts/check_wheel.py` in each repository checks the finished wheel's file list and the installed binaries' search paths, locally and in CI. The workflows are adapted to the vallis names and layout, and the release runs in the spec's order with the owner's go-ahead at each push.

**Tech Stack:** CMake 3.26+, scikit-build-core, SWIG 4.4.1+, cmake-openeye v1.3.0, OpenEye Toolkits 2026.1, auditwheel, delocate, GitHub Actions, PyPI trusted publishing, pytest.

## Global Constraints

- Python wheels are `cp311-abi3`, built once per platform (`wheel.py-api = "cp311"`).
- Wheels are built against OpenEye Toolkits 2026.1, linked shared from the `openeye-toolkits` wheel; the runtime requirement stays `openeye-toolkits>=2026.1`. CMake 3.26 or newer. SWIG 4.4.1 or newer.
- One vallis-chem version is the selected release, initially 0.1.0. vallis-bio's pin, its CI install of vallis-chem and its CI checkout tag all name that version.
- `vallis` stays a PEP 420 namespace package: no wheel ships `vallis/__init__.py`.
- No wheel contains an OpenEye library, and the vallis-bio wheel contains no vallis-chem library.
- No binary in a wheel carries an absolute build-machine path in its RPATH, RUNPATH or install name.
- vallis-bio pins `vallis-chem==<selected version>` in both `build-system.requires` and `project.dependencies`; vrzn does not track the pin.
- vrzn owns every version string. Both packages are first released as 0.1.0. Do not hand-edit `version` fields.
- Author metadata in both root `pyproject.toml` files: `{ name = "Scott Johnson", email = "scott@meridianmoon.llc" }`.
- cmake-openeye and the openeye-swig cookiecutter are not changed.
- Nothing is pushed and no tag is created without the owner's go-ahead for that step. The controller asks before dispatching each task marked **Owner go-ahead**.
- Release mechanics: the feature branches are pushed with `main`, and the manual workflow runs use the feature branch (`gh workflow run build-wheels.yml --ref wheel-packaging-ci`). Before a tag, the feature branch is fast-forward merged into `main` locally and `main` is pushed; the tag goes on `main`. Fix commits found by CI land on the feature branch and are pushed under the go-ahead already given for that task.
- Work happens on branch `wheel-packaging-ci` in both repositories. SDD Setup creates it in vallis-chem from `main` (new branch in place) before Task 1; Task 4 creates it in `/Users/johnss51/Development/cpp/vallis-bio` from `main`.
- Commit messages: conventional prefixes (`feat:`, `fix:`, `build:`, `ci:`, `test:`, `docs:`), no attribution or `Co-Authored-By` lines.
- Committed files (workflows included) must not carry the corporate proxy host, the `NO_PROXY` list or the GCP project id; the workflows read GCP identities only from `secrets.*` and `vars.*`. Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- Before each commit that changes Python, run `ruff check` and `mypy` from that repository's root (both are on PATH and read the repository's `pyproject.toml`) and expect no findings.
- Git writes fail in the Bash sandbox in this environment ("Operation not permitted" on `.git/index.lock`); retry the same git command with the sandbox disabled. `git push` may need the same.
- Install build tools only into a project `.venv` or a scratch virtual environment under `$TMPDIR`, never into a shared micromamba environment.
- Scratch environment recipe, referred to below as "a scratch venv `<name>`" (run from the repository root):
  1. `OE_VERSION=$(.venv/bin/python -c "import importlib.metadata as m; print(m.version('openeye-toolkits'))")`
  2. `uv venv --python 3.11 "$TMPDIR/<name>"`
  3. `uv pip install --python "$TMPDIR/<name>/bin/python" --extra-index-url https://pypi.anaconda.org/openeye/simple "openeye-toolkits==$OE_VERSION" pytest`
  4. A build venv also gets `uv pip install --python "$TMPDIR/<name>/bin/python" scikit-build-core ninja cmake "swig>=4.4.1" delocate wheel pip`.
  Expected: `"$TMPDIR/<name>/bin/python" -c "from openeye import oechem; print(oechem.OEToolkitsGetRelease())"` prints a 2026.1 release.
- CI fix scope (Tasks 9 and 11): a fix for a CI failure may change only `CMakeLists.txt`, `swig/CMakeLists.txt`, `cmake/*`, `pyproject.toml`, `.github/workflows/build-wheels.yml`, `scripts/build_python.py`, `scripts/check_wheel.py`, `scripts/check_tag.sh` and tests. A failure whose fix needs C++ sources, SWIG interfaces or the runtime Python (`_openeye_runtime.py`, package `__init__.py` files) stops the task as BLOCKED, for the controller to add a scoped task.
- Python changes pass `ruff check` and `mypy` with each repository's configuration. Python docstrings are reStructuredText.
- **Merge-expected files:** `CHANGELOG.md`, `BACKLOG.md`, `pyproject.toml`

## Review Focus

1. A wheel built on a machine that also has an editable checkout: stale editable copies in `python/vallis/<pkg>/` (`.so`, `.dylib`, generated proxies, `_sdk/`) must never reach the wheel. Task 2 and Task 5 build the wheel after an editable build exists and `check_wheel.py manifest` must pass.
2. The tests run from the repository checkout against an installed wheel: tests that restage the SDK into `python/vallis/chem/_sdk` while reading the installed package would compare the wrong directories. Task 3 adds the guard and its test.
3. The vallis-bio wheel's repair step on Linux and macOS finding `libvallis_chem` through `../chem`, which does not exist inside an unpacked wheel: the repair must neither fail nor copy the library in. Task 6 (delocate) and Task 8 (auditwheel) exclude it, and `check_wheel.py manifest` rejects a copy.
4. A tag whose version differs from the wheel version (for example `v0.1` or `v0.1.0` pushed before the vrzn bump): the publish job must refuse. Task 7 adds the check and a dry run of its shell logic.
5. A user with only vallis-bio checked out running the test suite: the golden test must skip with a message naming the expected directory. Task 4 tests the skip.

## Grounding

- CMake target properties and RPATH switch: `CMakeLists.txt:178-194` (vallis-chem), the `_VALLIS_CHEM_ORIGIN` pair and `BUILD_WITH_INSTALL_RPATH TRUE`.
- Existing default-component install rules: `CMakeLists.txt:319-333` (vallis-chem), `/Users/johnss51/Development/cpp/vallis-bio/CMakeLists.txt:261-275`.
- SDK staging target: `CMakeLists.txt:240-306` (vallis-chem), `vallis_chem_sdk` and `VALLIS_CHEM_SDK_DIR`.
- SDK imported target: `cmake/VallisChemConfig.cmake.in:11-18`.
- Extension RPATH and output names: `swig/CMakeLists.txt:24-81` (vallis-chem), `/Users/johnss51/Development/cpp/vallis-bio/swig/CMakeLists.txt:54-61`.
- Where cmake-openeye writes the proxy and how it renames it: `build/debug/_deps/cmake_openeye-src/OpenEyeSWIG.cmake:350-354` (fetched source, present after a configure), `${CMAKE_CURRENT_BINARY_DIR}/${_MODULE_NAME}.py` renamed `${ARG_NAME}.py`; `_build_info.py` at `${CMAKE_CURRENT_BINARY_DIR}/_build_info.py` (same file, lines 405-410).
- Wheel build and macOS post-processing: `scripts/build_python.py:389-449` (`build_wheel`), `451-553` (`run_delocate`), `556-618` (`fix_rpath_and_sign`).
- Windows DLL directory handle kept for the process: `python/vallis/chem/_openeye_runtime.py:38-40` and `519-551`.
- Test that runs a script as a subprocess: `tests/python/MolHealth/test_generate_allen_1987.py:12-40`.
- Test that patches `sys.platform` and `os.add_dll_directory`: `tests/python/MolHealth/test_dll_directory.py:24-60`.
- Test that runs only against an installed wheel: `tests/python/MolIO/test_package_notices.py:12-19` (`VALLIS_CHEM_CHECK_INSTALLED=1`).
- Golden test's directory lookup: `/Users/johnss51/Development/cpp/vallis-bio/tests/python/StructureHealth/test_cli_golden.py:26-28`.
- Workflow Linux repair and test steps: `.github/workflows/build-wheels.yml:126-176`; macOS job `177-282`; Windows abi3 check `376-404`; collect and publish `438-481`.
- Naming: Python functions and variables `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`; output lines of the checker: none: no existing pattern for a wheel checker's output (this plan fixes it as `<kind>: <path>[: <detail>]`).

---

## Stage 1: vallis-chem wheel

### Task 1: vallis-chem wheel checker

**Risk tier:** high — new script whose output CI trusts

**Depends on:** none

**Files:**
- Create: `scripts/check_wheel.py`
- Test: `tests/python/test_check_wheel.py`

**Interfaces:**
- Produces, in `scripts/check_wheel.py` (stdlib only, Python 3.11):
  - `PACKAGE = "vallis.chem"`, `DIST_NAME = "vallis_chem"`, `ENTRY_POINT = "mol_doctor = vallis.chem.MolHealth.cli:main"`
  - `library_name(platform_tag: str) -> str`: `vallis_chem.dll` when the tag starts with `win`, `libvallis_chem.dylib` when it starts with `macosx`, else `libvallis_chem.so`.
  - `required_paths(platform_tag: str) -> list[str]`: exact archive paths and `fnmatch` patterns, listed under Step 1.
  - `forbidden_paths(names: list[str]) -> list[str]`: the archive names that break a rule, each as `forbidden: <name>`.
  - `check_manifest(wheel: Path) -> list[str]`: problems, each `missing: <pattern>` or `forbidden: <name>` or `entry-point: <ENTRY_POINT> not declared`; empty when the wheel passes. The platform tag is the last dash field of the file name without `.whl`.
  - `rpath_problems(entries: list[str], origin: str) -> list[str]`: the entries that do not start with `origin` (`$ORIGIN` or `@loader_path`).
  - `check_linking(package: str) -> list[str]`: imports `package`, then for every extension `_<Name>_ext.*` in its directory imports `package + "._" + Name`; on Linux runs `readelf -d` and `ldd`, on macOS `otool -l` and `otool -L`, on every `*.so`/`*.dylib` in the package directory; on Windows only imports. Problems: `import: <module>: <error>`, `bad-rpath: <file>: <entry>`, `not-found: <file>: <library>`, `absolute: <file>: <path>` (macOS `otool -L` paths starting `/` outside `/usr/lib/` and `/System/`).
  - `main(argv: list[str] | None = None) -> int`: `check_wheel.py manifest <wheel>` or `check_wheel.py linking <package>`; prints each problem on its own line, then `ok: <n> checks` or `failed: <n> problems`; returns 0 or 1; usage errors return 2.

**Mirror:** `tests/python/MolHealth/test_generate_allen_1987.py:12-40`, loading and running a script under `scripts/`.

- [ ] **Step 1: Write the failing tests**

Load the script with `importlib.util.spec_from_file_location` from `ROOT / "scripts" / "check_wheel.py"`. Build synthetic wheels in `tmp_path` with `zipfile`, each with a `vallis_chem-0.1.0.dist-info/entry_points.txt` holding `[console_scripts]\nmol_doctor = vallis.chem.MolHealth.cli:main\n` unless a test says otherwise. The complete vallis-chem file list a passing macOS wheel holds:

```python
COMPLETE = [
    "vallis/chem/__init__.py", "vallis/chem/_openeye_runtime.py", "vallis/chem/py.typed",
    "vallis/chem/MolIO/__init__.py", "vallis/chem/MolHealth/__init__.py",
    "vallis/chem/MolHealth/cli/__init__.py",
    "vallis/chem/_MolIO.py", "vallis/chem/_MolHealth.py", "vallis/chem/_build_info.py",
    "vallis/chem/_MolIO_ext.abi3.so", "vallis/chem/_MolHealth_ext.abi3.so",
    "vallis/chem/libvallis_chem.dylib",
    "vallis/chem/_sdk/cmake/VallisChemConfig.cmake",
    "vallis/chem/_sdk/cmake/VallisChemConfigVersion.cmake",
    "vallis/chem/_sdk/include/vallis/chem/MolHealth/MolHealth.h",
    "vallis/chem/_sdk/include/vallis/chem/MolIO/MolIO.h",
    "vallis/chem/_sdk/swig/MolIO.i", "vallis/chem/_sdk/swig/MolHealth.i",
]
MAC = "vallis_chem-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
WIN = "vallis_chem-0.1.0-cp311-abi3-win_amd64.whl"
```

Tests and their assertions:

```python
def test_complete_wheel_passes(tmp_path): assert check.check_manifest(make(tmp_path, MAC, COMPLETE)) == []

def test_missing_library_is_reported(tmp_path):
    files = [f for f in COMPLETE if not f.endswith(".dylib")]
    assert check.check_manifest(make(tmp_path, MAC, files)) == ["missing: vallis/chem/libvallis_chem.dylib"]

def test_windows_needs_import_library(tmp_path):
    files = [f.replace(".abi3.so", ".pyd").replace("libvallis_chem.dylib", "vallis_chem.dll") for f in COMPLETE]
    assert check.check_manifest(make(tmp_path, WIN, files)) == ["missing: vallis/chem/_sdk/lib/vallis_chem.lib"]

@pytest.mark.parametrize("extra", [
    "vallis/__init__.py", "vallis/chem/liboechem-4.3.0.so", "vallis/chem/oechem-4.3.0.dll",
    "vallis/chem/liboechem.so", "vallis/chem/oechem.dll", "vallis/chem/liboesystem.dylib",
    "openeye/libs/x/liboesystem.dylib", "vallis_chem.libs/libz-123.so.1", "vallis/chem/.dylibs/libfoo.dylib",
])
def test_forbidden_files_are_reported(tmp_path, extra):
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == [f"forbidden: {extra}"]

def test_missing_entry_point_is_reported(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE, entry_points="")) == [
        "entry-point: mol_doctor = vallis.chem.MolHealth.cli:main not declared"]

def test_rpath_problems():
    assert check.rpath_problems(["$ORIGIN", "$ORIGIN/../../openeye/libs/x", "/home/runner/oe"], "$ORIGIN") == ["/home/runner/oe"]

def test_main_exit_codes(tmp_path, capsys):
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE))]) == 0
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE[1:]))]) == 1
    assert check.main([]) == 2

def test_linking_on_the_installed_package():
    # Runs against whatever vallis.chem this interpreter imports (editable or wheel).
    assert check.check_linking("vallis.chem") == []
```

Required patterns in `required_paths`: every non-binary entry of `COMPLETE` exactly, `vallis/chem/_MolIO_ext.*`, `vallis/chem/_MolHealth_ext.*`, `vallis/chem/<library_name(tag)>`, and on Windows `vallis/chem/_sdk/lib/vallis_chem.lib`. Forbidden rules: `vallis/__init__.py`; any path under `openeye/`; any path with a directory component ending `.libs` or equal to `.dylibs`; any basename matching `^(lib)?oe[a-z0-9]*([-.][0-9][0-9.]*)?\.(so|dylib|dll)(\.[0-9.]+)?$` (versioned and unversioned OpenEye names).

`test_linking_on_the_installed_package` runs against the editable install here. Before this task, the editable copies carry absolute RPATHs (cmake-openeye's editable step), so the editable package must be exempt: `check_linking` checks search paths only when the package directory is not inside a source checkout, detected by a sibling `pyproject.toml` at `Path(package_dir).parents[1]`. An editable package still gets the import and `not-found` checks.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `.venv/bin/python -m pytest tests/python/test_check_wheel.py -v`
Expected: FAIL (script missing).

- [ ] **Step 3: Implement `scripts/check_wheel.py` to the Interfaces above**

Parse `readelf -d` lines containing `(RPATH)` or `(RUNPATH)` (value inside `[...]`, split on `:`), `ldd` lines containing `not found`, `otool -l` `cmd LC_RPATH` blocks (the `path` line that follows), and `otool -L` dependency lines.

- [ ] **Step 4: Run the tests to verify they pass; run ruff and mypy**

Run: `.venv/bin/python -m pytest tests/python/test_check_wheel.py -v`, then `ruff check scripts/check_wheel.py tests/python/test_check_wheel.py` and `mypy`
Expected: all pass, no findings.

- [ ] **Step 5: Commit**

```bash
git add scripts/check_wheel.py tests/python/test_check_wheel.py
git commit -m "test: add the wheel manifest and linking checker"
```

### Task 2: vallis-chem install rules and wheel configuration

**Risk tier:** standard — multi-file build integration

**Depends on:** Task 1

**Files:**
- Modify: `CMakeLists.txt:178-194` (RPATH, export-all), `CMakeLists.txt:319-333` (add `python` component rules)
- Modify: `swig/CMakeLists.txt` (install rules for proxies and `_build_info.py`)
- Modify: `cmake/VallisChemConfig.cmake.in:11-18`
- Modify: `pyproject.toml` (`[project]` authors, `[tool.scikit-build]`, `[tool.oe-build]`)

**Interfaces:**
- Consumes: `scripts/check_wheel.py manifest <wheel>` (Task 1).
- Produces: `pip wheel . --no-build-isolation` yields `dist/vallis_chem-0.1.0-cp311-abi3-<platform>.whl` holding exactly Part 1 of the spec. `[tool.oe-build] package-name = "vallis_chem"`.

- [ ] **Step 1: Set up a scratch build environment and record the failing baseline**

Make a scratch build venv `vallis-chem-build-venv` (Global Constraints recipe, steps 1-4). Run `"$TMPDIR/vallis-chem-build-venv/bin/python" scripts/build_python.py --python "$TMPDIR/vallis-chem-build-venv/bin/python" --clean --verbose` (OPENEYE_ROOT comes from `CMakeUserPresets.json`), then `.venv/bin/python scripts/check_wheel.py manifest dist/vallis*.whl`.
Expected now: the build either finds no `vallischem-*.whl` or the manifest check prints `missing:` lines. Record which.

- [ ] **Step 2: pyproject**

In `[tool.scikit-build]`: `cmake.version = ">=3.26"`, `build.targets = ["_MolIO_python", "_MolHealth_python", "vallis_chem_sdk"]`, `install.components = ["python"]`, `wheel.packages = []`. In `[tool.oe-build]`: `package-name = "vallis_chem"`, `rpath-strategy = "none"` (Task 3 gives the value its meaning). Authors per Global Constraints.

- [ ] **Step 3: CMake**

- `vallis_chem` properties: `WINDOWS_EXPORT_ALL_SYMBOLS ON`; `INSTALL_RPATH` is `${_VALLIS_CHEM_ORIGIN};${_VALLIS_CHEM_ORIGIN}/../../openeye/libs/${OpenEyePython_PLATFORM}` when `SKBUILD` is set, and that pair plus `${OPENEYE_RUNTIME_LIB_DIR}` otherwise. Update the comment above it.
- New rules after the existing ones. `install(TARGETS)` takes `COMPONENT` per artifact group, so each group names it: `install(TARGETS vallis_chem LIBRARY DESTINATION vallis/chem COMPONENT python RUNTIME DESTINATION vallis/chem COMPONENT python ARCHIVE DESTINATION vallis/chem/_sdk/lib COMPONENT python)`; `install(TARGETS _MolIO_python _MolHealth_python LIBRARY DESTINATION vallis/chem COMPONENT python RUNTIME DESTINATION vallis/chem COMPONENT python)` (in `swig/CMakeLists.txt`); the `install(FILES)` and `install(DIRECTORY)` rules below each take `COMPONENT python`: each proxy `${CMAKE_CURRENT_BINARY_DIR}/__<Module>.py` renamed `_<Module>.py`, and `${CMAKE_CURRENT_BINARY_DIR}/_build_info.py`, to `vallis/chem`; `install(DIRECTORY python/vallis/chem/ DESTINATION vallis/chem FILES_MATCHING PATTERN "*.py" PATTERN "py.typed")` excluding `_sdk`, `__pycache__`, `_MolIO.py`, `_MolHealth.py`, `_build_info.py`; `install(DIRECTORY ${VALLIS_CHEM_SDK_DIR}/ DESTINATION vallis/chem/_sdk)`.
- Targets are installed with `install(TARGETS ...)`, never from the editable copies, and keep `BUILD_WITH_INSTALL_RPATH TRUE` so installing rewrites nothing (a rewrite on macOS would invalidate the arm64 signature).
- `VallisChemConfig.cmake.in`: on `WIN32`, also set `IMPORTED_IMPLIB "${CMAKE_CURRENT_LIST_DIR}/../lib/vallis_chem.lib"`. The import library reaches `_sdk/lib/` through the `ARCHIVE DESTINATION` above; nothing new is staged for editable builds.

- [ ] **Step 4: Build and check**

Run the Step 1 build again, then `python scripts/check_wheel.py manifest dist/vallis_chem-0.1.0-cp311-abi3-*.whl`.
Expected: `ok:` and exit 0. Also `unzip -l` shows no `_MolIO/` or `_MolHealth/` top-level directory.

- [ ] **Step 5: Editable build still works**

Run: `cmake --build build/debug` and `.venv/bin/python -m pytest tests/python -q`
Expected: the same pass count as before this task (505 passed, 2 skipped, plus Task 1's tests).

- [ ] **Step 6: Commit**

```bash
git add CMakeLists.txt swig/CMakeLists.txt cmake/VallisChemConfig.cmake.in pyproject.toml
git commit -m "build: install the vallis-chem wheel contents in a python component"
```

### Task 3: vallis-chem build script and the installed-wheel test run

**Risk tier:** high — changes the script that produces the published wheel

**Depends on:** Task 2

**Files:**
- Modify: `scripts/build_python.py:389-449`, `556-618`
- Modify: `tests/python/test_sdk.py:20-80`
- Create: `tests/python/test_build_python.py`
- Modify: `BACKLOG.md`, `CHANGELOG.md`

**Interfaces:**
- Consumes: the wheel from Task 2; `scripts/check_wheel.py linking vallis.chem` (Task 1).
- Produces: `verify_macos_signatures(wheel_file: Path) -> list[str]` in `scripts/build_python.py`, returning the archive paths of Mach-O files (`*.so`, `*.dylib`) for which `codesign --verify --strict` fails; `rpath-strategy = "none"` makes `fix_rpath_and_sign` return the wheel unchanged.

- [ ] **Step 1: Write the failing SDK-test guard test**

In `tests/python/test_sdk.py` add `_installed_from_checkout() -> bool` (true when `Path(get_cmake_dir()).resolve()` is inside `REPO_ROOT / "python"`). Every test that calls `_stage_sdk()` or compares against the staged tree skips with `"vallis.chem is installed outside this checkout"` when it is false. `test_config_is_consumable` skips with `"cmake not on PATH"` when `shutil.which("cmake")` is None. New test:

```python
def test_restaging_skips_outside_checkout(monkeypatch, tmp_path):
    monkeypatch.setattr(vallis.chem, "_SDK_ROOT", tmp_path)
    (tmp_path / "cmake").mkdir()
    assert not _installed_from_checkout()
```

Run: `.venv/bin/python -m pytest tests/python/test_sdk.py -v`; expected FAIL (name missing), then implement and expect PASS.

- [ ] **Step 2: Write the failing signature-check tests**

New file `tests/python/test_build_python.py`, loading `scripts/build_python.py` with `importlib.util.spec_from_file_location`. Build a wheel in `tmp_path` holding `vallis/chem/a.abi3.so`, `vallis/chem/libb.dylib` and `vallis/chem/c.py`, and patch the module's `subprocess.run` with a fake that records each command and returns `returncode=1` only when the path ends in `libb.dylib`:

```python
def test_reports_only_failing_binaries(tmp_path, monkeypatch):
    assert bp.verify_macos_signatures(wheel) == ["vallis/chem/libb.dylib"]
    assert all(cmd[:3] == ["codesign", "--verify", "--strict"] for cmd in calls)
    assert len(calls) == 2  # c.py is not checked

def test_none_strategy_leaves_the_wheel_alone(tmp_path):
    before = wheel.read_bytes()
    assert bp.fix_rpath_and_sign(wheel, {"PLATFORM": "x"}, {"package-name": "vallis_chem", "rpath-strategy": "none"}) == wheel
    assert wheel.read_bytes() == before

def test_delocate_excludes_configured_libraries(tmp_path, monkeypatch):
    # patch subprocess.run to record the command and return returncode=0 with empty output
    bp.run_delocate(tmp_path, "python", wheel, {"PLATFORM": "x"},
                    {"package-name": "vallis_bio", "delocate-exclude": ["libvallis_chem"]})
    cmd = calls[0]
    assert cmd[cmd.index("--exclude") + 1] == "libvallis_chem"
```

Run: `.venv/bin/python -m pytest tests/python/test_build_python.py -v`; expected FAIL.

- [ ] **Step 3: build_python.py**

`run_delocate` passes `--exclude <name>` to `delocate.cmd.delocate_wheel` for each entry of the optional `[tool.oe-build] delocate-exclude` list (empty by default). `verify_macos_signatures` extracts the wheel to a temporary directory, runs `codesign --verify --strict <file>` with `check=False` on every `*.so` and `*.dylib`, and returns the archive paths (POSIX form, sorted) whose return code is non-zero. `fix_rpath_and_sign`: when `rpath-strategy` is `"none"`, return `wheel_file` without unpacking. `build_wheel`: on Darwin, after `run_delocate`, call `verify_macos_signatures`; for each returned path print `print_error(f"invalid code signature: {path}")` and return None. The script stays identical in both repositories (Task 6 copies it). Run the Step 2 tests again; expected PASS.

- [ ] **Step 4: Install the wheel into a clean environment and run the checks**

Make a scratch venv `vallis-chem-test-venv` (recipe steps 1-3), then `uv pip install --python "$TMPDIR/vallis-chem-test-venv/bin/python" dist/vallis_chem-0.1.0-*.whl`. From the repository root run:
`$TMPDIR/vallis-chem-test-venv/bin/python scripts/check_wheel.py linking vallis.chem` and `VALLIS_CHEM_CHECK_INSTALLED=1 $TMPDIR/vallis-chem-test-venv/bin/python -m pytest tests/python -q`
Expected: `ok:`; pytest passes with skips only for the viewer extra, `VALLIS_MOLHEALTH_ALLEN_PDF`, the restaging tests and `cmake not on PATH`. `test_installed_distribution_carries_notices` passes.

- [ ] **Step 5: Backlog and changelog**

Remove from `BACKLOG.md`: the "Wheel and CI packaging (deferred ...)" item, the placeholder author email item, and the SDK-tests item about bare `cmake` and `/fast`. Keep the Linux RUNPATH re-check item until Task 9 sees Linux green. Add to `CHANGELOG.md` under `## 0.1.0` a bullet: wheels ship `vallis/chem/` with the extensions, `libvallis_chem` and the SDK, use relative search paths only, and are checked by `scripts/check_wheel.py`.

- [ ] **Step 6: Commit**

```bash
git add scripts/build_python.py tests/python/test_sdk.py tests/python/test_build_python.py BACKLOG.md CHANGELOG.md
git commit -m "build: verify macOS signatures and test the installed vallis-chem wheel"
```

## Stage 2: vallis-bio wheel

All paths in this stage are relative to `/Users/johnss51/Development/cpp/vallis-bio`, on its branch `wheel-packaging-ci`.

### Task 4: vallis-bio runtime and test fixes

**Risk tier:** standard — runtime loading change on Windows

**Depends on:** none

**Files:**
- Modify: `python/vallis/bio/__init__.py`
- Modify: `tests/python/StructureHealth/test_cli_golden.py:26-60`
- Create: `tests/python/test_dll_directory.py`

**Interfaces:**
- Produces: `vallis.bio._CHEM_DLL_DIRECTORIES: list[Any]` and `vallis.bio._add_chem_dll_directory() -> None`, called before `_prepare(...)`; on `sys.platform == "win32"` it calls `os.add_dll_directory(str(Path(vallis.chem.__file__).parent))` once and appends the handle; elsewhere it does nothing. An `OSError` is swallowed, as `_openeye_runtime._add_openeye_dll_directory` does.
- Produces: the golden test reads `VALLIS_CHEM_CHECKOUT` (a vallis-chem checkout directory), defaulting to `REPO_ROOT.parent / "vallis-chem"`, and skips every golden test with `f"no vallis-chem checkout at {checkout}; set VALLIS_CHEM_CHECKOUT"` when `<checkout>/docs/migration/golden` is not a directory.

**Mirror:** `/Users/johnss51/Development/cpp/vallis-chem/tests/python/MolHealth/test_dll_directory.py:24-60`

- [ ] **Step 1: Create the branch and write the failing tests**

`git switch -c wheel-packaging-ci` in vallis-bio. Tests:

```python
@pytest.mark.parametrize("platform", ["darwin", "linux"])
def test_inert_off_windows(monkeypatch, platform):  # registered == [] after _add_chem_dll_directory()
def test_registers_vallis_chem_directory(monkeypatch):
    # sys.platform "win32", os.add_dll_directory recording, _CHEM_DLL_DIRECTORIES patched to []
    # assert registered == [str(Path(vallis.chem.__file__).parent)] and len(handles) == 1
def test_registered_before_extension_loads():
    # ast of vallis/bio/__init__.py: the _add_chem_dll_directory() call's line < the _prepare(...) call's line
def test_golden_skips_without_checkout(tmp_path):
    # subprocess.run([sys.executable, "-m", "pytest", <path of test_cli_golden.py>, "-q", "-rs"],
    #                env={**os.environ, "VALLIS_CHEM_CHECKOUT": str(tmp_path)}, capture_output=True, text=True)
    # assert returncode == 0 and "no vallis-chem checkout at" in stdout and " passed" not in stdout
```

Run: `.venv/bin/python -m pytest tests/python/test_dll_directory.py -v`; expected FAIL.

- [ ] **Step 2: Implement both changes; run the full Python suite**

Run: `.venv/bin/python -m pytest tests/python -q`
Expected: 85 passed, 1 skipped as before, plus the new tests passing.

- [ ] **Step 3: Commit**

```bash
git add python/vallis/bio/__init__.py tests/python/test_dll_directory.py tests/python/StructureHealth/test_cli_golden.py
git commit -m "feat: register vallis-chem's DLL directory on Windows and locate the golden files"
```

### Task 5: vallis-bio wheel checker

**Risk tier:** high — new script whose output CI trusts

**Depends on:** Task 1, Task 4

**Files:**
- Create: `scripts/check_wheel.py` (copied from vallis-chem's, constants and rules changed)
- Test: `tests/python/test_check_wheel.py`

**Interfaces:**
- Consumes: vallis-chem's `scripts/check_wheel.py` (Task 1) as the starting copy; same function names and signatures.
- Produces: `PACKAGE = "vallis.bio"`, `DIST_NAME = "vallis_bio"`, `ENTRY_POINT = "structure_doctor = vallis.bio.StructureHealth.cli:main"`; `library_name` returns `vallis_bio.dll` / `libvallis_bio.dylib` / `libvallis_bio.so`; no Windows import library is required. Forbidden rules: vallis-chem's, plus any path under `vallis/chem/` and any basename containing `vallis_chem`.

- [ ] **Step 1: Write the failing tests**

The same tests as vallis-chem's `tests/python/test_check_wheel.py`, with this complete list and wheel names `vallis_bio-0.1.0-cp311-abi3-macosx_11_0_arm64.whl` / `...-win_amd64.whl`:

```python
COMPLETE = [
    "vallis/bio/__init__.py", "vallis/bio/py.typed",
    "vallis/bio/StructureHealth/__init__.py", "vallis/bio/StructureHealth/cli/__init__.py",
    "vallis/bio/_StructureHealth.py", "vallis/bio/_build_info.py",
    "vallis/bio/_StructureHealth_ext.abi3.so", "vallis/bio/libvallis_bio.dylib",
]
```

Replace `test_windows_needs_import_library` with `test_windows_complete_wheel_passes` (the `.pyd`/`vallis_bio.dll` variant gives `[]`), and add `"vallis/chem/libvallis_chem.dylib"`, `"vallis/bio/libvallis_chem.so"`, `"vallis/bio/liboechem.so"` and `"vallis/bio/oechem.dll"` to the forbidden parametrization. `test_linking_on_the_installed_package` checks `"vallis.bio"`.

- [ ] **Step 2: Run to verify failure; implement; run to verify pass; ruff and mypy**

Run: `.venv/bin/python -m pytest tests/python/test_check_wheel.py -v`, then `ruff check` and `mypy` from the repository root
Expected: FAIL, then PASS after the copy and edits; ruff and mypy report nothing.

- [ ] **Step 3: Commit**

```bash
git add scripts/check_wheel.py tests/python/test_check_wheel.py
git commit -m "test: add the vallis-bio wheel checker"
```

### Task 6: vallis-bio install rules, wheel configuration and the local cross-repository check

**Risk tier:** high — changes the script and rules that produce the published wheel

**Depends on:** Task 3, Task 5

**Files:**
- Modify: `CMakeLists.txt:200-222` (export-all), `CMakeLists.txt:261-275` (add `python` component rules)
- Modify: `swig/CMakeLists.txt:54-61` (install rules)
- Modify: `pyproject.toml`
- Modify: `scripts/build_python.py` (replace with vallis-chem's Task 3 version)
- Modify: `BACKLOG.md`, `CHANGELOG.md`

**Interfaces:**
- Consumes: the vallis-chem wheel built in Task 2 (`/Users/johnss51/Development/cpp/vallis-chem/dist/vallis_chem-0.1.0-*.whl`); `scripts/check_wheel.py` (Task 5).
- Produces: `dist/vallis_bio-0.1.0-cp311-abi3-<platform>.whl`; `[tool.oe-build] package-name = "vallis_bio"`.

- [ ] **Step 1: pyproject**

`build-system.requires` gains `"vallis-chem==0.1.0"`; `dependencies = ["vallis-chem==0.1.0"]` (the comment above it says the pin is the exact vallis-chem version built against and is edited by hand); add `[project.scripts] structure_doctor = "vallis.bio.StructureHealth.cli:main"`; authors per Global Constraints; `[tool.scikit-build]` gets `cmake.version = ">=3.26"`, `install.components = ["python"]`, `wheel.packages = []`; `[tool.oe-build]` gets `rpath-strategy = "none"`, `delocate-exclude = ["libvallis_chem"]` (Task 3's option, so delocate never copies it into the wheel), and `"libvallis_chem"` in `expected-missing-libs`. `license-files` stays `["LICENSE"]`: vallis-bio compiles no third-party code (its only FetchContent is cmake-openeye, CMake modules only).

- [ ] **Step 2: CMake**

`vallis_bio` gets `WINDOWS_EXPORT_ALL_SYMBOLS ON`. New rules, `COMPONENT python` unless stated: `install(TARGETS vallis_bio LIBRARY DESTINATION vallis/bio COMPONENT python RUNTIME DESTINATION vallis/bio COMPONENT python ARCHIVE DESTINATION lib COMPONENT devel)`; `install(TARGETS _StructureHealth_python LIBRARY DESTINATION vallis/bio COMPONENT python RUNTIME DESTINATION vallis/bio COMPONENT python)`; `${CMAKE_CURRENT_BINARY_DIR}/__StructureHealth.py` renamed `_StructureHealth.py` and `_build_info.py` to `vallis/bio`; `install(DIRECTORY python/vallis/bio/ DESTINATION vallis/bio FILES_MATCHING PATTERN "*.py" PATTERN "py.typed")` excluding `__pycache__`, `_StructureHealth.py` and `_build_info.py`. Nothing installs `libvallis_chem`. `VALLIS_BIO_PACKAGE_RPATH` is unchanged.

- [ ] **Step 3: Build against the local vallis-chem wheel**

Copy vallis-chem's `scripts/build_python.py` over vallis-bio's (they must stay identical: `diff` prints nothing). Make a scratch build venv `vallis-bio-build-venv` (recipe steps 1-4) and `uv pip install --python "$TMPDIR/vallis-bio-build-venv/bin/python" /Users/johnss51/Development/cpp/vallis-chem/dist/vallis_chem-0.1.0-*.whl`, then `"$TMPDIR/vallis-bio-build-venv/bin/python" scripts/build_python.py --python "$TMPDIR/vallis-bio-build-venv/bin/python" --clean --verbose` and `.venv/bin/python scripts/check_wheel.py manifest dist/vallis_bio-0.1.0-cp311-abi3-*.whl`.
Expected: `ok:`.

- [ ] **Step 4: Clean-environment test run**

Make a scratch venv `vallis-bio-test-venv` (recipe steps 1-3), then install the vallis-chem wheel and the vallis-bio wheel into it with `uv pip install --python ...`. With that interpreter run `scripts/check_wheel.py linking vallis.bio` and `VALLIS_CHEM_CHECKOUT=/Users/johnss51/Development/cpp/vallis-chem <python> -m pytest tests/python -q`.
Expected: `ok:`; pytest passes with skips only for the viewer extra and `cmake not on PATH`; the golden test runs.

- [ ] **Step 5: Editable build still works**

Run: `cmake --build build/debug`, `ctest --test-dir build/debug -j8`, `.venv/bin/python -m pytest tests/python -q`
Expected: 178 C++ tests pass; Python as at the end of Task 5.

- [ ] **Step 6: Backlog and changelog**

Remove from vallis-bio's `BACKLOG.md` the "Wheel packaging for vallis-bio (deferred ...)" item and the placeholder author email item. Add a `CHANGELOG.md` bullet under `## 0.1.0` for the wheel contents, the exact vallis-chem pin and the `structure_doctor` script in the wheel.

- [ ] **Step 7: Commit (in vallis-bio)**

```bash
git add CMakeLists.txt swig/CMakeLists.txt pyproject.toml scripts/build_python.py BACKLOG.md CHANGELOG.md
git commit -m "build: install the vallis-bio wheel contents and pin vallis-chem 0.1.0"
```

## Stage 3: Workflows

### Task 7: vallis-chem workflow

**Risk tier:** high — the publishing workflow and its tag check

**Depends on:** Task 3

**Files:**
- Modify: `.github/workflows/build-wheels.yml`
- Create: `scripts/check_tag.sh`
- Test: `tests/python/test_check_tag.py`

**Interfaces:**
- Consumes: `scripts/check_wheel.py manifest <wheel>` and `linking vallis.chem` (Task 1).
- Produces: `scripts/check_tag.sh <tag> <wheel>...`: exits 0 when every wheel's version (second `-` field of its file name) equals `<tag>` without its leading `v`; otherwise prints `::error::tag <tag> does not match <wheel>` per mismatch and exits 1; exits 2 with no wheels.

- [ ] **Step 1: Write the failing tag-check tests**

Run the script through `subprocess.run(["bash", str(SCRIPT), ...])`:

```python
def test_matching_tag(tmp_path):   # "v0.1.0", vallis_chem-0.1.0-cp311-abi3-win_amd64.whl -> returncode 0
def test_mismatched_tag(tmp_path): # "v0.1" -> returncode 1, "does not match" in stdout
def test_no_wheels():              # "v0.1.0" alone -> returncode 2
```

Run: `.venv/bin/python -m pytest tests/python/test_check_tag.py -v`; expected FAIL, then implement and PASS.

- [ ] **Step 2: Edit the workflow**

- Every job's "Validate configuration" step fails with `::error::OPENEYE_VERSION must be a 2026.1 release, got <value>` unless `OPENEYE_VERSION` matches `^2026\.1(\.[0-9]+)?$`.
- Every `vallischem` glob becomes `vallis_chem`; remove the Linux "Fix RPATH for OpenEye shared libraries" step.
- macOS: `runs-on: macos-15`; `pip install` adds `swig`; a step fails unless `uname -m` prints `arm64`; artifact name `wheel-macos-arm64`; after building, fail unless the wheel name ends `_arm64.whl`.
- Correction (2026-12-16): the macOS build job sets `MACOSX_DEPLOYMENT_TARGET: "14.0"` in its `env`, matching the `minos 14.0` of OpenEye's own `liboechem`. Without it the binaries take the runner's OS version as their minimum (a local build on macOS 26 produced `macosx_26_0_arm64`), and the wheel would not install on older macOS. After building, the job also fails unless the wheel name contains `macosx_14_0_arm64`. Found by the Task 2 review; no earlier task set a deployment target.
- After each build (and Linux repair): `python scripts/check_wheel.py manifest dist/vallis_chem-*.whl`.
- Test step on each platform: create a fresh venv (`/opt/testenv` on Linux, `$RUNNER_TEMP/testenv` elsewhere), install `openeye-toolkits==$OPENEYE_VERSION` from the same index as the build, `pytest`, and the wheel; run `scripts/check_wheel.py linking vallis.chem` and `VALLIS_CHEM_CHECK_INSTALLED=1 pytest tests/python/ -v` with that venv.
- Windows abi3 check loops over every `_*_ext*.pyd` in the wheel. The Python 3.13 smoke test imports `vallis.chem`, `vallis.chem.MolIO` and `vallis.chem.MolHealth` and prints `vallis.chem.__version__`.
- Publish job: before `pypa/gh-action-pypi-publish`, check out the repository and run `bash scripts/check_tag.sh "$GITHUB_REF_NAME" dist/*.whl`.

- [ ] **Step 3: Lint the workflow**

Run: `uv tool run --from actionlint-py actionlint .github/workflows/build-wheels.yml` and `grep -c vallischem .github/workflows/build-wheels.yml`
Expected: actionlint prints nothing and exits 0 (shellcheck notes on unchanged template lines may be left if they predate this task; list them in the report); grep prints `0`.

- [ ] **Step 4: Commit**

```bash
git add .github/workflows/build-wheels.yml scripts/check_tag.sh tests/python/test_check_tag.py
git commit -m "ci: build, check and publish the vallis_chem wheels"
```

### Task 8: vallis-bio workflow

**Risk tier:** high — the publishing workflow and its tag check

**Depends on:** Task 6, Task 7

**Files (vallis-bio):**
- Modify: `.github/workflows/build-wheels.yml`
- Create: `scripts/check_tag.sh` (copied from vallis-chem)
- Test: `tests/python/test_check_tag.py`, `tests/python/test_packaging.py`

**Interfaces:**
- Consumes: vallis-chem's `scripts/check_tag.sh` and its tests (Task 7), `scripts/check_wheel.py` (Task 5).
- Produces: workflow-level `env: VALLIS_CHEM_VERSION: "0.1.0"`, the one place in the workflow that names the selected vallis-chem version.

- [ ] **Step 1: Write the failing pin-consistency test**

```python
def test_vallis_chem_pin_is_one_version():
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text())
    pins = [r for r in cfg["build-system"]["requires"] if r.startswith("vallis-chem")]
    assert len(pins) == 1 and pins[0].startswith("vallis-chem==")
    version = pins[0].removeprefix("vallis-chem==")
    assert cfg["project"]["dependencies"] == [f"vallis-chem=={version}"]
    # workflow_env reads the `VALLIS_CHEM_VERSION: "<v>"` line of the workflow with a regex
    assert workflow_env("VALLIS_CHEM_VERSION") == version
```

The test holds no version literal, so moving the selected version is the three edits it checks. Copy `test_check_tag.py` with `vallis_bio` wheel names. Run: expected FAIL.

- [ ] **Step 2: Edit the workflow**

Everything Task 7 Step 2 lists, with `vallis_bio` names and `vallis.bio` in the linking check, `StructureHealth` in the smoke test, and no `VALLIS_CHEM_CHECK_INSTALLED`. Also:
- Each build job runs `pip install "vallis-chem==$VALLIS_CHEM_VERSION"` into the build environment before `scripts/build_python.py`.
- Linux repair adds `--exclude libvallis_chem.so`; the wheel glob is `vallis_bio-*.whl`.
- Each build job checks out `meridian-moon/vallis-chem` at `ref: v${{ env.VALLIS_CHEM_VERSION }}` into `path: _vallis-chem`, and the test step sets `VALLIS_CHEM_CHECKOUT="$GITHUB_WORKSPACE/_vallis-chem"`.
- The test venv installs `vallis-chem==$VALLIS_CHEM_VERSION` before the vallis-bio wheel.

- [ ] **Step 3: Run the tests; lint the workflow**

Run: `.venv/bin/python -m pytest tests/python/test_packaging.py tests/python/test_check_tag.py -v`, `uv tool run --from actionlint-py actionlint .github/workflows/build-wheels.yml`, `grep -c vallisbio .github/workflows/build-wheels.yml`
Expected: PASS; actionlint as in Task 7; grep prints `0`.

- [ ] **Step 4: Commit (in vallis-bio)**

```bash
git add .github/workflows/build-wheels.yml scripts/check_tag.sh tests/python/test_check_tag.py tests/python/test_packaging.py
git commit -m "ci: build vallis_bio wheels against the published vallis-chem"
```

## Stage 4: Release

These tasks change GitHub and PyPI. Each one marked **Owner go-ahead** is dispatched only after the controller has asked the owner and received a yes for exactly that task.

### Task 9: Push and prove vallis-chem

**Risk tier:** high — outward push; CI fixes may touch the publishing workflow

**Depends on:** Task 7, Task 8

**Owner go-ahead:** add the `origin` remotes and push `main` and `wheel-packaging-ci` in both repositories; push CI fix commits to vallis-chem's `wheel-packaging-ci` during this task.

**Files:** whatever the CI failures require, in vallis-chem; `BACKLOG.md`.

- [ ] **Step 1: Remotes and pushes**

In each repository: `git remote add origin https://github.com/meridian-moon/<repo>.git`, `git push -u origin main`, `git push -u origin wheel-packaging-ci`.
Expected: `gh repo view meridian-moon/<repo> --json defaultBranchRef` shows `main`.

- [ ] **Step 2: Manual run**

Run: `gh workflow run build-wheels.yml --repo meridian-moon/vallis-chem --ref wheel-packaging-ci`, then find the run id with `gh run list --repo meridian-moon/vallis-chem --workflow build-wheels.yml --limit 1 --json databaseId` and block on `gh run watch <id> --repo meridian-moon/vallis-chem --exit-status`.
Expected: every build job green; the publish job skipped. Record from the logs the `OpenEye_VERSION` cmake-openeye printed on each platform (validates the spec's SDK-version assumption) and that the repository variables resolved (validates the secrets assumption).

- [ ] **Step 3: Fix until green**

For a failure, read `gh run view <id> --log-failed`, fix on the branch within the CI fix scope (Global Constraints) with a test or check that reproduces it where one can run locally, commit, push, and repeat Step 2. Each fix commit's message names the failing job and step. Stop and report BLOCKED when Windows fails to link because export-all cannot export a symbol, or a Windows test fails for a reason this plan does not foresee: the spec's Windows checkpoint decides the fix with the owner.

- [ ] **Step 4: Backlog**

After Linux is green, remove vallis-chem's backlog item "Linux: `libvallis_chem`'s RUNPATH lacks a bare `$ORIGIN` ..." and commit with `docs: drop the Linux RUNPATH re-check, verified in CI`.

### Task 10: Publish vallis-chem

**Risk tier:** high — publishes a permanent PyPI version

**Depends on:** Task 9

**Owner go-ahead:** confirm vallis-chem's PyPI trusted publisher (workflow `build-wheels.yml`, environment `pypi`); merge `wheel-packaging-ci` into `main` in vallis-chem, push `main`, create and push tag `v<VERSION>`.

`VERSION` is the selected vallis-chem version: `0.1.0` on the first pass, `0.1.1` if Task 11's fallback runs.

- [ ] **Step 1: Confirm the trusted publisher**

The owner's go-ahead for this task includes confirming that vallis-chem's PyPI trusted publisher names workflow `build-wheels.yml` and environment `pypi` (validates that spec assumption). Run `/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn get` and expect `<VERSION>` in every configured location.

- [ ] **Step 1b: Re-run the local cross-repository check on the final candidate**

At the head of vallis-chem's `wheel-packaging-ci`, rebuild the vallis-chem wheel (Task 2 Step 1 build command), then repeat Task 3 Step 4 and Task 6 Steps 3-4 against it (vallis-bio's pin temporarily edited to `<VERSION>` in the working tree only if `VERSION` is not the pinned one; revert it afterwards).
Expected: every check prints `ok:` and both pytest runs pass as in those tasks. Any failure stops the task before tagging.

- [ ] **Step 2: Merge, tag, push**

`git switch main`, `git merge --ff-only wheel-packaging-ci`, `git push origin main`, `git tag -a v<VERSION> -m "vallis-chem <VERSION>"`, `git push origin v<VERSION>`.

- [ ] **Step 3: Watch the release run**

Block on `gh run watch <id> --repo meridian-moon/vallis-chem --exit-status` for the tag's run.
Expected: all jobs green including `publish`.

- [ ] **Step 4: Verify from PyPI**

In a fresh `$TMPDIR` venv: `pip install vallis-chem==<VERSION>` from PyPI alone. If `openeye-toolkits` does not resolve, retry with `--extra-index-url https://pypi.anaconda.org/openeye/simple`, record that in vallis-chem's README install section and the report (validates that spec assumption). Then `python -c "import vallis.chem.MolHealth, vallis.chem.MolIO; print(vallis.chem.__version__)"` and `mol_doctor --version`.
Expected: `<VERSION>` twice.

### Task 11: Prove vallis-bio against the published vallis-chem

**Risk tier:** high — outward push; CI fixes may touch the publishing workflow

**Depends on:** Task 10

**Owner go-ahead:** push CI fix commits to vallis-bio's `wheel-packaging-ci` during this task.

**Files:** whatever the CI failures require, in vallis-bio.

- [ ] **Step 1: Manual run**

`gh workflow run build-wheels.yml --repo meridian-moon/vallis-bio --ref wheel-packaging-ci`, then watch as in Task 9 Step 2.
Expected: every build job green, including the golden test (not skipped) on every platform; the publish job skipped.

- [ ] **Step 2: Fix until green**

As in Task 9 Step 3, within the CI fix scope. A defect that lies in the vallis-chem wheel stops this task and is reported BLOCKED. The owner then decides on the spec's fallback, and the controller adds these tasks, in order: (a) in vallis-chem on `wheel-packaging-ci` (recreated from `main`), `vrzn bump patch -y`, the fix with its test, and a CHANGELOG entry for 0.1.1; (b) Task 9 Steps 2-3 again for vallis-chem; (c) Task 10 with `VERSION=0.1.1`; (d) in vallis-bio, the pin moved to `vallis-chem==0.1.1` in both `pyproject.toml` places and `VALLIS_CHEM_VERSION: "0.1.1"` in the workflow, with `test_packaging.py` passing; then this task again. vallis-bio stays at 0.1.0.

### Task 12: Publish vallis-bio 0.1.0

**Risk tier:** high — publishes a permanent PyPI version

**Depends on:** Task 11

**Owner go-ahead:** confirm vallis-bio's PyPI trusted publisher (workflow `build-wheels.yml`, environment `pypi`); merge `wheel-packaging-ci` into `main` in vallis-bio, push `main`, create and push tag `v0.1.0`.

- [ ] **Step 1: Merge, tag, push**

In vallis-bio: `vrzn get` shows `0.1.0` everywhere; then `git switch main`, `git merge --ff-only wheel-packaging-ci`, `git push origin main`, `git tag -a v0.1.0 -m "vallis-bio 0.1.0"`, `git push origin v0.1.0`.

- [ ] **Step 2: Watch the release run**

As in Task 10 Step 3, for `meridian-moon/vallis-bio`.

- [ ] **Step 3: Verify from PyPI**

In a fresh `$TMPDIR` venv: `pip install vallis-bio==0.1.0`, then `python -c "import vallis.bio.StructureHealth, vallis.chem; print(vallis.bio.__version__, vallis.chem.__version__)"` and `structure_doctor --version`.
Expected: `0.1.0 <selected vallis-chem version>` and `0.1.0`; `pip show vallis-bio` lists `Requires: vallis-chem`.
