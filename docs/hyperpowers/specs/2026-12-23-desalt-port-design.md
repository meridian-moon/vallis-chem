# Desalt port: oedesalt into vallis-chem as `vallis::chem::desalt`

## Goal

Move oedesalt, the salt and solvent remover for OpenEye molecules, into
vallis-chem as the module `vallis::chem::desalt`, without the OpenEye ("OE")
branding, so oedesalt can be retired. The port preserves behavior; one defect
in the copied molecule data is then fixed in a commit of its own.

Names and layout follow the select port
(`2026-12-17-select-port-design.md`) and the grid port (commits `d1c6ebf` to
`1bc2df8`).

## Scope

In scope:

- oedesalt at commit `2cd4f51` (version 0.1.3) becomes the module `desalt`:
  C++ compiled into `libvallis_chem`, a SWIG extension `_desalt_ext`, the
  Python package `vallis.chem.desalt`, its tests, and its headers and `.i`
  file in the SDK.
- A fix for molecule data that is repeated once per surviving component.
- Version 0.6.0, README, CHANGELOG, `BACKLOG.md` and one decision record.
- oedesalt 0.2.0 in the oedesalt repository: 0.1.3 plus a deprecation warning
  and a README notice.

Out of scope:

- oedesalt's downstream users. oemmpa (C++) fetches oedesalt at the tag
  `v0.1.3` and links it statically; oemlflow (Python) imports `oedesalt`.
  Both go in `BACKLOG.md` with this spec's rename table as their guide.
- A compatibility shim for `import oedesalt` or `#include <oedesalt/...>`.
- Any change to which components match: the SMARTS patterns, their names and
  order, and the matching rule stay as they are.
- oedesalt files vallis-chem already covers: the OpenEye runtime loading in
  `python/oedesalt/__init__.py`, `scripts/build_python.py`, both CI
  workflows, `CMakePresets.json`, `vrzn.toml`, `tests/consumer/` and its
  planning documents.

## Global Constraints

- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye linked as
  shared libraries from the `openeye-toolkits` wheel, as the repository
  builds today.
- Work happens in `.worktrees/desalt-port` on the branch `desalt-port`, with
  a virtual environment and build directory of its own. The untracked
  `_MolHealth.py` and `_MolIO.py` in the main checkout are left alone.
- Nothing is installed into a global Python environment.
- clang-format and clang-tidy cover the new C++; ruff and mypy cover the new
  Python.
- Commits follow the user's global git rules and pass the staged-diff leak
  scan. Pushing, tagging and publishing each wait for the user's approval, in
  both repositories.

## Layout

```
include/vallis/chem/desalt.h               umbrella header
include/vallis/chem/desalt/desalter.h
include/vallis/chem/desalt/error.h
src/desalt/desalter.cpp
src/desalt/bundled_patterns.h              private: the embedded pattern text
src/desalt/bundled_patterns.cpp            generated and committed
src/desalt/data/salts.smarts
src/desalt/data/solvents.smarts
scripts/generate_desalt_patterns.py
swig/desalt.i                              %module(package="vallis.chem") _desalt
python/vallis/chem/desalt/__init__.py
tests/cpp/desalt/test_desalter.cpp
tests/python/desalt/
```

Include guards are `VALLIS_DESALT_*`.

## Naming

| oedesalt | vallis-chem |
|---|---|
| namespace `OEDESALT` | `vallis::chem::desalt` |
| `Desalter`, `DesaltResult`, `SaltPattern`, `load_salt_patterns` | unchanged |
| `Desalter::FromFiles`, `WithBundledPatterns`, `Desalt`, `PatternCount`, `IsAggressive` | unchanged |
| `PatternFileError`, `InvalidPatternError` | unchanged |
| `OEDesaltError` | `DesaltError` |
| `oedesalt/oedesalt.h`, `oedesalt/Desalter.h`, `oedesalt/Error.h` | `vallis/chem/desalt.h`, `vallis/chem/desalt/desalter.h`, `vallis/chem/desalt/error.h` |
| `oedesalt/BundledPatterns.h` | private, `src/desalt/bundled_patterns.h` |
| `OEDESALT_VERSION_*` | removed; the module shares `VALLIS_CHEM_VERSION_*` |
| Python `import oedesalt` | `from vallis.chem import desalt` |
| Python `oedesalt.OEDesaltError` | `vallis.chem.desalt.DesaltError` |
| Python `oedesalt.__version__`, `__version_info__` | removed; use `vallis.chem.__version__` |

Comments in the pattern files that name oedesalt are reworded. Every
non-comment line stays identical.

## C++ API

Two free functions join the ported API:

```cpp
/// The salt patterns compiled into the library.
std::vector<SaltPattern> bundled_salt_patterns();
/// The solvent patterns compiled into the library.
std::vector<SaltPattern> bundled_solvent_patterns();
```

They let a caller combine a pattern file with a bundled set.
`Desalter::WithBundledPatterns` is implemented with them. Parse errors in the
embedded text keep oedesalt's labels, `<bundled salts>` and
`<bundled solvents>`.

The embedded text comes from `src/desalt/bundled_patterns.cpp`, which
`scripts/generate_desalt_patterns.py` writes from the two `.smarts` files and
which is committed, as `src/health/data/allen_1987.cpp` is. The generated file
records the SHA-256 of each source file. The generator reads its sources with
universal newlines and hashes and embeds the text with LF endings, so a Windows
checkout with CRLF files gives the same result. A Python test runs the
generator and compares its output with the committed file, both read as text.
The embedded text has the same lines as the source file, so a line number in an
`InvalidPatternError` is the line in the `.smarts` file.

## Python API

`vallis.chem.desalt.__all__` is exactly `["Desalter", "DesaltResult",
"DesaltError", "PatternFileError", "InvalidPatternError"]`.

`Desalter` is the SWIG class itself, following
`decisions/2026-12-17-python-uses-the-swig-classes-without-oefp-s-wrapper-layer.md`,
with the interface of oedesalt's Python wrapper:

- `Desalter(salt_file=None, solvent_file=None, strip_solvents=False,
  aggressive=False)`. The arguments work by position or by name. File
  arguments accept `str` and `os.PathLike`. The two flags are converted with
  `bool()`, as before. With no `salt_file` the bundled salts are used. A
  `solvent_file` replaces the bundled solvents and implies `strip_solvents`;
  `strip_solvents=True` alone adds the bundled solvents.
- `desalt(mol)` returns a `DesaltResult` whose `mol` is a new
  `oechem.OEGraphMol` and whose `stripped_names` is a `list[str]`.
- `pattern_count` and `aggressive` are read-only properties.
- Setting any attribute of a `Desalter` raises `AttributeError`.

SWIG wraps constructors as `*args`, so `swig/desalt.i` defines `__init__` by
hand to get this signature. It ignores the C++ constructor, the two factories,
`Desalt`, `PatternCount`, `IsAggressive`, `SaltPattern`, the C++
`DesaltResult`, `load_salt_patterns` and the two `bundled_*` functions.
Python's `DesaltResult` stays a small Python class with the same attributes
and `repr`. The molecule crosses the boundary as in oedesalt and in io's
`Next`: Python allocates it and C++ fills it.

The three exceptions are created in the extension's init block and reused if
that block runs again, as in `grid.i`. They report the module
`vallis.chem.desalt`. `DesaltError` derives from `Exception`, and the other two
from `DesaltError`. Any other C++ exception becomes `RuntimeError`.

Importing `vallis.chem.desalt` does not import `openeye.oechem`.

One edge case changes. In oedesalt, `solvent_file=""` was accepted and loaded
no solvents. An empty path is now an ordinary path that cannot be opened, so
it raises `PatternFileError`, as `salt_file=""` already did.

The wheel ships no `.smarts` files. oedesalt read its installed copies only
when one custom file was combined with a bundled set, which
`bundled_salt_patterns` and `bundled_solvent_patterns` now cover.

## Molecule data fix

`Desalter::Desalt` builds its result by adding each surviving component with
`OEAddMols`. `OESubsetMol` gives every component a copy of the input's data and
`OEAddMols` copies it again, so with two survivors each SD tag and each value
stored with `AddData` appears twice. This was reproduced with the same OEChem
calls from Python on OpenEye's current toolkit.

After the port, a separate commit removes the generic data (SD data included)
from every surviving component except the first before adding it. The result
then holds each entry as often as the input does. Atom order, title and
structure do not change. When no component survives, the result stays an empty
molecule with only the title, as today.

## Build and packaging

`desalt` is added wherever `grid` is registered:

- `CMakeLists.txt`: `VALLIS_CHEM_MODULES`, `VALLIS_CHEM_desalt_SOURCES`, the
  SDK copy list and its `add_dependencies`, and the `_desalt.py` exclusion in
  the install rule.
- `swig/CMakeLists.txt`: an `openeye_add_swig_module` block with
  `VALLIS_CHEM_SWIG_PLATFORM_FLAGS`, plus the install lists.
- `pyproject.toml` (build targets, ruff, mypy, package description),
  `python/pyproject.toml` (packages) and `.gitignore`.
- `python/vallis/chem/__init__.py`: the extension list and the docstring.
- `scripts/check_wheel.py`, `scripts/lint_cpp.sh`, and `.clang-tidy`'s header
  filter.
- `tests/cpp/CMakeLists.txt`, with the executable `vallis_chem_desalt_tests`.
- `tests/python/test_check_wheel.py`, `test_runtime_alias_cache.py` and
  `test_sdk.py`.
- `.github/workflows/build-wheels.yml`: the Windows smoke test imports
  `vallis.chem.desalt`. The same line gains `vallis.chem.grid`, whose absence
  `BACKLOG.md` records, and that backlog item is removed.

The embedded text is global data, which `WINDOWS_EXPORT_ALL_SYMBOLS` does not
export. It is used only inside `libvallis_chem`, and tests reach it through the
two `bundled_*` functions.

## Build order

One plan in four stages.

1. **Import.** One commit copies the C++ headers and source, `oedesalt.i`, the
   Python package file, both `.smarts` files, the generator and the tests to
   their new paths unchanged, naming `oedesalt@2cd4f51`. Before it, build that
   commit's C++ and Python tests in a temporary export and record the result,
   so a later failure can be traced to the port or to oedesalt.
2. **Port.** C++ rename, generator and tests; then SWIG and Python; then
   packaging.
3. **Data fix**, with its tests written first and seen to fail.
4. **Documentation, version and retirement.** README, CHANGELOG, BACKLOG and
   `vrzn bump minor` to 0.6.0, then the oedesalt commits.

## Testing and acceptance

### Disposition of oedesalt's tests

- 20 of the 21 C++ tests move to `tests/cpp/desalt/test_desalter.cpp` with the
  renames only. `Version.MacrosDefined` is removed, because the module has no
  version macros of its own.
- 13 of the 15 Python tests move to `tests/python/desalt/test_desalt.py`.
  `test_version_available` is removed for the same reason, and
  `test_macos_skips_openeye_preload_without_version_drift` because it tests
  oedesalt's loader; `tests/python/test_runtime.py` covers vallis-chem's.

### New tests

- C++: the two `bundled_*` functions return as many patterns as their
  `.smarts` files have pattern lines; `WithBundledPatterns(true)` has their
  sum; a custom salt file combined with `bundled_solvent_patterns()` strips
  water.
- C++ and Python, for the data fix: an input with a repeated SD tag, a
  repeated `AddData` value and two surviving components keeps each entry once
  per occurrence in the input. Atom order matches the result before the fix.
- Python: the generator reproduces the committed file; arguments work by
  position and by name; a file argument accepts `str` and `pathlib.Path`;
  setting an existing or a new attribute raises `AttributeError`;
  `solvent_file=""` raises `PatternFileError`; a custom `solvent_file` alone
  keeps the bundled salts; `__all__` is as listed; importing the module leaves
  `openeye.oechem` unimported.
- The alias-cache test loads `_desalt_ext` from the cache and desalts one
  molecule, as it does for `_grid_ext`.

### Acceptance

- The full C++ and Python test suites pass from a clean build directory.
- A wheel builds locally, and `scripts/check_wheel.py manifest` and `linking`
  pass on it.
- `scripts/lint_cpp.sh`, ruff and mypy pass.
- The non-comment lines of both `.smarts` files equal oedesalt's.
- `rg -i 'oedesalt'` over `include`, `src`, `swig`, `python`, `scripts` and
  `tests` finds nothing.
- `build-wheels.yml` passes on every platform. This needs a push, which waits
  for the user's approval; no Windows build can run locally.

## Documentation

- README: a `desalt` section with Python and C++ usage, oedesalt's
  matching rules and the pattern-file format, and `desalt` in the module
  lists.
- CHANGELOG: 0.6.0 names oedesalt 0.1.3 (commit `2cd4f51`) as the source and
  lists the data fix, the `solvent_file=""` change and the renamed error.
- `BACKLOG.md`: migrate oemmpa and oemlflow, using the rename table. oemmpa
  also wraps `Desalter` in its own SWIG module, and moving it means linking the
  shared `libvallis_chem` in place of a static library.

## Retiring oedesalt

oedesalt is on PyPI, so it retires the way maptitude did. Version 0.2.0 is
0.1.3 plus a `DeprecationWarning` on import and a README notice, both naming
`vallis.chem.desalt`; the notice carries the rename table. Its tests check the
warning. Existing code keeps working, and oemmpa's pinned tag does not move.

The commits are made locally in the oedesalt repository. Pushing them, tagging
and publishing wait for the user's approval, and vallis-chem 0.6.0 should be
available to install first, because the warning tells people to use it.

## Decisions

- **oedesalt becomes `vallis::chem::desalt`, and only the OE branding goes.**
  Classes and functions keep their names; `OEDesaltError` becomes
  `DesaltError`. Rejected: a broader module such as `standardize` that could
  later hold neutralization and tautomers (it would promise features nobody
  has specified), and shorter names such as `desalt::Result` (a second set of
  renames for oemmpa and oemlflow). Recorded in
  `decisions/2026-12-23-oedesalt-becomes-vallis-chem-desalt.md`.
- **Python's `Desalter` is the SWIG class.** Rejected: porting oedesalt's
  Python wrapper class, which other extensions and vallis-bio could not accept
  as a `Desalter`. The cost is a hand-written `__init__` in the interface file.
- **The generated pattern source is committed.** Rejected: generating it
  during the build, as oedesalt did, which differs from how health's table is
  handled and hides the embedded text from review. The cost is one generated
  file to refresh when a pattern changes, which a test enforces.
- **The bundled sets are available as functions.** Rejected: shipping the
  `.smarts` files in the wheel so Python can pass their paths, which keeps two
  copies of the patterns in one installation.
- **The repeated data is fixed after the port, in its own commit.** The user
  chose this over keeping the defect and logging it. Rejected as the method:
  taking one subset of all survivors, which is simpler but can reorder atoms
  when components are interleaved in the input.
- **oedesalt retires through a release that warns.** The user chose this over
  a README note alone, as oeselect and oefp had, because people installing from
  PyPI would not see the note.
