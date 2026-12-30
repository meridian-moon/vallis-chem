# Select port: oeselect into vallis-chem as `vallis::chem::select`

## Goal

Move oeselect, the PyMOL-style atom selection library for OpenEye molecules,
into vallis-chem as the module `vallis::chem::select`, without the OpenEye
("OE") branding, so oeselect can be archived. Behavior is preserved: the
selection language, the residue selectors, the atom-bond sets and the way the
Python predicates plug into OpenEye functions stay as they are. Only names,
paths and packaging change.

Names follow the convention set by the fingerprint integration spec
(`2026-12-17-fingerprint-integration-design.md`, "Naming"): the namespace
carries the concept, PascalCase classes and methods in C++, snake_case free
functions, PEP 8 in Python.

## Scope

In scope, in a worktree off `main` (`.worktrees/select-port`, branch
`select-port`):

- oeselect at commit `9245651` (version 1.4.1) becomes the module
  `vallis::chem::select`: C++ library code compiled into `libvallis_chem`, a
  SWIG extension `_select_ext`, the Python package `vallis.chem.select`, its
  tests, and its headers and `.i` file in the SDK.
- A baseline of oeselect's tests and a disposition of each one.
- oeselect's two header-only dependencies, PEGTL 3.2.7 (parser) and
  nanoflann 1.5.5 (spatial index), fetched and linked privately into
  `libvallis_chem`, with their licence notices.
- One new test-backed change outside the module: the `OEAtomBondSet`
  return helper moves into the shared `swig/openeye_typemaps.i`.
- `select` builds, tests and ships on every platform vallis-chem's
  `build-wheels.yml` covers: Linux x86_64 and aarch64, macOS arm64 and
  Windows x86_64. oeselect already builds Windows wheels in its own CI.
- Two decision records, README, CHANGELOG, BACKLOG, and an archive note in
  oeselect's README.

Out of scope:

- oeselect's downstream users: oeifd (C++), chimerax-oeselect,
  orion-ternary-complex-prep and posit-bms. They are listed in `BACKLOG.md`
  with this spec's rename tables as their guide.
- A compatibility shim for `import oeselect` or `#include <oeselect/...>`.
- Changes to the oeselect repository other than the archive note. Its
  uncommitted `pyproject.toml` change is left unstaged.
- oeselect files that vallis-chem already covers or does not keep: the 580
  lines of OpenEye runtime loading in `python/oeselect/__init__.py`
  (vallis-chem's `_openeye_runtime.py` does this), `scripts/build_python.py`,
  `tasks.py`, `.github/workflows/build-wheels.yml`, `CMakePresets.json`,
  `vrzn.toml`, `pyrightconfig.json`, the Sphinx site under `docs/` and
  oeselect's own planning documents under `docs/plans/` and
  `docs/superpowers/`. They stay readable in the archived oeselect
  repository.
- The version bump. It happens when the branch merges into `main`
  (`vrzn bump minor`), so this branch and `fingerprint-integration` do not
  both claim 0.2.0.

### Relation to the fingerprint-integration branch

`fingerprint-integration` (in progress, Stage 0 done) renames `MolIO` and
`MolHealth` to `io` and `health` and introduces the layout used here. This
branch starts from `main` before that rename and writes `select` in the new
layout from the start, so `main` will briefly hold `MolIO` and `MolHealth`
beside `select`. The branches overlap in `CMakeLists.txt`,
`swig/CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `pyproject.toml`,
`python/pyproject.toml`, `python/vallis/chem/__init__.py` (the extension list
and docstring), `scripts/check_wheel.py`, `scripts/lint_cpp.sh`,
`tests/python/test_sdk.py`, `THIRD_PARTY_NOTICES.txt`, the README, CHANGELOG
and `BACKLOG.md`. Whichever branch merges second resolves those conflicts.

Until `fingerprint-integration` merges, `select` refers to another module by
its current name in one place: `swig/select.i` includes
`vallis/chem/MolIO/version.h` for the version macros, as `MolHealth.i` does.
Because `swig/select.i` is a new file, a merge in either order does not flag
that include as a conflict. So whichever merge comes second ends with this
step: change the include to the renamed `version.h`, and confirm that
`rg -n 'MolIO|MolHealth|Vallis::' include/vallis/chem/select.h
include/vallis/chem/select src/select swig/select.i python/vallis/chem/select
tests/cpp/select tests/python/select` prints nothing once both branches are
on `main`. The plan for whichever branch merges second carries that step and
the check.

## Global Constraints

- C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, cmake-openeye v1.3.0,
  OpenEye linked as shared libraries from the `openeye-toolkits` wheel, as in
  the repository layout spec.
- `select` compiles into the one shared library `libvallis_chem`; its SWIG
  extension sits in `python/vallis/chem/` beside the others.
- Python environment: the repository's project-local `.venv`; nothing goes
  into a global environment.
- Tooling: clang-format and clang-tidy cover `include/vallis/chem/select`,
  `src/select` and `tests/cpp/select`; ruff and mypy cover the new Python.
- Tests: GoogleTest for C++, pytest for Python.
- Commits follow the user's global git rules and pass the staged-diff leak
  scan.

## Layout

```
include/vallis/chem/select.h               umbrella header
include/vallis/chem/select/*.h             public headers
include/vallis/chem/select/detail/*.h      evaluation internals (shipped in the SDK)
src/select/*.cpp
swig/select.i                              %module(package="vallis.chem") _select
python/vallis/chem/select/__init__.py
python/vallis/chem/_select.py, _select_ext*.so   (build output)
tests/cpp/select/
tests/python/select/
tests/data/9Q03.cif
```

Header file names are snake_case, matching vallis-chem's existing headers:
`selection.h`, `select.h` (the `Select` class), `residue_selector.h`,
`custom_predicates.h`, `atom_bond_set.h`, `predicate.h`, `tagger.h`,
`error.h`; under `detail/`: `context.h`, `spatial_index.h`, `parser.h`,
`glob_match.h` and the eight `predicates/*.h` files as
`detail/predicates/<snake_case>.h`. Include guards are `VALLIS_SELECT_*`.

## Naming

### C++

`OESel` becomes `vallis::chem::select`. Methods are already PascalCase and
keep their names.

| oeselect | vallis-chem |
|---|---|
| `OESelection` | `select::Selection` |
| `OESelect` | `select::Select` |
| `OEResidueSelector` | `select::ResidueSelector` |
| `OEHasResidueName` | `select::HasResidueName` |
| `OEHasAtomNameAdvanced` | `select::HasAtomName` |
| `Selector`, `selector_set`, `parse_selector_set`, `mol_to_selector_set`, `str_selector_set`, `get_selector_string`, `atom_bond_set`, `SelectionError`, `Tagger`, `ComponentFlag`, `Predicate`, `PredicateType` | unchanged, public |
| `Context`, `SpatialIndex`, `parse_selection`, the 36 concrete predicate classes (`NamePredicate`, `AroundPredicate`, `ByResPredicate`, `AndPredicate`, ...), `glob_match` | `select::detail` |
| `OESELECT_VERSION_MAJOR`, `_MINOR`, `_PATCH` | removed; `select` shares `libvallis_chem`'s version macros |
| umbrella `oeselect/oeselect.h`, headers `oeselect/X.h` | `vallis/chem/select.h`, `vallis/chem/select/<snake_case>.h` |

`HasAtomName` drops oeselect's "Advanced" suffix, which existed only to keep
it apart from OEChem's `OEHasAtomName`; the namespace now does that.

`Predicate` and `PredicateType` stay public because `Selection::Root()` and
`Selection::ContainsPredicate()` use them. `Predicate::Evaluate` takes a
`detail::Context&`, so the `detail` headers ship in the SDK even though they
are not stable API. `Tagger` and `ComponentFlag` stay public because oeifd
uses them (25 references); oeifd's other uses are `Selector` (114),
`OESelection`, `OESelect` and `SelectionError`.

### Python

Python follows PEP 8. `select.i` applies
`%rename("%(undercase)s", %$isfunction, %$ismember)`, so methods are
snake_case; classes stay PascalCase.

| oeselect | `vallis.chem.select` |
|---|---|
| `OESelection`, `OESelect`, `OEResidueSelector`, `OEHasResidueName`, `OEHasAtomNameAdvanced` | `Selection`, `Select`, `ResidueSelector`, `HasResidueName`, `HasAtomName` |
| `OESelection.Parse`, `ToCanonical`, `ContainsPredicate`, `IsEmpty` | `Selection.parse`, `to_canonical`, `contains_predicate`, `is_empty` |
| `Selector.FromString`, `FromAtom`, `ToString` | `Selector.from_string`, `from_atom`, `to_string` |
| `OESelect.sele` property | `Select.get_selection()`, and `Select.get_mol()` (as the C++ methods) |
| `PredicateType.And`, `.Or`, `.Around`, `.BFactor`, `.True_`, `.False_`, ... | `PredicateType` with one attribute per C++ enumerator, spelled as in C++ (list below) |
| `EvaluateSelection`, `CountSelection` | removed: they duplicate `select` and `count` |
| `__version__`, `__version_info__` | removed from the module: `vallis.chem.__version__` is the version |
| `select`, `count`, `parse`, `selector_set`, `parse_selector_set`, `mol_to_selector_set`, `str_selector_set`, `get_selector_string`, `atom_bond_set` | unchanged |

`vallis.chem.select.__all__` is exactly, in this order:

```python
__all__ = [
    "Selection", "Select", "ResidueSelector", "HasResidueName", "HasAtomName",
    "Selector", "PredicateType",
    "select", "count", "parse",
    "selector_set", "parse_selector_set", "mol_to_selector_set",
    "str_selector_set", "get_selector_string", "atom_bond_set",
]
```

`PredicateType` has these 38 attributes, the C++ enumerators in declaration
order, each equal to the SWIG constant `_select.PredicateType_<NAME>`:
`AND`, `OR`, `NOT`, `XOR`, `NAME`, `RESN`, `RESI`, `CHAIN`, `ELEM`, `INDEX`,
`ID`, `ALT`, `B_FACTOR`, `FRAGMENT`, `SECONDARY_STRUCTURE`, `PROTEIN`,
`LIGAND`, `WATER`, `SOLVENT`, `ORGANIC`, `BACKBONE`, `METAL`, `CAPPING`,
`HEAVY`, `HYDROGEN`, `POLAR_HYDROGEN`, `NONPOLAR_HYDROGEN`, `BY_RES`,
`BY_CHAIN`, `AROUND`, `EXPAND`, `BEYOND`, `HELIX`, `SHEET`, `TURN`, `LOOP`,
`ALL_MATCH`, `NO_MATCH`. (oeselect's Python class lacked `CAPPING`.) The flat
SWIG constants are not exported from `vallis.chem.select`: the class carries
the same values.

The predicate adapters keep the OpenEye protocol names `__call__` and
`CreateCopy`, because OpenEye's director calls them by those names.

`SelectionError` is not a Python name. A selection that fails to parse
raises `ValueError` carrying the C++ message, as in oeselect (whose
`SelectionError` proxy class was never raised or exported); `select.i`
`%ignore`s the class.

The Python API wraps the classes oeselect's did and no others:
`Selection.Root`, `Predicate`, `Tagger` and `ComponentFlag` are not wrapped
(they were not in oeselect's Python API, and wrapping `Root` would hand Python
a reference into a `Selection` that can be collected first). Because
`select.i` `%include`s the headers, wrapped classes gain the public methods
oeselect's hand-copied declarations had left out; the one such method is
`Selector.from_residue`, which is kept and gets a test.

## SWIG interface

`swig/select.i` `%include`s the public headers, as `MolHealth.i` does,
replacing oeselect's 835-line file of hand-copied declarations, so the
bindings cannot drift from the headers. Specifically:

- `%include "openeye_typemaps.i"` for the cross-runtime OpenEye types, and
  the version macros from `vallis/chem/MolIO/version.h`.
- `Select`, `ResidueSelector`, `HasResidueName` and `HasAtomName` are wrapped
  without their `OESystem::OEUnaryPredicate<OEChem::OEAtomBase>` base, which
  lives in OpenEye's SWIG runtime and is unknown to vallis-chem's (warning
  401 is suppressed for these four). `operator()` is renamed `__call__`;
  `CreateCopy` is `%ignore`d on the SWIG classes, because only the Python
  adapters (below) implement OpenEye's copy protocol.
- `%ignore` for `Selection::Root`, `Predicate`, `Tagger`, `ComponentFlag`
  and `SelectionError`; nothing from `detail` is wrapped.
- `Select::GetSelection()` returns a copy of the `Selection` in Python (the
  `MOLHEALTH_RETURN_COPY` pattern from
  `decisions/2026-11-18-python-reads-result-fields-and-options-by-value.md`),
  so a `Selection` taken from a `Select` stays valid after the `Select` is
  collected. `Select::GetMol()` is `%ignore`d: the cross-runtime typemaps
  convert OpenEye arguments but not return values, so the adapter returns the
  Python molecule it holds instead.
- Templates `UnsignedIntVector`, `SelectorSet`, `StringSet`, as in oeselect.
- The C++ helpers that back `select` and `count` (a vector of atom indices,
  a count) move from oeselect's global scope into a `%{ %}` block in
  `select.i` under internal names (`_select_indices`, `_select_count`), and
  are not exported from `vallis.chem.select`.
- The public C++ `atom_bond_set` overloads return `OEChem::OEAtomBondSet` by
  value and stay that way. `select.i` `%ignore`s all three and wraps three
  internal helpers instead, defined in `select.i` as oeselect's
  `AtomBondSetFrom*` helpers are: `_atom_bond_set_from_string(mol, str)`,
  `_atom_bond_set_from_selection(mol, Selection)` and
  `_atom_bond_set_from_select(Select)`. Each calls the matching public
  overload and returns `new OEChem::OEAtomBondSet(...)`, which the shared
  out-typemap turns into a native `openeye.oechem.OEAtomBondSet` that owns
  it. The Python `atom_bond_set(*args)` dispatches on its arguments: one
  `Select` adapter goes to `_atom_bond_set_from_select` with its SWIG object;
  a molecule and a `Selection` go to `_atom_bond_set_from_selection`; a
  molecule and anything else go to `_atom_bond_set_from_string` through
  `str()`. The helpers are not exported. `openeye_typemaps.i` gains the
  forward declaration `class OEAtomBondSet;` in its `OEChem` block.
- Exceptions: `select::SelectionError` becomes `ValueError`; any other
  `std::exception` becomes `RuntimeError`.
- `%extend` `__repr__`/`__str__` for `Selection` and `Selector`, and
  `Selector.__hash__`, as in oeselect.

### `OEAtomBondSet` return helper

oeselect's `_oeselect_wrap_as_oe_atombondset` moves into
`swig/openeye_typemaps.i` beside `_vallis_wrap_as_oe_grid`, renamed
`_vallis_wrap_as_oe_atombondset`, with the out-typemap
`%typemap(out) OEChem::OEAtomBondSet*`. It is built the same way as the grid
helper after its fix in commit `98c99f8`: it checks the SWIG type name of the
proxy it swaps into and raises `TypeError` rather than swapping into anything
else. The grid helper's two remaining defects recorded in `BACKLOG.md`
(trusting the class found on the OpenEye module, and deleting the replaced
pointer without checking SWIG's `own` flag) apply to both helpers; the
BACKLOG item is extended to name both and is not fixed here.

## Python package

`python/vallis/chem/select/__init__.py` re-exports the SWIG names from
`vallis.chem._select` (`Selection`, `Selector`, `parse_selector_set`,
`mol_to_selector_set`, `str_selector_set`, `get_selector_string`) and
defines:

- `PredicateType`: the class described under "Naming", built from the SWIG
  constants.
- `select(mol, selection)`: a list of atom indices; `count(mol, selection)`;
  `parse(selection)`: a `Selection`. Each accepts a selection string, as in
  oeselect.
- Four predicate adapters, `Select`, `ResidueSelector`, `HasResidueName` and
  `HasAtomName`, using oeselect's mechanism. On first instantiation each
  public class creates, once, a subclass of itself and
  `oechem.OEUnaryAtomPred` (OpenEye's SWIG director class), so importing
  `vallis.chem.select` does not import `openeye.oechem`. The adapter holds
  the SWIG object (`Select` also holds the Python molecule, so the molecule
  outlives the C++ `Select` that points into it), forwards `__call__(atom)`
  to the SWIG object, and implements `CreateCopy()` by building a new adapter
  around a copy of the SWIG object and returning `copy.__disown__()`.
  Constructors accept what oeselect's did: `Select(mol)` (selects all),
  `Select(mol, str)`, `Select(mol, Selection)`, anything else through
  `str()` except `None`, which raises `TypeError("selection must not be
  None")` as it does in `select`, `count`, `parse`, `selector_set`,
  `parse_selector_set`, `str_selector_set` and `atom_bond_set`;
  `ResidueSelector(str)` or `ResidueSelector(set_of_selectors)`;
  `HasResidueName(name, case_sensitive=False, whitespace=False)` and the same
  for `HasAtomName`. `Select` also has `get_selection()`, `get_mol()`,
  `__iter__` over its matching atoms, and `__repr__`.
- `selector_set(*args)` accepts a `Select` adapter and passes its SWIG object
  to the SWIG `selector_set`; a lone string routes to `parse_selector_set`;
  other arguments go to it unchanged.
- `atom_bond_set(*args)` dispatches to the internal helpers as described
  under "SWIG interface".

`vallis.chem.__init__` adds `_select_ext` to the extensions it prepares and
names `vallis.chem.select` in its docstring.

## Build and packaging

### Third-party dependencies

oeselect's parser uses PEGTL and its spatial index uses nanoflann, both
header-only and fetched by oeselect's CMake. vallis-chem's `CMakeLists.txt`
fetches them the same way (`FetchContent`, PEGTL tag `3.2.7`, nanoflann tag
`v1.5.5`, shallow) and links `taocpp::pegtl` and `nanoflann::nanoflann`
PRIVATE to `vallis_chem`. Neither appears in a public or `detail` header
(`SpatialIndex` and the parser hide them behind PIMPL and a `.cpp`), so the
SDK does not need them.

vallis-chem already compiles PEGTL 2.8.3, which gemmi bundles for the mmCIF
reader under `gemmi/third_party/tao/` in the namespace `tao::pegtl`. PEGTL
3.2.7 uses `tao::pegtl` too, and the two versions define different entities
under the same names, so linking both into `libvallis_chem` unchanged would
break the one-definition rule. `src/select/parser.cpp`, the only file that
includes PEGTL 3, is therefore compiled with
`TAO_PEGTL_NAMESPACE=vallis_select_pegtl` (a per-source compile definition,
not a target-wide one, because gemmi's PEGTL 2 reads that macro differently),
and refers to PEGTL through `namespace pegtl = TAO_PEGTL_NAMESPACE;`. It
`static_assert`s `TAO_PEGTL_VERSION_MAJOR == 3`. After the build, `nm -C` on
the object file for `parser.cpp` lists no symbol containing `tao::pegtl`;
`scripts/lint_cpp.sh` runs that check.

`THIRD_PARTY_NOTICES.txt` gains entries for PEGTL 3.2.7 (MIT; its licence
text goes in `LICENSES/PEGTL-3.2.7-MIT.txt` if it differs from the
`LICENSES/PEGTL-MIT.txt` that covers gemmi's copy) and nanoflann 1.5.5
(BSD-2-Clause, `LICENSES/nanoflann-BSD-2-Clause.txt`).

### Build graph and packaging

- `CMakeLists.txt`:
  - adds the `src/select/*.cpp` files, listed explicitly as the other
    modules' sources are, to `vallis_chem`;
  - adds `"${CMAKE_CURRENT_SOURCE_DIR}/swig/select.i"` to the
    `vallis_chem_sdk` copy list, and `_select_python` to
    `add_dependencies(vallis_chem_sdk ...)`;
  - adds `PATTERN "_select.py" EXCLUDE` to the
    `install(DIRECTORY python/vallis/chem/ ...)` rule, beside `_MolIO.py` and
    `_MolHealth.py`.
  Public and `detail` headers reach the SDK and `install(DIRECTORY
  include/vallis ...)` without changes, because both copy the whole
  `include/` tree.
- `swig/CMakeLists.txt`: an `openeye_add_swig_module(NAME _select SWIG_FILE
  select.i LINK_LIBS vallis_chem ...)` block like `_MolHealth`'s, with
  `OUTPUT_NAME _select_ext` and the same `INSTALL_RPATH`; `_select_python`
  joins `install(TARGETS ...)`, and `select` joins the `foreach` that
  installs the generated proxies.
- `tests/cpp/select/CMakeLists.txt` (new) defines the executable
  `vallis_chem_select_tests` from the three test files, with the compile
  definition `VALLIS_SELECT_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"`,
  links `vallis_chem` and `GTest::gtest_main`, and registers it with
  `gtest_discover_tests`, as `tests/cpp/MolHealth/CMakeLists.txt` does.
  `tests/cpp/CMakeLists.txt` adds `add_subdirectory(select)`. oeselect's
  `test_main.cpp` is not kept.
- `pyproject.toml`: `_select_python` joins `[tool.scikit-build]
  build.targets`; `python/vallis/chem/_select.py` joins ruff's
  `extend-exclude`; `^python/vallis/chem/_select\.py$` joins mypy's
  `exclude`; `vallis.chem._select` joins the mypy override for generated
  modules.
- `python/pyproject.toml`: `vallis.chem.select` joins
  `[tool.setuptools] packages`.
- `scripts/check_wheel.py` requires `select/__init__.py`, `_select.py`,
  `_select_ext.*`, `_sdk/swig/select.i` and
  `_sdk/include/vallis/chem/select.h`; its editable-artifact list gains
  `_select_ext.*`.
- `scripts/lint_cpp.sh` adds `include/vallis/chem/select.h`,
  `include/vallis/chem/select`, `src/select` and `tests/cpp/select`, and the
  PEGTL symbol check above.
- `tests/data/9Q03.cif` is oeselect's `tests/assets/9Q03.cif`; the tests'
  asset paths change to match.
- Windows: `vallis_chem` already builds with `WINDOWS_EXPORT_ALL_SYMBOLS`,
  which does not export global data; `select`'s public headers declare no
  global variables or static data members, so nothing needs an export
  macro.

## Build order

One plan in five stages.

1. **Baseline.** Export oeselect at `9245651` into a fresh temporary
   directory with `git -C ~/Development/cpp/oeselect archive 9245651 | tar -x
   -C <dir>`, which leaves the oeselect checkout and its uncommitted change
   untouched, build it there, and record every GoogleTest name and pytest
   node ID with its outcome in `docs/migration/baseline-oeselect.tsv`
   (columns as `baseline-oeio.tsv`). Add one row per oeselect test to
   `docs/migration/disposition.tsv` with destination `chem`, its new test ID
   and the stage that ports it (3 for C++, 4 for Python), or a removal
   reason. A test that fails or errors in the baseline keeps that outcome as
   its expected outcome and gets a `BACKLOG.md` line.
2. **Import.** One commit copies, from the same export, the files under
   `include/`, `src/`, `swig/oeselect.i`, `python/oeselect/__init__.py`,
   `tests/cpp/`, `tests/python/` and `tests/assets/9Q03.cif` to their new
   paths unchanged, with a message naming `oeselect@9245651`. Git history is
   not carried over, following
   `decisions/2026-12-15-fresh-import-without-oeio-or-oehealth-history.md`.
3. **C++.** Following commits rename the C++ into `vallis::chem::select`,
   split off `detail`, add PEGTL and nanoflann, and add the module and its
   test executable to the build.
4. **SWIG and Python.** `select.i`, the shared `OEAtomBondSet` helper, the
   Python package, and the packaging entries it needs to import in an
   editable build.
5. **Packaging and docs.** Wheel, SDK, notices and lint checks; README,
   CHANGELOG, `BACKLOG.md`; the archive note in oeselect's README, committed
   alone in that repository.

A stage's tests pass when, on that stage's results from
`bash scripts/migration/run_tests.sh . <build-dir>`,
`python scripts/migration/check_manifest.py --baseline
docs/migration/baseline-oeio.tsv --baseline
docs/migration/baseline-oehealth.tsv --baseline
docs/migration/baseline-oeselect.tsv --disposition
docs/migration/disposition.tsv --repo chem --through-stage <stage> --results
<build-dir>/results` exits 0. That means every oeselect test ported through that stage
has its expected outcome (a baseline failure stays an expected failure, not a
pass), and no other test fails. Stages 3, 4 and 5 each end with that check.

## Testing and acceptance

### Disposition of oeselect's tests

- `tests/cpp/test_selection.cpp`, `test_spatial_index.cpp` and
  `test_glob_match.cpp` move to `tests/cpp/select/` with the renames only.
  `test_selection.cpp` (3,221 lines) is not split in this port.
- `tests/python/test_oeselect.py` becomes
  `tests/python/select/test_select.py` with the Python renames.
- `tests/python/test_package_imports.py`:
  `test_import_does_not_load_openeye_runtime_modules` becomes
  `tests/python/select/test_imports.py`, checking that importing
  `vallis.chem.select` does not import `openeye.oechem`. Its four other tests
  exercise oeselect's own runtime loading and are removed, with the reason
  that vallis-chem's `tests/python/test_runtime*.py` cover the same loader.
- `tests/python/test_build_python.py` is removed: it tests oeselect's build
  script, which is not kept.
- Tests of the removed names (`EvaluateSelection`, `CountSelection`,
  `__version__`) are rewritten against `select`, `count` and
  `vallis.chem.__version__`, or removed with that reason.

### New tests

- The shared `OEAtomBondSet` out-typemap returns an
  `openeye.oechem.OEAtomBondSet` whose atoms and bonds match the selection,
  and `_vallis_wrap_as_oe_atombondset` raises `TypeError` when the proxy it
  would swap into has a different SWIG type name.
- `tests/python/select/test_imports.py` also checks that
  `vallis.chem.select.__all__` equals the list under "Naming", and that
  `PredicateType` has exactly the 38 listed attributes, each equal to its
  `_select.PredicateType_<NAME>` constant.
- `Selector.from_residue` returns the same `Selector` as `from_atom` on an
  atom of that residue.
- A selection that fails to parse raises `ValueError` from `parse`,
  `select`, `count` and the `Select` constructor.
- `tests/python/test_sdk.py`: `get_include()` contains
  `vallis/chem/select.h` and `vallis/chem/select/detail/context.h`, and
  `get_swig_dir()` contains `select.i`.

### Acceptance

The work is done when, in the worktree, built from a clean build directory:

- the stage check under "Build order" exits 0 with `--through-stage 5`:
  every oeselect test marked ported has its expected outcome and no other
  test, existing or new, fails;
- the wheel builds locally and `scripts/check_wheel.py manifest` and
  `linking` pass on it;
- `scripts/lint_cpp.sh` (clang-format, clang-tidy, the PEGTL symbol check),
  ruff and mypy pass;
- `build-wheels.yml` passes on Linux x86_64 and aarch64, macOS arm64 and
  Windows x86_64 for the branch head. No Windows build can run locally, so
  this is the first Windows result; running it means pushing the branch,
  which waits for the owner's go-ahead at that point. If Windows fails for a
  reason this spec did not foresee, work stops to decide the fix with the
  owner.

## Documentation

- README: a `select` section with Python and C++ usage and oeselect's
  selection-language reference (keywords, operators, macro syntax), with the
  new names.
- CHANGELOG: an entry for the new module, naming oeselect 1.4.1 as its
  source.
- `BACKLOG.md`:
  - Hand selection predicates to OpenEye as native proxies (no per-atom
    Python call) if predicate throughput through `GetAtoms`/`OECount` ever
    matters; see the adapter decision record.
  - The extended typemap-helper item (grid and atom-bond-set helpers).
  - Migrate oeifd, chimerax-oeselect, orion-ternary-complex-prep and
    posit-bms to `vallis::chem::select` / `vallis.chem.select`, using this
    spec's rename tables.
  - Consider folding `select::Selector` into the annotation module's
    `ResidueKey` once `structure-annotations` merges (`ResidueKey` leaves the
    residue name out of equality and ordering; `Selector` includes it).
  - Split `tests/cpp/select/test_selection.cpp` by selection-language area.
- oeselect `README.md`: an archive note at the top pointing to
  `vallis.chem.select` / `vallis::chem::select`, with the C++ and Python
  rename tables from this spec.

## Decisions

- **oeselect becomes `vallis::chem::select`, and only the OE prefixes go.**
  The module is `select` (C++ `vallis::chem::select`, Python
  `vallis.chem.select`); `OESelection`, `OESelect`, `OEResidueSelector`,
  `OEHasResidueName` and `OEHasAtomNameAdvanced` become `Selection`,
  `Select`, `ResidueSelector`, `HasResidueName` and `HasAtomName`; the
  `Selector` residue-identifier API keeps its names. Rejected: the module
  name `selection` (reads better for `selection.select()`, but longer and no
  longer matches the library being retired), and renaming the residue
  identifiers to `Residue`, `ResiduePredicate`, `residue_set` and so on
  (clearer, but a second set of renames for oeifd and chimerax-oeselect, and
  a `Residue` type beside the annotation branch's different `ResidueKey`).
  Accepted costs: four similar names (`Select`, `Selection`, `Selector`,
  `ResidueSelector`) in one namespace, the `select.select()` stutter in
  Python, and an ambiguous-name error for code that has
  `using namespace vallis::chem;` and calls POSIX `select()` unqualified.
  Recorded in `decisions/2026-12-17-oeselect-becomes-vallis-chem-select.md`.
- **Python selection predicates are thin adapter subclasses of
  `oechem.OEUnaryAtomPred`.** OpenEye's functions accept only instances of
  their own SWIG class, which lives in a different SWIG runtime, so the four
  predicate classes are Python adapters that forward `__call__` to the SWIG
  object, as in oeselect. This is an exception to
  `decisions/2026-12-17-python-uses-the-swig-classes-without-oefp-s-wrapper-layer.md`,
  limited to classes OpenEye must accept as atom predicates. Rejected:
  returning the C++ predicate as a native OpenEye proxy by pointer swap (no
  per-atom Python call, but it depends on OpenEye's undocumented SWIG layout,
  risks double frees, and the returned object lacks `Select`'s own methods),
  and evaluating once into `oechem.OEIsAtomMember` / `OEAtomMatchResidue`
  (turns a live predicate into a snapshot and swaps in OpenEye's residue
  matching rules). Accepted cost: one Python call per atom when a predicate
  is passed to an OEChem function; `select`, `count`, `selector_set` and
  `atom_bond_set` stay entirely in C++. Recorded in
  `decisions/2026-12-17-python-selection-predicates-are-adapter-subclasses.md`.
- **The port starts from `main` ahead of the fingerprint integration.**
  Written in the new layout from the start, so it does not wait for
  `fingerprint-integration`. Rejected: waiting for that branch to merge
  (delays the port behind the Arrow and oefp work), branching off it after
  its Stage 2 (rebases whenever it changes), and adding a stage to its plan
  (a larger branch behind its Arrow checkpoint). Accepted cost: `main`
  briefly mixes `MolIO`/`MolHealth` with `select`, and the second branch to
  merge resolves conflicts in shared build and documentation files.
- **The Python API is oeselect's, renamed.** `select.i` `%include`s the
  public headers but ignores `Selection::Root`, `Predicate`, `Tagger` and
  `ComponentFlag`, which oeselect's Python did not expose. Rejected: wrapping
  them because the headers are included anyway (new API in a port, and `Root`
  would return a reference into a collectable `Selection`).
- **`EvaluateSelection` and `CountSelection` are removed.** They duplicate
  `select` and `count`. Rejected: keeping them under snake_case names (two
  names for one function).
- **`detail` holds the evaluation internals.** `Context`, `SpatialIndex`, the
  parser entry point, `glob_match` and the concrete predicate classes move to
  `select::detail`. Rejected: keeping oeselect's flat public namespace (it
  presents internals as API), and hiding them in `src/` only (`Predicate`'s
  public interface names `detail::Context`).
- **The `OEAtomBondSet` return helper is shared.** It moves to
  `openeye_typemaps.i` with the grid helper's type-name check, so later
  modules returning atom-bond sets reuse it. Rejected: keeping it private to
  `select.i` (a second copy of the pointer-swap code to keep in step).
- **PEGTL 3 is compiled into its own namespace.** `parser.cpp` builds with
  `TAO_PEGTL_NAMESPACE=vallis_select_pegtl`, so PEGTL 3.2.7 and gemmi's
  bundled PEGTL 2.8.3 do not define different entities under `tao::pegtl` in
  one library. Rejected: porting the parser to gemmi's PEGTL 2.8.3 (rewrites
  1,188 lines of grammar against an older API and ties `select` to gemmi's
  bundled copy), and linking both unchanged (a one-definition-rule
  violation, whose symptoms depend on which inline definitions the linker
  keeps).
- **`select` ships on every platform the wheels cover, Windows included.**
  vallis-chem's CI builds Windows wheels and oeselect already builds on
  Windows. Rejected: leaving `select` out of Windows builds (a platform gate
  in CMake, packaging and the wheel check, for a library that already
  supports Windows).

## Assumptions

- Assumption: a namespace named `select` inside `vallis::chem` compiles
  beside the global `select()` function from `<sys/select.h>` (Linux, macOS)
  and `<winsock.h>` (Windows, reached through OpenEye's headers), validate
  via the Stage 3 build on macOS and the CI builds on Linux and Windows.
- Assumption: PEGTL 3.2.7 places all of its declarations in
  `TAO_PEGTL_NAMESPACE` when that macro is defined, validate via the
  `nm -C` check on `parser.cpp`'s object file in Stage 3.
- Assumption: oeselect's tests pass when built against the shared OpenEye
  libraries from the `openeye-toolkits` wheel inside `libvallis_chem`, as
  they do in oeselect's own build, validate via Stage 3 and Stage 4 against
  the baseline manifest.
- Assumption: OpenEye's SWIG type name for `OEAtomBondSet*` is stable across
  the OpenEye versions vallis-chem supports, validate via the atom-bond-set
  helper test in CI against the pinned `OPENEYE_VERSION`.
