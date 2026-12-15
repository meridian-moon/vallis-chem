# Vallis repository layout: migrating oeio and oehealth

## Goal

Move oeio and oehealth into two new repositories, vallis-chem and vallis-bio,
dropping the OpenEye ("OE") branding, in a layout that can take many more
modules later. vallis-chem holds molecule I/O (all of oeio) and the
small-molecule half of oehealth together with its framework. vallis-bio
holds the macromolecule (protein) checks and depends on vallis-chem. Both
use the OpenEye Toolkits underneath.

This round adds no features. It scaffolds both repositories from the
openeye-swig cookiecutter, moves and renames the code, and gets both
building and passing their tests locally. GitHub repositories and CI come
later.

## Scope

In scope:

- Scaffold `/Users/johnss51/Development/cpp/vallis-chem` and
  `/Users/johnss51/Development/cpp/vallis-bio` from
  `/Users/johnss51/Development/cookiecutter/openeye-swig`.
- Move oeio (at commit `9bfde6c`, version 0.7.6) into vallis-chem whole.
- Split oehealth (at commit `31aa4dc`, version 0.4.0) between the two.
- Rename identifiers, paths, macros, Python modules, the CLI and the mmCIF
  private categories.
- Build and test both locally on macOS (arm64).

Out of scope:

- New features, API restyling (oeio's snake_case methods and lowercase
  sub-namespaces stay), and behavior changes beyond the renames listed here.
- CI, wheels, GitHub remotes, and Windows. oeio's Windows code moves
  unchanged and is not built or tested.
- `/Users/johnss51/Development/cpp/vallis-view` (empty; untouched).
- Changes to the oeio, oehealth, cookiecutter or cmake-openeye repositories.

## Global Constraints

- Every task leaves both source repositories (oeio, oehealth) unmodified.
- C++17, CMake >= 3.26 (cmake-openeye v1.3.0 stops configuring below 3.26
  when stable ABI is on, which is the default), Python >= 3.11,
  SWIG >= 4.4.1. Both repositories require the same SWIG version (see the
  shared-library decision below).
- OpenEye is linked as shared libraries from the `openeye-toolkits` wheel
  (cmake-openeye's `OPENEYE_USE_SHARED`) in both repositories. vallis-bio's
  configure step fails with a clear message if shared OpenEye is not found.
- cmake-openeye is pinned to `v1.3.0` in both repositories. oehealth already
  pins commit `ab79006`, which is the v1.3.0 release commit; the
  cookiecutter's default `v1.2.2` does not contain it.
- Python environments are project-local uv virtualenvs (`.venv/` in each
  repository). Nothing is installed into the global micromamba `main`
  environment.
- Machine paths (`OPENEYE_ROOT`, `Python3_EXECUTABLE`) live only in a
  gitignored `CMakeUserPresets.json` that inherits the tracked presets.
- Tooling in both repositories, configured from oehealth's current files:
  clang-format, clang-tidy, ruff and mypy. clang-format and clang-tidy
  exclude the MolIO sources and headers this round; a `BACKLOG.md` item in
  vallis-chem records the separate formatting pass. ruff and mypy cover all
  Python, including MolIO's.
- Tests: GoogleTest (via FetchContent, as in the cookiecutter) for C++,
  pytest for Python.
- Commits follow the user's global git rules (no attribution lines) and pass
  the staged-diff leak scan before each commit.

## Decisions

- **Fresh import, no carried history.** Each repository is scaffolded, then
  the source files are copied in, unchanged, in one commit that names the
  source repository and commit. Rejected: rewriting oeio/oehealth history
  with git filter-repo and merging it under the scaffold, because the rename
  touches nearly every line (so blame lands on the rename either way) and
  the merge with the scaffold's own CMakeLists/pyproject/README is costly.
  oeio and oehealth stay as read-only archives. Recorded in
  `decisions/2026-12-15-fresh-import-without-oeio-or-oehealth-history.md`.
- **RDKit-style module names under a `vallis` namespace.** Python
  `vallis.chem.MolIO`, `vallis.chem.MolHealth`, `vallis.bio.StructureHealth`;
  C++ `Vallis::MolIO`, `Vallis::MolHealth`, `Vallis::StructureHealth`.
  `vallis` is a PEP 420 namespace package: neither repository ships
  `vallis/__init__.py`. Rejected: flat top-level `molio`/`molhealth`
  packages (generic names that can collide, and the import does not show
  the repository) and PEP 8 lowercase `vallis.chem.io` (drops the requested
  Mol prefix and shadows the standard-library `io` inside the package).
  Recorded in
  `decisions/2026-12-15-rdkit-style-mol-module-names-under-a-vallis-namespace.md`.
- **vallis-bio links a shared vallis-chem library and `%import`s its SWIG
  interfaces.** One `libvallis_chem` per process means one MolIO format
  registry and one Python class per wrapped C++ type. Rejected: a static
  vallis-chem linked into both repositories' extensions (two registries,
  two copies of every static; `%include` would also create two incompatible
  `AssessmentResult` classes), and vallis-bio as a native plugin registering
  factories through a C ABI (new loader and ABI-handshake code, and bio's
  Python API limited to chem base types). Recorded in
  `decisions/2026-12-15-vallis-bio-links-a-shared-vallis-chem-library.md`.
- **One SWIG extension per module.** Each `Mol*` (and bio) module is its own
  SWIG extension linking the repository's one shared library. Rejected: one
  extension per repository, which places every class from every C++
  namespace in one Python namespace and needs `%rename` as modules grow.
  Per-module extensions also exercise, inside vallis-chem, the same
  cross-extension type sharing vallis-bio depends on. Part of the shared
  library record above.
- **Macromolecule module name `StructureHealth`.** Rejected: `MacroHealth`
  and `ProteinHealth` (narrower once nucleic-acid or glycan checks arrive).
  Accepted cost: "structure" also names MolIO's PDB/mmCIF model
  (`Vallis::MolIO::structure`).
- **A CLI in each repository.** Focused console scripts: `molhealth`
  (vallis-chem) and `structurehealth` (vallis-bio), each with oehealth's
  `check` and `list` subcommands. Shared CLI code lives in
  `vallis.chem.MolHealth.cli`. Rejected: a single CLI in vallis-chem that
  discovers bio suites through entry points, and a single CLI in vallis-bio.
- **mmCIF private categories renamed without a compatibility read.**
  `_oeio_*` becomes `_vallis_*` for both writing and reading. Files written
  by oeio 0.7.x are still readable, but MolIO ignores their `_oeio_*`
  categories, so the extra bonds and PDB records stored there are not
  restored. Rejected: reading both prefixes (more code in a no-features
  round) and keeping `_oeio_*` (keeps the brand in every written file).
  Recorded in
  `decisions/2026-12-15-mmcif-private-categories-renamed-without-a-compatibility-read.md`.
- **Generic checks and the residue table stay in chemistry.** The framework,
  `clashes`, `valence`, `atom_integrity`, the two ligand checks,
  `StructureContext` (with its `ResidueInfo` table) and the standard-residue
  name list go to vallis-chem: they apply to any molecule or read only
  OEChem residue data, and ligand detection needs the list. Checks that
  assume a polypeptide (backbone geometry, peptide links, residue
  completeness, protein reference tables) go to vallis-bio, even where they
  also use chemistry's generic helpers.

## Build order

The plan runs in five stages. Stage 2 exists to test the cross-repository
assumptions (see Assumptions) before most of the work depends on them.

0. **Baseline** (Part 0).
1. **vallis-chem core**: scaffold, verbatim import, rename, the shared
   library, both extensions, the SDK and its path helpers; every migrated
   C++ and Python test assigned to vallis-chem passes, except the CLI tests.
2. **Cross-repository slice**: vallis-bio scaffold, verbatim import and
   rename of all its files, but with only the framework link and
   `chain_breaks` enabled in its CMake, plus the three cross-repository
   tests (see Testing and acceptance). Checkpoint: if any of the three
   fails and the cause is the linking design, not a local bug, stop and
   return to design before Stage 3.
3. **vallis-chem remainder**: CLI factory and `molhealth`, documentation,
   decision records, tooling.
4. **vallis-bio remainder**: the other eight checks, both suites,
   `structurehealth`, documentation, decision records, tooling.

## Part 0: Baseline

Before copying anything, build oeio and oehealth as they are, in throwaway
build directories outside their source trees, and record for each
repository a per-test manifest: every GoogleTest test name (from
`ctest --output-junit` or the test binaries' `--gtest_output=xml`) and every
pytest node ID (parameterized cases included, from `--junitxml`), each with
its outcome (passed, failed, skipped, error).

From these, the plan writes a disposition manifest that assigns every
baseline test to exactly one of: `chem`, `bio`, `both` (copied to each
repository, such as shared fixtures' self-tests), or `removed` (with a
reason, such as a test of the cookiecutter sample or of a file that no
longer exists). Tests that mix chemistry and protein cases in one function
or parameter list (such as oehealth's CLI tests) are split, and the
manifest records which new test IDs replace each old one.

A test that fails or errors in the baseline keeps that status as its
expected outcome in both Part 1 and Part 2 and is listed in the destination
repository's `BACKLOG.md`; it is not fixed in this round. The manifests are
the acceptance reference in Parts 1 and 2.

## Part 1: vallis-chem

### Source layout

```
vallis-chem/
  CMakeLists.txt  CMakePresets.json  pyproject.toml  vrzn.toml
  LICENSE  LICENSES/  THIRD_PARTY_NOTICES.txt  README.md  CHANGELOG.md
  BACKLOG.md  .clang-format  .clang-tidy  .gitignore
  include/vallis/chem/
    MolIO/                  all of oeio's public headers
      MolIO.h               umbrella header (was oeio/oeio.h)
      detail/  structure/
    MolHealth/
      MolHealth.h           umbrella header
      assessment.h  result.h  suite.h  context.h  index.h  json.h
      assessments/          clashes, valence, atom_integrity,
                            ligand_bond_lengths, ligand_planarity
      detail/               common.h, measure.h, neighbor_grid.h, sasa.h,
                            row_span.h
  src/
    MolIO/                  oeio's src/ (structure/ included)
    MolHealth/              framework, the five checks above, data/allen_1987*,
                            ligand/, geometry/plane_fit, common, context, ...
  swig/
    openeye_typemaps.i      one copy of the cross-runtime OEMolBase typemaps
    MolIO.i  MolHealth.i
  python/
    pyproject.toml
    vallis/chem/            (no vallis/__init__.py)
      __init__.py           OpenEye runtime setup, SDK path helpers, __version__
      _openeye_runtime.py   the preload/alias layer, once
      _MolIO.py  __MolIO*.so  _MolHealth.py  __MolHealth*.so   (build output)
      libvallis_chem.dylib                                     (build output)
      MolIO/__init__.py     re-exports the public API from _MolIO
      MolHealth/
        __init__.py         re-exports the public API from _MolHealth
        cli/                reading, writers, annotate, running, __main__
        view.py
      _sdk/                 (build output, gitignored)
  tests/
    cpp/MolIO/  cpp/MolHealth/  python/MolIO/  python/MolHealth/  data/
  benchmarks/MolIO/  scripts/  examples/
  docs/hyperpowers/{specs,plans,decisions}/
```

A new module later is a sibling directory in `include/vallis/chem/`, `src/`,
`swig/`, `python/vallis/chem/` and `tests/`, plus one entry in the CMake
module list.

### Build

- `libvallis_chem` is a shared library built from every module's sources.
  gemmi (CIF tokenizer) and nlohmann_json stay private dependencies; neither
  appears in a public header today.
- The top-level CMake keeps a module list, initially `MolIO MolHealth`. For
  each it calls cmake-openeye's `openeye_add_swig_module` with
  `NAME _<Module>`, `LINK_LIBS vallis_chem` and
  `PYTHON_OUTPUT_DIR python/vallis/chem`.
- All extensions and the shared library share that one output directory.
  `openeye_add_swig_module` copies the first `LINK_LIBS` target into its
  output directory, so per-module output directories would leave several
  copies of `libvallis_chem` on disk, and with them several registries.
- `openeye_add_swig_module` sets `INSTALL_RPATH` assuming the extension sits
  directly under `site-packages/<pkg>/` (`@loader_path/../openeye/libs/...`).
  The extensions sit two levels down (`site-packages/vallis/chem/`), so the
  vallis-chem CMake overrides `INSTALL_RPATH` on each `_<Module>_python`
  target to `@loader_path;@loader_path/../../openeye/libs/<platform>` (and
  the `$ORIGIN` equivalent on Linux). `libvallis_chem` gets the same
  OpenEye RPATH. cmake-openeye's editable-install step, which adds the
  absolute OpenEye library directory, is kept.
- Each `.i` file declares `%module(package="vallis.chem") _<Module>`, so the
  generated Python imports are package-qualified and other packages can
  `%import` it.
- Repository-level CMake options are `VALLIS_CHEM_BUILD_TESTS`,
  `VALLIS_CHEM_BUILD_PYTHON`, `VALLIS_CHEM_USE_STABLE_ABI`,
  `VALLIS_CHEM_UNIVERSAL2` and `VALLIS_CHEM_BUILD_BENCHMARKS` (oeio's
  benchmarks option).

### The SDK for vallis-bio

Every build fills the gitignored `python/vallis/chem/_sdk/` with:

- `include/`: the public headers, `detail/` included;
- `swig/`: `openeye_typemaps.i`, `MolIO.i`, `MolHealth.i`;
- `cmake/`: a relocatable `VallisChemConfig.cmake` and version file
  exporting the imported target `VallisChem::vallis_chem`, whose location is
  the `libvallis_chem` beside the extensions.

The layout is the same in an editable checkout and in a future wheel.
`vallis/chem/__init__.py` provides `get_include()`, `get_swig_dir()`,
`get_cmake_dir()` and `get_library_dir()`, each returning an absolute path
under the installed package.

The `detail/` headers carry no stability promise and are not wrapped by
SWIG. They hold the helpers vallis-bio's checks need from oehealth's private
sources: `common.h` (labels, threshold checks, `is_standard_amino_acid`),
`measure.h` (distances, angles, torsions, chiral volume), `neighbor_grid.h`,
`sasa.h`, and `row_span.h` (the row view the Allen, Engh & Huber and ProtOr
tables share). `measure.h`'s `peptide_successor` and `peptide_predecessor`
are protein-only and move to vallis-bio.

### Python package

- `vallis/chem/_openeye_runtime.py` holds the OpenEye preload and
  version-matched alias layer that today is duplicated in
  `oeio/__init__.py` and `oehealth/__init__.py`. `vallis/chem/__init__.py`
  runs it before any extension is imported. The per-user cache directory
  becomes `~/.cache/vallis` (`$XDG_CACHE_HOME/vallis` when set).
- `vallis.chem.MolIO` exposes oeio's Python API under its current names.
  oeio's plugin entry-point group `oeio.plugins` becomes
  `vallis.chem.MolIO.plugins`.
- `vallis.chem.MolHealth` exposes the framework, the five checks,
  `make_ligand_geometry_suite`, `to_json` and the index functions.
- `vallis.chem.MolHealth.view` keeps the optional extra
  `view = ["cnotebook>=4.0"]`.
- Dependencies: `openeye-toolkits>=2026.1`, `rich>=13.0`, `click>=8.2`,
  `rich-click>=1.8.9`.

### CLI

`vallis.chem.MolHealth.cli` holds oehealth's reading, writing (table, JSON,
JSON Lines, CSV), annotation and option code, plus one new function that
builds a click group from a table of suite and assessment factories and a
default suite list. This function is the only refactor beyond a move; it
lets vallis-bio's CLI reuse about 600 lines instead of copying them.

The console script `molhealth` (`check`, `list`) offers `ligand_geometry` and
the assessments `clashes`, `valence`, `atom_integrity`, `ligand_bond_lengths`
and `ligand_planarity`. Its default is `ligand_geometry`. MolIO gets no CLI.

### Migration commits

After the commit carrying this spec, vallis-chem gets:

1. **Scaffold.** `uvx cookiecutter` with: project name "Vallis Chem",
   author Scott Johnson, org `scott-arne`, MIT, Python minimum 3.11,
   OpenEye 2026.1.0, `cloud_provider` gcs, stable ABI on, version 0.1.0.
   Generated into a temporary directory, moved into the repository, and
   reshaped to the layout above, with cmake-openeye set to v1.3.0. The
   cookiecutter's `calculate_molecular_weight` sample and its tests are
   removed.
2. **Verbatim import.** Files copied to their new paths with contents
   unchanged. The message names `oeio@9bfde6c` and `oehealth@31aa4dc`.
3. **Rename and build fixes.** The rename table below, the build changes
   above, and whatever the moved code needs to compile and pass.

Later commits in this part add the CLI factory, the SDK, the documentation
and the tooling.

### Rename table

| Old | New |
|---|---|
| `namespace oeio` | `namespace Vallis::MolIO` (sub-namespaces `structure`, `builtin`, `cube` keep their names) |
| `namespace OEHEALTH` | `namespace Vallis::MolHealth` (chemistry files), `Vallis::StructureHealth` (vallis-bio) |
| `#include "oeio/x.h"` | `#include "vallis/chem/MolIO/x.h"` |
| `#include "oehealth/x.h"` | `#include "vallis/chem/MolHealth/x.h"` or `"vallis/bio/StructureHealth/x.h"` |
| `OEIO_*` macros and guards | `VALLIS_MOLIO_*` |
| `OEHEALTH_*` macros and guards | `VALLIS_MOLHEALTH_*` or `VALLIS_STRUCTUREHEALTH_*` |
| `OEIO_VERSION_*`, `OEHEALTH_VERSION_*` | `VALLIS_CHEM_VERSION_*`, `VALLIS_BIO_VERSION_*` |
| CMake options `OEIO_*`, `OEHEALTH_*` | `VALLIS_CHEM_*`, `VALLIS_BIO_*` |
| `liboeio.a`, `liboehealth.a` | `libvallis_chem`, `libvallis_bio` (shared) |
| `import oeio` | `from vallis.chem import MolIO` |
| `import oehealth` | `from vallis.chem import MolHealth` or `from vallis.bio import StructureHealth` |
| mmCIF `_oeio_*` categories | `_vallis_*` |
| entry-point group `oeio.plugins` | `vallis.chem.MolIO.plugins` |
| cache `~/.cache/oeio`, `~/.cache/oehealth` | `~/.cache/vallis` |
| CLI `oehealth` | `molhealth`, `structurehealth` |
| Prose in docstrings, comments, READMEs | Same renames |

Unchanged: OpenEye's own names (`OEChem::`, `OEFormat`, `OEMolBase`,
`OEGraphMol`), class names that describe the toolkit (`OEChemHandler`,
`OEChemMolSource`, `OEChemMolSink`), exception names, method and function
names, the JSON schema (`schema_version` 2).

### What else moves

- oehealth decision records whose subject is the framework, the generic
  checks or the ligand checks, with identifiers updated. The generated
  `decisions/README.md` index is not copied.
- Open `BACKLOG.md` items from both sources that concern this repository's
  code.
- oeio's `LICENSES/` (gemmi, PEGTL) and `THIRD_PARTY_NOTICES.txt`.
- oeio's `benchmarks/` (as `benchmarks/MolIO/`), `examples/` notebook and
  assets, and the chemistry scripts (`generate_allen_1987.py`,
  `check_allen_1987.py`).
- README rewritten from the two current READMEs with the new names.
- `CHANGELOG.md` started with a 0.1.0 entry naming oeio 0.7.6 and
  oehealth 0.4.0 as sources.

Not carried: specs, finished plans, oeio's old `CHANGELOG.md`, build
directories, caches, `.egg-info`, and `.idea/`.

## Part 2: vallis-bio

Part 2 starts after Stage 1 (see Build order): vallis-bio's build needs
vallis-chem's shared library and SDK.

### Source layout

```
vallis-bio/
  CMakeLists.txt  CMakePresets.json  pyproject.toml  vrzn.toml
  LICENSE  README.md  CHANGELOG.md  BACKLOG.md
  .clang-format  .clang-tidy  .gitignore
  include/vallis/bio/StructureHealth/
    StructureHealth.h       umbrella header
    assessments/            bond_lengths, bond_angles, ramachandran,
                            peptide_omega, cbeta_deviation, ca_chirality,
                            chain_breaks, missing_atoms,
                            buried_unsatisfied_hbonds
  src/StructureHealth/
    assessments/            the nine checks, geometry_outliers
    data/                   engh_huber_2001, protor_radii
    geometry/               targets, expected_atoms, ideal_cbeta,
                            peptide neighbors (from measure.h)
    hbond/                  criteria, polar_atoms
    suites.cpp              make_protein_geometry_suite, make_protein_health_suite
  swig/StructureHealth.i    %import of vallis-chem's MolHealth.i
  python/vallis/bio/
    __init__.py             imports vallis.chem first, then the extension
    _StructureHealth.py  __StructureHealth*.so  libvallis_bio.dylib  (build output)
    StructureHealth/
      __init__.py
      cli/                  the structurehealth command
  tests/cpp/StructureHealth/  tests/python/StructureHealth/  tests/data/
  scripts/                  generate_engh_huber.py, generate_freesasa_reference.py
  examples/                 oehealth_demo.py (marimo), renamed
  docs/hyperpowers/{specs,plans,decisions}/
```

### Build

- vallis-bio's CMake runs its configured `Python3_EXECUTABLE` to call
  `vallis.chem.get_cmake_dir()`, sets `VallisChem_DIR` from it, and calls
  `find_package(VallisChem CONFIG REQUIRED)`. If `vallis.chem` cannot be
  imported, configuring fails with a message that says to install
  vallis-chem into that interpreter.
- `libvallis_bio` is shared and links `VallisChem::vallis_chem` and OpenEye
  (shared).
- `StructureHealth.i` declares
  `%module(package="vallis.bio") _StructureHealth` and uses
  `%import "MolHealth.i"`. The SWIG flags include both
  `-I<vallis.chem.get_swig_dir()>` and `-I<vallis.chem.get_include()>`,
  because the imported `MolHealth.i` `%include`s chemistry headers and
  cmake-openeye passes only the caller's `SWIG_FLAGS` to SWIG (target include
  directories reach the C++ compiler, not SWIG). The C++ compile gets
  chemistry's headers from the imported target's interface include
  directory.
- The extension and `libvallis_bio` are written to `python/vallis/bio/`.
  Their `INSTALL_RPATH` is
  `@loader_path;@loader_path/../chem;@loader_path/../../openeye/libs/<platform>`
  (Linux `$ORIGIN` equivalents) for wheels, plus the absolute
  `vallis.chem.get_library_dir()` added after build for editable
  development.
- Repository-level options: `VALLIS_BIO_BUILD_TESTS`,
  `VALLIS_BIO_BUILD_PYTHON`, `VALLIS_BIO_USE_STABLE_ABI`,
  `VALLIS_BIO_UNIVERSAL2`.

### Python package

- `vallis/bio/__init__.py` imports `vallis.chem` (OpenEye runtime and
  `libvallis_chem` loaded once) before loading `_StructureHealth`.
- `vallis.bio.StructureHealth` exposes the nine checks, their options
  structs and the two suite factories. Results are
  `vallis.chem.MolHealth.AssessmentResult` objects, and bio suites can hold
  chem assessments.
- Dependency: `vallis-chem` (the exact version built against, once wheels
  exist; an unpinned name in this round).

### CLI

The console script `structurehealth` (`check`, `list`) uses the chem CLI
factory. It offers `protein_health`, `protein_geometry`, the nine protein
checks, and every suite and assessment `molhealth` offers. Its default is
`protein_health` then `ligand_geometry`, the same as `oehealth check` today.

### Migration commits

The same three-step sequence as Part 1 (scaffold with project name
"Vallis Bio", verbatim import naming `oehealth@31aa4dc`, rename and build
fixes), in a new repository on `main` with no remote. The decision records
for the shared-library link and the module naming are copied into
vallis-bio's `docs/hyperpowers/decisions/`, along with the oehealth records
whose subject is a protein check or the protein reference data. Test
helpers both repositories need (`test_helpers.h`, `conftest.py` fixtures,
`1crn.pdb`) are copied to each.

## Local workflow

1. vallis-chem: `uv venv` (Python >= 3.11), install `openeye-toolkits`,
   pytest and the CLI dependencies into `.venv`; configure through
   `CMakeUserPresets.json` pointing `Python3_EXECUTABLE` at
   `.venv/bin/python`; build; `uv pip install --config-settings
   editable_mode=compat -e python/`.
2. vallis-bio: its own `.venv` with the same packages, plus
   `uv pip install --config-settings editable_mode=compat -e ../vallis-chem/python`;
   then configure, build and install itself the same way.
3. Rebuilding vallis-chem refreshes `libvallis_chem` and `_sdk/` in place;
   vallis-bio needs a rebuild only when vallis-chem's headers or `.i` files
   change.

Both READMEs document these steps.

## Testing and acceptance

Expected outcomes come from the Part 0 manifests. A migrated test passes
unless it failed or errored in the baseline, in which case it keeps that
outcome (in either part). Across both repositories, the tests marked
`chem`, `bio` and `both`, and the replacements of split tests, account for
every baseline test that is not marked `removed`.

Part 1 is done when, in vallis-chem:

- every test the disposition manifest assigns to `chem` or `both` exists
  under its new ID and has its expected outcome;
- the mmCIF tests pass with `_vallis_*` names;
- the oehealth CLI tests pass against `molhealth`, apart from the
  protein-suite cases, which move to vallis-bio;
- a test shows `get_cmake_dir()` returns a directory containing
  `VallisChemConfig.cmake`, and `get_include()`, `get_swig_dir()` and
  `get_library_dir()` return existing directories;
- clang-format, clang-tidy (outside MolIO), ruff and mypy pass.

Part 2 is done when, in vallis-bio, built from a clean build directory
against the editable vallis-chem:

- every test the disposition manifest assigns to `bio` or `both` exists
  under its new ID and has its expected outcome;
- the protein-suite CLI tests pass against `structurehealth`, including the
  default run on a protein-ligand complex;
- three cross-repository tests pass (written in Stage 2, run again here):
  - a `StructureHealth` check's result is an instance of
    `vallis.chem.MolHealth.AssessmentResult`;
  - a `vallis.chem.MolHealth.AssessmentSuite` constructed in Python from a
    `StructureHealth` check and a `MolHealth.ClashAssessment` runs both and
    returns both children's results;
  - after importing `vallis.chem.MolIO`, `vallis.chem.MolHealth` and
    `vallis.bio.StructureHealth`, the process has exactly one loaded image
    named `libvallis_chem`, and its path is the file in
    `vallis.chem.get_library_dir()` (read from the dynamic loader's image
    list: `_dyld_image_count`/`_dyld_get_image_name` through ctypes on
    macOS, `/proc/self/maps` on Linux). One image means one MolIO format
    registry and one copy of every other static, so no test-only registry
    probe is added to vallis-bio;
- the same tooling checks pass.

## Assumptions

- Assumption: SWIG `%import` across two separately built extensions shares
  type information correctly alongside the custom cross-runtime OEMolBase
  typemaps, validate via the `AssessmentResult` identity and mixed-suite
  tests in Stage 2, before the bulk of the bio code is enabled.
- Assumption: with `libvallis_chem`'s install name set to
  `@rpath/libvallis_chem.dylib` and vallis-bio's RPATH entries, the dynamic
  loader resolves one image, validate via the one-image test in Stage 2.
- Assumption: the five chemistry checks and the framework compile without any
  header that moves to vallis-bio, validate via the Part 1 build.
- Assumption: oehealth's untracked `examples/oehealth_demo.py` runs against
  the current oehealth build, validate by running it in marimo during
  Part 0; if it does not, it moves as is with a BACKLOG item.

## Deferred

- Windows: export macros or `CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS`, DLL search
  directories, and a replacement for oeio's static OEB handoff now that
  vallis-chem is shared.
- Wheels and CI, including RPATH repair and the exact vallis-chem version
  pin in vallis-bio.
- A cmake-openeye option for deeper package paths and for skipping the
  per-module library copy, which would remove the RPATH overrides above.
- clang-format and clang-tidy over MolIO.
