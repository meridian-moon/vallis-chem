# Wheel packaging and CI for vallis-chem and vallis-bio

## Goal

Both repositories build, test and publish abi3 wheels from GitHub Actions on Linux (x86_64, aarch64), macOS (arm64) and Windows (x86_64). vallis-chem publishes first; vallis-bio builds against the published vallis-chem wheel and pins it exactly.

The GitHub repositories are `meridian-moon/vallis-chem` and `meridian-moon/vallis-bio`. Both are empty. The repository owner reports that the GCS secrets and variables the template workflow reads, and a PyPI trusted publisher for `build-wheels.yml` in each repository, are configured; the Assumptions section says how each is confirmed.

This work closes the packaging items deferred to "the CI round" in both `BACKLOG.md` files: the `[tool.oe-build]` package names, the SDK missing from `build.targets`, the `cmake.version` floor, the absolute RPATH in `libvallis_chem`, the vallis-bio install layout, the exact vallis-chem pin, the template names left in `build-wheels.yml`, the placeholder author email, and the Linux RUNPATH re-checks.

## Scope

In scope:

- CMake install rules, `pyproject.toml` settings and runtime loading changes that make each wheel complete and loadable on all four platforms.
- `scripts/build_python.py` and `.github/workflows/build-wheels.yml` in both repositories, adapted to the vallis layout.
- Pushing `main`, proving each workflow with a manual run, and publishing `v0.1.0` of each package, in the order below.

Out of scope:

- Changes to cmake-openeye or to the openeye-swig cookiecutter. Folding these fixes back into the template is a later job.
- An sdist (see Decisions).
- CI on every push or pull request, and running the C++ test suites in CI.
- New features or behaviour changes in MolIO, MolHealth or StructureHealth.

## Global constraints

- Python wheels are `cp311-abi3`, built once per platform, as configured today (`wheel.py-api = "cp311"`).
- Wheels are built against OpenEye Toolkits 2026.1, linked shared from the `openeye-toolkits` wheel; the runtime requirement stays `openeye-toolkits>=2026.1`. CMake 3.26 or newer. SWIG 4.4.1 or newer.
- One vallis-chem version is the selected release, initially 0.1.0. vallis-bio's pin, its CI install of vallis-chem, and its CI checkout tag all name that version, so changing it (see the release order) is one edit applied to all three.
- `vallis` stays a PEP 420 namespace package: no wheel ships `vallis/__init__.py`.
- No wheel contains an OpenEye library, and the vallis-bio wheel contains no vallis-chem library.
- No binary in a wheel carries an absolute build-machine path in its RPATH, RUNPATH or install name.
- vallis-bio pins `vallis-chem==<exact version>` in both `build-system.requires` and `project.dependencies`. The pin is edited by hand; vrzn does not track it.
- vrzn owns every version string. Both packages are first released as 0.1.0; a vallis-chem fix release follows the release order below.
- Nothing is pushed, and no tag is created, without the repository owner's go-ahead for that step.
- The committed files carry no corporate proxy host, `NO_PROXY` list or GCP project id.

## Part 1: Wheel contents

### vallis-chem wheel

`vallis_chem-0.1.0-cp311-abi3-<platform>.whl` holds:

- `vallis/chem/`: the hand-written Python (`__init__.py`, `_openeye_runtime.py`, the `MolIO/` and `MolHealth/` packages including `MolHealth/cli/`), `py.typed`, the SWIG proxies `_MolIO.py` and `_MolHealth.py`, `_build_info.py`, the extensions `_MolIO_ext` and `_MolHealth_ext`, and the shared library (`libvallis_chem.so`, `libvallis_chem.dylib` or `vallis_chem.dll`).
- `vallis/chem/_sdk/`: `include/`, the `.i` files, and `cmake/` (`VallisChemConfig.cmake` and its version file). On Windows it also holds `lib/vallis_chem.lib`, the import library vallis-bio links against, and the config sets `IMPORTED_IMPLIB` to it.
- The `mol_doctor` console script and the existing license files.

### vallis-bio wheel

`vallis_bio-0.1.0-cp311-abi3-<platform>.whl` holds `vallis/bio/` (its Python, `py.typed`, `_StructureHealth.py`, `_build_info.py`, `_StructureHealth_ext`, and `libvallis_bio` or `vallis_bio.dll`), the `structure_doctor` console script, and its license files. `license-files` gains `THIRD_PARTY_NOTICES.txt` only if vallis-bio compiles third-party code; the implementation checks and records which.

### How files reach the wheel

- Each repository adds `install()` rules, all with `COMPONENT python`, and destinations relative to the wheel root (`wheel.install-dir = "."`): `vallis/chem` or `vallis/bio` for Python files, proxies, `_build_info.py`, extensions and the library; `vallis/chem/_sdk` for the SDK.
- Binaries are installed from their targets (`install(TARGETS ...)` or `$<TARGET_FILE:...>`), never from the editable copies cmake-openeye writes into `python/vallis/<pkg>/`. The SDK is installed from the staged SDK directory that `vallis_chem_sdk` writes.
- `[tool.scikit-build]` sets `install.components = ["python"]`, so the existing default-component rules (C++ headers, export sets) and cmake-openeye's per-module rules (top-level `_MolIO/` and similar directories) stay out of the wheel. cmake-openeye is not changed.
- `[tool.scikit-build]` sets `wheel.packages = []`. The Python sources come only from the install rules, so stale editable build products in `python/vallis/` cannot leak into a wheel.
- `build.targets` lists every target the install step needs: `["_MolIO_python", "_MolHealth_python", "vallis_chem_sdk"]` in vallis-chem and `["_StructureHealth_python"]` in vallis-bio.

### pyproject changes

- Both repositories: `cmake.version = ">=3.26"`; `[tool.oe-build] package-name` becomes `vallis_chem` and `vallis_bio`, the wheel file name prefixes; the placeholder author email `you@example.com` is replaced with `scott@meridianmoon.llc`, which PyPI will show.
- vallis-bio: `vallis-chem==<selected version>` is added to `build-system.requires` and replaces the unpinned `vallis-chem` in `dependencies`. Its configure step already requires the VallisChem version that `vallis.chem.__version__` reports.

## Part 2: Linking and runtime loading

### Linux and macOS

- The extensions keep their current search paths: their own directory, then `../../openeye/libs/<platform>`.
- `libvallis_chem`'s install RPATH becomes the same pair. The absolute `OPENEYE_RUNTIME_LIB_DIR` entry stays only when `SKBUILD` is not set, for build-tree tests, benchmarks and editable installs. This also gives the Linux library the bare `$ORIGIN` it lacks today.
- vallis-bio's extension and `libvallis_bio` keep `VALLIS_BIO_PACKAGE_RPATH` (own directory, `../chem`, `../../openeye/libs/<platform>`). The post-build step that adds the absolute vallis-chem directory touches only the editable copies, which no wheel contains.
- On macOS the libraries keep `@rpath/` install names (`INSTALL_NAME_DIR "@rpath"`).

### Windows

- `vallis_chem` and `vallis_bio` build with `WINDOWS_EXPORT_ALL_SYMBOLS ON`.
- Within one package nothing more is needed: CPython loads a `.pyd` with `LOAD_WITH_ALTERED_SEARCH_PATH`, so a DLL beside the `.pyd` resolves.
- `_StructureHealth_ext.pyd` also needs `vallis_chem.dll` from `vallis/chem/`. Before loading its extension, `vallis.bio` imports `vallis.chem` and registers `vallis/chem/` with `os.add_dll_directory`, keeping the handle for the life of the process as `_openeye_runtime` already does for the OpenEye directory.
- Export-all does not export global data. If the public headers of either library expose static data members or global variables, the Windows link fails; those symbols then get an export macro, decided at the Windows checkpoint (Part 3).

### Wheel repair

- auditwheel (Linux) and delocate (macOS) exclude the OpenEye libraries, as the template does.
- vallis-bio's repair also excludes `libvallis_chem`, so the tools do not copy a second one into the bio wheel. A second copy would load a second MolIO format registry.
- Windows runs no repair step, as in the template.

### Build script

- `scripts/build_python.py` in each repository is adapted to the vallis layout: the wheel glob uses the new `package-name`, and the macOS RPATH fix and signing step finds the extensions and library under `vallis/chem/` or `vallis/bio/` instead of expecting `<pkg>/_<pkg>.so`. Where the link-time search paths are already right, the step verifies them instead of rewriting them.
- The workflow's Linux patchelf step is removed: the search paths are set at link time.

## Part 3: Workflows, release order and testing

### Workflow changes in both repositories

- Every `vallischem` or `vallisbio` name becomes the real wheel and extension glob.
- The Windows abi3 import-table check covers every `_*_ext*.pyd` in the wheel.
- The macOS job runs on an arm64 runner named by a fixed label (`macos-15`), not the moving `macos-latest` alias, and fails unless `uname -m` prints `arm64` and the wheel's platform tag ends in `_arm64`.
- Each build job fails before building when `OPENEYE_VERSION` is not a 2026.1 release (`2026.1` or `2026.1.<n>`). The existing `pip install openeye-toolkits==$OPENEYE_VERSION` then pins the Python package to it.
- Triggers stay `push: tags: ['v*']` and `workflow_dispatch`.
- The publish job keeps `environment: pypi`, `id-token: write` and the `refs/tags/v` condition. It first checks that the tag equals `v` plus the version in every wheel's file name and fails otherwise.
- Only wheels are uploaded.

### vallis-bio CI

- Each build job installs `vallis-chem==<selected version>` from PyPI before building, because the build runs without isolation and its configure step imports `vallis.chem` to find the SDK.
- Each build job, which also runs the tests, checks out `meridian-moon/vallis-chem` at tag `v<selected version>` beside vallis-bio, for the golden files in `docs/migration/golden` only.
- `tests/python/StructureHealth/test_cli_golden.py` skips with a message naming the expected directory when the vallis-chem checkout is absent.

### Testing in CI

- `pytest tests/python/` runs against the installed wheel in a clean environment on every platform, followed by the existing Python 3.13 abi3 smoke test.
- A wheel manifest check, `scripts/check_wheel.py manifest <wheel>` in each repository (the same script's `linking <package>` subcommand runs the linking check below), reads the final wheel after any repair step, on every platform, and fails when a required file is missing or a forbidden one is present. Required: the files Part 1 lists for that package (for vallis-chem, every extension, the library, both proxies, `_build_info.py`, `py.typed`, and the `_sdk/` config, version file and headers; on Windows also `_sdk/lib/vallis_chem.lib`). Forbidden: `vallis/__init__.py`, any OpenEye library (file names starting `liboe`, `oe` plus a library suffix, or under an `openeye/` path), any `*.libs/` or `.dylibs/` directory, and in the vallis-bio wheel any `vallis_chem` library or anything under `vallis/chem/`.
- A linking check runs after installing the wheel: every extension imports. On Linux, `readelf -d` on every extension and shared library in the wheel shows only RPATH or RUNPATH entries that start with `$ORIGIN`, and `ldd` shows no `not found`. On macOS, `otool -l` shows only `@loader_path` LC_RPATH entries and `otool -L` shows no absolute path outside `/usr/lib` and `/System`.
- Tests that need `VALLIS_MOLHEALTH_ALLEN_PDF`, the viewer extra, or a `cmake` on `PATH` skip when it is missing. The SDK test that calls bare `cmake` gains that skip if it lacks one.
- The C++ suites stay local.

### Local check before any tag

Before vallis-chem is tagged, the vallis-chem wheel is built on this Mac, installed into a scratch virtual environment, and vallis-bio's wheel is built and tested against it in that environment, including the manifest and linking checks. This catches a missing SDK file or a wrong search path before the PyPI version is spent.

### Release order

Each step needs the owner's go-ahead, because a PyPI version can never be reused:

1. Add the `origin` remotes and push `main` in both repositories.
2. Run vallis-chem's workflow by hand. It builds and tests on every platform and publishes nothing. Fix and re-run until green.
3. Tag vallis-chem `v0.1.0` and push the tag; CI publishes it.
4. Run vallis-bio's workflow by hand against the published vallis-chem. Fix and re-run until green.
5. Tag vallis-bio `v0.1.0` and push the tag; CI publishes it.

If step 4 uncovers a vallis-chem packaging defect, the fix ships as vallis-chem 0.1.1 through steps 2 and 3 again, the selected vallis-chem version becomes 0.1.1 (vallis-bio's pin, CI install and checkout tag together), and step 4 runs again before step 5. vallis-bio itself stays at 0.1.0.

### Windows checkpoint

No Windows build can run locally, so step 2 gives the first Windows result. If export-all does not link, or the Windows tests fail for a reason the plan did not foresee, work stops at a checkpoint to decide the fix with the owner, and nothing is tagged until it is settled.

## Decisions

1. **Explicit install rules in a `python` component.** Each repository installs its wheel contents with its own `install()` rules in the `python` component, and scikit-build-core installs only that component. Rejected: changing cmake-openeye's install rules, which other projects use and which assume one top-level package per extension; and relying on scikit-build-core's package discovery, which finds no `vallis_chem` package and would pick up editable build products from `python/vallis/`.
2. **Linux, macOS and Windows from the first release.** All three platforms build and publish. Rejected: Linux and macOS first, Windows later, which the owner declined.
3. **Exact vallis-chem pin from PyPI.** vallis-bio builds against, and depends on, `vallis-chem==0.1.0` from PyPI. Rejected: building vallis-chem from source in vallis-bio's CI, which doubles the build and can drift from the published wheel; and a compatible range such as `~=0.1`, which the ABI coupling recorded in "vallis-bio links a shared vallis-chem library" does not allow. Cost: vallis-bio's first CI run waits for vallis-chem's publish, which the local check offsets.
4. **Tags and manual runs only.** Workflows run on `v*` tags and `workflow_dispatch`. Rejected: running on every push and pull request, and a cheap Linux check on push, both declined by the owner for now.
5. **Export-all on Windows, annotate if needed.** `WINDOWS_EXPORT_ALL_SYMBOLS` exports the libraries' functions; export macros are added only for symbols export-all cannot handle. Rejected: annotating the public API with export macros up front (for example through `GenerateExportHeader`), which touches every public header before knowing it is needed.
6. **Wheels only, no sdist.** Building from source needs the licensed OpenEye C++ SDK, so an sdist would fail for anyone installing it. Rejected: publishing an sdist anyway.
7. **Relative search paths in wheels.** Wheels carry only `$ORIGIN`/`@loader_path`-relative search paths; the absolute OpenEye path is kept only outside scikit-build-core builds. Rejected: post-build patching with patchelf, which the template does and which link-time paths make unnecessary.
8. **vallis-bio's CI reads the golden files from a vallis-chem checkout.** The test job checks out vallis-chem at the pinned tag beside vallis-bio, and the test skips without it. Rejected: skipping the golden test in CI, which leaves the StructureHealth golden comparison unrun on every platform; and copying the golden files into vallis-bio, which duplicates the baseline.

## Assumptions

- Assumption: the repository variables and secrets the template reads (`OPENEYE_VERSION`, `SDK_BUCKET`, `SDK_LINUX_X86_64`, `SDK_LINUX_AARCH64`, `SDK_MACOS`, `SDK_WINDOWS`, `GCP_WORKLOAD_IDENTITY_PROVIDER`, `GCP_SERVICE_ACCOUNT`) exist in both repositories under these names, validate via the first manual workflow run (the token used here cannot list them).
- Assumption: each PyPI trusted publisher names workflow `build-wheels.yml` and environment `pypi`, validate via the owner's PyPI settings before the first tag.
- Assumption: `openeye-toolkits` 2026.1 resolves from PyPI for vallis-chem's runtime dependency, validate via the clean-environment install in the local check.
- Assumption: neither library's public headers expose global data that export-all cannot export, validate via the first Windows build.
- Assumption: the SDK archives named by the `SDK_*` variables are the same 2026.1 release as `OPENEYE_VERSION`, validate via the `OpenEye_VERSION` that cmake-openeye prints in each manual run's build log.
