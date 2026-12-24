# Backlog

- Draw findings on alternate conformers other than A in 3D (from oehealth's backlog, 2026-11-30): 3Dmol.js loads only blank and conformer-A records from PDB text, and cnotebook 5.2.0 (the newest as of 2026-12-17) passes no option to load every alternate location, so `vallis.chem.health.view.show_3d` cannot draw findings on conformers B and later and counts them in its "not drawn" warning. Once cnotebook passes the option, drop the exclusion from `show_3d` and extend its alternate-location test to conformer B
- Exercise vallis-bio's cached `libvallis_bio` resolving `libvallis_chem` when the two cache keys differ (unconfirmed on macOS); vallis-chem's own alias-cache load path is covered by `tests/python/test_runtime_alias_cache.py`. A failure needs a vallis-chem patch release
- vallis-bio's `scripts/check_wheel.py` (about line 154) still prints a multi-line configparser error from `entry_points.txt` over several lines; vallis-chem now collapses it to one line (backlog round 2, Task 6). Make the same change in vallis-bio, as agreed when the entry was opened
- vallis-bio follow-up to the health renames (fingerprint integration, Stage 2; from the spec's "vallis-bio follow-up" section). vallis-bio is a separate repository and must make these changes when it moves to this vallis-chem:
  - `%import "MolHealth.i"` becomes `%import "health.i"`.
  - `Vallis::MolHealth::` becomes `vallis::chem::health::`; headers `vallis/chem/MolHealth/...` become `vallis/chem/health/...`, including `detail/`.
  - `AssessmentResult`, `AssessmentSuite`, `StructureContext` become `Result`, `Suite`, `Context`.
  - `make_ligand_geometry_suite` becomes `ligand_geometry_suite`, in C++ and Python.
  - Python: `vallis.chem.MolHealth` becomes `vallis.chem.health`, the CLI factory moves to `vallis.chem.health.cli`, and methods are snake_case (`get_name`, `run`). `Assessment::Assess` stays hidden from Python, as before; Python calls `run`.
  - `VALLIS_MOLHEALTH_*` macros become `VALLIS_HEALTH_*`.
  - vallis-bio's own module (`Vallis::StructureHealth`) is renamed in that work, presumably to `vallis::bio::health`.
- oefp's Sphinx documentation site (`docs/` with `conf.py`, `cpp-api/` and `python-lib/` at oefp df00397) was not carried into vallis-chem (fingerprint integration spec, "Out of scope"). vallis-chem has no documentation site; the fingerprint, descriptor and similarity usage moved into `README.md` and the docstrings. Build a site for all five modules, reusing oefp's Doxygen and Sphinx setup
- Windows Arrow build (fingerprint integration, Tasks 4 and 5): the Windows Arrow build and the Windows paths in `src/io/table.cpp` (the `_WIN32` branches) have not yet been run by anyone; the wheel workflow's Windows job will be the first to run them
- A multi-config generator builds Arrow in the configuration being built (`cmake --build --config`), which `vallis-arrow-options.txt` does not record, so a prefix filled by a Debug build would be reused for Release (fingerprint integration, Task 4)
- CI runs no C++ tests: the wheel jobs build with `VALLIS_CHEM_BUILD_TESTS=OFF` (`pyproject.toml`) and never call ctest, so `tests/cpp` runs only on developer machines. The one exception is the check that `libvallis_chem` exports no Arrow symbols, which the Linux wheel job runs on the installed wheel
- `swig/io.i:1076`'s guard against an Arrow stream with a null `get_schema` callback is untested, because Python cannot build such a stream (it needs a C++ test extension) (fingerprint integration, Task 23)
- Migrate oeifd, chimerax-oeselect, orion-ternary-complex-prep and posit-bms from oeselect to `vallis::chem::select` / `vallis.chem.select`, using the rename tables in `docs/hyperpowers/specs/2026-12-17-select-port-design.md`
