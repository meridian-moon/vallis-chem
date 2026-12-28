# Cluster port: oecluster into vallis-chem as `distance` and `cluster`

## Goal

Move oecluster, the pairwise-distance and clustering library for OpenEye
molecules, into vallis-chem without the OpenEye ("OE") branding, so oecluster
can be retired. Distances and matrices become the module
`vallis::chem::distance`; clustering and everything that evaluates or picks
from a clustering becomes `vallis::chem::cluster`. Protein comparison goes to
vallis-bio's `compare` module.

Every library oecluster took from outside is replaced by the vallis-chem module
that already does the work. Names follow vallis-chem's conventions. Distances,
labels and scores stay what oecluster 5.30.0 gives, apart from differences this
spec or the changelog explains.

Names and layout follow the oefp port
(`2026-12-17-fingerprint-integration-design.md`) and the desalt port
(`2026-12-23-desalt-port-design.md`).

## Scope

In scope:

- oecluster at commit `186b2e2` (version 5.30.0): its C++, SWIG and Python
  code, tests and benchmarks.
- The commands `mol_distance` and `mol_cluster` in vallis-chem, and
  `structure_distance` in vallis-bio.
- OpenEye circular, tree, path and MACCS generation in `fingerprint`.
- The next minor version of vallis-chem (0.10.0 if `main` is still at 0.9.0),
  then the next minor version of vallis-bio.
- oecluster 5.31.0 in its own repository: 5.30.0 plus a deprecation warning
  and a README notice.

Out of scope:

- New algorithms, metrics or scores.
- A compatibility shim for `import oecluster` or `#include <oecluster/...>`.
- Downstream users. `oechemicalspace` and `orion-ml-scan` go in `BACKLOG.md`
  with the name map as their guide.
- Changes to `similarity`'s API.
- oecluster files vallis-chem already covers: the OpenEye runtime loader in
  `python/oecluster/__init__.py`, `_oepdist_main.py`, `_cli.py`,
  `scripts/build_python.py`, the CI workflow, `CMakePresets.json`, `vrzn.toml`,
  `tasks.py`, `DropStaleSwigCache.cmake`, the Sphinx site and
  `docs/swig_reference.py`.
- The tracked `python/oeselect/` files in oecluster, which are build output of
  another package.

## Global Constraints

- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye linked as shared
  libraries from the `openeye-toolkits` wheel, as both repositories build today.
- vallis-chem work happens in `.worktrees/cluster-port` on the branch
  `cluster-port`, with a virtual environment and build directory of its own.
  vallis-bio work happens in a worktree of the same name there. The untracked
  `_MolHealth.py` and `_MolIO.py` in the main checkout are left alone.
- Nothing is installed into a global Python environment. SciPy and
  scikit-learn are test dependencies in the worktree's `.venv`.
- No new runtime dependency. The Python code uses numpy, click, rich-click and
  rich, which vallis-chem already requires.
- C++ classes and methods are PascalCase, free functions and variables
  lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE. Python
  follows PEP 8 through each interface file's `%rename` rule.
- clang-format and clang-tidy cover the new C++; ruff and mypy cover the new
  Python.
- Commits follow the user's global git rules and pass the staged-diff leak
  scan. Pushing, tagging and publishing each wait for the user's approval, in
  all three repositories.

## Layout

```
include/vallis/chem/distance.h, cluster.h            umbrella headers
include/vallis/chem/distance/
    comparison.h  facts.h  error.h  storage.h  matrix.h  cross_matrix.h
    condensed_index.h  pdist.h  cdist.h  subset.h  descriptor_statistics.h
    fingerprint_comparison.h  descriptor_comparison.h
    rocs_comparison.h  rmsd_comparison.h  mcs_comparison.h
    detail/pool_mode.h
include/vallis/chem/cluster/                         one header per clustering
                                                     header, and consensus.h
include/vallis/chem/fingerprint/openeye_generator.h
src/distance/  src/cluster/
swig/distance.i  swig/cluster.i
python/vallis/chem/distance/__init__.py  _comparisons.py  _facts.py  _files.py
python/vallis/chem/distance/cli/                     mol_distance
python/vallis/chem/cluster/__init__.py  _report.py  _diversity.py
    _parameter_selection.py  _stability.py  _consensus.py
python/vallis/chem/cluster/cli/                      mol_cluster
tests/cpp/distance/  tests/cpp/cluster/
tests/python/distance/  tests/python/cluster/
tests/data/cluster/                                  golden results
benchmarks/distance/  benchmarks/cluster/
```

Headers are oecluster's names in lowercase snake_case (`KMedoids.h` becomes
`k_medoids.h`). Include guards are `VALLIS_DISTANCE_*` and `VALLIS_CLUSTER_*`.

`cluster` depends on `distance`; `distance` depends on `similarity`,
`descriptor` and `fingerprint`. Nothing depends on `cluster`.

## Naming

`2026-12-27-cluster-port-api-map.tsv`, beside this spec, gives the destination
of every public C++ name (178, from a Clang inventory of the headers) and every
name in Python's `__all__` (102). The rules behind it:

- A name does not repeat its namespace: `ClusteringResult` becomes
  `cluster::Result`, `ClusterReport` becomes `cluster::Report`,
  `cluster_report` becomes `cluster::report`.
- The C++ functions `butina_cluster`, `dbscan_cluster` and the five others with
  that suffix lose it, so C++ and Python agree: `cluster::butina`.
- Algorithm names and per-algorithm types keep their names (`ButinaResult`,
  `HDBSCANOptions`), as `health` keeps `ClashAssessment`.
- `ClusterActivity` keeps its name: `Activity` alone reads as one activity
  value.
- Enumerators become CAPITAL_SNAKE_CASE. `NaNPresent` becomes `NAN_PRESENT`.
  None may match a macro in `windows.h`, as
  `decisions/2026-11-18-public-headers-guard-against-the-windows-error-macro.md`
  explains.

Members are not listed in the map. They change only by the convention, except:

| oecluster | vallis-chem |
|---|---|
| option and keyword `numbits` | `num_bits`, as in `fingerprint` |
| `FingerprintOptions::oe_numbits`, `oe_min_distance`, `oe_max_distance` | `openeye_num_bits`, `openeye_min_distance`, `openeye_max_distance` |
| `fp_type="topological_torsions"` | `"topological_torsion"`, as in `fingerprint` |
| `fp_type="topological_atom_pair"` | removed; it selected the same generator as `"atom_pair"`, and the oefp port removed it there |
| comparison names `"superpose"`, `"sitehopper"` | removed from `distance.pdist`; build vallis-bio's comparison object |
| environment `OECLUSTER_CLI_TRACEBACK` | `VALLIS_CLUSTER_CLI_TRACEBACK` |

## Dependencies made internal

| oecluster used | vallis-chem uses |
|---|---|
| oefp fingerprint batches and generators | `fingerprint` |
| oefp descriptor calculator, schema and statistics | `descriptor` |
| oefp metrics and pairwise kernels | `similarity` |
| oeselect predicates, in `SuperposeComparison` only | `select`, in vallis-bio |
| `tools/MolReader.cpp` and its Maestro reader | `io`, through `io.read` |
| CLI11 and indicators | rich-click and rich |
| pyarrow, and the check that oefp's version matches | nothing; one shared library holds every type |
| its own OpenEye library loader | `vallis/chem/_openeye_runtime.py` |
| `ThreadPool` | `src/detail/thread_pool.h` |

Consequences:

- `libvallis_chem` newly links `OpenEye::OEShape` (ROCS) and
  `OpenEye::OEMedChem` (Murcko scaffolds). CMake stops with a clear message when
  either is missing. The library lists grow with them: `VALLIS_CHEM_EXPECTED_LIB_VARS`
  in `swig/CMakeLists.txt`, from which the Python loader learns what
  `libvallis_chem` needs, and `expected-missing-libs` in `pyproject.toml`, which
  the wheel check reads. Both gain OEShape, OEHermite, OEMedChem, OESheffield and
  OEZap, the libraries OEShape and OEMedChem load on macOS that are not listed
  yet. (OEShape also loads OEIEFF, which OEFF already brings in unlisted.) The
  Linux and Windows wheel jobs confirm the lists there by importing `distance`
  and `cluster` from an installed wheel. vallis-bio's lists gain OEMedChem, which
  `libvallis_chem` now brings with it.
- `fingerprint::OpenEyeGenerator` is a new `Generator` for circular, tree, path
  and MACCS fingerprints. Its options resolve OpenEye's defaults and reject what
  OEGraphSim would silently replace, as oecluster does. It makes binary and
  sparse forms. `Count` and `CountSpec` both throw `std::logic_error` with the
  message "NAME has no count form", as `Generator`'s other missing forms do, so a
  count batch fails before it reads a record. `FingerprintComparison` uses the
  generator, and so can anyone else.
- `fingerprint::Batch::Take(indices)` replaces `take_fingerprints`.
- `src/detail/thread_pool.h` gains what oecluster's pool has and `ParallelFor`
  lacks: a run with one worker uses the calling thread, a failed thread start
  joins the started workers and rethrows, and a run can be cancelled. A run with
  more workers starts min(threads, chunks) new threads and the calling thread
  waits, as in both pools today. Existing callers of `ParallelFor` keep its
  signature and results.
- `src/cluster/symmetric_eigen.cpp` stays separate from
  `src/detail/linear_algebra.cpp`. It returns eigenvalues only, by a method
  suited to matrices of thousands of rows; the existing Jacobi solver also
  returns vectors and is meant for small ones.

### OpenEye's memory pool

oecluster runs OpenEye scoring on one thread when the application's memory-pool
mode is not thread-safe, and never changes the mode. Both rules are kept. The
Python bindings keep reading the mode through `openeye.oechem`, as today.

The unmerged `mmpa-port` branch takes the other approach: before parallel work
it sets the mode to `System`, once per process. oecluster's check counts only
`ThreadLocal` and `Mutexed` as thread-safe, so after an mmpa analysis every
OpenEye-scored distance would run on one thread: right, but slow. Whichever
branch merges second settles this with a test that runs an mmpa analysis and
then a ROCS `pdist` in one process. Assumption: `System` mode is thread-safe and
may join the check, validate via OpenEye's documentation of `OEMemPoolMode` and
that test. If it is not, mmpa's choice is the defect, and it is reported to the
user.

## The `distance` module

- `Comparison` is the abstract base, with `Compare`, `Clone`, `Size`,
  `ComparisonName`, `Facts`, `IsRepeatable`, `RunsOpenEyeCode`, `TryPDist` and
  `TryCDist`, as in oecluster. Subclasses in C++, vallis-bio's included, plug
  into `pdist`, `cdist` and every clustering that streams.
- `FingerprintComparison` and `DescriptorComparison` compute their batches with
  `fingerprint` and `descriptor` and score with `similarity`.
- `DenseStorage`, `MMapStorage` and `SparseStorage` keep their behaviour. An
  mmap file written by oecluster opens unchanged.
- `Matrix` holds its storage through `std::shared_ptr<StorageBackend>`, so a
  numpy view keeps the storage alive, with the comparison name, labels, a JSON
  string of parameters and its facts. `CrossMatrix` is a new C++ class holding
  what Python's `CrossDistanceMatrix` held.
- `Facts` describes a comparison. The facts Python kept beside it (the result
  of the triangle-inequality probe) become fields of `Matrix`.

Assumption: every value oecluster puts in a matrix's `params` can be written as
JSON, validate via a test over each comparison's options before `Matrix`
stores the string.

Errors: `DistanceError` is the base, `ComparisonError` and `StorageError` derive
from it, and `cluster` throws the same types. They become Python exceptions of
those names in `vallis.chem.distance`, deriving from `RuntimeError`, because
oecluster raised `RuntimeError` for them and callers may catch that.
`std::invalid_argument` becomes `ValueError`, as in the other modules.

### Python

`distance.pdist(items, comparison, ...)` and `distance.cdist` keep oecluster's
arguments. `comparison` is `"fingerprint"`, `"descriptor"`, `"rocs"`, `"rmsd"`
or `"mcs"`, or a `Comparison` object. `items` may also be an `io.Reader`, which
is read to its end first.

`distance.cdist(items_a, items_b, comparison, ...)` builds one comparison over
both sets, so it refuses a finished `Comparison` object, as oecluster's does. It
takes a name or, new here, a `Comparison` class, which it calls with the combined
items, `similarity` and the remaining keywords. The class form exists for
vallis-bio: oecluster accepted `cdist(a, b, "superpose")`, and
`cdist(a, b, compare.SuperposeComparison, method=...)` replaces it.

`distance.pdist` returns a `Matrix`; `similarity.pdist` returns an array. Each
docstring points to the other.

`Matrix` keeps every public member of `SymmetricDistanceMatrix` and the base
class it inherits from, and `CrossMatrix` every one of `CrossDistanceMatrix`,
`matrix`, `labels_a`, `labels_b`, `to_file` and `from_file` among them; the
inventory of stage 0 is the full list. `Matrix.take(indices)` replaces the free
function. `CrossMatrix.matrix` is a numpy view that keeps its owner alive, as
`Matrix.condensed` does. `sparse` still imports SciPy when it is called and says
so when SciPy is missing. `squareform()` no longer needs SciPy.

### Files

`to_file` writes oecluster's `.npz` layout with the same keys, and
`distance.load` reads files written by oecluster, including the older ones it
could read. Matrices with `comparison_name` `superpose` or `sitehopper` load
like any other.

## The `cluster` module

Every algorithm, report, agreement score, representative and diversity function
keeps its arguments, defaults and overloads, including those that cluster
straight from a comparison without storing a matrix.

- `items` accepts what it accepts today: molecules with a comparison name, a
  `Comparison`, or a `Matrix`. `bitbirch`, `isim` and their variants take a
  `fingerprint.Batch`.
- The checks that refuse unsuitable distances are kept with their two levels:
  similarities, non-zero self-distances and non-finite values are always
  refused; the others can be overridden with `allow_nonmetric=True`. They stay
  in Python (`_facts.py`), because only Python has the override.
- Result classes are the SWIG classes. `labels` is a writable numpy `intp`
  array, `clusters` a tuple of tuples, and a `Result` can be built by hand from
  labels and clusters, because `report` accepts one.
- When a comparison drops items (descriptor rows with missing values), results
  still use the caller's positions. The mapping, written several times in
  Python today, becomes one C++ function in `cluster::detail`, and `excluded`
  is set by the Python functions that know the reasons.
- `select_parameter`, `stability` and `consensus` stay Python: they call
  whichever clustering function the caller names. `ConsensusResult` is a Python
  subclass of `Result`.

## Python layer

The SWIG classes are the public classes
(`decisions/2026-12-17-python-uses-the-swig-classes-without-oefp-s-wrapper-layer.md`).
Keyword constructors use a hand-written `__init__` in `%pythoncode`, as
`desalt.i` does, and keep oecluster's validation and messages, with the new
names in them. Values are read by value.

`cluster.i` imports `distance.i` and `fingerprint.i`; `distance.i` imports
`fingerprint.i`, `descriptor.i` and `io.i`. A type is wrapped once, so a
`Matrix` made by one extension is accepted by the other.

Importing either module does not import `openeye.oechem` or SciPy.

Long calls treat the GIL and progress callbacks as oecluster does:

- With a thread-safe memory-pool mode the GIL is released. A progress callback
  runs on whichever worker finished a chunk, one at a time, with counts that only
  rise; the binding takes the GIL for each call.
- With an unsafe mode the GIL is kept. A call with a progress callback uses one
  worker, on the calling thread, because another thread could never take the GIL.

Tests record the callback's thread in both modes.

## Commands

### `mol_distance`

```
mol_distance INPUT [INPUT2] -o OUTPUT --distance NAME
             [--metric NAME] [--distance-option KEY=VALUE]...
             [--similarity] [--threads N] [--cutoff X] [--quiet]
```

- It replaces `oepdist fp` and `oepdist rocs`, and also offers `descriptor`,
  `rmsd` and `mcs`. One set of options for every distance replaces oepdist's
  flags per subcommand, so `mol_cluster` can share it.
- `mol_distance --describe NAME` lists that distance's options with their types
  and defaults.
- With `INPUT2` it writes the rectangular matrix between the two files.
- The output extension picks the format: `.npz` keeps labels, parameters and
  facts; `.npy` and `.bin` write oepdist's arrays and `.json` sidecar; `.csv`
  writes the labelled table, now quoting titles that need it. CSV is for reading
  elsewhere: `mol_cluster` does not take it back, as oecluster's does not.
- An untitled molecule is labelled `mol_<index>`, as in oepdist.

### `mol_cluster`

It has oecluster's subcommands: `algorithms`, `cluster`, `select-parameter`,
`stability` and `consensus`. Each takes one input:

- Without `--distance`, the input is a matrix: `.npz`, `.npy` or `.bin`.
- With `--distance NAME`, the input is a molecule file that `io` can read. The
  command computes the matrix in memory with the same options as
  `mol_distance`, then clusters it.

`--distance` decides, and the file extension never does, because `.csv` can hold
molecules for OEChem or a table written by `mol_distance`. Without `--distance`,
any other extension is refused: the message for `.csv` says to write the matrix
as `.npz`, or to add `--distance` if the file holds molecules, and the message
for the rest names `--distance`. Output formats and exit codes stay oecluster's.

A matrix too large for memory is a case for the Python functions that cluster
without one; the help text says so.

## vallis-bio

- `compare::SuperposeComparison` derives from `vallis::chem::distance::Comparison`
  and keeps oecluster's methods, scores and options. `compare` already has
  `SuperposeMethod` and `SuperposeOptions` with other meanings, so the ported
  ones are `SuperposeComparisonMethod` and `SuperposeComparisonOptions`.
- It does not call `compare::superpose`, which can choose another fit and would
  change every distance.
- `compare.i` imports `distance.i`. A Python user passes the object to
  `distance.pdist(items, comparison)` or to a clustering function, and the class
  to `distance.cdist`.
- `structure_distance` mirrors `mol_distance`, with `--distance superpose` or
  `sitehopper`. It reads `.oedu` with OEChem and other formats with
  `vallis.chem.io`. `mol_cluster` clusters the `.npz`, `.npy` and `.bin` matrices
  it writes from one input.
- vallis-bio already links OESpruce and OEShape, and its lists already name
  OESiteHopper, so the comparison adds no link.

Assumption: a class wrapped in `compare.i` can derive from one wrapped in
`distance.i` and be accepted by `cluster.i`, validate via a small test
comparison in vallis-bio, built as soon as `distance.i` exists and before the
rest of the Python layer.

## Build and packaging

`distance` and `cluster` are added wherever `hierarchy` and `desalt` are
registered: `CMakeLists.txt`, `swig/CMakeLists.txt`, `tests/cpp/CMakeLists.txt`,
both `pyproject.toml` files, `.gitignore`, `python/vallis/chem/__init__.py`,
`scripts/check_wheel.py`, `scripts/lint_cpp.sh`, `.clang-tidy`, the
documentation site and the Windows smoke test in
`.github/workflows/build-wheels.yml`. The console scripts go in both
`pyproject.toml` files.

No notice is added for oecluster itself, as none was for the earlier ports. Its
license names "oecluster contributors", but every commit is by the author of
vallis-chem. Notices its sources carry for third-party algorithms move to
`THIRD_PARTY_NOTICES.txt`.

## Build order

One plan, in stages:

0. **Baseline.** Build oecluster at `186b2e2` in a temporary export. Record
   every C++ and Python test with its outcome in
   `docs/migration/baseline-oecluster.tsv`, and assign each to a new test or a
   reason for removal in `docs/migration/disposition-cluster.tsv`. Record golden
   results and benchmark times. Commit the inventory of public names, members
   included, as `docs/migration/oecluster-inventory.tsv`.
1. **Import.** One commit copies the source files to their new paths unchanged,
   naming `oecluster@186b2e2`.
2. **`distance` in C++**, with the thread pool and `OpenEyeGenerator`.
3. **`cluster` in C++.**
4. **`distance` in Python**, then the vallis-bio check of the assumption above.
   If it fails, stop and return to design.
5. **`cluster` in Python.**
6. **Commands.**
7. **Benchmarks, documentation and version** of vallis-chem.
8. **vallis-bio**: comparison, command, tests and version.
9. **Retirement** of oecluster.

`mmpa-port` changes some of the same files: the build lists, `thread_pool.h`
and the OEMedChem link. The branch that merges second resolves the conflicts
and settles the memory-pool question.

## Testing and acceptance

vallis-chem is done when, from a clean build directory:

- Every oecluster test marked `ported` passes under its new name. Reasons for
  `removed` are limited to code that no longer exists: the oefp version check,
  the library loader, the SWIG cache guard, version macros, and wrapper classes
  replaced by SWIG classes. Protein tests are marked for vallis-bio.
- Golden comparison: for a fixed set of 500 molecules, plus conformer and pose
  sets for ROCS and RMSD, distances from every comparison and labels from every
  algorithm equal oecluster 5.30.0's. Fingerprint and integer results are equal
  exactly; floating-point results agree within 1e-12 relative, and OpenEye
  overlay scores within 1e-6. A difference caused by a fix made in vallis-chem
  since oefp 0.3.0 is listed in the changelog with its cause. Any other
  difference is a defect.
- `tests/migration/test_oecluster_inventory.py` finds no public name of
  oecluster without a destination, and `tests/python/test_api_map.py`,
  extended to read this map, finds every destination.
- New tests cover: `OpenEyeGenerator` against OEGraphSim; `Batch::Take`; the
  thread pool's new behaviour; `cdist` given a class, a name and an object; a
  `Matrix` view that outlives its matrix; loading
  `.npz` and mmap files written by oecluster 5.30.0; a matrix passed between the
  two extensions; both kinds of `mol_cluster` input giving the same labels; and
  the refusal of a molecule file without `--distance`.
- A search for `oecluster`, `oefp`, `oeselect` and `oepdist`, ignoring case,
  finds nothing under `include`, `src`, `swig` and `python`, apart from comments
  that explain file compatibility.
- `scripts/lint_cpp.sh`, ruff, mypy and `scripts/check_wheel.py` pass.

vallis-bio is done when its suite passes, the protein tests give oecluster's
scores within 1e-6, for `pdist` and `cdist`, and `mol_cluster` clusters what
`structure_distance` writes in each of the three matrix formats.

oecluster 5.31.0 is done when its own suite passes unchanged, apart from tests of
the version number; a new test shows that `import oecluster` in a fresh process
gives exactly one `DeprecationWarning`, naming the three new modules; the README
carries the notice; and its wheel installs beside the two new packages and
imports.

Performance: `pdist` for each comparison, each clustering algorithm from a
matrix and, where it exists, without one, are timed against oecluster 5.30.0 on
the same machine: same inputs and thread count, both built as Release, one
discarded call, then the median wall time of at least 7 calls, alternating
between the two libraries. Each must be within 5%. A result between 3% and 8% is
measured again with 21 calls, and that median decides. A miss is profiled and
reported, and the user decides whether to fix it now or record it in
`BACKLOG.md`.

The wheel jobs need a push, which waits for the user's approval.

## Documentation and retirement

- vallis-chem: README sections and documentation pages for `distance` and
  `cluster`, a changelog entry with the renames and the source commit, and the
  README quickstart as a tested example.
- vallis-bio: README, documentation and changelog.
- oecluster 5.31.0: importing it gives one `DeprecationWarning` naming
  `vallis.chem.distance`, `vallis.chem.cluster` and `vallis.bio.compare`, and
  the README carries the rename table. Its behaviour does not change. The
  commits are made locally. Publishing waits until both new versions can be
  installed, and for the user's approval.

## Decisions

- **oecluster splits into `distance` and `cluster`.** The user chose this. One
  module per concept, as with oefp, and vallis-bio depends only on `distance`.
  Rejected: one `cluster` module (matrices filed under clustering, and
  vallis-bio importing all of it to define a distance); building comparisons
  into `similarity` (redesigns an API that has users); and clustering only from
  finished matrices (loses clustering without a stored matrix). The cost is two
  functions named `pdist`. Recorded in
  `decisions/2026-12-27-oecluster-splits-into-distance-and-cluster.md`.
- **Protein comparison goes to vallis-bio.** The user chose this, following the
  maptitude split. Rejected: keeping it in vallis-chem, which would link
  OESpruce into the library every extension loads; and leaving it out, which
  would keep oecluster alive. Recorded in
  `decisions/2026-12-27-protein-distances-live-in-vallis-bio.md`.
- **Two Python commands, `mol_distance` and `mol_cluster`.** The user chose
  this, with `mol_cluster` taking a matrix or molecules. Rejected: one command,
  porting the C++ program with its two libraries, and no commands.
- **`--distance` decides what `mol_cluster` reads.** Rejected: deciding by file
  extension, because `.csv` is ambiguous.
- **One option style for every distance in the commands.** Rejected: oepdist's
  subcommands with their own flags, which `mol_cluster` would have to repeat.
- **OpenEye fingerprints become a `fingerprint` generator.** Rejected: keeping
  them private to `distance`, where nobody else could use them and two modules
  would generate fingerprints.
- **`distance.cdist` also takes a `Comparison` class.** Added after the design was
  approved, so that protein distances between two sets survive the move to
  vallis-bio. Rejected: a second `cdist` in vallis-bio, which would repeat the
  handling of labels, exclusions and facts; and a finished object with a split
  index, which leaves the caller to join the sets.
- **The `.npz` and mmap formats do not change.** They carry no oecluster name,
  and matrices are expensive to recompute.
- **The memory-pool rule is oecluster's.** Rejected: setting the mode as
  `mmpa-port` does, because OpenEye allows it once per process and the choice
  belongs to the application.
- **`SuperposeComparison` keeps its own superposition.** Rejected: calling
  `compare::superpose`, which would change results.
- **Work starts now, from `main`.** The user chose this over waiting for
  `mmpa-port`. The cost is merge conflicts in shared files.
