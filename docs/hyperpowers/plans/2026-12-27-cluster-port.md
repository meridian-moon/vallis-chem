# Cluster Port Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-27-cluster-port-design.md`, with `docs/hyperpowers/specs/2026-12-27-cluster-port-api-map.tsv` ("the map"), which gives the destination of every oecluster name.

**Goal:** Move oecluster 5.30.0 into vallis-chem as `distance` and `cluster` and into vallis-bio as a protein comparison, with the same results, and prepare oecluster 5.31.0 as a release that warns.

**Architecture:** The C++ compiles into the shared `libvallis_chem`, using vallis-chem's `fingerprint`, `descriptor`, `similarity` and `io` in place of oefp and the command-line readers. Two SWIG extensions, `_distance_ext` and `_cluster_ext`, make the C++ classes the public Python classes. vallis-bio's `SuperposeComparison` derives from `vallis::chem::distance::Comparison` and is accepted by both.

**Tech Stack:** C++20, OpenEye Toolkits 2026.1, SWIG 4.5.1, CMake, GoogleTest, pytest, numpy, rich-click.

## Global Constraints

- C++20, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11; OpenEye is linked as shared libraries from the `openeye-toolkits` wheel.
- Tasks 1 to 28 and 33 work in `/Users/johnss51/Development/cpp/vallis-chem/.worktrees/cluster-port` (branch `cluster-port`), "the worktree". Paths are relative to it. Tasks 17, 29 to 31 and 33 also work in `/Users/johnss51/Development/cpp/vallis-bio/.worktrees/cluster-port` (branch `cluster-port`), "the bio worktree". Task 32 works, and Task 33 may work, in `/Users/johnss51/Development/cpp/oecluster`.
- Never touch the main checkouts of vallis-chem or vallis-bio, or any other worktree (`mmpa-port` and `protein-toolkit` belong to other sessions).
- Read oecluster at commit `186b2e2` from the export Task 1 makes, never from its working tree. oefp is read at tag `v0.3.0`.
- Install Python packages only into a worktree's own `.venv` or a temporary one, never a global environment. SciPy and scikit-learn are test dependencies. No new runtime dependency.
- Names follow the map and the spec's "Naming" section. C++ classes and methods PascalCase, free functions and variables lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE. Python follows PEP 8 with reStructuredText docstrings.
- A signature, default, message or algorithm changes only where the map, the spec or this plan says so. A message that names a renamed option or class uses the new name.
- A golden or ported test that fails because of an intended difference is recorded in `CHANGELOG.md` with its cause. Any other difference is a defect.
- `docs/migration/disposition-cluster.tsv` decides, test by test, where each oecluster test goes and in which stage. Where a task's Test list disagrees with it, the disposition governs: a file listed under `distance` whose tests call cluster functions is split, those tests go to the same file name under `tests/.../cluster/`, and the cluster task that adds the function they call ports them. Task 24 ports any stage 5 row still left.
- Comments explain why. No emojis. No line, comment or commit message mentions AI assistance, and there is no `Co-Authored-By` line.
- Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Stage files by name.
- The Bash sandbox blocks git's index in the worktrees. Run `git add` and `git commit` outside it.
- Do not push, tag, publish or upload anything.
- SDD lanes: serial. A second lane would need its own environment and a full build of every extension, and two builds at once would disturb the timings.
- Minor review findings go in `BACKLOG.md` unless the fix is one line.
- **Merge-expected files:** `CMakeLists.txt`, `swig/CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `BACKLOG.md`, `CHANGELOG.md`, `docs/migration/disposition-cluster.tsv`, `tests/python/conftest.py`

### Commands

Tasks name these blocks. Run them from the worktree root. `/private/tmp/cluster-port` is the scratch directory for the whole plan. Start full builds and full suites as background jobs, and run independent ones at the same time.

BUILD (expected: exit 0):

```bash
cmake --preset local
cmake --build --preset local -j 8
```

CPPTEST (expected: every test passes):

```bash
ctest --test-dir build/debug --output-on-failure -j 8 -R '<pattern the task gives>'
```

PYTEST (expected: every test passes, apart from skips the baseline also has):

```bash
.venv/bin/python -m pytest <paths the task gives> -q
```

MANIFEST N (expected: exit 0; no `missing`, `unexpected-outcome` or `unexpected-failure` line):

```bash
bash scripts/migration/run_tests.sh . build/debug
python3 scripts/migration/check_manifest.py --baseline docs/migration/baseline-oecluster.tsv --disposition docs/migration/disposition-cluster.tsv --repo chem --through-stage N --results build/debug/results
```

REGRESS, after a MANIFEST run (expected: no output, so no vallis-chem test vanished or changed its outcome):

```bash
python3 scripts/migration/check_manifest.py --emit-baseline vallis-chem --results build/debug/results | sort > /private/tmp/cluster-port/chem-now.tsv
comm -23 /private/tmp/cluster-port/chem-baseline.tsv /private/tmp/cluster-port/chem-now.tsv
```

LINT (expected: exit 0): `bash scripts/lint_cpp.sh build/debug`. While working on one module, run its two tools on that module's files alone.

PYLINT (expected: `All checks passed!`, then no line starting with `>`):

```bash
ruff check --no-cache
mypy --python-executable .venv/bin/python | grep ': error:' | sed -E 's/:[0-9]+:/:/' | sort > /private/tmp/cluster-port/mypy-now.txt
diff /private/tmp/cluster-port/mypy-baseline.txt /private/tmp/cluster-port/mypy-now.txt
```

**Failures that the unchanged import causes until its files are ported** (added 2026-12-27, after Task 4). No other failure is accepted, and each must be gone at the stage check named here:

| Failure | Cause | Gone at |
|---|---|---|
| `tests/python/test_sdk.py::test_every_detail_header_is_reachable_or_withheld` | `distance/detail/pool_mode.h` | Task 10 |
| `tests/python/test_api_map.py::test_cpp_destinations_exist`, `::test_cpp_replacement_destinations_exist` | copied headers include `oecluster/...`: `distance/` until Task 10, then `cluster/` | Task 14 |
| `ruff check` and new `mypy` lines in `python/vallis/chem/distance` and `tests/python/distance` | unported Python | Task 18 |
| the same in `python/vallis/chem/cluster` and `tests/python/cluster` | unported Python | Task 24; the commands' files at Task 26 |
| `tests/python/test_packaging.py::test_setuptools_packages_list_every_subpackage` | `vallis.chem.cluster.cli` is not listed | Task 19, which lists `vallis.chem.cluster` and `vallis.chem.cluster.cli` in `python/pyproject.toml` |

`test_sdk.py::test_sdk_headers_mirror_include` fails only until the next build stages the headers. No wheel is built for use before Task 27.

## Review Focus

- Molecules with empty or repeated titles, from Python or through the commands: an untitled one is labelled `mol_<index>` by the commands, repeated titles keep a row each, and nothing is dropped or merged. Tested in Tasks 25 and 26.
- A record in the input file that cannot be read: OEChem skips it and names it in a warning on standard error, and the commands keep going and leave that warning visible, `--quiet` included; a file with no readable molecule is an error. Tested in Task 25.
- One item, or none: `pdist` of one item gives a matrix with no pairs and clustering it gives one cluster; no items raise `ValueError`. Tested in Tasks 16 and 19.
- A result or report sent between processes: `pickle` and `copy.deepcopy` work on every result class that they work on in 5.30.0, now that these are SWIG classes. Tested in Tasks 19 to 22.
- A progress callback that raises, including `KeyboardInterrupt`: the run stops, the workers are joined and the caller sees that exception. Tested in Tasks 5 and 15.

## Grounding

- Where a module is registered: `README.md:2217-2259`, the "Adding a module" checklist. Work through every item for `distance` and for `cluster`.
- Umbrella and error headers: `include/vallis/chem/grid.h:1-41`, `include/vallis/chem/grid/error.h:1-39`.
- Module sources, link libraries and the SDK: `CMakeLists.txt:301-302` (`VALLIS_CHEM_MODULES`), `:379-402`, `:633-661`.
- SWIG module block, library list and install list: `swig/CMakeLists.txt:68-81`, `:26-32`, `:249-263`.
- Exception and GIL macros: `swig/common_in.i:13-61`. Exceptions created in the extension's init: `swig/grid.i:16-131`.
- Importing another module's types: `swig/similarity.i:36-52`; the hazard of container types registered by two extensions: `tests/python/test_cross_extension.py:1-12`.
- Hand-written `__init__` in `%pythoncode`, and `%pythonnondynamic`: `swig/desalt.i:217-296`, `:190`.
- Molecule arguments across SWIG runtimes: `swig/openeye_typemaps.i:667-760`.
- Missing forms of a generator: `src/fingerprint/fingerprint.cpp:16-46`; OpenEye fingerprints today: `include/vallis/chem/fingerprint/openeye.h:8-19`.
- Existing parallel loop: `src/detail/thread_pool.h:15-76`.
- C++ test target: `tests/cpp/similarity/CMakeLists.txt:1-15`.
- API map and inventory tests: `tests/python/test_api_map.py:1-90`, `tests/migration/test_oefp_inventory.py:1-60`.
- Commands: `python/vallis/chem/health/cli/__init__.py:54-381`, `python/vallis/chem/health/cli/reading.py:18-60`.
- vallis-bio's compare module and its SWIG block: `/Users/johnss51/Development/cpp/vallis-bio/swig/compare.i:1-90`, `/Users/johnss51/Development/cpp/vallis-bio/swig/CMakeLists.txt:33-45`.
- Retirement release: commits `dc7454f` and `b213b39` in `/Users/johnss51/Development/cpp/maptitude`.
- An abstract C++ class wrapped by one extension with a subclass wrapped by another: `none: no existing pattern for this`. Task 17 proves it.
- Pickling a SWIG class: `none: no existing pattern for this`. Task 19 gives the shape.

---

## Stage 0: Baseline

### Task 1: Environment, baselines and disposition

**Risk tier:** standard — the baseline and disposition decide what every later stage counts as done

**Depends on:** none

**Files:**
- Create: `docs/migration/baseline-oecluster.tsv`, `docs/migration/disposition-cluster.tsv`
- Test: `tests/migration/test_check_manifest.py`

**Interfaces:**
- Produces: the worktree's `.venv`; preset `local` writing to `build/debug`; the exports `/private/tmp/cluster-port/oecluster` and `/private/tmp/cluster-port/oefp`; a Release build of both installed in `/private/tmp/cluster-port/baseline-env`; `/private/tmp/cluster-port/chem-baseline.tsv` and `mypy-baseline.txt`; the disposition with columns `source old_test_id destination new_test_ids stage reason`. Manifest stages: 2 `distance` C++, 3 `cluster` C++, 4 `distance` Python, 5 `cluster` Python, 6 commands, 7 vallis-bio (`destination` `bio`).

- [ ] **Step 1: Create the environment.**

```bash
mkdir -p /private/tmp/cluster-port
git merge --ff-only main || git merge --no-edit main
uv venv --python 3.12 .venv
uv pip freeze --exclude-editable --python /Users/johnss51/Development/cpp/vallis-chem/.venv/bin/python > /private/tmp/cluster-port/requirements.txt
uv pip install --python .venv/bin/python --extra-index-url https://pypi.anaconda.org/openeye/simple -r /private/tmp/cluster-port/requirements.txt scipy scikit-learn
```

  Copy the main checkout's `CMakeUserPresets.json` and add the cache variable `"VALLIS_ARROW_PREFIX": {"type": "PATH", "value": "/Users/johnss51/Development/cpp/vallis-chem/build/debug/_deps/arrow-install"}`. Add a second preset `local-tsan` (configure and build) that inherits `tsan` with the same `OPENEYE_ROOT`, `Python3_EXECUTABLE` and Arrow prefix; it writes to `build/tsan`. Run BUILD, then `uv pip install --python .venv/bin/python --config-settings editable_mode=compat -e python/`.

  Expected: `.venv/bin/python -c "import vallis.chem.similarity"` exits 0.

- [ ] **Step 2: Record vallis-chem's own baseline.** `bash scripts/migration/run_tests.sh . build/debug`, then the first line of REGRESS writing to `chem-baseline.tsv`, and the first two lines of PYLINT writing to `mypy-baseline.txt`. These stay in the scratch directory.

- [ ] **Step 3: Build the baseline of oecluster.** `git archive` oecluster `186b2e2` and oefp `v0.3.0` into the two export directories. Create the environment with `uv venv --python 3.12 /private/tmp/cluster-port/baseline-env` and install `requirements.txt`, `scipy`, `scikit-learn`, `pytest`, `pytest-reportlog` and `pyarrow` into it with `uv pip install --python /private/tmp/cluster-port/baseline-env/bin/python` and the same extra index. Build both in Release with tests on, `-DOECLUSTER_OEFP_SOURCE_DIR=/private/tmp/cluster-port/oefp`, `-DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits` and `baseline-env`'s interpreter, and install both Python packages into it with `--no-deps`. OpenEye must be the version the worktree's `.venv` has, so that a difference in the results comes from the port.

  Expected: `/private/tmp/cluster-port/baseline-env/bin/python -c "import oecluster; print(oecluster.__version__, oecluster.__file__)"` prints `5.30.0` and a path under the export.

- [ ] **Step 4: Record oecluster's tests.** Run `run_tests.sh` on the export with `PYTHON` set to `baseline-env`'s interpreter, then `check_manifest.py --emit-baseline oecluster` into `docs/migration/baseline-oecluster.tsv`. CTest entries that `run_tests.sh` does not see (`tests/cli/*.cmake`) are added by hand as `ctest::<name>`.

  Expected: about 1,043 C++ rows, a Python row per node ID and 3 CTest rows. A test that fails keeps that outcome and gets a line in `BACKLOG.md`.

- [ ] **Step 5: Write the disposition.** One row per baseline test. New IDs follow the file placement in Task 4 and the map's names. `removed` rows carry one of these reasons, and no other: the oefp version check (`test_oefp_abi_guard.py`, the oefp parts of `test_dependency_pins.py`), the library loader and its cache, the SWIG cache guard (`test_swig_cache_guard.py`), version macros, oecluster's documentation generator (`test_swig_reference_page.py`), and wrapper-class internals replaced by the SWIG classes. Protein tests go to `bio`, stage 7. A test of behaviour that survives is never `removed`: rewrite it for the new class.

- [ ] **Step 6: Add the disposition test.**

```python
def test_cluster_disposition_covers_the_baseline(tmp_path):
    result = run_check(["--baseline", "docs/migration/baseline-oecluster.tsv",
                        "--disposition", "docs/migration/disposition-cluster.tsv",
                        "--repo", "chem", "--through-stage", "7",
                        "--results", str(synthesized_results(tmp_path, CLUSTER_DISPOSITION, CLUSTER_BASELINES))])
    assert result.returncode == 0
    for prefix in ("undisposed", "duplicate", "invalid", "unknown"):
        assert prefix not in result.stdout
```

  It follows `test_fingerprint_disposition_covers_both_baselines` in the same file, and defines the two `CLUSTER_*` constants beside its `FINGERPRINT_*` ones.

  Run: PYTEST on `tests/migration/test_check_manifest.py`. Expected: PASS.

- [ ] **Step 7: Commit** as `test: record oecluster's baseline and the cluster disposition`. The body gives the counts per outcome and per destination.

### Task 2: Inventory of oecluster's public names

**Risk tier:** low — test data and tests

**Depends on:** Task 1

**Files:**
- Create: `docs/migration/oecluster-inventory.tsv`, `docs/migration/oecluster-signatures.json`, `tests/migration/test_oecluster_inventory.py`

**Interfaces:**
- Produces: the inventory from `scripts/migration/api_inventory.py cpp --methods` over the export's `include/oecluster` and `api_inventory.py python` over its `__init__.py`. Tasks 15 and 19 use it as the list of members.
- Produces: `oecluster-signatures.json`, `{old public Python name: [[parameter, kind, repr(default)], ...]}` for every function and class constructor in `__all__`, read with `inspect.signature` from `baseline-env`. It is the authority wherever this plan says "the export's signature" or "the export's keywords", and Task 24 compares the port with it.

- [ ] **Step 1: Write the failing tests.**

```python
def test_every_public_name_has_a_map_row():
    missing = [n for n in inventory_names(methods=False) if n not in map_old_names()]
    assert missing == []

def test_every_map_row_names_something_public():
    assert sorted(set(map_old_names()) - set(inventory_names(methods=False))) == []

def test_inventory_counts():
    rows = read_tsv(INVENTORY)
    assert sum(r["language"] == "Python" for r in rows) == 102
    assert sum(r["language"] == "C++" and r["kind"] != "method" for r in rows) == 178

def test_every_destination_is_unique_and_every_exception_has_a_reason():
    rows = read_tsv(API_MAP)
    renamed = [(r["language"], r["new"]) for r in rows if r["disposition"] == "renamed"]
    assert len(renamed) == len(set(renamed))
    assert all(r["new"] for r in rows if r["disposition"] != "removed")
    assert all(r["note"] for r in rows if r["disposition"] == "removed")
```

  The map's columns are `language source_header old new disposition note`; the inventory's are `language kind name header`. `map_old_names()` returns `old`, `inventory_names(methods)` returns `name`, both as `(language, name)` pairs.

- [ ] **Step 2: Run them.** Expected: FAIL, inventory missing.
- [ ] **Step 3: Generate the signatures** and **the inventory**, the latter with `-I` for the export's `include`, oefp's `include` and OpenEye's headers. Run the tests again. Expected: PASS.
- [ ] **Step 4: Commit** as `test: inventory oecluster's public names`.

### Task 3: Golden results and benchmark baseline

**Risk tier:** standard — later tasks accept or reject the port by these numbers

**Depends on:** Task 1

**Files:**
- Create: `tests/data/cluster/molecules.smi`, `conformers.sdf`, `golden.npz`, `golden.json`, `matrix_5_30_0.npz`, `matrix_5_30_0_cross.npz`, `matrix_5_30_0.mmap`; `tests/python/cluster/golden_cases.py`; `scripts/generate_cluster_golden.py`; `benchmarks/cluster/bench_against_oecluster.py`; `benchmarks/results/2026-12-cluster-port.md`

**Interfaces:**
- Produces: `golden_cases.CASES: dict[str, Callable[[Api], np.ndarray]]`, where `Api` is a protocol with one method per call the cases make, and two implementations: `OeclusterApi` in the generator script, and `VallisApi` in `golden_cases.py`, which Task 24 completes. `EXACT: frozenset[str]` and `TOLERANCE: dict[str, float]` name how each case is compared: exact for fingerprint distances, labels and counts, `1e-12` relative for other floats, `1e-6` for ROCS.
- Produces: `bench_against_oecluster.py --library {oecluster,vallis} --case NAME --runs N`, printing one JSON line with the wall times.

- [ ] **Step 1: Make the inputs.** `molecules.smi`: the first 500 rows of the export's `examples/assets/Bender.csv` that parse, as `SMILES title`. `conformers.sdf`: up to 5 OMEGA conformers of the first 40 of them, written once with `openeye.oeomega` and committed.
- [ ] **Step 2: Write the cases.** Distances: fingerprint with `morgan`, `atom_pair`, `topological_torsion`, `circular`, `tree`, `path`, `maccs`, each binary, and `morgan` also as sparse and count, with `tanimoto`, and `morgan` binary with every other metric; descriptor with `euclidean`, `mahalanobis`, `minkowski` p=3; `mcs`; `rocs` with each score type; `rmsd` over the conformers of one molecule. Labels: every algorithm from the `morgan` matrix, and every one that streams from the comparison, each with two parameter settings; `bitbirch` and its two variants; `murcko` in both scaffold types. Scores: every number in `report`, `isim_report`, `partition_agreement`, `sar_coherence`, `activity_landscape` and `modelability` (activities are Bender's `pIC50`, split at 6.5 for classes), `vendi_score`, `logdet_diversity`, `circles`, `maxmin_select`, `stability` with seed 0 and 20 resamples, `consensus`, `select_parameter`.
- [ ] **Step 3: Generate** with `baseline-env`. `golden.json` holds the versions of oecluster, oefp, OpenEye and numpy and the case list. The three `matrix_5_30_0*` files are oecluster's own saved matrices, for Task 16.

  Run the generator twice. Expected: identical arrays both times. No case is dropped. One that differs is generated with one thread and every seed fixed; one that still differs is stored as what does not vary (the sorted distances, or the partition up to label order), with that rule in `golden_cases.py` and the cause in the commit message. If nothing about it is stable, stop and ask the user.

- [ ] **Step 4: Time oecluster.** Cases: `pdist` for each of the five comparisons and each algorithm in both forms, with 8 threads, inputs sized so that a call takes 0.2 to 2 seconds (fingerprint cases take molecules from `/Users/johnss51/Data/benchmarks/chembl/chembl_37_first100k.sdf`). One discarded call, then 7. Write the sizes, machine and medians in the results file.
- [ ] **Step 5: Commit** as `test: record oecluster 5.30.0's results and timings`.

---

## Stage 1: Import

### Task 4: Unchanged import

**Risk tier:** low — copies files unchanged; nothing builds them yet

**Depends on:** Task 1, Task 2, Task 3

**Files:** copied byte for byte from the export:

| oecluster | vallis-chem |
|---|---|
| `include/oecluster/{CDist,CondensedIndex,DescriptorStatistics,Error,PDist,Subset}.h` | `include/vallis/chem/distance/`, snake_case (`cdist.h`, `pdist.h`, `condensed_index.h`) |
| `GateFacts.h`, `PairwiseComparison.h`, `StorageBackend.h`, `DistanceMatrix.h`, `PoolMode.h` | `distance/facts.h`, `comparison.h`, `storage.h`, `matrix.h`, `detail/pool_mode.h` |
| `include/oecluster/comparisons/*.h` except `SuperposeComparison.h` | `distance/`, snake_case (`rocs_comparison.h`, `mcs_comparison.h`, `rmsd_comparison.h`) |
| `include/oecluster/clustering/*.h`, `Consensus.h` | `include/vallis/chem/cluster/`, snake_case; `ClusterTypes.h` is `types.h`, `ClusterReport.h` is `report.h`, `BitBirch.h` is `bitbirch.h`, `ISimReport.h` is `isim_report.h`, `KNNGraph.h` is `knn_graph.h` |
| `src/*.cpp`, `src/*.h`, `src/comparisons/*` except `Consensus.cpp`, `ThreadPool*`, `SuperposeComparison.cpp` | `src/distance/`, snake_case |
| `src/clustering/*`, `src/Consensus.cpp` | `src/cluster/`, snake_case |
| `tests/cpp/*` | `tests/cpp/distance/` or `tests/cpp/cluster/`, by the header each tests; `test_thread_pool.cpp` to `tests/cpp/distance/`; `test_main.cpp` and `test_superpose_comparison.cpp` are not copied |
| `tests/python/test_*.py` not marked `removed` or `bio`, `conftest.py` | `tests/python/distance/` or `tests/python/cluster/`, by the module each tests |
| `_comparisons.py`, `_gate.py` | `python/vallis/chem/distance/_comparisons.py`, `_facts.py` |
| `_parameter_selection.py`, `_stability.py`, `_consensus.py` | `python/vallis/chem/cluster/`, same names |
| `_cli_main.py`, `_cli_input.py`, `_cli_registry.py`, `_cli_render.py` | `python/vallis/chem/cluster/cli/__init__.py`, `input.py`, `registry.py`, `render.py` |
| `benchmarks/*.py` | `benchmarks/distance/rocs_overlay_reuse.py`; the rest to `benchmarks/cluster/` |
| `tests/assets/sar_coherence_reference.py` | `tests/python/cluster/sar_coherence_reference.py` |

- Not copied, and read from the export by later tasks: `python/oecluster/__init__.py`, `swig/oecluster.i`, `src/ThreadPool.cpp`, `src/ThreadPoolLaunch.h`, `include/oecluster/ThreadPool.h`, `oecluster.h`, `tools/`, the superpose files and the protein assets.
- Modify: `tests/python/conftest.py`: `collect_ignore = ["distance", "cluster"]`, with a comment saying the copied tests still import oecluster. Tasks 15 and 19 remove their entry.

**Interfaces:**
- Produces: the files at the paths every later task names.

- A Python test file whose rows go to both folders is copied to both; the task that ports each copy deletes the tests that belong to the other.

- [ ] **Step 1: Copy** with a script kept in the scratch directory that also writes `old<TAB>new` for each file. Run `cmp` on every pair. Expected: no output.
- [ ] **Step 2: Check** that every C++ and Python file named in a `chem` row of the disposition exists. Expected: none missing.
- [ ] **Step 3: Commit** as `chore: import oecluster from oecluster@186b2e2 (5.30.0)`, with the file count in the body.

---

## Stage 2: distance in C++

### Task 5: The shared thread pool

**Risk tier:** high — concurrency, in a loop every batch computation runs through

**Depends on:** Task 4

**Files:**
- Modify: `src/detail/thread_pool.h`
- Test: `tests/cpp/distance/test_thread_pool.cpp`, `tests/cpp/distance/CMakeLists.txt` (new target `vallis_chem_distance_tests`, with `src/` on its include path)

**Interfaces:**
- Consumes: the export's `ThreadPool.cpp` and `ThreadPoolLaunch.h`.
- Produces, in `vallis::chem::detail`:

```cpp
class CancellationToken {
public:
    void Cancel() noexcept;
    bool IsCancelled() const noexcept;
};
// 0 means hardware_concurrency(); at least 1; at most chunk_count when that is not 0.
std::size_t resolve_worker_count(std::size_t requested, std::size_t chunk_count);
void ParallelFor(std::size_t begin, std::size_t end, std::size_t chunk_size, std::size_t num_threads,
                 const std::function<void(std::size_t, std::size_t)>& body,
                 CancellationToken* cancellation = nullptr);
template <typename Spawn, typename OnFailure>
void launch_threads(std::size_t num_threads, Spawn&& spawn, OnFailure&& on_failure);
template <typename Spawn, typename OnFailure>
void launch_workers(std::size_t num_threads, std::size_t total_chunks, Spawn&& spawn, OnFailure&& on_failure);
```

- Invariants: one worker runs on the calling thread and starts none; with more, min(threads, chunks) new threads are started for each call (the comparison clones in `pdist` rely on fresh threads for their `thread_local` ordinals); the first exception stops the other workers at their next chunk and is rethrown after every worker is joined; a thread that cannot start joins the others and rethrows.

- [ ] **Step 1: Port `test_thread_pool.cpp`** to these functions under the disposition's names, and add:

```cpp
TEST(ParallelFor, OneWorkerUsesTheCallingThread)      // every body call has std::this_thread::get_id() of the caller
TEST(ParallelFor, SeveralWorkersNeverUseTheCallingThread)
TEST(ParallelFor, StartsNoMoreWorkersThanChunks)      // 8 threads, 3 chunks: at most 3 distinct ids
TEST(ParallelFor, CancelledTokenStopsBeforeTheNextChunk)
TEST(ParallelFor, FirstExceptionStopsTheOthersAndIsRethrown)
TEST(ParallelFor, ChunkSizeNearTheMaximumVisitsEveryIndex)   // chunk_size = SIZE_MAX, range 10: 10 visits
TEST(LaunchThreads, FailedStartJoinsTheStartedThreads)       // spawn throws std::system_error on the third call
```

- [ ] **Step 2: Build.** Expected: compile errors on the new names.
- [ ] **Step 3: Implement** in `thread_pool.h`. Existing callers of `ParallelFor` are not edited.
- [ ] **Step 4: Run** CPPTEST with `ParallelFor|LaunchThreads|ThreadPool`, then the whole suite. Build the preset `local-tsan` and run the same pattern with `ctest --test-dir build/tsan`. Expected: PASS, and no ThreadSanitizer report.
- [ ] **Step 5: Commit** as `feat: cancel parallel loops and run one worker on the calling thread`.

### Task 6: OpenEye fingerprint generator and `Batch::Take`

**Risk tier:** standard — new public API in an existing module

**Depends on:** Task 4

**Files:**
- Create: `include/vallis/chem/fingerprint/openeye_generator.h`, `src/fingerprint/openeye_generator.cpp`, `tests/cpp/fingerprint/test_openeye_generator.cpp`, `tests/python/fingerprint/test_openeye_generator.py`
- Modify: `include/vallis/chem/fingerprint.h`, `include/vallis/chem/fingerprint/batch.h`, `src/fingerprint/batch.cpp`, `swig/fingerprint.i`, `python/vallis/chem/fingerprint/__init__.py`, `CMakeLists.txt`, `tests/cpp/fingerprint/CMakeLists.txt`
- Delete: `src/distance/openeye_fingerprint.{h,cpp}` once their code has moved here

**Interfaces:**
- Produces, in `vallis::chem::fingerprint`:

```cpp
enum class OpenEyeType { CIRCULAR, TREE, PATH, MACCS };
struct OpenEyeOptions {
    OpenEyeType type = OpenEyeType::CIRCULAR;
    int num_bits = -1;       // -1 selects OEGraphSim's default
    int min_distance = -1;
    int max_distance = -1;
    std::string atom_type;   // empty selects the default
    std::string bond_type;
};
class OpenEyeGenerator final : public Generator {
public:
    explicit OpenEyeGenerator(const OpenEyeOptions& options = {});
    const OpenEyeOptions& Options() const;   // with every default resolved
    // Fingerprint, Sparse, BinarySpec, SparseSpec; Count and CountSpec throw std::logic_error
};
Batch Batch::Take(const std::vector<std::size_t>& indices) const;   // std::out_of_range names the first bad index
```

- Python: `fingerprint.OpenEyeGenerator(type="circular", *, num_bits=None, min_distance=None, max_distance=None, atom_type=None, bond_type=None)`, `.options`, and `Batch.take(indices)`, which accepts any iterable of integers and raises `IndexError`.
- The resolution and refusal rules are those of the export's `OpenEyeFingerprint.cpp` and `resolve_openeye_fingerprint_options`, messages included, with `num_bits` for `numbits`. MACCS refuses every option but the type.
- `Take` keeps titles and record indices with their rows, keeps the order given and allows repeats.

- [ ] **Step 1: Write the tests.** C++: `MatchesOEGraphSimForEveryType` (bits equal `OEMakeCircularFP`, `OEMakeTreeFP`, `OEMakePathFP` and `OEMakeMACCS166FP` for aspirin, ethanol and an empty molecule); `CountThrowsLogicError`, whose message is `"<source_type> has no count form"`; `CountBatchFailsBeforeReadingARecord`; `RefusesABitCountOEGraphSimWouldReplace`; `TakeKeepsIdentityOrderAndRepeats`; `TakeRefusesAnIndexOutOfRange`. Python: the same for one type through `Batch.from_molecules`, `take([2, 0, 2])` gives the titles in that order, `take([99])` raises `IndexError`, and `TypeError` for `take(["a"])`.
- [ ] **Step 2: Build.** Expected: compile errors on the new names.
- [ ] **Step 3: Implement**, moving the export's OpenEye fingerprint code. Wrap it in `fingerprint.i` as the other generators are.
- [ ] **Step 4: Run** CPPTEST with `OpenEyeGenerator|Batch`, and PYTEST on `tests/python/fingerprint`. Expected: PASS.
- [ ] **Step 5: Commit** as `feat: generate OpenEye fingerprints and take rows of a batch`.

### Task 7: Distance core

**Risk tier:** high — concurrency, and files written through a memory map

**Depends on:** Task 5

**Files:**
- Modify: everything under `include/vallis/chem/distance/` and `src/distance/` except the comparisons and descriptor files; `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `tests/cpp/distance/CMakeLists.txt`, `cmake/sdk_withheld_headers.txt` (when `test_sdk.py` asks for it)
- Create: `include/vallis/chem/distance.h`, `include/vallis/chem/distance/cross_matrix.h`, `src/distance/cross_matrix.cpp`
- Test: `test_storage.cpp`, `test_pdist.cpp`, `test_cdist.cpp`, `test_condensed_index.cpp`, `test_subset.cpp`, `test_gate_facts.cpp` (as `test_facts.cpp`), `test_pool_mode.cpp`, `test_worker_gate.cpp`, `test_unordered_seam.cpp`, new `test_matrix.cpp`

**Interfaces:**
- Consumes: Task 5's functions.
- Produces: every C++ map row of these headers at its new name, in `vallis::chem::distance`, with the signature it has in the export. Changed or new:

```cpp
class DistanceError : public std::runtime_error;   // using std::runtime_error::runtime_error
class ComparisonError : public DistanceError;  class StorageError : public DistanceError;
enum class Capability { UNKNOWN, NO, YES };
enum class DataIntegrity { COMPLETE, NAN_PRESENT, SUBSET_SCORED, UNKNOWN };   // UNKNOWN is new: a file without the stamp
enum class MetricProbe { NOT_RUN, NO_VIOLATIONS_FOUND, VIOLATIONS_FOUND };
struct MatrixFacts : Facts { MetricProbe metric_probe = MetricProbe::NOT_RUN;
                             std::size_t probe_violations = 0; std::size_t probe_sampled = 0; };
class Matrix {
public:
    Matrix(std::shared_ptr<StorageBackend> storage, std::string comparison_name,
           std::vector<std::string> labels = {}, std::string params_json = "{}", MatrixFacts facts = {});
    const std::shared_ptr<StorageBackend>& SharedStorage() const;
    const std::string& ParamsJson() const;  const MatrixFacts& Facts() const;  void SetFacts(const MatrixFacts&);
    // Storage, ComparisonName, Labels, NumSamples, NumPairs as in the export
};
class CrossMatrix {
public:
    // std::invalid_argument when values->size() != rows * columns, or a non-empty label list has another length
    CrossMatrix(std::shared_ptr<std::vector<double>> values, std::size_t rows, std::size_t columns,
                std::string comparison_name, std::vector<std::string> labels_a = {},
                std::vector<std::string> labels_b = {}, std::string params_json = "{}", MatrixFacts facts = {});
    const std::shared_ptr<std::vector<double>>& SharedValues() const;   // row-major; a numpy view holds this pointer
    const double* Data() const;  double* Data();
    std::size_t NumRows() const;  std::size_t NumColumns() const;
    double Get(std::size_t row, std::size_t column) const;              // std::out_of_range names the bad index
    const std::string& ComparisonName() const;
    const std::vector<std::string>& LabelsA() const;  const std::vector<std::string>& LabelsB() const;
    const std::string& ParamsJson() const;  const MatrixFacts& Facts() const;  void SetFacts(const MatrixFacts&);
};
```

- `pool_is_thread_safe` keeps its rule: only `ThreadLocal` and `Mutexed` count.
- `distance` joins `VALLIS_CHEM_MODULES`, with `src/detail` on its include path as for `similarity`.

- [ ] **Step 1: Rename the tests** by the map and the disposition, and write `test_matrix.cpp`: `StorageOutlivesTheMatrix`, `CrossMatrixRefusesAWrongSize`, `CrossMatrixRefusesAWrongLabelCount`, `CrossMatrixReadsRowMajor` (2 x 3 values 0 to 5: `Get(1, 0) == 3`, `NumRows() == 2`, `NumColumns() == 3`), `CrossMatrixGetRefusesAnIndexOutOfRange`, `CrossMatrixSharedValuesOutliveIt`, `FactsRoundTrip` (both classes).
- [ ] **Step 2: Build.** Expected: compile errors on the new names.
- [ ] **Step 3: Rename and wire.** Namespaces, include paths, guards `VALLIS_DISTANCE_*`, `ThreadPool` uses to Task 5's functions, clang-format.
- [ ] **Step 4: Run** CPPTEST for the target's tests, and the `local-tsan` preset for `PDist|CDist|Storage|WorkerGate`. Expected: PASS, no report.
- [ ] **Step 5: Commit** as `feat: add the distance module's matrices, storages and drivers`.

### Task 8: Fingerprint and descriptor comparisons

**Risk tier:** standard — replaces oefp behind two comparisons and the descriptor statistics

**Depends on:** Task 6, Task 7

**Files:**
- Modify: `include/vallis/chem/distance/{fingerprint_comparison,descriptor_comparison,descriptor_statistics}.h`, `src/distance/{fingerprint_comparison,descriptor_comparison,descriptor_build,descriptor_statistics,metric_table,index_range,kernel_options}.*`, `CMakeLists.txt`
- Test: `test_fingerprint_comparison.cpp`, `test_descriptor_comparison.cpp`, `test_descriptor_statistics.cpp`, `test_metric_table.cpp`

**Interfaces:**
- Consumes: `fingerprint::{MorganGenerator, AtomPairGenerator, TopologicalTorsionGenerator, OpenEyeGenerator, Batch, SparseBatch, CountBatch}`, `descriptor::Calculator`, `similarity`'s kernels and `Metric`.
- Produces: `distance::FingerprintOptions` with `num_bits`, `openeye_num_bits`, `openeye_min_distance`, `openeye_max_distance`, and the other fields as in the export; `fp_type` `"topological_torsion"`. `"topological_torsions"` and `"topological_atom_pair"` raise the unknown-type error, whose message lists the accepted names. Everything else at its map name.
- No `oefp` name or include is left. The options of a generator are validated by the generator; the comparison validates only what combines two of them.

- [ ] **Step 1: Rename the tests**, and add `RefusesTheOldTorsionAndAtomPairNames` and `ComputesTheSameDistancesAsSimilarity` (`TryPDist` for morgan with tanimoto equals `1 - similarity::pdist` on the same batch within 1e-15).
- [ ] **Step 2: Build.** Expected: compile errors.
- [ ] **Step 3: Port.** Where a vallis-chem kernel has a different signature from oefp's, adapt the call here; do not change `similarity`.
- [ ] **Step 4: Run** CPPTEST for the four files' suites. Expected: PASS.
- [ ] **Step 5: Commit** as `feat: compare molecules by fingerprint and by descriptor`.

### Task 9: ROCS, RMSD and MCS comparisons

**Risk tier:** standard — a new OpenEye library in every extension's load path

**Depends on:** Task 7

**Files:**
- Modify: `include/vallis/chem/distance/{rocs,rmsd,mcs}_comparison.h`, `src/distance/{rocs,rmsd,mcs}_comparison.cpp`, `src/distance/{mcs_comparison_snapshot_access,rocs_score_combine}.h`, `CMakeLists.txt`, `swig/CMakeLists.txt:26-32`, `pyproject.toml` (`expected-missing-libs`)
- Test: `test_rocs_comparison.cpp`, `test_rmsd_comparison.cpp`, `test_mcs_comparison.cpp`, `test_comparison_repeatability.cpp`, `tests/python/test_packaging.py`

**Interfaces:**
- Produces: the three comparisons, their options and enums at their map names, signatures unchanged.
- `libvallis_chem` links `OpenEye::OEShape`, `PRIVATE` unless a public header includes its headers. Configuring stops with `OpenEye OEShape library is required for the distance module's ROCS comparison.`
- OEShape loads the other four, OEMedChem included, so all five are listed here: `VALLIS_CHEM_EXPECTED_LIB_VARS` gains `OESHAPE_LIBRARY OEHERMITE_LIBRARY OEMEDCHEM_LIBRARY OESHEFFIELD_LIBRARY OEZAP_LIBRARY`; `expected-missing-libs` gains `liboeshape`, `liboehermite`, `liboemedchem`, `liboesheffield`, `liboezap`.

- [ ] **Step 1: Rename the tests.** In `test_packaging.py` add `test_expected_libraries_agree`: the five names are in both lists.
- [ ] **Step 2: Build.** Expected: compile errors.
- [ ] **Step 3: Port, link and extend the lists.**
- [ ] **Step 4: Run** CPPTEST for the four suites and PYTEST on `tests/python/test_packaging.py tests/python/test_runtime.py`. Then `otool -L` on `libvallis_chem.dylib`: every OpenEye library it names is in both lists or was unlisted before. Expected: PASS.
- [ ] **Step 5: Commit** as `feat: compare molecules by shape overlay, RMSD and common substructure`.

### Task 10: Stage 2 verification

**Risk tier:** low — lint configuration and verification

**Depends on:** Task 8, Task 9

**Files:**
- Modify: `scripts/lint_cpp.sh`, `.clang-tidy` (`HeaderFilterRegex`), and what the linters ask for in `distance`

- [ ] **Step 1:** Add `distance` to both. Run a clean build (`rm -rf build/debug`, BUILD), LINT, MANIFEST 2 and REGRESS. Expected: as their blocks say. A clang-tidy finding whose fix would change behaviour gets a `NOLINT(<check>)` with a reason.
- [ ] **Step 2:** `grep -rniE 'oecluster|oefp|oepdist' include/vallis/chem/distance* src/distance`. Expected: only comments that explain file compatibility.
- [ ] **Step 3: Commit** as `style: lint the distance module`.

---

## Stage 3: cluster in C++

### Task 11: Neighbour-based algorithms and the shared pieces

**Risk tier:** high — several algorithms run their own worker teams

**Depends on:** Task 10

**Files:**
- Modify: `include/vallis/chem/cluster/{types,butina,sphere_exclusion,knn_graph,jarvis_patrick,leiden,dbscan}.h`, the sources in `src/cluster/` that implement or serve them (`threshold_graph`, `step_team`, `chunked_comparisons`, `distance_access`, `snn_weights`, `leiden_engine`, `streaming_core_distances`), `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`
- Create: `include/vallis/chem/cluster.h`, `src/cluster/positions.{h,cpp}`, `tests/cpp/cluster/CMakeLists.txt` (target `vallis_chem_cluster_tests`), `tests/cpp/cluster/test_positions.cpp`
- Test: the imported tests and support headers of these algorithms and their kernels

**Interfaces:**
- Consumes: `distance::{Comparison, StorageBackend, StorageError, ComparisonError}`, `distance::detail::{compare_unordered, safe_worker_count}`, `fingerprint::Batch`, Task 5's functions.
- Produces: every C++ map row of these headers in `vallis::chem::cluster` (`Result`, `butina`, `dbscan`, `leiden` and the rest), signatures unchanged apart from the renamed types. `cluster` joins `VALLIS_CHEM_MODULES` with only the sources ported so far. The umbrella header includes only the headers ported so far. New:

```cpp
namespace vallis::chem::cluster::detail {
// Rewrites labels and members given over the kept items to the caller's positions.
// labels gets num_positions entries, NOISE_LABEL where no item was kept.
// std::invalid_argument when positions.size() != labels.size(), or a position is not
// below num_positions, or positions are not strictly ascending.
void map_to_positions(std::vector<ClusterLabel>& labels, Clusters& members,
                      const std::vector<std::size_t>& positions, std::size_t num_positions);
}
```

- [ ] **Step 1: Rename the tests** by the map, and write `test_positions.cpp`: labels `{0, 1, 0}`, members `{{0, 2}, {1}}`, positions `{0, 2, 3}`, 5 positions give labels `{0, -1, 1, 0, -1}` and members `{{0, 3}, {2}}`; identity positions change nothing; each of the three refusals throws.
- [ ] **Step 2: Build.** Expected: compile errors.
- [ ] **Step 3: Rename and wire**, guards `VALLIS_CLUSTER_*`, clang-format.
- [ ] **Step 4: Run** CPPTEST for the target, and the `local-tsan` preset for `StepTeam|ThresholdGraph|Leiden|KNN|Streaming`. Expected: PASS, no report.
- [ ] **Step 5: Commit** as `feat: add the cluster module's neighbour-based algorithms`.

### Task 12: Hierarchical, medoid, BitBirch and scaffold clustering

**Risk tier:** high — k-medoids and the minimum spanning tree run their own worker teams

**Depends on:** Task 11

**Files:**
- Modify: `include/vallis/chem/cluster/{agglomerative,hdbscan,k_medoids,bitbirch,murcko_scaffold}.h`, the sources in `src/cluster/` that implement or serve them (`prim_mst`, `agglomerative_*`, `hdbscan_*`, `k_medoids*`, `bitbirch_*`, `murcko_*`), `include/vallis/chem/cluster.h`, `CMakeLists.txt`, `tests/cpp/cluster/CMakeLists.txt`
- Test: the imported C++ tests and support headers of these algorithms

**Interfaces:**
- Consumes: Task 11's shared sources and its `cluster::Result`; Task 9's library lists, which already name OEMedChem.
- Produces: every C++ map row of these headers in `vallis::chem::cluster`, signatures unchanged apart from the renamed types.
- `libvallis_chem` links `OpenEye::OEMedChem`, `PRIVATE` unless a public header includes its headers. Configuring stops with `OpenEye OEMedChem library is required for the cluster module's Murcko scaffolds.`

- [ ] **Step 1: Rename the tests** by the map.
- [ ] **Step 2: Build.** Expected: compile errors.
- [ ] **Step 3: Rename, link and wire.**
- [ ] **Step 4: Run** CPPTEST for the target, the `local-tsan` preset for `KMedoids|PrimMST|BitBirch|Agglomerative|HDBSCAN|Streaming`. Expected: PASS, no report.
- [ ] **Step 5: Commit** as `feat: add hierarchical, medoid, BitBirch and scaffold clustering`.

### Task 13: Reports, agreement, representatives, SAR, diversity and consensus

**Risk tier:** standard — numerical code moved with its tests

**Depends on:** Task 12

**Files:**
- Modify: `include/vallis/chem/cluster/{report,isim_report,representative,partition_agreement,sar_coherence,diversity_selection,set_diversity,consensus}.h`, the remaining sources in `src/cluster/`, `include/vallis/chem/cluster.h`, `CMakeLists.txt`, `tests/cpp/cluster/CMakeLists.txt`
- Test: the remaining imported C++ tests, `test_umbrella_header.cpp` split into one per module. The stage 3 rows of `test_unordered_seam.cpp` (7), `test_worker_gate.cpp` (2) and `test_comparison_repeatability.cpp` (1) come from the export's files of those names and go to `tests/cpp/cluster/`; Tasks 7 and 9 leave them out of the distance files

**Interfaces:**
- Consumes: Tasks 11 and 12.
- Produces: the remaining C++ map rows in `vallis::chem::cluster`, signatures unchanged apart from the renamed types. `src/cluster/symmetric_eigen.cpp` stays its own file.

- [ ] **Step 1: Rename the tests.** Build. Expected: compile errors.
- [ ] **Step 2: Rename the code.** Run CPPTEST for the whole target. Expected: PASS.
- [ ] **Step 3: Commit** as `feat: score, compare and sample clusterings`.

### Task 14: Stage 3 verification

**Risk tier:** low — verification

**Depends on:** Task 13

**Files:**
- Modify: `scripts/lint_cpp.sh`, `.clang-tidy`, and what the linters ask for in `cluster`

- [ ] **Step 1:** Add `cluster` to both. Run a clean build (`rm -rf build/debug`, BUILD), LINT, MANIFEST 3 and REGRESS. Expected: as their blocks say. A clang-tidy finding whose fix would change behaviour gets a `NOLINT(<check>)` with a reason.
- [ ] **Step 2:** `grep -rniE 'oecluster|oefp|oepdist' include/vallis/chem/cluster* src/cluster`. Expected: only comments that explain file compatibility. Then run `scripts/migration/api_inventory.py cpp` over `include/vallis/chem`: it lists every C++ destination of the map that is not `internal` or in vallis-bio.
- [ ] **Step 3: Commit** as `style: lint the cluster module`.

---

## Stage 4: distance in Python

### Task 15: The distance extension

**Risk tier:** high — GIL handling, callbacks and memory shared with numpy

**Depends on:** Task 14

**Files:**
- Create: `swig/distance.i`, `python/vallis/chem/distance/__init__.py`
- Modify: `swig/CMakeLists.txt`, `CMakeLists.txt`, `python/vallis/chem/__init__.py`, `python/pyproject.toml`, `pyproject.toml`, `.gitignore`, `scripts/check_wheel.py`, `.github/workflows/build-wheels.yml`, `tests/python/health/test_extension_layout.py`, `tests/python/conftest.py`
- Test: in `tests/python/distance/`: `test_native_bindings.py`, `test_binding_lifetime.py`, `test_gil_release.py`, `test_pool_mode.py`, `test_caller_pool_mode.py`, `test_progress_accessor.py`, `test_swig_type_verification.py`, `test_sparse_accessors.py`, new `test_matrix_class.py`

**Interfaces:**
- Consumes: the C++ of Stage 2 and the export's `swig/oecluster.i`.
- Produces: `%module(package="vallis.chem") _distance`, importing `fingerprint.i`, `descriptor.i` and `io.i`; `_distance_ext`; the classes `Comparison`, `FingerprintComparison`, `DescriptorComparison`, `ROCSComparison`, `RMSDComparison`, `MCSComparison`, `DenseStorage`, `MMapStorage`, `SparseStorage`, `Matrix`, `CrossMatrix`, `Facts`, `PDistOptions` with every member the inventory lists, in snake_case; the exceptions `DistanceError(RuntimeError)`, `ComparisonError` and `StorageError`.
- Produces, for `cluster.i` (Task 17) and vallis-bio, in a new `swig/distance_in.i`: the macros `VALLIS_POOL_SCOPED_CALL(function)` (releases the GIL by the memory-pool rule and maps exceptions) and `VALLIS_DISTANCE_EXCEPTION`, and the typemap for `std::function<void(std::size_t, std::size_t)> progress`. The file ships in the SDK.
- Produces, private to the package: `_distance._pdist(comparison, storage, options)` and `_distance._cdist_into_address(comparison, n_a, address, options)`, which the callback and GIL tests here call. A ported test that needs `distance.pdist` waits, with its file, for Task 16.
- Constructors take the export's keywords with the new names: `FingerprintComparison(mols, *, fp_type="morgan", num_bits=2048, ...)`. A comparison is created only from its class's constructor; `Comparison` itself cannot be created in Python.
- `Matrix.condensed` is a read-write numpy view for dense and mmap storage whose base keeps the storage alive, and a cached dense array for sparse storage, as today. `CrossMatrix.matrix` is a view likewise. `labels` returns the same list each time. `params` returns a dict read from the JSON string. `facts` returns a dict with the export's seven keys and values (`True`, `False`, `"unknown"`, and the strings of `_gate.default_facts`).
- Importing `vallis.chem.distance` imports neither `openeye.oechem` nor SciPy.

- [ ] **Step 1: Register the module** in every place of the README checklist except the documentation site. Remove `"distance"` from `collect_ignore`, and list in its place the test files Task 16 ports.
- [ ] **Step 2: Port the tests**, and write `test_matrix_class.py`:

```python
def test_condensed_view_outlives_the_matrix():
    view = distance.Matrix.from_condensed([0.1, 0.9, 0.8]).condensed
    gc.collect()
    assert view.tolist() == [0.1, 0.9, 0.8]

def test_exceptions_derive_from_runtime_error():
    assert issubclass(distance.ComparisonError, distance.DistanceError)
    assert issubclass(distance.StorageError, distance.DistanceError)
    assert issubclass(distance.DistanceError, RuntimeError)
def test_import_is_light():                              # in a subprocess: neither "openeye.oechem" nor "scipy" in sys.modules
def test_callback_thread_with_a_safe_pool():             # 4 threads: more than one thread id over a large run, counts only rise
def test_callback_thread_with_an_unsafe_pool():          # every call on threading.get_ident() of the caller
@pytest.mark.parametrize("error", [ValueError, KeyboardInterrupt])
def test_callback_error_reaches_the_caller(error): ...   # and threading.active_count() returns to its earlier value
```

  The two callback tests run in subprocesses, because OpenEye's mode is set once per process. `from_condensed` is a class method of `Matrix` written here from the export's.

- [ ] **Step 3: Run them.** Expected: FAIL, no module `vallis.chem.distance`.
- [ ] **Step 4: Write `distance.i`** from the export's interface: the comparison, storage, progress and pool-gate parts. Molecule lists use `openeye_typemaps.i`; add a list typemap there only if none fits. No `std::vector` is wrapped as a class (`swig/sequence_in.i`), so no container type is registered twice.
- [ ] **Step 5: Build and run** PYTEST on `tests/python/distance tests/python/test_cross_extension.py tests/python/test_sdk.py tests/python/health/test_extension_layout.py`. Expected: PASS.
- [ ] **Step 6: Commit** as `feat: add the vallis.chem.distance extension`.

### Task 16: `pdist`, `cdist` and files

**Risk tier:** high — writes the matrix files users keep

**Depends on:** Task 15

**Files:**
- Modify: `python/vallis/chem/distance/__init__.py`, `_comparisons.py`, `_facts.py`, `tests/python/conftest.py`
- Create: `python/vallis/chem/distance/_files.py`
- Test: `tests/python/distance/`: `test_pdist.py`, `test_cdist.py`, `test_comparison_registry.py`, `test_comparison_list_errors.py`, `test_descriptor_comparison.py`, `test_fingerprint_storage.py`, `test_from_condensed.py`, `test_archive_counts.py`, `test_null_self.py`, `test_mcs.py`, `test_rmsd.py`, `test_rocs_conformer_order.py`, `test_dependency_pins.py`, `test_oecluster.py`, `test_package_imports.py`, `test_stability.py` (the `take` tests), new `test_files.py`; two rows go to `tests/python/test_runtime.py`

**Interfaces:**
- Produces:

```python
def pdist(items, comparison, *, ...) -> Matrix          # the export's keywords and defaults
def cdist(items_a, items_b, comparison, *, ...) -> CrossMatrix
def load(path) -> Matrix | CrossMatrix
def descriptor_statistics(mols, *, sources=None, columns=None, groups=None, ...)
Matrix.take(indices, *, num_threads=0) -> Matrix
Matrix.to_file(path); Matrix.from_file(path); Matrix.squareform(); Matrix.sparse
```

- Produces in `_comparisons`, used by `cluster` and vallis-bio: `normalize_items`, `build_comparison`, `extract_labels`, `validate_request`, `supported_comparisons() == ("fingerprint", "descriptor", "rocs", "rmsd", "mcs")` in the order the export gives them.
- `items` may be an `io.Reader`, read to its end first. `cdist`'s `comparison` is a name or a `Comparison` subclass, called as `comparison(items_a + items_b, similarity=similarity, **kwargs)`; a finished object raises `TypeError`, whose message names the class form.
- `"superpose"` and `"sitehopper"` raise `ValueError`: `comparison 'superpose' is in vallis-bio: pass a vallis.bio.compare.SuperposeComparison`.
- `params` values become plain JSON values before the matrix stores them (tuples and arrays to lists, numpy scalars to Python ones); a value JSON cannot hold raises `TypeError` naming the key.

- [ ] **Step 1: Port the tests**, and add:

```python
@pytest.mark.parametrize("name", distance_names_with_every_option)   # one kwargs set per option of each comparison
def test_params_survive_json(name, kwargs, mols): assert json.loads(json.dumps(m.params)) == m.params
def test_cdist_takes_a_class(mols):
    by_name = distance.cdist(mols[:2], mols[2:], "fingerprint", radius=3)
    by_class = distance.cdist(mols[:2], mols[2:], distance.FingerprintComparison, radius=3)
    assert np.array_equal(by_name.matrix, by_class.matrix) and by_name.labels_b == by_class.labels_b
def test_cdist_refuses_an_object(mols): ...              # TypeError
def test_pdist_reads_a_reader(tmp_path, mols): ...       # equals pdist of the list
def test_one_item(mols): m = distance.pdist(mols[:1], "fingerprint"); assert (m.num_samples, m.num_pairs) == (1, 0)
def test_no_items():
    with pytest.raises(ValueError): distance.pdist([], "fingerprint")
def test_cross_view_outlives_the_matrix(mols): ...       # view = cdist(...).matrix; gc.collect(); view equals the copy made before
def test_squareform_needs_no_scipy(): ...                # subprocess, sys.modules["scipy"] = None: 3x3, symmetric, zero diagonal
# test_files.py, on Task 3's files
def test_loads_a_matrix_saved_by_oecluster(): ...        # values, labels, params and facts equal golden.json's
def test_loads_a_cross_matrix_saved_by_oecluster(): ...  # type is CrossMatrix; matrix, labels_a, labels_b equal golden.json's
def test_opens_an_mmap_file_written_by_oecluster(): ...  # MMapStorage on a copy of the file: every value equals the .npz's
def test_same_keys_as_oecluster(tmp_path): ...           # np.load(saved).files equals that of matrix_5_30_0.npz
```

- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement**, from the export's `__init__.py` lines 766 to 2014, 2733 to 3094 and 8629 to 8726 and the two imported modules. Empty `collect_ignore` of the distance tests.
- [ ] **Step 4: Run** PYTEST on `tests/python/distance`. Expected: PASS. If `test_params_survive_json` finds a value that cannot be written as JSON, stop: the spec's assumption is false, and it goes to the user.
- [ ] **Step 5: Commit** as `feat: compute, save and load distance matrices from Python`.

### Task 17: A comparison from vallis-bio, across the extensions

**Risk tier:** high — decides whether the design holds; stops the plan if it does not

**Depends on:** Task 16

**Files:**
- Create in the worktree: `swig/cluster.i` (first cut), `python/vallis/chem/cluster/__init__.py` (first cut)
- Modify in the worktree: the registration places of Task 15, for `cluster`
- Create in the bio worktree, uncommitted: `include/vallis/bio/compare/probe_comparison.h`, `tests/python/compare/test_probe_comparison.py`
- Modify in the bio worktree, uncommitted: `swig/compare.i`

**Interfaces:**
- Produces: `_cluster_ext`, importing `distance.i` and `fingerprint.i` and wrapping `Result`, `ButinaResult`, `ButinaOptions` and both overloads of `butina`. Task 19 completes it.
- The probe: `class ProbeComparison : public vallis::chem::distance::Comparison`, over `std::vector<double>` values, with `Compare(i, j)` returning the absolute difference and `RunsOpenEyeCode()` false.

- [ ] **Step 1: Write and build the first cut of `cluster.i`.** Create the bio worktree with `git worktree add .worktrees/cluster-port -b cluster-port` in vallis-bio, with a `.venv` and `CMakeUserPresets.json` as its README says, and vallis-chem installed editable from this worktree's `python/`.
- [ ] **Step 2: Write the probe test**, each case in its own subprocess, because the first extension imported registers the shared types:

```python
@pytest.mark.parametrize("order", list(itertools.permutations(
    ["vallis.chem.distance", "vallis.chem.cluster", "vallis.bio.compare"])))
def test_probe_is_accepted_in_every_import_order(order):
    # values [0, 1, 5]: distance.pdist gives [1, 5, 4]; isinstance(probe, distance.Comparison);
    # the butina overload that takes a comparison, threshold 1.5, gives labels [0, 0, 1];
    # a distance.Matrix from the same values gives the same labels
```

  Also: the probe object is deleted from Python after the calls without a crash or a leak message, and a C++ exception thrown by `Compare` arrives as `distance.ComparisonError` or `RuntimeError`, never as a crash.

- [ ] **Step 3: Build vallis-bio and run it.** Expected: PASS in all six orders. If it fails and a change confined to the interface files does not fix it, stop the plan: the design returns to the user, as the spec says.
- [ ] **Step 4: Keep the probe** as a patch in the scratch directory and leave the bio worktree clean. Commit the worktree's files as `feat: start the vallis.chem.cluster extension`. The body says the check passed and which orders ran.

### Task 18: Stage 4 verification

**Risk tier:** low — verification

**Depends on:** Task 17

**Files:**
- Modify: what the checks ask for in `python/vallis/chem/distance` and `tests/python/distance`

- [ ] **Step 1:** Clean build, MANIFEST 4, REGRESS, LINT, PYLINT. Expected: as the blocks say.
- [ ] **Step 2: Commit** any fix as `style: lint the distance package`.

---

## Stage 5: cluster in Python

### Task 19: Result classes, input handling and neighbour-based algorithms

**Risk tier:** standard — the public result classes change from Python wrappers to SWIG classes

**Depends on:** Task 18

**Files:**
- Modify: `swig/cluster.i`, `python/vallis/chem/cluster/__init__.py`, `tests/python/conftest.py`, `python/pyproject.toml`
- Create: `python/vallis/chem/cluster/_algorithms.py`, `_input.py`
- Test: `tests/python/cluster/`: the ported tests of `butina`, `dbscan`, `sphere_exclusion`, `knn_graph`, `jarvis_patrick`, `leiden`, their streaming forms, `test_clustering_result.py`, new `test_result_class.py`. A ported test file that also covers Task 20's algorithms moves to Task 20 whole.

**Interfaces:**
- Consumes: `distance`'s `_comparisons` and `_facts`, `cluster::detail::map_to_positions`.
- Produces: `butina`, `dbscan`, `sphere_exclusion`, `knn_graph`, `jarvis_patrick`, `leiden` with the export's signatures and defaults; `Result`, their result classes and `KNNGraph` as SWIG classes with the members of the export's Python class of that name. The rules below hold for every result class of Tasks 20 to 22 too.
- Result classes: `Result(labels, clusters)` can be built by hand, with the export's coercion and errors. `labels` is one writable numpy `intp` array per object: the same array on each access, and every function that takes a `Result` reads that array, so an edited label counts, as today. `clusters` is a tuple of tuples. Properties cannot be rebound. `excluded` is `[]` unless the Python function set it.
- Pickling: each class whose instances pickle in 5.30.0 defines `__reduce__`, rebuilding it from its constructor's arguments. `Matrix` and `KNNGraph` do not pickle, as today.
- `_input.py` holds the export's `_metric_input`, `_streaming_target` and `_diversity_source`, under those names without the underscore and with their parameters, and the steps they repeat are written once.

- Test files of the same name exist in `tests/python/distance` and `tests/python/cluster`, and pytest refuses to collect two modules of one name from folders without `__init__.py`. When this task removes `"cluster"` from `collect_ignore`, a cluster file whose name `distance` also uses is renamed `test_cluster_<rest>.py`, with its new IDs in the disposition.

- [ ] **Step 1: Port the tests**, and write `test_result_class.py`:

```python
def test_labels_is_one_writable_intp_array(matrix):
    r = cluster.butina(matrix, 0.3)
    assert r.labels is r.labels and r.labels.dtype == np.intp and r.labels.flags.writeable
def test_an_edited_label_counts(matrix): ...             # after r.labels[0] = 1, pickle.loads(pickle.dumps(r)).labels[0] == 1
def test_labels_outlive_the_result(matrix): ...          # labels = butina(...).labels; gc.collect(); equals the copy made before
def test_properties_cannot_be_rebound(matrix):
    with pytest.raises(AttributeError): cluster.butina(matrix, 0.3).labels = []
@pytest.mark.parametrize("result", this_tasks_result_classes)
def test_pickle_and_deepcopy(result): ...                # same type, labels, clusters, and every public property
def test_one_item(mols): assert cluster.butina(mols[:1], 0.3, comparison="fingerprint").clusters == ((0,),)
def test_dropped_items_keep_the_callers_positions(): ... # a descriptor row with a missing value: label -1, listed in excluded
def test_matrix_from_distance_and_comparison_give_the_same_labels(mols): ...  # butina and dbscan, FingerprintComparison
```

  The keyword that names the comparison is the one the export's `butina` uses.

- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement**, from the export's `__init__.py` lines 2015 to 2296, 2471 to 2689, 3095 to 3402, 3741 to 3847, 7072 to 7350 (the shared input checks) and 7960 to 8628.
- [ ] **Step 4: Run** PYTEST on `tests/python/cluster` for these files, and `test_cross_extension.py`. Expected: PASS.
- [ ] **Step 5: Commit** as `feat: cluster molecules and matrices from Python`.

### Task 20: Hierarchical, medoid, BitBirch and scaffold clustering from Python

**Risk tier:** standard — public API with its own overloads and batch input

**Depends on:** Task 19

**Files:**
- Modify: `swig/cluster.i`, `python/vallis/chem/cluster/__init__.py`, `_algorithms.py`, `tests/python/conftest.py`
- Test: `tests/python/cluster/`: the ported tests of `hdbscan`, `agglomerative`, `k_medoids`, `murcko`, `bitbirch`, their streaming forms, `test_metric_gate.py`, `test_lazy_metrics.py`, `test_bounded_scans.py`, `test_result_class.py`

**Interfaces:**
- Consumes: Task 19's `Result` rules and `_input` functions.
- Produces: `hdbscan`, `agglomerative`, `k_medoids`, `murcko`, `murcko_scaffolds`, `bitbirch`, `bitbirch_recluster`, `bitbirch_refine` with the export's signatures and defaults, and their result classes. `bitbirch` and its variants take a `fingerprint.Batch`, and refuse anything else with the export's error. `BitBirchResult.centroids` is a `fingerprint.Batch`.

- [ ] **Step 1: Port the tests**, and add this task's result classes to `test_pickle_and_deepcopy`. Run them. Expected: FAIL.
- [ ] **Step 2: Implement**, from the export's `__init__.py` lines 2297 to 2470, 2690 to 2732 and 3848 to 4918.
- [ ] **Step 3: Run** PYTEST on `tests/python/cluster` for these files, and `test_cross_extension.py`. Expected: PASS.
- [ ] **Step 4: Commit** as `feat: add hierarchical, medoid, BitBirch and scaffold clustering to Python`.

### Task 21: Reports, agreement and representatives

**Risk tier:** standard — public API that reads results built by either side

**Depends on:** Task 20

**Files:**
- Modify: `swig/cluster.i`, `python/vallis/chem/cluster/__init__.py`, `tests/python/conftest.py`
- Create: `python/vallis/chem/cluster/_report.py`
- Test: `tests/python/cluster/`: the ported tests of reports, `isim`, agreement and representatives

**Interfaces:**
- Produces: the map's Python rows for these functions and classes, with the export's signatures and members. The record types (`Record`, `ISimClusterRecord`, the `*Requested` tuples) stay `NamedTuple`s, because callers unpack them.
- `Report`, `ISimReport` and `PartitionAgreement` pickle as Task 19's results do. They read a result's `labels` array, so an edited label counts.

- [ ] **Step 1: Port the tests**, and add `test_reports_pickle` over each report class, `test_report_accepts_a_result_built_by_hand` (the report equals that of the `butina` result with the same labels and clusters), and `test_agreement_reads_an_edited_label` (`partition_agreement(r, copy)` is perfect before `r.labels[0] = 1` and is not after it).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement**, from the export's `__init__.py` lines 3403 to 3740 and 4919 to 6112.
- [ ] **Step 4: Run** PYTEST on `tests/python/cluster` for these files. Expected: PASS.
- [ ] **Step 5: Commit** as `feat: report on and compare clusterings from Python`.

### Task 22: SAR scores and diversity

**Risk tier:** standard — the rest of the module's Python API

**Depends on:** Task 21

**Files:**
- Modify: `swig/cluster.i`, `python/vallis/chem/cluster/__init__.py`, `tests/python/conftest.py`, `THIRD_PARTY_NOTICES.txt`
- Create: `python/vallis/chem/cluster/_sar.py`, `_diversity.py`
- Test: `tests/python/cluster/`: the ported tests of SAR coherence, activity landscape, modelability, `maxmin_select`, `circles`, `vendi_score`, `logdet_diversity`

**Interfaces:**
- Consumes: Task 19's `_input` functions.
- Produces: the map's Python rows for these functions and classes, with the export's signatures and members. `ClusterActivity` and `ClassConcordance` stay `NamedTuple`s. The SAR and diversity result classes that pickle in 5.30.0 pickle as Task 19's results do.

- [ ] **Step 1: Port the tests**, and add `test_scores_pickle` over each such class. Run them. Expected: FAIL.
- [ ] **Step 2: Implement**, from the export's `__init__.py` lines 6113 to 7071 and 7351 to 7959. `sar_coherence_reference.py` keeps its MIT notice, and `THIRD_PARTY_NOTICES.txt` gains an entry for coleygroup/rogi.
- [ ] **Step 3: Run** PYTEST on `tests/python/cluster` for these files. Expected: PASS.
- [ ] **Step 4: Commit** as `feat: score SAR and choose diverse sets from Python`.

### Task 23: Parameter selection, stability and consensus

**Risk tier:** standard — Python code that calls whichever algorithm the caller names

**Depends on:** Task 22

**Files:**
- Modify: `python/vallis/chem/cluster/_parameter_selection.py`, `_stability.py`, `_consensus.py`, `__init__.py`, `swig/cluster.i`, `tests/python/conftest.py`
- Test: `tests/python/cluster/test_parameter_selection.py`, `test_stability.py`, `test_consensus.py`

**Interfaces:**
- Produces: `cluster.Spec`, `select_parameter`, `ParameterSelection`, `SweepRow`, `stability`, `Stability`, `StabilityRecord`, `consensus`, `ConsensusRecord`, `ConsensusResult(Result)`. `collect_ignore` no longer names either module.
- Resampling uses `Matrix.take` and `fingerprint.Batch.take`. The random numbers are drawn exactly as in the export, so a seed gives the same subsets.

- [ ] **Step 1: Port the tests.** Run them. Expected: FAIL.
- [ ] **Step 2: Port the three modules.** Run PYTEST on `tests/python/cluster`. Expected: PASS.
- [ ] **Step 3: Commit** as `feat: choose parameters and measure stability and consensus`.

### Task 24: Golden comparison and Stage 5 verification

**Risk tier:** standard — the acceptance test of the whole port

**Depends on:** Task 23, Task 3, Task 2

**Files:**
- Create: `tests/python/cluster/test_golden.py`, `examples/cluster/quickstart.py`
- Modify: `tests/python/cluster/golden_cases.py` (`VallisApi`), `tests/python/test_api_map.py`, `CHANGELOG.md` (each accepted difference), `benchmarks/cluster/*.py`, `benchmarks/distance/*.py` (new names)
- Test: `test_examples.py`, `test_bitbirch_benchmark.py`, `test_streaming_benchmark.py`, `test_streaming_mst_benchmark.py` under `tests/python/cluster/`, and every other stage 5 row not ported yet

**Interfaces:**
- Consumes: `CASES`, `EXACT`, `TOLERANCE`, `golden.npz`.

- [ ] **Step 1: Write the tests.** `test_golden[<case>]` compares each case by its rule. In `test_api_map.py`, the map becomes a parameter: every Python destination of this map imports (`cluster.x` means `vallis.chem.cluster.x`; `vallis.bio.*` rows are left to vallis-bio), every C++ destination is declared, and no `internal` or `removed` name is public in `vallis.chem.distance` or `vallis.chem.cluster`. `test_signature[<old name>]` compares each function and constructor with `oecluster-signatures.json`, after applying a table of the renamed parameters and defaults; the table holds only what the map or the spec's member table lists.
- [ ] **Step 2: Run them.** Expected: PASS. A failing case is traced to its cause. If vallis-chem fixed something after oefp 0.3.0, the case moves to a table in `golden_cases.py` that names the commit, and `CHANGELOG.md` lists it. Otherwise it is a defect and is fixed here.
- [ ] **Step 3:** Port the tests listed above, with the benchmark scripts and the example they run. Clean build, MANIFEST 5, REGRESS, LINT, PYLINT, and the word search of the spec (`oecluster`, `oefp`, `oeselect`, `oepdist` under `include src swig python`). Expected: as the blocks say, and only compatibility comments.
- [ ] **Step 4: Commit** as `test: compare distances and clusterings with oecluster 5.30.0`. The body gives the number of cases and any difference.

---

## Stage 6: Commands

### Task 25: `mol_distance`

**Risk tier:** high — writes files and replaces existing ones

**Depends on:** Task 24

**Files:**
- Create: `python/vallis/chem/distance/cli/__init__.py`, `options.py`, `reading.py`, `writing.py`, `tests/python/distance/test_cli.py`
- Modify: both `pyproject.toml` files (`mol_distance = "vallis.chem.distance.cli:main"`, the package list), `docs/migration/disposition-cluster.tsv`

**Interfaces:**
- Produces, for Task 26 and vallis-bio:

```python
# options.py
class DistanceSpec(NamedTuple): name: str; metric: str | None; options: dict[str, Any]; similarity: bool
def describe(name: str) -> list[OptionInfo]              # name, type, default, from the comparison's signature
def parse(name: str, metric: str | None, assignments: Sequence[str], similarity: bool) -> DistanceSpec
def distance_options(names: Sequence[str]) -> Callable   # the click decorator for --distance, --metric, --distance-option, --similarity
# reading.py
def read_molecules(path: str) -> list                    # io.read to the end; ValueError when it holds no molecule
def labels_of(mols: Sequence) -> list[str]               # the title, or mol_<index>
# writing.py
def write(matrix: Matrix | CrossMatrix, path: str) -> None
def make_cli(prog_name: str, version: str, names: Sequence[str], read: Callable, build: Callable) -> click.Command
```

- Behaviour is the spec's "`mol_distance`" section. `KEY=VALUE` values are converted by the option's type; an unknown key lists the known ones; `--metric` for a distance without metrics is a usage error. `--cutoff` with `--similarity` is refused as in Python.
- Before any computing: the output's extension is one of the four, its directory exists, and it is not an input file. An existing output is replaced through a temporary file in the same directory, so a failed run leaves it as it was.
- Exit codes: 0; 2 for a usage or input problem; 1 for a failure while computing. Diagnostics go to standard error; `--quiet` hides the progress bar and the summary.
- `rocs`, `rmsd` and `mcs` read every conformer of a multi-conformer file; `rmsd` and `rocs` refuse a molecule without 3D coordinates, naming it.

- [ ] **Step 1: Write the tests** with click's runner. Port the three `oepdist_fp_*.cmake` tests and the `oepdist` parts of `test_cli.py`, and add: `.npz`, `.npy`, `.bin` and `.csv` hold the values of `distance.pdist`; the sidecar equals one written by oepdist for the same input (recorded from the baseline build into `tests/data/cluster/oepdist_sidecar.json`); a title with a comma and a quote reads back through `csv.reader`; two inputs give a rectangular matrix; untitled molecules become `mol_1`, and two molecules with one title keep two rows; an SDF whose second of three records has a damaged counts line, and a SMILES file whose second line does not parse, each give the other two molecules, exit 0, and a line naming the bad record on standard error; an empty file exits 2; output equal to input exits 2 and leaves the input's bytes unchanged; an unwritable directory exits 2 before computing; a failure injected into the computation, and one into the write, each exit 1, leave an existing output's bytes unchanged and leave no temporary file; `--describe fingerprint` lists `num_bits` with `int` and `2048`; an unknown option key exits 2.
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement.** `make_cli` follows `health/cli`'s `make_cli`. Reading goes through `io.read`.
- [ ] **Step 4: Run** PYTEST on the file. Then run the installed `mol_distance` on `tests/data/cluster/molecules.smi` and load the result. Expected: PASS, and a 500-item matrix.
- [ ] **Step 5: Commit** as `feat: add the mol_distance command`.

### Task 26: `mol_cluster`

**Risk tier:** high — writes result files and reads two kinds of input

**Depends on:** Task 25

**Files:**
- Modify: `python/vallis/chem/cluster/cli/__init__.py`, `input.py`, `registry.py`, `render.py`, both `pyproject.toml` files (`mol_cluster = "vallis.chem.cluster.cli:main"`)
- Test: `tests/python/cluster/test_cli.py`

**Interfaces:**
- Consumes: Task 25's `distance_options`, `parse`, `read_molecules`, `labels_of`.
- Produces: the commands `algorithms`, `cluster`, `select-parameter`, `stability`, `consensus`, with oecluster's options, output and exit codes; each of the last four also takes the distance options. `input.load(path, spec: DistanceSpec | None, *, threads) -> Matrix`.
- `--metric`, `--distance-option` or `--similarity` without `--distance` is a usage error. Without `--distance`, `.csv` is refused with `write the matrix as .npz, or add --distance NAME if this file holds molecules`, and any other unknown extension with a message naming `--distance`. With it, the extension is not looked at beyond what `io.read` needs. The environment variable is `VALLIS_CLUSTER_CLI_TRACEBACK`.
- `--help` says that a set too large for a matrix in memory is a case for the Python functions that cluster without one.

- [ ] **Step 1: Port the tests**, and add:

```python
def test_molecules_and_matrix_give_the_same_labels(tmp_path): ...
    # mol_distance m.smi -o d.npz --distance fingerprint; then cluster d.npz, and cluster m.smi --distance fingerprint:
    # the two --output CSV files are equal
@pytest.mark.parametrize("command", ["select-parameter", "stability", "consensus"])
def test_every_command_takes_molecules(command, tmp_path): ...       # exit 0; standard output equals the run on the .npz
def test_molecules_without_distance_are_refused(tmp_path): ...   # exit 2, "--distance" on standard error
def test_csv_matrix_is_refused(tmp_path): ...                    # exit 2, both remedies in the message
def test_csv_of_molecules_with_distance_works(tmp_path): ...        # exit 0, one row per molecule in --output
def test_a_failed_run_keeps_the_previous_output(tmp_path): ...   # failure injected into the clustering: exit 1, --output unchanged
def test_metric_without_distance_is_a_usage_error(tmp_path): ...    # exit 2, "--distance" on standard error
def test_repeated_and_empty_titles_keep_their_rows(tmp_path): ...   # titles A, "", A: three rows, labels A, mol_1, A
```

- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement.** Run PYTEST on both CLI files, then MANIFEST 6, REGRESS and PYLINT. Expected: as the blocks say.
- [ ] **Step 4: Commit** as `feat: add the mol_cluster command for matrices and molecules`.

---

## Stage 7: Benchmarks, documentation and version

### Task 27: Performance

**Risk tier:** standard — decides an acceptance criterion

**Depends on:** Task 26

**Files:**
- Modify: `benchmarks/results/2026-12-cluster-port.md`, `benchmarks/cluster/bench_against_oecluster.py`

- [ ] **Step 1:** If `main` has commits this branch lacks, merge it now, then run a clean build, MANIFEST 6 and REGRESS (a test new on `main` is not a regression). `main` is not merged again before Task 33. Build a wheel with `scripts/build_python.py` and install it in `/private/tmp/cluster-port/bench-env`. A debug build is never timed.
- [ ] **Step 2:** Run every case of Task 3 by the spec's protocol: the two libraries in turn, one discarded call, 7 timed, on a machine with nothing else running. A result 3% to 8% slower is measured again with 21 calls, and that median decides.
- [ ] **Step 3:** For each case more than 5% slower, profile it with hyperpowers:profiling-performance and write the cause in the results file. A cause whose fix is a few lines and changes no result is fixed here. Any other goes to the user, with the measurement, as a choice between fixing it now and `BACKLOG.md`.
- [ ] **Step 4: Commit** as `bench: compare distances and clustering with oecluster 5.30.0`, with the worst ratio in the body.

### Task 28: Documentation, version and acceptance of vallis-chem

**Risk tier:** standard — sets the version vallis-bio pins

**Depends on:** Task 27

**Files:**
- Modify: `README.md`, `CHANGELOG.md`, `BACKLOG.md`, `docs/site/conf.py`, `docs/site/index.rst`, `docs/site/python/index.rst`, `docs/site/getting-started/quickstart.rst`, the files `vrzn` manages
- Create: `docs/site/python/distance.rst`, `cluster.rst`
- Test: `tests/python/test_sdk.py`

- [ ] **Step 1: Write the documentation.** README sections `distance` and `cluster`, the module lists, the two commands, and the SDK table; port what stays true from the export's `README.md`, `docs/python-api.md`, `docs/cpp-core.md`, `docs/cli.md` and `docs/mcs-measurements.md`. The changelog lists the renames in a table, the source commit, the options that changed, and any difference Task 24 found. `BACKLOG.md` gains the moves of `oechemicalspace` and `orion-ml-scan`, naming the map; that `io.read` ends early, without an error, at a damaged record of a binary file, which these commands inherit; and the memory-pool question the spec leaves to whichever of `cluster-port` and `mmpa-port` merges second, with the test it asks for. The README quickstart is `examples/cluster/quickstart.py`, which `test_examples.py` runs.
- [ ] **Step 2: Bump the version** with `vrzn bump minor -y`. Expected: 0.10.0 if `main` was at 0.9.0 when Task 27 merged it. If `main` moves after that, leave it to Task 33.
- [ ] **Step 3: Accept.** At the same time where independent: a clean build with MANIFEST 6, REGRESS, LINT, PYLINT; `make -C docs/site check`; the wheel, `check_wheel.py manifest`, and in a fresh environment `check_wheel.py linking vallis.chem`, `import vallis.chem.distance, vallis.chem.cluster` and both commands on `molecules.smi`. Expected: all pass. The task report names, for each item of the spec's vallis-chem acceptance list, the test or file that shows it.
- [ ] **Step 4: Commit** as `docs: describe distances and clustering and bump the minor version`.

---

## Stage 8: vallis-bio

### Task 29: `SuperposeComparison`

**Risk tier:** standard — new public class in another repository

**Depends on:** Task 28

**Files, in the bio worktree:**
- Create: `include/vallis/bio/compare/superpose_comparison.h`, `src/compare/superpose_comparison.cpp`, `tests/cpp/compare/test_superpose_comparison.cpp`, `tests/python/compare/test_superpose_comparison.py`, `tests/data/compare/` (the four protein assets of the export), `tests/data/compare/superpose_golden.json`
- Modify: `include/vallis/bio/compare.h`, `swig/compare.i`, `python/vallis/bio/compare/__init__.py`, `CMakeLists.txt`, `swig/CMakeLists.txt` (`OEMEDCHEM_LIBRARY`), `pyproject.toml` (`liboemedchem`, and the version of vallis-chem it pins)

**Interfaces:**
- Consumes: `vallis/chem/distance/comparison.h`, `vallis/chem/select.h`, `swig/distance_in.i`.
- Produces, in `vallis::bio::compare`, from the export's header with these names:

```cpp
enum class SuperposeComparisonMethod { GLOBAL_CARBON_ALPHA, GLOBAL, DDM, WEIGHTED, SSE, SITE_HOPPER };
enum class SuperposeScoreType { AUTO, RMSD, TANIMOTO, PATCH_SCORE };
struct SuperposeComparisonOptions;    // method, score_type, similarity, predicate, ref_predicate, fit_predicate
class SuperposeComparison : public vallis::chem::distance::Comparison;   // from design units or molecules
```

- Python: `compare.SuperposeComparison(items, *, method="global_carbon_alpha", score_type="auto", similarity=False, predicate=None, ref_predicate=None, fit_predicate=None)`, method names as in the export, `"sitehopper"` included. `ComparisonName` gives what the export gives, so a saved matrix has the same `comparison_name`.
- Predicates are `vallis::chem::select` expressions. It does not call `compare::superpose`.

- [ ] **Step 1: Record `superpose_golden.json`** with `baseline-env`: for every method, `pdist` and `cdist` over the four assets, and with one predicate.
- [ ] **Step 2: Port the tests** the disposition sends to `bio`, and add: the golden comparison within 1e-6 for `distance.pdist(items, compare.SuperposeComparison(items, ...))` and for `distance.cdist(a, b, compare.SuperposeComparison, method=...)`; `cluster.butina` accepts the object; Task 17's six import orders with this class; a bad predicate raises `ValueError`.
- [ ] **Step 3: Run them.** Expected: FAIL.
- [ ] **Step 4: Implement.** Build and run vallis-bio's C++ and Python suites, and `check_manifest.py --repo bio --through-stage 7`. Expected: PASS.
- [ ] **Step 5: Commit** in the bio worktree as `feat: compare proteins by superposition and binding site`.

### Task 30: `structure_distance`

**Risk tier:** high — writes files through the shared command

**Depends on:** Task 29, Task 25

**Files, in the bio worktree:**
- Create: `python/vallis/bio/compare/cli/__init__.py`, `tests/python/compare/test_cli.py`
- Modify: both `pyproject.toml` files (`structure_distance = "vallis.bio.compare.cli:main"`, the package list)

**Interfaces:**
- Consumes: `vallis.chem.distance.cli.make_cli`. Names: `superpose` and `sitehopper`. `.oedu` is read with OEChem, everything else through `vallis.chem.io`.

- [ ] **Step 1: Write the tests:** each distance over the assets equals `distance.pdist`; two inputs give a rectangular matrix; `.oedu` and `.pdb` inputs; an unreadable file exits 2; `mol_cluster cluster` accepts the `.npz`, `.npy` and `.bin` it writes.
- [ ] **Step 2: Run them.** Expected: FAIL. **Step 3: Implement.** Run them again. Expected: PASS.
- [ ] **Step 4: Commit** as `feat: add the structure_distance command`.

### Task 31: Documentation, version and acceptance of vallis-bio

**Risk tier:** low — documentation, version and verification

**Depends on:** Task 30

**Files, in the bio worktree:** `README.md`, `CHANGELOG.md`, `docs/`, the files `vrzn` manages

- [ ] **Step 1:** Document the comparison, both ways to call it and the command. Say how it differs from `compare.superpose`. Bump the minor version with `vrzn`.
- [ ] **Step 2:** Clean build, both suites, the repository's lint and type checks, its documentation check, and a wheel installed beside vallis-chem's in a fresh environment that imports `vallis.bio.compare` and runs `structure_distance`. Expected: all pass.
- [ ] **Step 3: Commit** as `docs: describe protein distances and bump the minor version`.

---

## Stage 9: Retirement

### Task 32: oecluster 5.31.0

**Risk tier:** standard — a release users will install

**Depends on:** Task 31

**Files, in `/Users/johnss51/Development/cpp/oecluster`, on a new branch `deprecate-for-vallis` from `master`:**
- Create: `tests/python/test_deprecation.py`
- Modify: `python/oecluster/__init__.py`, `README.md`, `CHANGELOG.md`, the files `vrzn` manages, tests of the version number

**Interfaces:**
- Produces: at import, once, `DeprecationWarning`: `oecluster is retired. Use vallis.chem.distance and vallis.chem.cluster (vallis-chem <version>), and vallis.bio.compare for proteins (vallis-bio <version>). The README lists the new names.` with the two versions Tasks 28 and 31 set.

- [ ] **Step 1: Check** that `git status --short` is clean. If it is not, stop and ask the user.
- [ ] **Step 2: Write `test_deprecation.py`** after maptitude's: a fresh interpreter with `-W always` sees exactly one `DeprecationWarning` that names the three modules; a second import adds none; importing with `-W error::DeprecationWarning` fails with that message. Run it. Expected: FAIL.
- [ ] **Step 3: Implement.** The README's notice goes above everything else, with the rename table from the map (renamed Python names and options, and a pointer to the map for C++). Bump to 5.31.0 with `vrzn`.
- [ ] **Step 4: Verify.** The whole suite passes in an environment built as Task 1 built it. Then the wheel installs in one environment beside the new vallis-chem and vallis-bio wheels, and all three import in one process in either order. Expected: pass.
- [ ] **Step 5: Commit** as `chore: deprecate oecluster in favor of vallis-chem and vallis-bio and release 5.31.0`. Publishing it waits for both new versions and for the user.

### Task 33: Final integration with `main`

**Risk tier:** standard — may bring other sessions' work into both branches

**Depends on:** Task 32

**Files:** whatever the merges touch, and `benchmarks/results/2026-12-cluster-port.md`

- [ ] **Step 1:** In each worktree, `git log --oneline HEAD..main`. If both print nothing, record that in the report and skip to the end: this task then makes no commit.
- [ ] **Step 2:** Otherwise merge `main` into that branch. Where the version files conflict, take `main`'s version and bump the minor version from it with `vrzn`; then update vallis-bio's pin of vallis-chem and the versions in oecluster's warning, README and `test_deprecation.py`, each in its own repository. If the merge brings `mmpa-port`, settle the memory-pool question with the test the spec describes under "OpenEye's memory pool"; if `System` turns out not to be thread-safe, stop and tell the user.
- [ ] **Step 3:** Repeat Task 28's acceptance step for vallis-chem and Task 31's for vallis-bio in whichever changed; vallis-bio's also when vallis-chem changed. If the merge changed a file under vallis-chem's `src/` or `include/`, repeat Task 27's timing. Expected: as those tasks say.
- [ ] **Step 4: Commit** the merges, and any fix as `fix: adapt the cluster port to main`.
