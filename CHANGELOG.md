# Changelog

## 0.12.0

vallis-chem 0.12.0 adds the `mmpa` module, matched molecular pair analysis,
imported from oemmpa 6.0.0 (commit `9a6e2e1`) without its history, and the
`mol_mmpa` command. For vallis-chem's own callers no existing name or header
changes, and the memory-pool note under Added is the one behavior change.
oemmpa's users move to a new API; what changes for them is listed under
Changed for oemmpa users, and
[`docs/hyperpowers/specs/2026-12-24-mmpa-port-api-map.tsv`](docs/hyperpowers/specs/2026-12-24-mmpa-port-api-map.tsv)
gives the vallis-chem name, or the reason for the removal, of every public C++
and Python name of oemmpa 6.0.0.

### Added: mmpa

- `vallis::chem::mmpa` in C++ (headers under `include/vallis/chem/mmpa/`,
  umbrella `vallis/chem/mmpa.h`) and `vallis.chem.mmpa` in Python (the SWIG
  extension `_mmpa_ext`, interface `mmpa.i`). It finds matched molecular pairs
  with four methods (`fragmentation`, `dmcss`, `oemedchem` and `wizepairz`),
  summarizes and predicts property changes by transform, with Kramer
  uncertainty statistics, generates products, finds opportunities for a
  molecule, and finds and queries matched molecular series (Matsy ranking,
  series similarity and series networks).
- The pairs, transforms, environments and series are oemmpa 6.0.0's. oemmpa's
  mmpdb and RDKit parity suite runs unchanged, with its fixtures and golden
  store tables.
- The DuckDB store, `DuckDBStore`, is a second shared library,
  `libvallis_chem_mmpa_store`, which links `libvallis_chem`. It holds DuckDB
  1.5.4, built from source as a static library with its symbols hidden, so the
  `duckdb` Python package of any version can be loaded in the same process.
  C++ code that links only `vallis_chem` does not load DuckDB.
- Stores keep oemmpa's `dataset.oemmpa_schema_version` column, so a store
  written by oemmpa 6.0.0 opens in vallis-chem and one written by vallis-chem
  opens in oemmpa 6.0.0.
- `mol_mmpa` (also `python -m vallis.chem.mmpa.cli`) is oemmpa's command line
  with the same subcommands, options, outputs and exit codes: `build`, `list`,
  `series`, `series-rank`, `series-similar`, `series-network`,
  `refresh-stats`, `predict`, `generate` and `rgroup2smarts`.
- The mmpa lists (`MatchedPairList`, `TransformList` and the others) follow the
  rule of every vallis-chem module and have no SWIG iterator methods. `for`
  copies their elements out in blocks of 16, then twice as many each time up to
  4096, one C++ call per block, and holds no C++ iterator, so appending to a
  list while iterating over it is safe. Iterating over 30,476 pairs takes
  15.4 ms, where SWIG's iterator, which oemmpa used, took 28.7 ms, and reading
  the first pair takes 0.008 ms. The lists and results export the
  Arrow PyCapsule interface, so pyarrow and polars read them, and have
  `to_dicts`, `to_dataframe` and a notebook preview.
- Analysis, saving, store reads, queries and statistics release the GIL.
  Analyzing with more than one thread switches OEChem's memory pool to its
  thread-safe System mode for the rest of the process, as oemmpa did. Until
  BACKLOG's memory-pool item is settled, distances that OpenEye scores then
  run on one thread in that process.
- Analysis, saving and store reads are no slower than oemmpa 6.0.0's on the
  500-molecule SureChEMBL fixture, with one and with eight threads
  (`benchmarks/mmpa/compare_oemmpa.py`).
- The wheel's SDK ships mmpa's headers, `mmpa.i` and the store library. Its
  CMake package has the imported target `VallisChem::vallis_chem_mmpa_store`.

### Changed for oemmpa users

Python:

- `import oemmpa` becomes `from vallis.chem import mmpa`. There is no
  compatibility shim. `oemmpa.__version__` and `__version_info__` are
  `vallis.chem.__version__` and `__version_info__`.
- oemmpa's Python classes over its SWIG module are gone. The SWIG classes are
  the public classes, with snake_case methods named after the C++ methods, so
  some names change: `Analyzer.pairs()` is `get_pairs()`, `transforms()` is
  `get_transforms()`, `add_molecules_from_file` is
  `add_molecules_from_smiles_file`, and `PairResult`, `PairCollection` and
  `TransformCollection` are `MatchedPair`, `MatchedPairList` and
  `TransformList`. Results are read by value, and the `.raw` and `._raw_pair`
  handles are gone.
- `analyze_dataframe` returns the `Analyzer`, where it returned an
  `AnalysisResult`. Its members are `Analyzer` methods: `pairs` and
  `transforms` are `query_pairs()` and `query_transforms(objective)`, `series`
  is `get_series(SeriesSelection)`, `summary()` is `get_summary()`,
  `opportunities(...)` is `find_opportunities(...)`, and `load_report` is
  `get_load_report()`. `PairQuery` and `TransformQuery` filter and rank in
  C++.
- `find_opportunities` returns one `Opportunity`, as `opportunities` returned
  one `OpportunityResult`.
- Methods that returned a dict or JSON text return a struct with `to_dict()`:
  `get_summary()` returns an `AnalysisSummary` or a `DatabaseSummary`, and
  `DuckDBStore.get_fragment_options()` a `FragmentationSettings`, or `None`
  where oemmpa returned `{}`.
- Options that oemmpa built as dataclasses are SWIG structs constructed by
  keyword: `Objective`, `GenerateOptions`, `OpportunityOptions`,
  `KramerConfig`, `SeriesSelection` (oemmpa's `SeriesSelectionOptions`, which
  gains `constant`) and `RuleSelection`, which replaces both `Selection` and
  `RuleSelectionOptions`. `Selection`'s aliases `substructure_smarts` and
  `substructure` are gone; use `variable_smarts`.
- `RuleEnvironmentMatch` is `RuleEnvironmentStatistics`, and its
  `supporting_pairs()` is
  `DuckDBStore.get_pairs_for_rule_environment(rule_environment_id)`.
- `configure_fragmentation` leaves an omitted keyword as it is and changes all
  of the given ones or none. `None` clears `max_heavy_atoms` and
  `max_rotatable_bonds` and is a `TypeError` for the others.
- Errors are typed. A store error raises `StorageError`, where oemmpa raised
  `RuntimeError`, and an invalid source molecule for `apply_transform_smirks`,
  `generate_products`, `find_opportunities` and the other transform functions
  raises `InvalidMoleculeError`, where oemmpa raised `ValueError`. Both derive
  from `MMPAError`. A lookup that finds nothing still raises `KeyError`.
- The series results report `environment_radius` -1 for stored series, where
  oemmpa reported `None`.
- Removed: `calculate_molecular_weight` (use `vallis.chem.descriptor`),
  `duckdb_available()` (the store is always built), `ObjectiveAnalysis` and
  `AnalysisResult.objective` (pass `objective=` to `query_transforms`,
  `generate` and `find_opportunities`), the `Uncertainty*` wrapper types
  (`UncertaintyTransformStatisticsResult`, its collection and the
  rule-environment pair, whose Kramer values are now in the `kramer` field of
  `TransformStatistics` and `RuleEnvironmentStatistics`), and the `model=` hook
  with `TransformEffectModel` and `AnalyticKramerModel`.
- Statistics, the Kramer overlay and `ExperimentalUncertainty` are C++, and
  the store and `compute_transform_statistics` share one implementation of the
  delta statistics. SciPy is no longer needed at runtime. A kurtosis that oemmpa
  printed as an exact 0 can differ from it by about 1e-17.
- Importing `vallis.chem.mmpa` no longer checks for a clashing DuckDB, since
  the store's DuckDB is private.

C++:

- Namespace `OEMMPA` is `vallis::chem::mmpa`, `OEMMPAError` is `MMPAError`, and
  `oemmpa/FooBar.h` is `vallis/chem/mmpa/foo_bar.h` (`oemmpa/oemmpa.h` is
  `vallis/chem/mmpa.h`). The code is part of the shared `libvallis_chem`, and
  the store is in `libvallis_chem_mmpa_store`.
- `Analyzer` desalts with the bundled salt patterns from the start, as oemmpa's
  Python `Analyzer` did; oemmpa's C++ `Analyzer` did not desalt.
  `ClearDesalting` turns it off.
- `Analyzer::AddMolecule` returns the external ID, given or generated
  (`molecule_N`), where it returned the internal ID, and the analyzer looks
  molecules up by external ID, as in `GetStrippedNames`.
- `ConfigureFragmentation` takes one `FragmentationUpdate` of `std::optional`
  fields, which also holds `max_up_enumerations`, in place of 16 positional
  arguments with `set_*` and `clear_*` flags. -1 clears `max_heavy_atoms` and
  `max_rotatable_bonds`. The `SetFragmentation*` and `ClearFragmentation*`
  setters are gone.
- `Analyzer::SaveTo` is `DuckDBStore::SaveAnalyzer`, because the core library
  does not link the store.
- `calculate_molecular_weight` and the macros `OEMMPA_HAS_DUCKDB` and
  `OEMMPA_HAS_OEMEDCHEM` are gone; the store and OEMedChem are always built.

Both:

- The environment variable `OEMMPA_ANALYZE_THREADS` is
  `VALLIS_MMPA_ANALYZE_THREADS`.
- The `oemmpa` command is `mol_mmpa`.

### Build and test

- The first build in a new build directory downloads DuckDB 1.5.4 and builds
  it; `VALLIS_DUCKDB_PREFIX` names a directory with a build to reuse. The wheel
  workflow caches the build on Linux and macOS.
- The package license is `MIT AND BSD-3-Clause`: `src/mmpa/ring_perception.cpp`
  is derived from RDKit. `THIRD_PARTY_NOTICES.txt` and `LICENSES/` gain RDKit,
  DuckDB and the libraries DuckDB bundles.
- `scripts/check_wheel.py` requires mmpa's files and the store library, and
  `scripts/check_exported_symbols.py` checks that the store library exports no
  DuckDB symbol; given a directory, it checks every vallis-chem library below
  it.
- `tests/python/test_api_map.py` checks the mmpa map beside the fingerprint and
  cluster maps, and `tests/migration/test_oemmpa_inventory.py`
  fails when a public name of oemmpa 6.0.0 has no row in the mmpa map.
- pandas, polars, pyarrow, RDKit, SciPy and the `duckdb` package are optional
  test dependencies of the mmpa tests, which skip what is not installed. The
  parity tests compare with committed mmpdb output and do not need mmpdb.

## 0.11.0

vallis-chem 0.11.0 adds two modules, imported from oecluster 5.30.0 (commit
186b2e2) without its history: `distance`, the comparisons, `pdist`, `cdist` and
the distance matrices, and `cluster`, the clustering algorithms, reports, SAR and
diversity scores, parameter selection, stability and consensus. There are no
breaking changes for vallis-chem's own callers. oecluster's callers change their
imports and names, as the table under Breaking says; there is no compatibility
shim for `import oecluster`. Every public oecluster name, with its destination and
disposition, is in
`docs/hyperpowers/specs/2026-12-27-cluster-port-api-map.tsv`.

The results agree with oecluster 5.30.0: the 386 cases of
`tests/python/cluster/golden_cases.py` (distances, clusterings, reports, scores,
selection, stability and consensus, fingerprint storage included) match the
results oecluster recorded, 299 of them exactly, 83 within a relative 1e-12 and
the 4 ROCS cases within 1e-6. The comparison found no difference.

### Added

- `vallis.chem.distance` and `vallis.chem.cluster`, in C++ and Python, with the
  commands `mol_distance` and `mol_cluster`. The wheel and the SDK hold both
  modules (`distance.i`, `cluster.i`), and `libvallis_chem` now also links OEShape
  and OEMedChem. A comparison of another library, wrapped by its own extension,
  works in `pdist`, `cdist` and the clustering functions.
- `fingerprint::OpenEyeGenerator` (`fingerprint.OpenEyeGenerator`) makes OpenEye's
  circular, tree, path and MACCS fingerprints, for single molecules and batch
  builds. Options that are not given take OpenEye's defaults, and a value that
  OEGraphSim would replace is refused. It has no counts, so a count batch refuses
  it with `TypeError`.
- `fingerprint::Batch::Take` (`fingerprint.Batch.take`) returns the chosen rows of
  a batch with their titles and record indices, in the order given. An index may
  repeat; one out of range throws `std::out_of_range` (`IndexError`).
- Ctrl-C stops `pdist`, `cdist`, the functions of `cluster` and the commands once
  the comparisons in progress have finished. In oecluster a computation ran to
  its end first. As everywhere in Python, only a call on the main thread is
  interrupted.
- `pdist` and `cdist` take an io reader as well as a list, and `cdist` a
  `Comparison` subclass as well as a name.

### Breaking: oecluster names

| oecluster | vallis-chem |
|-----------|-------------|
| `SymmetricDistanceMatrix`, `CrossDistanceMatrix` | `distance.Matrix`, `distance.CrossMatrix` |
| Python `DistanceMatrix` | removed; test for `(distance.Matrix, distance.CrossMatrix)` |
| C++ `DistanceMatrix` | `distance::Matrix` |
| `load_distance_matrix` | `distance.load` |
| `take(matrix, indices)`, `take(batch, indices)` | `distance.Matrix.take`, `fingerprint.Batch.take` |
| `SuperposeComparison`, `"superpose"`, `"sitehopper"` | vallis-bio's `vallis.bio.compare.SuperposeComparison`; the names are refused with a `ValueError` that says how to pass it: built to `pdist`, as a class to `cdist`, and built in place of the items to the functions of `cluster` |
| `ClusteringResult`, `ClusteringSpec` | `cluster.Result`, `cluster.Spec` |
| `cluster_report`, `ClusterReport`, `ClusterRecord` | `cluster.report`, `cluster.Report`, `cluster.Record` |
| `ClusterReportRequested`, `ClusterReportComparison` | `cluster.ReportRequested`, `cluster.ReportComparison` |
| `ClusterRepresentative` | `cluster.Representative` |
| `cluster_stability`, `ClusterStability`, `ClusterStabilityRecord` | `cluster.stability`, `cluster.Stability`, `cluster.StabilityRecord` |
| `__version__`, `OECLUSTER_VERSION_*` | vallis-chem's |
| Python `Get`, `Set`, `Finalize`, `NumPairs`, `NumSamples` of the storage classes, `Cutoff` of `SparseStorage` | `get`, `set`, `finalize`, `num_pairs`, `num_samples`, `cutoff` |
| Python `Compare`, `Size`, `ComparisonName`, `Facts`, `IsRepeatable` of the comparisons | `compare`, `size`, `comparison_name`, `facts`, `is_repeatable` |
| Python `Columns`, `DroppedColumns`, `DroppedReasons`, `Variances`, `InverseCovariance` of `DescriptorComparison` | `columns`, `dropped_columns`, `dropped_reasons`, `variances`, `inverse_covariance` |
| option `numbits` | `num_bits` |
| `fp_type="topological_torsions"` | `"topological_torsion"` |
| `fp_type="topological_atom_pair"` | refused; `"atom_pair"` is the same generator |
| `OECLUSTER_CLI_TRACEBACK` | `VALLIS_CLUSTER_CLI_TRACEBACK` |
| C++ `OECluster::` | `vallis::chem::distance`, `vallis::chem::cluster` |
| C++ `PairwiseComparison`, `GateFacts`, `OEClusterError` | `distance::Comparison`, `distance::Facts`, `distance::DistanceError` |
| C++ `butina_cluster` and the other `*_cluster` functions | `cluster::butina` and so on |
| C++ `cluster_representative`, `ClusterLabel`, `ClusterThreshold`, `ClusterReportOptions` | `cluster::representative`, `cluster::Label`, `cluster::Threshold`, `cluster::ReportOptions` |
| C++ `take_fingerprints` | `fingerprint::Batch::Take` |
| C++ `resolve_openeye_fingerprint_options` | `fingerprint::OpenEyeGenerator` |
| `oe_numbits`, `oe_min_distance`, `oe_max_distance` of `FingerprintOptions` | `openeye_num_bits`, `openeye_min_distance`, `openeye_max_distance` |
| C++ `SuperposeMethod`, `SuperposeOptions` | vallis-bio's `compare::SuperposeComparisonMethod`, `compare::SuperposeComparisonOptions` |
| C++ `SuperposeScoreType` | vallis-bio's `compare::SuperposeScoreType` |
| C++ `ThreadPool`, and the functions and class of `PoolMode.h` | internal |

The other public names, and the methods in Python, are unchanged. In addition:

- C++ methods are PascalCase and enumerators CAPITAL_SNAKE_CASE
  (`AgglomerativeLinkageMethod::SINGLE`, `CirclesMethod::SEQUENTIAL`; in Python
  `_cluster.CirclesMethod_SEQUENTIAL`), and the headers are under
  `vallis/chem/distance/` and `vallis/chem/cluster/`.
- The Python classes are the SWIG classes, with `__module__`
  `vallis.chem._distance` or `vallis.chem._cluster`; oecluster's wrapper classes
  are gone. A comparison's constructor takes an options object after the
  molecules as well as oecluster's keywords, and refuses both at once with
  `TypeError`; so `similarity` on `FingerprintComparison`, `ROCSComparison` and
  `MCSComparison` defaults to `None` (not given) rather than `False`.
  `ROCSComparison` also takes `score_type` and `color_ff_type`, as `pdist` did for
  `"rocs"`, and `MMapStorage(path, n, mode)` an optional open mode
  (`_distance.MMapOpenMode_CREATE_OR_OPEN`, the default, `..._CREATE_EXCLUSIVE` or
  `..._EXISTING_ONLY`).
- The native extensions wrap no `std::vector`: the native calls take and return
  Python lists, so `SizeTVector`, `IntVector`, `DoubleVector`,
  `ClusterActivityVector` and the other vector classes are gone. The score and
  diversity result classes hold their C++ fields under a leading underscore
  (`_indices`), which only the native calls return; the Python functions fill the
  field names oecluster had (`indices`).

### Changed for oecluster users

- `std::invalid_argument` maps to `ValueError`, so refusals oecluster raised as
  `RuntimeError` are now `ValueError`: the sparse-storage cutoff of `butina`,
  `knn_graph`, `jarvis_patrick` and `leiden`; a result whose labels and members
  describe different partitions in `report` and `isim_report`, and an empty
  cluster in `isim_report` (and so in `select_parameter` over a fingerprint
  batch); the input refusals of `sar_coherence`, `maxmin_select`, `circles`,
  `vendi_score`, `logdet_diversity` and the consensus kernels. A failed allocation
  is `MemoryError`. `DistanceError`, `ComparisonError` and `StorageError` are still
  `RuntimeError` subclasses.
- `MMapStorage` throws `StorageError`; in C++ it threw `std::runtime_error`. A new
  or extended file is filled when it is opened, so a full disk is a
  `StorageError` rather than a crash later, and a constructor that fails removes a
  file it created. On Windows the file can be renamed or deleted while it is
  mapped. C++'s `cdist` refuses a split index past the last item with
  `ComparisonError`.
- `pdist([])` raises `ValueError` ("pdist requires a non-empty input set");
  oecluster returned a matrix of no samples. The refusal comes before the
  descriptor source-name check and before `output` is touched.
- `pdist(output=path)` for a path that names no file computes the matrix in a
  hidden `.pdist-<16 hex digits>.tmp` file beside it and links it to the path when
  the run finishes, so a failed or interrupted run leaves nothing at the path. A
  dangling symbolic link is written through, and its target appears only then. A
  file that appears at the path meanwhile is not replaced (`FileExistsError`). On a
  file system without hard links, and for a link loop or a name too long, pdist
  raises `OSError` before scoring any pair; without hard links, create the file
  first, which pdist then writes in place. A process killed outright leaves the
  hidden file behind. The hidden file is removed by name, so a process that deletes
  it and creates its own file under that name during the run loses that file; macOS
  offers no portable way to close this. An existing file is written in place, as
  before.
- Matrix labels must be `str`. Matrix params are stored as plain JSON values: a
  value JSON cannot hold, a key that is not a string, a NaN or an infinity, a numpy
  `longdouble`, or a list or dict that holds itself raises `TypeError` naming the
  key when a matrix is built or saved. oecluster turned keys into strings and wrote
  NaN as `NaN`, which is not JSON; such a file still loads.
- `to_file` writes to a temporary file beside the destination and replaces it, so a
  failed save leaves an existing file intact. It needs write access to the
  directory, keeps the permission bits but not the owner, group, ACLs or extended
  attributes, and breaks a hard link. A read-only destination raises
  `PermissionError` before anything is written. Labels and params are written as
  last set.
- A cross-matrix file whose matrix is not real-valued is refused.
- `distance.load` reads an `is_distance`, `zero_self` or `triangle` fact that is not
  a boolean as `"unknown"`, so such a file clusters, and `mol_cluster` warns.
- `fingerprint.Batch.take` accepts a repeated index and raises `IndexError` for one
  out of range; oecluster's `take` raised `ValueError` and refused repeats. A seed
  draws the same resampling subsets as before.
- `representative`, `rank_representatives` and `select_representatives` refuse a
  matrix of similarities, one of a measure with a non-zero self-distance, one with
  non-finite values and one scored with `missing="ignore"` (`ValueError`), as
  `k_medoids` and `maxmin_select` do. oecluster accepted them, and from
  similarities it picked the wrong member.
- `Matrix.squareform` no longer needs SciPy; `Matrix.sparse` still does.
- A progress callback that raises stops the run and the exception reaches the
  caller; oecluster swallowed it.
- `bitbirch`, `bitbirch_recluster` and `bitbirch_refine` take a `fingerprint.Batch`
  and return their centroids as one; they refuse anything else with `TypeError`.
- The result classes, `Report`, `ISimReport`, `PartitionAgreement`,
  `Representative`, `RepresentativeMetrics` and the score and diversity results
  pickle and deep-copy. The result classes rebuild from their constructor
  arguments; `KNNGraph` and a `BitBirchResult` with centroids do not pickle, and
  `ConsensusResult` pickles when its matrix is `None`. `RepresentativeMetrics` and
  the SAR and diversity results list their fields in `_FIELDS`. The SAR and
  diversity results still refuse an unknown attribute, as their `__slots__` did;
  `PartitionAgreement`, `Representative` and `RepresentativeMetrics` no longer do.
- `report`, `isim_report`, `partition_agreement` and `scaffold_agreement` read a
  result's labels as Python holds them, so an edited label counts and a hand-built
  or unpickled result works.
- Messages use the new names, `murcko` and `Comparison::IsRepeatable()` included,
  and say `fingerprint.Batch` for `OEFPBatch`. Those of the fingerprint comparison
  have new texts: an unknown `fp_type` lists the supported ones, errors in OpenEye's
  options begin with `Fingerprint type '<family>': `, and a failed build names the
  molecule and the family.

### Changed for oepdist users

- `mol_distance INPUT [INPUT2] -o OUTPUT --distance NAME` replaces `oepdist fp`
  and `oepdist rocs`, and also computes `descriptor`, `rmsd` and `mcs`. A
  distance's options are `--distance-option KEY=VALUE`, named as the
  comparison's keyword options (`fp_type`, `num_bits`, `score_type`), and
  `mol_distance --describe NAME` lists them with their types and defaults.
  `--sim` is `--similarity`, `-t` is `--threads`, `-c` is `--cutoff`, and
  `--no-progress` is `--quiet`, which also hides the closing summary.
  `--color-ff` took a name; `--distance-option color_ff_type=` takes OEShape's
  number: 1 for `implicit-mills-dean` (the default), 2 for `explicit-mills-dean`,
  3 for `implicit-no-rings` and 4 for `explicit-no-rings`.
  `--chunk-size` and `--verbose` are gone. `oepdist superpose` is vallis-bio's
  `structure_distance`.
- `--cutoff` sets the distances above it to 0 for one input as well; oepdist did so
  for two inputs only, and wrote every distance for one. The `.json` sidecar then
  records the `cutoff`. A matrix written with `--cutoff` must be `.npz` to be
  clustered.
- Refusals are the Python layer's, naming keys rather than flags
  (`radius does not apply to fp_type='atom_pair'`). The fingerprint family is
  `topological_torsion`, not `topological_torsions`, and
  `topological_atom_pair` is refused, as in Python.
- Exit status 2 means a usage or input problem, a file with no readable
  molecule or an option the comparison refuses included, and 1 a failure
  while computing or writing; oepdist exited 1 for nearly all of these.
- A `.npz` output keeps the labels, the parameters and the facts.
- The output's extension, its directory and that it is not an input file are
  checked before any molecule is read. A link that was there before the run is
  written through, but an output that links make one file with its sidecar is
  refused. So is a named pipe or a device at either, with exit status 1 if it
  was put there while the matrix is computed. A link put there meanwhile is not
  followed; a parent directory swapped meanwhile is.
- An existing output, and its sidecar, are replaced through a temporary file in
  the same directory; oepdist wrote in place. The previous files are kept there
  as `.NAME.<16 hex digits>.bak` until every new one is in place, so a run that
  fails or is interrupted before then leaves them as they were. If one cannot
  be put back, the error names its backup. An interrupt once the backups are
  being removed leaves the new files, though the exit status is 1.
- A kill (SIGKILL, SIGTERM), or an interrupt while files are put back, can leave
  a new `.npy` or `.bin` file beside the old sidecar, or the reverse; a previous
  file that is not in place is then in its `.bak` file. A kill, or a second
  interrupt during the clean-up, can also leave `.tmp` and `.bak` files, and an
  interrupt just as a temporary file is created leaves it, empty. After a power
  loss the `.bak` files may be missing too.
- Without `--cutoff`, the `.npy` and `.bin` files hold the bytes oepdist wrote, and
  the `.json` sidecar the same JSON, `numbits` included, now through a JSON encoder: a
  title with a newline or another control character no longer makes it
  invalid. The sidecar of a distance other than `fingerprint` records each of
  its options with its value, then `metric` where it has one, and
  `similarity`. For `rocs` that renames two of oepdist's keys: `score` is
  `score_type` and `color_ff` is `color_ff_type`; `similarity` is new.
- A `.csv` title holding a comma, a quote or a newline is quoted as CSV quotes
  it. The `.csv` table of one input has 0 on its diagonal, with `--similarity`
  too, as oepdist's did.
- A title that is not valid UTF-8 is escaped (`\udcb5-ethanol`) in every
  format; oepdist wrote its bytes as they were.
- A molecule left out of the matrix is reported on standard error, with
  `--quiet` too: one that `descriptor` excludes for a missing value, and an SDF,
  `.oeb` or `.oez` record that OEChem could not read, some of which it drops
  without a warning. That includes a molecule without atoms.
- An `.oeb` or `.oez` file, gzipped or not, is refused with exit status 2 when
  fewer molecules were read than it has sound records, when its last record is
  damaged or has no atoms (one with no more than a title is left out instead), and
  when it cannot be decompressed: OEChem can end at a damaged record as at the end
  of the file. oepdist wrote the matrix of the molecules before it.
- `rocs` and `rmsd` refuse a molecule without 3D coordinates before scoring
  any pair, naming its position, its title and its input. The coordinates
  decide, not the file's header: a molecule whose z values are all 0 is refused.

### Changed for users of the oecluster command

- `mol_cluster` has the commands (`algorithms`, `cluster`, `select-parameter`,
  `stability` and `consensus`) and options of the `oecluster` command. For a
  matrix it prints and writes what that did, except as listed here.
- New: with `--distance NAME` the input is a molecule file, whatever its
  extension, and `--metric` and `--distance-option` are those of
  `mol_distance`. The matrix is computed in memory. Repeated and empty titles
  are kept (an empty one is `mol_<index>`), and molecules and records left out
  are reported on standard error, and an `.oeb` or `.oez` file that lost
  molecules is refused, as `mol_distance` does.
- A `.npy` or `.bin` matrix whose sidecar records a cutoff is refused with exit
  status 1, because the pairs above the cutoff are 0 in it, like identical
  molecules; oecluster clusters such a file. A `.npz` keeps the cutoff.
- A molecule that `descriptor` excludes keeps its row in `--output`, with the
  label -1; a `.json` output also lists it, with the reason, under `excluded`
  in `input`. It is not counted as noise. A matrix file holds no such rows,
  since `mol_distance` leaves the molecule out of it.
- `--metric`, `--distance-option` or `--similarity` without `--distance` is
  refused, and so is `--similarity` with it: clustering needs distances.
- A `.csv` file or an unknown extension without `--distance` exits 2 and names
  `--distance`; oecluster exited 1. Molecules that cannot be read or compared
  exit 2 as well. A matrix file that cannot be used still exits 1.
- `--output` and `--mmap` are replaced through temporary files, as
  `mol_distance` does it, so a run that fails or is interrupted leaves the
  previous files, and one that succeeds replaces both together; oecluster
  wrote in place. While `consensus --mmap` runs, the disk needs room for the
  previous matrix and the new one. A run that is killed can leave a hidden
  `.NAME.<16 hex digits>.tmp` file, which may be deleted, or a `.bak` one, which
  holds the previous file.
- An `--output` or `--mmap` that is a directory, a read-only file, a named pipe
  or a device, or whose directory is not writable, is refused before the input
  is read. So is an `--mmap` file of another user in a sticky directory such as
  `/tmp`.
- oecluster created empty files at the names of `--output` and `--mmap` to see
  whether they were one file, and then removed whatever was there. `mol_cluster`
  tries the names in a hidden directory, so a file that another process puts at
  one of them meanwhile is not removed.

### Fixed

- A fingerprint, descriptor or kallisto batch build could end the process under an
  OpenEye memory-pool mode without the `ThreadLocal` or `Mutexed` bit (`OEMemPoolMode`),
  because its workers used OpenEye at the same time. Such a build now runs on the
  calling thread. Reading a Maestro file still starts two threads of its own under
  such a mode; `set_num_threads(1)` of `io.maestro.ReaderConfig` avoids them.
- On Linux, `gemmi.read_structure` aborted the process once `vallis.chem` was imported.
  OpenEye's libraries contain another version of gemmi, and importing `vallis.chem`
  loaded them so that their symbols took the place of the gemmi package's own. They
  are no longer loaded globally.

## 0.10.0

vallis-chem 0.10.0 adds solvent-accessible areas of spheres to `geometry`, and to
`io` the renaming and removal of chains with the header records that name them,
the biological assemblies of a header and the molecules they describe, and
symmetry mates. Two changes can break callers, both listed under Changed:
selections name a chain by its whole id, so `chain A` no longer takes the atoms
of a chain `AA`, and the internal header `health/detail/sasa.h` is gone.

### Added

- `geometry::solvent_accessible_areas`
  (`vallis.chem.geometry.solvent_accessible_areas`) gives the Shrake-Rupley areas
  of spheres that a solvent probe can touch, in which spheres of different
  alternate locations never cover each other. In Python it takes centers and
  radii and returns a numpy array.
- `io::rename_chains` and `io::remove_chains` (`vallis.chem.io`) rename and
  remove chains of a molecule, in its atoms and in every header record that names
  one: SEQRES, DBREF, SEQADV, MODRES, HET, HELIX, SHEET, SSBOND, LINK, CISPEP,
  SITE, REMARK 350, 465 and 470, the entities, and the mmCIF items beside them.
  Several names apply at once, so two chains can be swapped. A new name must not
  be empty or have a comma, a colon, a semicolon, a quotation mark, white space
  or a control character. An attached annotation set stops a renaming unless
  `attached` says to clear or rewrite it. A molecule read from a PDB file gets an
  MMCIF block when a chain gets a name longer than one character, because PDB
  records cannot hold it.
- `io::structure::rename_chains` and `io::structure::remove_chains` (C++) do the
  same for a `Structure`. Their header lists what keeps the old names, such as
  text, label ids and mmCIF categories that the library does not model.
- `annotation::rename_chains` (`vallis.chem.annotation.rename_chains`) returns a
  copy of an annotation set with the chains of its keys renamed.
- `io::list_assemblies` and `io::expand_assembly` (`vallis.chem.io`) list the
  biological assemblies of REMARK 350 and of mmCIF, operator products such as
  `(X0)(1-60)` included, and build one as a new molecule. Copies of a chain are
  named `A-2`, `A-3` as in wwPDB's assembly files, or with one character each
  (`CopyNames::SHORT`, `names="short"`) for PDB and Maestro files. A copy keeps
  the bonds, charges, residue data, occupancies and B-factors of its source, its
  anisotropic B-factors rotated, and the header of the result repeats each record
  that names chains for every copy. The crystal cell, links to symmetry mates and
  the assemblies are left out. In Python `expand_assembly` returns an `Expansion`
  of the molecule and its `ChainCopy` list. Both raise `ValueError`
  (`std::invalid_argument`), before the operations are spelled out, for a file in
  which an operator expression has a range of more integers than the file defines
  operators or gives more than 100000 operations.
- `io::symmetry_mates` (`vallis.chem.io.symmetry_mates`) adds to a copy of a
  molecule every whole chain of its crystal that has an atom within a distance of
  it, named and built as `expand_assembly` builds copies; `ChainCopy.operation` is
  the triplet with the cell translation, such as `-y+1,x-y,z`. A copy that lies on
  its own chain, every atom within 0.2 angstroms of its source, is left out, so
  an ion on a symmetry axis that is a chain of its own has no copy; the atoms on
  an axis of a larger chain are copied, and the copies lie on them. The C++-only
  `io::crystal_symmetry` reads the cell, the space group (by gemmi's tables, R
  groups by their angles) and the frame of SCALE, with `grid::UnitCell` and
  `grid::SymOp`, and `io::symmetry_images` finds every image of an atom within a
  distance of given centers, for any distance and wherever the molecule lies.
  Both refuse a search beyond a fixed size (100000 operations with cell
  translations; for mates, 10000 copies of chains; `symmetry_images` returns at
  most 1000000 images), which only a cell far smaller than the distance or the
  molecule reaches. The search visits each operation and translation once and
  keeps each image once, however many centers it is near.

### Changed

- Selections name a chain by its whole id. `chain`, `bychain`, `byres` and the
  chain field of `//chain/resi/name` compare `OEResidue::GetExtChainID()`,
  trimmed, where they compared its first character. So `chain A` no longer takes
  the atoms of a chain `AA`, and `byres` and `bychain` no longer join two chains
  whose ids start alike. A chain id is a letter or digit followed by letters,
  digits, `_` and `-`, such as `chain A-2` and `chain 1`, or any text in double
  quotes; `chain ""` takes the atoms without a chain id. `alt` still takes one
  letter.
- The PDB data pairs of a molecule, and `io::structure::to_pdb_records`, leave out
  the records of a chain whose id is longer than one character. They had its first
  character, which could be the id of another chain. `io::structure::write_header`
  gives a molecule with such a chain an MMCIF block, which has the records, when it
  has pairs only. `io::structure::from_oemol` still reads molecules that earlier
  versions stored with the cut ids, and keeps the block's records of such a chain
  when the pairs were edited, where it dropped them or gave them to another chain.
- `NULL` in the chain lists of COMPND and REMARK 350, as old PDB files call a chain
  without an id, is read as the blank chain when an atom or a record has one. The
  SEQRES records of that chain then belong to its entity.
- The internal header `health/detail/sasa.h` is gone. `SasaSphere`,
  `SASA_POINT_COUNT` and `solvent_accessible_areas` are now public in
  `vallis/chem/geometry/sasa.h` and the namespace `vallis::chem::geometry`. The
  areas are the same, but a target that is not the index of a sphere, a
  `point_count` of 0 or above 1,000,000, a probe radius that is negative or not
  finite, and a radius that is negative or too large to compute with now throw
  `std::invalid_argument`.

### Fixed

- The README listed the operator aliases `!`, `&`, `|` and `^` for selections,
  which the selection language has never had. They are gone from the list.

## 0.9.0

vallis-chem 0.9.0 adds the superposition of two sets of points to `geometry`, and
to the internal sequence library an alignment that knows where a chain is broken.
There are no breaking changes.

### Added

- The internal sequence library has `align_with_breaks` (C++), a global alignment
  that is told where a chain is broken. A gap at a break costs nothing, and of the
  alignments with the best score it takes the one that agrees best with the
  numbers of missing residues.
- `geometry::superpose_points` (`vallis.chem.geometry.superpose_points`) gives the
  rotation and translation that bring one set of points closest to another, with
  optional weights and never with a reflection, and the weighted RMSD that is
  left. The result is a `PointSuperposition` whose `RigidTransform` moves a point
  with `Apply` and is undone by `Inverse`.
- `vallis.chem.hierarchy.ResidueKey` can be hashed in Python, so it can be a key
  of a dict or a member of a set. As for `==`, the name does not count. Do not
  change a key while it is in one.

## 0.8.0

vallis-chem 0.8.0 adds residue renumbering: a map from old residue keys to new
ones in `hierarchy`, functions that apply it to an annotation set and to the
header records of a structure, and one that writes a header back to a molecule.
There are no breaking changes.

### Added

- `hierarchy::ResidueRenumbering` (`vallis.chem.hierarchy.ResidueRenumbering`),
  a map from the residues of a molecule before a renumbering to those after it,
  built from one `RenumberedResidue` for each residue. `Find` gives the new key
  of a residue of the molecule, and `Place` also that of a residue the molecule
  lacks, from its neighbors in the chain. In Python the old key of a
  `RenumberedResidue` is `from_`.
- `annotation::renumber_residues` (`vallis.chem.annotation.renumber_residues`)
  returns a copy of an `AnnotationSet` with the residues of its targets and
  sequence maps replaced through a `ResidueRenumbering`. It throws
  `std::invalid_argument` (`ValueError`), naming the annotation or the map, when
  one would no longer point at the same residues.
- `io::structure::renumber_residues` (C++) gives the residues of a `Structure`,
  and the header records and mmCIF rows that name them, the numbers of a
  `ResidueRenumbering`. A record that names a residue without a new number, or
  the part of it that does, is removed and returned as a `DroppedRecord`. It
  throws `std::invalid_argument` when a residue with atoms has no new number, or
  when two residues of one name that were apart would get one number in a model,
  or where one of them has HET data. Old numbers stay in text, such as a
  `REMARK` other than 465 and 470, in unmodeled mmCIF categories and in PDB
  records kept verbatim (other than `HET`).
- `io::structure::write_header` (C++) replaces the PDB data pairs and the mmCIF
  block of a molecule, and those of its conformers, with the header of a
  `Structure`, and leaves its atoms, bonds and title alone. A molecule with
  neither gets PDB data pairs, unless the structure is headerless. A block with
  the atom table, as OEChem's mmCIF reader makes it, gets a new table with the
  atoms of the first model, because OEChem's PDB writer takes `SEQRES` and other
  records only from such a block.

## 0.7.0

vallis-chem 0.7.0 adds the `hierarchy` and `geometry` modules, Schrodinger
Maestro files in `io`, imported from oemaestro 0.9.1 (commit 8410083) without
its history, wildcards in residue selectors and batches of unfolded count
fingerprints. It gives `vallis.chem.annotation`'s Python methods snake_case
names, and fixes defects in annotation, io, select, the batch builders and the
ring descriptors, which could hang on a large cage. Some changes break callers;
they are listed under Breaking. What changes for oemaestro's users is listed
under Changed for oemaestro users.

### Breaking

- `annotation.align_sequences` and `annotation.align_to_reference` raise
  `ValueError` (`std::invalid_argument`) for a negative gap cost, which they
  used to accept.
- The neighbor grid moved out of health (C++). The header
  `vallis/chem/health/detail/neighbor_grid.h` is
  `vallis/chem/geometry/neighbor_grid.h`, and
  `vallis::chem::health::geometry::NeighborGrid` is
  `vallis::chem::geometry::NeighborGrid`, with no alias.
- `annotation::ResidueKey` is now an alias of `hierarchy::ResidueKey`, declared
  in `vallis/chem/hierarchy/residue_key.h` with `residue_order`, `SameName` and
  `normalize_insertion_code`; `vallis/chem/annotation/target.h` still provides
  all four names. A C++ forward declaration of
  `struct vallis::chem::annotation::ResidueKey` no longer compiles.
- The `io::ReadStatus` enumerators `Ok`, `EndOfStream` and `RecordError` are
  now `OK`, `END_OF_STREAM` and `RECORD_ERROR` (C++ only).
- `io::oechem::ReaderConfig::num_threads` and `WriterConfig::num_threads`
  (`vallis.chem.io.ReaderConfig.num_threads` and
  `io.WriterConfig.num_threads` in Python) are removed. The OEChem handler never
  read them; reading and writing are single-threaded as before. In C++,
  `ReaderConfig` can no longer be initialized with values in braces, neither by
  position nor by member name; set the members by name after construction.
  Python still accepts `config.num_threads = 4` and ignores it, with no error.
- The `iterator`, `begin`, `end`, `rbegin`, `rend`, `insert` and `erase`
  wrappers are gone from the SWIG vector classes of `_io`, `_health`,
  `_annotation`, `_select`, `_grid` and `_desalt` (such as
  `StringVector.iterator` and `grid.DoubleVector.iterator`), which held a
  C++ iterator that a later append or resize left dangling. `for x in v` and
  `list(v)` still work, through `__getitem__`. The same suppression is
  module-wide, so the `std::set` wrappers `SelectorSet` and `StringSet` in
  `_select` and the `std::array` wrappers `Double3Array` and `Double9Array` in
  `_grid` also lose `iterator`, `begin`, `end`, `rbegin`, `rend` and
  `__iter__`; `for x in s`, `in` and `len` still work.
- Every `vallis.chem.select` entry point that takes a selection (`select`,
  `count`, `parse`, `Select`, `selector_set`, `parse_selector_set`,
  `str_selector_set` and `atom_bond_set`) raises
  `TypeError("selection must not be None")` for an explicit `None`.
  `atom_bond_set(mol, None)` used to return an empty set, because `str(None)`
  parses as the `none` keyword, and `Select(mol, None)` used to select every
  atom. `Select(mol)` without a selection still selects every atom.
- The build SDK's typemap macros `OE_CROSS_RUNTIME_REF_TYPEMAPS` and
  `OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS` (`swig/openeye_typemaps.i`) take the
  `DEFINE_OE_TYPE_CHECKER` tag, such as `oemolbase`, where they took the
  checker's name, `_vallis_is_oemolbase`. A downstream `.i` file that calls
  them must change that argument.
- An OpenEye object whose SWIG class is not one the typemaps know raises
  `TypeError` where its pointer used to be taken unchecked.
- `SegmentAnnotation::GetSourceBegin`, `GetSourceEnd` and `GetTaxonId` return
  `std::int64_t` instead of `int`, so a source position or taxon id above
  2**31 is no longer truncated (Python callers already receive an `int`).
- The named annotation constructors (`SiteAnnotation::Catalytic`, `Covalent`
  and `Binding`, `InteractionAnnotation::For`, `MissingAnnotation::Residues`
  and `Atoms`, `RegionAnnotation::Domain` and `OfResidues`,
  `ConnectionAnnotation::Between` and `BetweenPositions`,
  `VariantAnnotation::Substitution`, `Insertion` and `Deletion`) validate the
  annotation they build and throw `std::invalid_argument` for an invalid one,
  where they used to return it and fail only at `AnnotationSet::Add`.
  `SegmentAnnotation::OfResidues` is the exception, because a `reference`
  segment needs properties set after it is built.
  `MissingAnnotation::Validate` now accepts a type other than `residues` and
  `atoms`, as `VariantAnnotation::Validate` does, and `AnnotationSet`
  rejects a `ReferenceSequence` with an empty sequence.
- `vallis.chem.annotation`'s Python methods are snake_case, as in every other
  module; the PascalCase names are gone, with no aliases. C++ does not change.
  - Each method is its C++ name in snake_case, with the `get_` and `set_`
    prefixes kept: `AnnotationSet.Add` is `add`, `Get` is `get`, `ForResidue`
    is `for_residue`, `OfKind` is `of_kind`, `Annotation.GetLabel` is
    `get_label`, `SiteAnnotation.Catalytic` is `catalytic`,
    `Resolution.AtomsFor` is `atoms_for`, `Value.FromInt` is `from_int` and
    `Blob.GetBytes` is `get_bytes`.
  - Four `Target` factories would clash with the field of the same name, so
    `Atom`, `Residue`, `Component` and `Point` are `of_atom`, `of_residue`,
    `of_component` and `of_point`. `InteractionAnnotation.For` is `for_target`,
    because `for` is a Python keyword.
  - `AnnotationSet.Find(query)` is gone. Use `AnnotationSet.find` with keyword
    criteria, which covers every field of `Query`: `tags_all` is `tags` there,
    and the three `reference_` fields are `reference=(id, begin, end)`.
  - `AnnotationSet.Annotations()` is `annotations()` and returns a list of typed
    annotations, as iteration does, where it used to return an
    `AnnotationVector` of plain `Annotation` objects.
  - A class passed to `register_kind_class` must provide a static
    `from_annotation` instead of `FromAnnotation`. Rename it in every class
    registered outside vallis-chem; `typed`, iteration and the queries raise
    `AttributeError` for a class that still has only the old name.
- `select::Selector` holds OEChem's extended chain id, trimmed, where it used to
  hold the first character, so chains `AA` and `AB` are no longer one chain `A`.
  `Selector::ToString`, `str_selector_set` and `get_selector_string` write the
  full chain id. Text saved from a structure with longer chain ids by an earlier
  version no longer matches it. One-character chains are unchanged and a blank
  chain is still one space. The selection language's `chain` keyword still
  compares one character.
- An empty field of a `select::Selector` is a wildcard for `ResidueSelector`,
  which used to look for a field that is empty. This includes a `Selector`
  built in code with an empty name, chain or insertion code, such as the chain
  of a default-constructed one; use one space for a blank name, a blank chain or
  no insertion code. `ResidueSelector` also compares residue names without the
  spaces around them. `Selector` equality, order and hashing stay exact.
- The `select::Selector` of a residue with a blank name holds one space as its
  name, where it used to hold the name as read, so its text starts with a space
  (` :1: :A`). `Selector::FromString` reads a name field of nothing but spaces
  the same way. In a list, spaces before a selector are dropped, so a blank name
  cannot be written there.
- The SDK in the wheel (`vallis.chem.get_include()`) no longer holds 15 internal
  headers that nothing else in it includes:
  `descriptor/detail/{input_normalization,kallisto_data,rdkit_stereogenicity,stereo}.h`,
  `grid/detail/map_io_helpers.h`, `select/detail/{glob_match,spatial_index}.h`
  and the eight in `select/detail/predicates/`. C++ code that includes one of
  them no longer compiles against the SDK. The `detail/` headers that public
  headers, the `.i` files or vallis-bio include are still there.

### Added

- A documentation site in `docs/site`, built with Sphinx, with the C++ API
  reference and a page for each Python module. `make -C docs/site html` builds it.
- `descriptor.Batch.column_names`, the column names in schema order (empty
  for a batch without a schema), as the kallisto classes have.
- The C++ molecule-list overloads of `Calculator::CalculateBatch`,
  `KallistoAtomSource::CalculateBatch`, `KallistoBondSource::CalculateBatch`
  and `kallisto_bond_batch` take a `BuildOptions`, so a list build can set
  `on_error`, `threads` and `chunk_size`. The one-argument forms are
  unchanged.
- Wildcards in residue selectors: `Selector::FromString` reads an empty field as
  matching anything, so `:300::` is residue 300 of every chain and `:::A` is
  chain A. `Selector::Matches` (`matches` in Python) applies them to a residue,
  and `Selector::any_residue_number` marks an empty number.
- The `hierarchy` module: `vallis::chem::hierarchy` in C++ (headers under
  `include/vallis/chem/hierarchy/`, umbrella `vallis/chem/hierarchy.h`) and
  `vallis.chem.hierarchy` in Python (the extension `_hierarchy_ext`).
  - `ResidueKey` names a residue by chain, number and insertion code, and
    `ResidueTable` groups a molecule's atoms into residues, looked up by key,
    chain and atom name. The table holds no reference to the molecule.
  - `select_residues` returns the residues of a table that a `select::Selector`,
    or any of a set of them, matches, and `selector_of` gives the selector of a
    `ResidueKey`.
  - `residues_near` returns the residues within a radius of given atoms, with
    `NearOptions` for hydrogens and for the residues of the query itself. It
    throws `std::invalid_argument` (`ValueError` in Python) for a molecule
    without coordinates.
- The `geometry` module: `geometry::NeighborGrid`, a uniform grid over a set of
  points for neighbor search, in C++ (`vallis/chem/geometry.h`) and as
  `vallis.chem.geometry.NeighborGrid` in Python (the extension
  `_geometry_ext`).
- The wheel's SDK ships `geometry.i`, `hierarchy.i`, `common_in.i` (exception
  handling shared by the fingerprint, descriptor and similarity interfaces) and
  `std_optional.i`, which converts `std::optional` to a value or `None` in a
  SWIG interface.
- Unfolded count batches: `fingerprint.CountBatch.from_reader` and
  `from_molecules` take `unfolded=True`, and C++ `CountBatch::FromReader` a
  `CountForm`, to build rows equal to `morgan_sparse_count` and
  `atom_pair_sparse_count`. Folded counts stay the default. In C++, `Generator`
  gains the virtual methods `SparseCount` and `SparseCountSpec`, which throw
  `std::logic_error` unless a generator overrides them, so existing subclasses
  still compile.
- `fingerprint.CountBatch64`, a batch of `CountFingerprint64` rows, for the
  unfolded counts of topological torsions, whose identifiers need 64 bits. Its
  `from_reader` and `from_molecules` take a `TopologicalTorsionGenerator` and
  build rows equal to `topological_torsion_sparse_count`. It has the numpy
  views and Arrow layout of `CountBatch`, with uint64 `indices`. In C++,
  `Generator` gains `SparseCount64` and `SparseCount64Spec`, with the same
  default as `SparseCount`. A generator without the unfolded form a batch type
  asks for (torsions in `CountBatch`, Morgan or atom pairs in `CountBatch64`)
  raises a `TypeError` before anything is read. `similarity.compare`, `cdist`
  and `pdist`, and their C++ counterparts, take `CountFingerprint64` and
  `CountBatch64` with every metric they take for `CountFingerprint` and
  `CountBatch`.
- Schrodinger Maestro files in `io`, imported from oemaestro 0.9.1:
  - `io::read`, `io::write`, `io.read` and `io.write` handle `.mae`, `.mae.gz`
    and `.maegz` files.
  - `MaestroReader`, `MaestroWriter`, `MaestroDesignUnitReader`, `read_maestro`,
    `write_maestro` and `read_maestro_design_unit`, in `vallis::chem::io` and
    `vallis.chem.io`.
  - `vallis::chem::io::maestro` and `vallis.chem.io.maestro`: `ReaderConfig`,
    `WriterConfig`, `TagConverter` and the tag, perception and write-mode
    constants.
  - The wheel's SDK ships the Maestro headers and `io_maestro.i`.

### Changed

- `residue_order` (`vallis.chem.annotation.residue_order`, also in
  `vallis.chem.hierarchy`) returns a tuple such as `(52, 1)` in Python. It used
  to return an opaque SWIG pointer that leaked.
- Annotation reads the residue variant names `HSD`, `HSE` and `HSP` as
  histidine, `AS4` as aspartate and `GL4` as glutamate, where their one-letter
  code used to be `X`. A MODRES record still wins over a variant name. A
  component with one of these names now counts as part of the protein chain by
  its name alone.
- The sequence aligner behind `annotation.align_sequences`,
  `align_to_reference` and `annotate_from_header` moved into an internal library
  and keeps about 2 bytes per (reference + 1) x (construct + 1) cell, where it
  kept 12.
- `vallis.chem.health.view.show_3d` shows every alternate location the molecule
  holds and draws findings on each, where it used to warn that atoms outside
  conformer `A` were not drawn. The `view` extra now needs cnotebook 5.3 or
  newer.
- `AnnotationSet` queries that name only `tags_any` read the tag index instead
  of scanning every annotation, and residue-range and reference-range lookups
  group ranges by length, so one chain-wide region no longer makes every
  residue query scan the whole chain. `annotate_sequence_differences`,
  `annotate_chain_breaks`, `find_motifs` and `annotate_from_header` add their
  results in one all-or-nothing step instead of copying the whole set on each
  call, so a per-chain loop over a large set is no longer quadratic. Adding
  annotations one at a time (`Add`, and the JSON reader) no longer reallocates
  the set's storage on every call. `AnnotationSet::Remove` stays O(N), as its
  documentation now says.
- A descriptor batch builds its column names once and reuses them until its
  schema changes, so a Python loop over `batch[i]` no longer copies the schema
  on every row (about 1.4 ms per row for the 1,826 Mordred columns).
- Descriptor and kallisto batches keep the buffers their Arrow export packs
  (validity bitmaps, bool bits, string offsets and characters) until a row is
  appended, and a descriptor schema keeps its JSON, so later exports of an
  unchanged batch no longer repeat that work. For a 100,000-row Mordred batch a
  later export takes 0.07 ms where every export took 70 ms, and the first takes
  18 ms. The batch keeps one more bit per value for each column with missing
  values and each bool column, and a second copy of the text for each string
  column.
- `AtomBatch::ToArrow` and `BondBatch::ToArrow` throw `std::invalid_argument`
  for a batch that was moved from, instead of dereferencing a null schema.
- An Arrow build in `VALLIS_ARROW_PREFIX` is reused only when it was built with
  the same Arrow release, options, compiler versions and macOS deployment target,
  which each build now records there in `vallis-arrow-options.txt`. The version
  alone used to decide, so a change of build options kept the old build. An
  existing prefix has no such file, so the first build after this change rebuilds
  Arrow into it once; the configure output says why a prefix is rebuilt.
- The CMake option `VALLIS_CHEM_OECLUSTER_SOURCE_DIR` is gone, with the oecluster
  parity benchmark it was for, which no longer compiled.
  `VALLIS_CHEM_BUILD_BENCHMARKS` still builds the io benchmarks.
- A project that adds vallis-chem with `add_subdirectory` keeps the values it
  has set for `NANOFLANN_BUILD_TESTS` and `NANOFLANN_BUILD_EXAMPLES`. Both still
  default to `OFF`.

### Changed for oemaestro users

The full mapping is
`docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv`.

Python:

- `import oemaestro` becomes `from vallis.chem import io` and
  `from vallis.chem.io import maestro`. There is no compatibility shim, and
  methods are snake_case (`SetTags` is `set_tags`).
- `OEMaestroReader`, `OEMaestroWriter` and `OEMaestroDesignUnitReader` are
  `io.MaestroReader`, `io.MaestroWriter` and `io.MaestroDesignUnitReader`.
- `OEReadMaestro`, `OEWriteMaestro` and `OEReadMaestroDesignUnit` are
  `io.read_maestro`, `io.write_maestro` and `io.read_maestro_design_unit`.
- `OEMaestroReaderConfig`, `OEMaestroWriterConfig` and `OEMaestroTagConverter`
  are `maestro.ReaderConfig`, `maestro.WriterConfig` and
  `maestro.TagConverter`.
- The `TAG_*`, `PERCEPTION_*` and `WRITE_*` constants are in
  `vallis.chem.io.maestro`.
- `MaestroReader` and `MaestroWriter` now name the former `OEMaestroReader` and
  `OEMaestroWriter`. The CT-block classes that had those names, `MaestroMol`,
  `MaestroAtom`, `MaestroBond` and `MolConverter` are no longer in Python.
- `set_conf_test(conf_test_object)` is replaced by
  `maestro.ReaderConfig.set_conf_test` with an `io.CONF_TEST_*` value; custom
  conformer test objects are not supported.
- The `num_threads=` keyword of the readers and one-call read functions is
  dropped; use `maestro.ReaderConfig.set_num_threads`.
- `MaestroReader.read(oechem.OEMol())` groups conformers when the config has a
  conformer test; oemaestro's `read()` always read one CT block and only
  iteration grouped.
- The first argument of `MaestroWriter` and `write_maestro` is `destination`,
  not `source`.
- `MaestroWriter(path, config=..., mode=...)` with both keywords raises
  `TypeError`; oemaestro silently used `config`.
- `__version__` and `__version_info__` are `vallis.chem.__version__` and
  `vallis.chem.__version_info__`.

C++:

- Namespace `OEMaestro` is split: the readers, writer and one-call functions
  are in `vallis::chem::io` (`MaestroReader`, `MaestroWriter`,
  `MaestroDesignUnitReader`, `read_maestro`, `write_maestro`,
  `read_maestro_design_unit`, formerly the `OE*` names).
- `OEMaestroReaderConfig`, `OEMaestroWriterConfig`, `OEMaestroTag`,
  `OEMaestroPerception`, `OEMaestroWriteMode` and `OEMaestroTagConverter` are
  `io::maestro::ReaderConfig`, `WriterConfig`, `Tag`, `Perception`, `WriteMode`
  and `TagConverter`. The enumerators (`TAG_*`, `PERCEPTION_*`, `WRITE_*`) and
  bitmask operators keep their names in `io::maestro`.
- `OEMaestroReader::SetConfTest(OEConfTestBase*)` is replaced by
  `maestro::ReaderConfig::SetConfTest`, which takes an `oechem::CONF_TEST_*`
  value and throws `std::invalid_argument` for any other.
- `ReadStatus` and `ReadResult` are io's, whose enumerators are `OK`,
  `END_OF_STREAM` and `RECORD_ERROR` (oemaestro's `Ok`, `EndOfStream` and
  `RecordError`).
- The parser layer is internal, in `io::maestro::detail`, and is not installed:
  `MaestroAtom`, `MaestroBond` and `MaestroMol` are `Atom`, `Bond` and `Mol`;
  the CT-level `MaestroReader` and `MaestroWriter` are `CtReader` and
  `CtWriter`; `MolConverter` is `Converter`; the stream adapters, gzip streams,
  `BoundedQueue`, `default_num_threads` and the residue classifier moved there
  too.
- `MaestroReader::Close` is new. It stops the reader's threads and releases its
  input before the reader is destroyed, as Python's `close()` did.
- The oeio plugin classes `MaestroFormatHandler`, `MaestroMolSource` and
  `MaestroMolSink` are `io::builtin::MaestroHandler`, `MaestroSource` and
  `MaestroSink`.
- `oemaestro/oemaestro.h` is replaced by `vallis/chem/io.h`. The code is part
  of the shared `libvallis_chem`, which needs C++20, in place of a static
  library.
- The `OEMAESTRO_VERSION_*` and `OEMAESTRO_HAS_OEIO` macros are gone.
  `OEMAESTRO_BUILD_TESTS`, `OEMAESTRO_BUILD_PYTHON`, `OEMAESTRO_UNIVERSAL2` and
  `OEMAESTRO_USE_STABLE_ABI` are the `VALLIS_CHEM_*` options of the same
  suffix, and `OEMAESTRO_BUILD_OEIO` is gone.

Behavior and packaging:

- `OEMaestroError`, `MaestroParseError` and `MaestroConvertError` are replaced
  by io's exceptions: `FileError` when a file or stream cannot be opened,
  `FormatError` for parse and conversion failures, and `Error` otherwise.
- Maestro is a built-in io format, so the `oeio.plugins` entry point is gone.
  A CT block that fails through `io::read` issues a warning naming the record
  and ends the input instead of throwing.
- The `oemaestro` command is dropped; convert files with `io.read` and
  `io.write`.
- `MaestroWriter.close()` and C++ `MaestroWriter::Close()` raise `io.Error`
  (`io::Error`) when the final flush fails, and `write_maestro` returns `False`
  in that case. oemaestro's `Close` ignored the failure.
- `read`, `write` and `close` of the Maestro readers and writer no longer
  release the GIL; oemaestro's bindings used `%threadallow`.
- A corrupt or truncated `.mae.gz` or `.maegz` file raises `FormatError` once
  the molecules decompressed before the damage was found have been read; for a
  small file that can be none (through `io::read`, a record error). oemaestro
  read it as fewer molecules, or none, without an error.
- The writer gives a data tag without an owner the `WriterConfig`'s default
  owner, so `foo` written with owner `owner` becomes `s_owner_foo`. oemaestro
  ignored the config's owner and always wrote `s_user_foo`.
- The readers take atom partial charges from `r_m_charge1`, the key the writer
  and Schrodinger's files use, and fall back to `r_m_partial_charge`. Neither
  key is repeated as atom data. oemaestro read only `r_m_partial_charge`, so
  the charges it wrote read back as zero and `r_m_charge1` appeared as atom
  data.

### Fixed

- `parse_selector_set` keeps a blank chain (`ALA:1: : `) wherever the selector
  stands in the list. It used to trim the space away and raise an error.
- `descriptor.RDKitSource` and `descriptor.MordredSource` no longer hang on a
  large cage such as a fullerene (CHEMBL439119, for example, stalled every batch
  that reached it). The ring search behind the
  ring counts, five of the RDKit fragment counts, the extended topochemical
  atom columns and `fMF` walked every simple path through the molecule. It now
  follows only paths that can still close a ring RDKit's ring set can use, and
  runs once per molecule for both sources. No value changes. A molecule that
  would still need more than 5,000,000 search steps (the most among the first
  10,000 ChEMBL records is 124,037) fails with a `RuntimeError` that names the
  ring search, so a batch build with `on_error="skip"` leaves out only that
  record.
- The ring counts of `descriptor.RDKitSource` and `descriptor.MordredSource` stay
  fast on a molecule with tens of thousands of equal rings, such as a macrocycle
  of para-linked benzene rings, and so does Mordred's `fMF`. The fused-ring counts
  compared every pair of rings, which took minutes for a macrocycle of 15
  benzenes, and `fMF` searched a path between every pair, which took about a
  minute for 13 benzenes and far longer for more. No value changes.
- Annotation residue keys treat a lower-case insertion code as its upper-case
  letter: `A:10a` and `A:10A` compare equal, hash equal and are one residue in
  every index and range. Keys read from a molecule or from JSON store the code
  upper-cased, and the JSON writer always writes the upper-case code, so a
  document written back carries `"A"` where it read `"a"`. Residue keys sort by
  `residue_order` (blank, then letters, then other characters), which ranks
  every insertion code in 0 to 154, where a non-letter code used to rank
  negative. An atom key's null alternate location (`'\0'`) is the same as a
  blank one for comparison, hashing and queries. A chain that holds both `10A`
  and `10a` can have no sequence map: `annotate_from_header` adds its other
  annotations without one, `align_to_reference` raises `ValueError`
  (`std::invalid_argument`), and `from_json` refuses a saved set with such a map.
- `AnnotationSet::AddSequenceMap` throws `std::invalid_argument`, leaving the set
  unchanged, for a map with a run that reaches past the reference's length or an
  observed residue whose key is on a chain other than the map's. A JSON map
  whose reference positions ran to `INT_MAX` used to be accepted and then
  overflowed `int` in `Recompute` and `ConstructToReference`.
- `sequence_map_from_pairs` derives each residue's one-letter code from its
  name (`ALA` gives `A`, a modified residue such as `MSE` gives its parent's
  `M`) and keeps `X` for an empty name or a name that is not an amino acid
  (nucleotides included). A map built from
  SIFTS-style pairs used to hold `X` at every position, so its identity was 0
  and it found no substitutions or motifs. Maps read from JSON keep the codes
  they store. No BLOSUM62 score changed: the aligner's matrix matches the NCBI
  file in all 576 cells.
- `AnnotationSet::Find` with `Query::use_atom`
  for an atom key with an alternate location now also returns annotations on
  the same atom with a blank alternate location, as `ForAtom` does.
- `annotate_from_header` skips a connection record that names an alternate
  location the molecule does not carry, such as 1AHO's disulfide between the B
  locations when read with the default flavour, which used to make a strict
  `resolve` throw.
- An unobserved run between two observed residues is given author numbers, which
  decide whether a SEQADV expression tag covers it, only when the residues'
  numbers leave exactly the run's length between them. A numbering jump used to
  let the run borrow the numbers just after its left neighbour and be marked an
  expression tag by mistake. Expression tags also match their residue whatever
  the case of the SEQADV insertion code.
- A residue with no one-letter code takes an unknown (`X`) position of the
  entity sequence only when the sequence names it there, so a ligand with
  backbone atoms no longer takes an `UNK` position. An mmCIF chain with such a
  residue at a position the sequence names differently gets no sequence map
  from `annotate_from_header`.
- `annotate_from_header` treats an entity with no polymer type (a PDB-format
  record) as a nucleic acid when most of its residues are nucleotides. One
  modified base without a MODRES record used to make a DNA or RNA entity a
  sequence of `X`.
- `annotate_from_header` adds a gap that several models list once, even when
  the models' lists differ elsewhere, and a residue's missing atoms once when
  several models list the same ones. Later models used to repeat them, and so
  did records with a model number beside records without one. Two gaps of equal
  length between the same observed residues, or without anchors, are now both
  added; the second used to be dropped. A missing residue listed under two names
  counts once instead of splitting its gap.
- `find_motifs` and `prosite_to_regex` accept a PROSITE `>` inside the brackets of
  the last element (`A-[ST>]`: S, T or the C-terminus). A repeat whose minimum is
  above its maximum (`x(4,2)`) or whose count is larger than `std::regex` accepts,
  a `>` inside the brackets of an earlier or repeated element, and a `<` inside
  brackets raise a `ValueError` (`std::invalid_argument`) that names the problem.
- `find_motifs` with `options.chain` searches the chain's `entity:` map when it
  has one, so whether a match carries a reference range no longer depends on the
  order the maps were added in.
- `resolve` compares a named residue target, or fragment member, that falls in a
  run of unobserved residues with the construct there: `GLY 15` where the
  construct has an alanine is now unresolved instead of counting as absent, and
  strict `resolve` raises for it. In a run at a chain end, such as a disordered
  expression tag, or between residues whose numbers do not leave exactly its
  length, the name may match any residue of the run, because the numbering may
  skip a number there. A modified residue has the parent that the set's
  `modified_residue` sites give it (from MODRES), else that of a built-in table.
  Names without a one-letter code, and `X` in the construct, still agree with
  anything.
- `write_json` replaces the file a symbolic link names, or creates it, and leaves
  the link in place; it used to replace the link. The mode of a new file comes
  from an empty probe file created beside it instead of from setting the umask,
  which gave files that other threads created at that moment too wide a mode.
  The new file keeps the replaced file's owner and group where the process may
  set them. Where it may not, for example in a container that does not know the
  old group, the permission bits still stay the same, so a group that could not
  read the old file may be able to read the new one. A path that names something
  other than a regular file, such as a FIFO, is refused instead of replaced. A
  write also fails, leaving every file as it was, when the path comes to lead to
  another place before the new file is moved there, because a link or a directory
  was changed. Of several `write_json` calls to one path at the same time, the
  last one still wins. The directory is flushed after the rename, and a failure
  there raises an error with the new file in place.
- Reading a molecule value stored as mmCIF (`from_json`, `read_json`) raises a
  `ValueError` when a block lists connections but its atom table has no rows or
  lacks a required item, such as `_atom_site.Cartn_x`, and no block before it can
  be read. The same holds for a block with atoms whose component table
  (`_chem_comp_atom`) starts with a null `comp_id`, which `to_json` in mmCIF
  format writes for a residue named `.`, `?` or `''`. OEChem's reader used to
  crash the process on such text.
- `fingerprint.Batch.from_reader` and its siblings take `source` and
  `generator` by keyword as well as by position. `threads` or `chunk_size`
  above 2**64 - 1 raises a `ValueError` naming the argument instead of SWIG's
  `OverflowError`, a call with missing arguments names the public method in its
  `TypeError`, and the build docstrings say that an `OEMol` in an iterable is
  copied as its active conformer only.
- A `chunk_size` far above the input's size, such as `sys.maxsize` to ask for one
  chunk, no longer fails with `RuntimeError: vector` or `MemoryError`.
- A Morgan generator with `count_simulation` set now fails when a sparse or
  count batch build starts, with one `ValueError` (`std::invalid_argument` in
  C++), instead of skipping every record as "N of N records skipped". Count
  simulation applies to binary fingerprints only.
- `io.write_table` checks the file extension before it calls the producer's
  `__arrow_c_stream__`, so a wrong extension no longer consumes a one-shot
  producer. The C++ `io::write_table` no longer writes a `get_last_error`
  into the stream it was given when the producer has none.
- Dropping an mmCIF reader early no longer terminates the process when an
  `OEThrow` handler throws on the skipped-model warning; the warning is lost
  instead.
- `io.formats()` describes mmCIF as "Macromolecular CIF (vallis-chem native)",
  and written cube files carry the comment "CUBE file written by vallis-chem",
  instead of the old MolIO name.
- `write_table` flushes the table to disk before it renames the temporary
  file over the target, and flushes the directory after (POSIX; Windows
  renames with write-through), so a crash no longer leaves an empty or
  partial file under the final name. The temporary name adds 13 characters
  instead of about 25, so names up to 242 bytes write, and on POSIX Arrow
  writes through the descriptor that created the temporary file instead of
  reopening it by name. A failed directory sync after the rename raises
  `FileError` with the new file in place; a directory that cannot be read,
  or a file system that cannot sync one, is skipped.
- Under `OnError::RAISE`, a build reports the failing record with the lowest
  index even when the input or a worker thread fails later; before, that
  later exception could win. The exception is rethrown only when no earlier
  record failed.
- The select tagger registers its two OEChem tag IDs inside one
  `std::call_once`, so concurrent first selections on separate molecules no
  longer rely on OpenEye's tag registry being thread-safe. A `tsan` CMake
  preset builds the C++ tests under ThreadSanitizer.

### Build and test

- maeparser v1.3.2 is fetched and built into `libvallis_chem` with hidden
  symbols. Building now needs Boost headers; no Boost library is linked and the
  SDK ships neither.

## 0.6.0

vallis-chem 0.6.0 adds the `desalt` module, imported from oedesalt 0.1.3
(commit 2cd4f51) without its history. The change is additive for vallis-chem's
own callers: no existing name, header or behavior changes.

### Added: desalt

- `vallis::chem::desalt` in C++ (headers under `include/vallis/chem/desalt/`,
  umbrella `vallis/chem/desalt.h`) and `vallis.chem.desalt` in Python (the SWIG
  extension `_desalt_ext`, interface `desalt.i`). `Desalter` removes the
  disconnected components of a molecule that are salts or, on request,
  solvents, with patterns compiled into the library or read from files.
- oedesalt's matching rules and pattern sets are unchanged.
- New C++ functions `bundled_salt_patterns` and `bundled_solvent_patterns`
  return the compiled-in sets, so that one of them can be combined with your own
  pattern file.
- The wheel's SDK ships desalt's headers and `desalt.i`. The wheel ships no
  `.smarts` files.

### Changes for oedesalt callers

- Python: `import oedesalt` becomes `from vallis.chem import desalt`.
- `OEDesaltError` is `DesaltError`, in Python and in C++.
  `PatternFileError` and `InvalidPatternError` keep their names.
- There is no `desalt.__version__` or `__version_info__`; use
  `vallis.chem.__version__`. In C++ the `OEDESALT_VERSION_*` macros are gone, and
  the module shares `VALLIS_CHEM_VERSION_*`.
- C++: namespace `OEDESALT` is `vallis::chem::desalt`; the headers are
  `vallis/chem/desalt.h`, `vallis/chem/desalt/desalter.h` and
  `vallis/chem/desalt/error.h`; the code is part of the shared
  `libvallis_chem`, which needs C++20, in place of a static library.
- A file argument that is not a `str`, `bytes` or `os.PathLike` raises
  `TypeError`. oedesalt converted it with `str()`.
- A pattern file path with an embedded NUL raises `PatternFileError`. oedesalt
  read the file named before the NUL.
- A pattern file path that names a directory raises `PatternFileError`. oedesalt
  could open it, read no patterns and strip nothing.
- oedesalt installed `data/salts.smarts` and `data/solvents.smarts`; the wheel
  does not. To extend a bundled set from Python, copy its file from
  `src/desalt/data/` in the source repository.

### Fixed

- When several components of a molecule survive, its SD and generic data appear
  on the result as often as on the input. oedesalt repeated each entry once for
  every surviving component.
- For an `OEMol`, the result includes the SD and generic data of the active
  conformer, after the molecule's own. OEChem stores the SD data it reads into an
  `OEMol` there, and oedesalt dropped it. Data on other conformers is not
  included.

### Build and test

- The wheel manifest check (`scripts/check_wheel.py manifest`) now requires
  desalt's files, among them `_desalt_ext`, `_desalt.py`, `desalt/__init__.py`,
  `_sdk/include/vallis/chem/desalt/desalter.h` and `_sdk/swig/desalt.i`.
- `scripts/generate_desalt_patterns.py` writes the C++ source that embeds the
  pattern files. The generated file is committed, and a test compares it with
  the generator's output.

## 0.5.0

vallis-chem 0.5.0 adds the `grid` module, imported from maptitude 0.6.5
(commit f21800c) without its history. The change is additive: no existing
name, header or behavior changes.

### Added: grid

- `vallis::chem::grid` in C++ (headers under `include/vallis/chem/grid/`,
  umbrella `vallis/chem/grid.h`) and `vallis.chem.grid` in Python (the SWIG
  extension `_grid_ext`, interface `grid.i`). It reads and writes CCP4 and MRC
  density maps as `OESkewGrid` objects with their ORIGIN and symmetry records,
  interpolates density (plain and periodic, single and batch), combines and
  scales maps, and parses symmetry operators.
- maptitude's numerical behavior is preserved, and its pinned test values moved
  with their tests unchanged.
- The wheel's SDK ships grid's headers and `grid.i`, so downstream libraries
  can `%import "grid.i"`.

### Build and test

- gemmi is now a test-only dependency: the `dev` extra and the CI wheel-test
  installs carry it, for the grid tests that compare against gemmi. The
  runtime dependencies do not change.
- The wheel manifest check (`scripts/check_wheel.py manifest`) now requires
  grid's files: `_grid_ext`, `_grid.py`, `grid/__init__.py`,
  `_sdk/include/vallis/chem/grid/map_io.h` and `_sdk/swig/grid.i`.

## 0.4.0

vallis-chem 0.4.0 follows the untagged 0.3.0, which added the `annotation` and
`select` modules. It renames two modules, `MolIO` and `MolHealth`, to `io`
and `health`, and adds three more, imported from oefp 0.3.0 (commit df00397)
without its history: `fingerprint`, `descriptor` and `similarity`. It breaks
C++ and Python callers of earlier vallis-chem versions and of oefp, and there
is no compatibility shim for the old names or for `import oefp`.

### Breaking: io and health

- `Vallis::MolIO` is `vallis::chem::io` and `Vallis::MolHealth` is
  `vallis::chem::health`; in Python, `vallis.chem.MolIO` is `vallis.chem.io`
  and `vallis.chem.MolHealth` is `vallis.chem.health`, with
  `vallis.chem.health.cli` and `vallis.chem.health.view`.
- Headers moved from `vallis/chem/MolIO/` and `vallis/chem/MolHealth/` to
  `vallis/chem/io/` and `vallis/chem/health/`, with umbrella headers
  `vallis/chem/io.h` and `vallis/chem/health.h`. The SWIG interfaces are
  `io.i` and `health.i` and the extensions `_io_ext` and `_health_ext`.
  Macros use `VALLIS_IO_*` and `VALLIS_HEALTH_*`
  (`VALLIS_IO_REGISTER_FORMAT`), and the Allen table's PDF check reads
  `VALLIS_HEALTH_ALLEN_PDF`.
- The format plugin entry-point group is `vallis.chem.io.plugins`.
- io's error and warning messages start with `io:` instead of `MolIO:`.
- io types lose the `Mol` prefix: `MolRange`, `TypedMolRange<T>` and
  `GridMolRange` are `io::Reader`, `io::TypedReader<T>` and `io::GridReader`;
  `MolSource` and `MolSink` are `io::Source` and `io::Sink`, and the cube,
  fchk, mmCIF and OEChem sources and sinks follow (`CubeSource`,
  `MmcifSink`, `oechem::Handler`). The C++ functions `mol_to_string`,
  `mol_from_string`, `mol_to_bytes` and `mol_from_bytes` are `to_string`,
  `from_string`, `to_bytes` and `from_bytes`. io's C++ methods are PascalCase
  (`FormatHandler::make_reader` is `MakeReader`, `Table::column` is
  `Table::ResolveColumn`). io's Python names do not change.
- health: `AssessmentResult`, `AssessmentSuite` and `StructureContext` are
  `Result`, `Suite` and `Context`, `make_ligand_geometry_suite` is
  `ligand_geometry_suite`, and the Python vector of results is
  `ResultVector`. health's Python methods are snake_case (`run`, `get_name`,
  `get_description`, `get_children`, `get_options`, and `FindingIndex`'s
  `findings`, `for_atom`, `for_residue`, `atom_severities` and
  `residue_severities`). `mol_doctor`'s output does not change.
- C++ follows one convention in every module: classes and methods PascalCase,
  free functions snake_case, constants and enumerators CAPITAL_SNAKE_CASE.
  Python methods are snake_case, except in `annotation`, whose Python methods
  keep their C++ names in this release and become snake_case in 0.7.0.
- The library is compiled as C++20 (Arrow 23 and later need it).

### Breaking: oefp names

`OEFP::` and the `oefp` Python package split into three namespaces, and the
`OE`, `OEFP` and redundant type prefixes are dropped. Every public oefp name,
with its destination and disposition (renamed, replaced, internal or
removed), is listed in
`docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv`. In
summary:

- `fingerprint`: `OEFP`, `OEFPSparse`, `OEFPCount`, `OEFPCount64` and the
  batches `OEFPBatch`, `OEFPSparseBatch`, `OEFPCountBatch` are `Fingerprint`,
  `SparseFingerprint`, `CountFingerprint`, `CountFingerprint64`, `Batch`,
  `SparseBatch` and `CountBatch`; `FingerprintSpec` is `Spec`;
  `TopologicalTorsionsGenerator` is `TopologicalTorsionGenerator`;
  `OEFPMappingSet` is `BitMapping`. The functions drop `make_` and
  `_fingerprint`: `morgan_fingerprint` is `fingerprint.morgan`,
  `atom_pair_sparse_count_fingerprint` is `fingerprint.atom_pair_sparse_count`,
  `from_openeye_fingerprint` is `fingerprint.from_openeye`, and in C++
  `MakeMorganFingerprint` is `fingerprint::morgan`.
- `descriptor`: `DescriptorBatch`, `DescriptorCalculator`, `DescriptorSchema`,
  `DescriptorSet` and the other `Descriptor*` types drop the prefix (`Batch`,
  `Calculator`, `Schema`, `Row`); `MordredDescriptorSource`,
  `RDKitDescriptorSource` and `OpenEyePropertyDescriptorSource` are
  `MordredSource`, `RDKitSource` and `PropertySource`; the kallisto types are
  `AtomRow`, `AtomBatch`, `BondRow` and `BondBatch`. `mordred_descriptors` is
  `descriptor.mordred`, `kallisto_atom_descriptors_batch` is
  `descriptor.kallisto_atom_batch`, `sterimol` is
  `descriptor.kallisto_sterimol`, and `DESCRIPTOR_PREREQUISITE_*` is
  `descriptor.PREREQUISITE_*`.
- `similarity`: `Metric`, `compare`, `pdist` and `cdist`. In C++ the
  metric's nested enums are the namespace-level `MetricName`, `MetricType`
  and `MetricSpace`, and `MissingPolicy::Ignore` is `IGNORE_MISSING`.
- Removed: the `distance_atom_pair_*` functions and
  `DISTANCE_ATOM_PAIR_PREREQUISITES`, which only raised "not implemented";
  the aliases `TopologicalAtomPairGenerator` and `topological_atom_pair_*`;
  and `AtomPairGenerator`'s `use_2d` option.
- `from_molecules` takes a generator (`Batch.from_molecules(mols,
  fingerprint.MorganGenerator(radius=2))`); oefp's form that took a function
  and keyword options is gone.
- Python objects are the SWIG classes; oefp's wrapper classes in `api.py` are
  gone, and the numpy views and Arrow entry points sit on the SWIG classes.

### Behaviour changes for oefp users

- `std::invalid_argument` maps to Python `ValueError` in the fingerprint,
  descriptor and similarity modules, so several errors oefp raised as
  `RuntimeError` are now `ValueError`: a Morgan batch whose spec does not
  match, torsion overflow, and the similarity input checks.
- The numpy view of a single fingerprint is a snapshot: a later `set_bit` does
  not show in a view taken before it. Batch views are copy-on-write
  snapshots: appending to a batch while a view or an Arrow export of it is
  alive copies the storage once instead of raising `BufferError`.
- Every raw `*_data_address` and `*_address` storage method is gone from
  Python; use the numpy views or the Arrow stream.
- oefp's Arrow functions (`descriptor/arrow.h`, `atom_arrow.h`:
  `ToArrowRecordBatch`, `FromArrowRecordBatch`, `WriteDescriptorParquet`,
  `ReadKallistoAtomIpc` and the rest) are replaced by `ToArrow` and
  `FromArrow` on every batch, `__arrow_c_stream__` and `from_arrow` in Python,
  and `io.read_table` and `io.write_table`.
- The descriptor table layout and metadata changed. Metadata keys are
  `vallis.*`, and `vallis.descriptor_schema_json` is a JSON array of
  definitions, not oefp's `{"definitions": [...]}` object. Row ids are no
  longer exported: the `record_index` and `title` columns replace them.
  Batches of counted-key descriptor rows cannot be exported, as in oefp.
  kallisto atom and bond tables have one row per molecule with list columns
  instead of one row per atom or bond.
- `FromArrow` and `from_arrow` reject tables without vallis metadata, so
  files written by oefp read as plain tables only.
- The raw-key descriptors from `descriptor::morgan`, `atom_pair` and
  `topological_torsion`, `Fingerprint.from_on_bits` and the `Row.from_strings`,
  `from_integers` and `from_floats` defaults name `vallis-chem` as their
  `source_name` instead of `OEFP`. Specs compare unequal to oefp's as a result.
- Descriptor schema ids hash a `vallis-descriptor-schema-v1` serialization
  instead of oefp's `oefp-descriptor-schema-v1`, so every schema id differs
  from the one oefp computed for the same definitions (Mordred's is
  `14fa7b6777724488`, RDKit's `5d5409367cc23f62`). Nothing reads oefp's ids.
- pyarrow is no longer needed: vallis-chem links its own private static Arrow
  C++ and exchanges data through the Arrow C Data Interface, so any pyarrow
  from 14 on works beside it.

### New

- Batches from readers: `fingerprint.Batch.from_reader`, the same on
  `SparseBatch` and `CountBatch`, and `descriptor.Calculator.calculate_batch`
  (with `kallisto_atom_batch` and `kallisto_bond_batch`) take an `io.Reader`
  or any iterable of molecules (C++: `FromReader` and `CalculateBatch` with
  `BuildOptions`). One thread reads, a worker pool computes with the GIL
  released, and rows come out in input order whatever the thread count; the
  pipeline keeps at most 3 x `threads` chunks in flight. `on_error="skip"`
  (the default) leaves failed records out with one warning, and
  `on_error="raise"` raises `vallis.chem.BuildError` with the lowest failing
  `record_index`.
- Every batch stores `titles()` and `record_indices()`, the zero-based
  position of each row's record among those the reader reported. `io.Reader`
  gains the `record_index` and `records_reported` properties.
- Table I/O in io: `io.write_table` and `io.read_table` (C++
  `io::write_table`, `io::read_table` and `io::ArrowStream`) write and read
  Parquet and Arrow IPC files in C++, with zstd, lz4 or (Parquet only) snappy
  compression.
  `io.read` and `io.write` refuse table paths and point to them.
- Arrow export without copying: every batch implements `__arrow_c_stream__`
  (C++ `ToArrow`), with `record_index` and `title` first, and exports
  fingerprint storage, titles, record indices, float and int descriptor
  columns and kallisto lists without copying. Round trips through
  `from_arrow` and through files are lossless.
- `similarity.pdist` and `cdist` accept batches built by any of the
  extensions.
- The package depends on numpy (`numpy>=1.24`).

## 0.3.0

0.2.0 and 0.3.0 were version bumps on the main branch and were never tagged or
published; this section covers both. Names are as they were then (`MolIO`,
`MolHealth`); 0.4.0 renames them.

- New `annotation` module: structure annotations as C++
  `vallis::chem::annotation` and Python `vallis.chem.annotation`. An
  `AnnotationSet` holds typed annotations (site, region, segment, variant,
  missing, connection and interaction classes, and the plain `Annotation`), each
  pointing at residues, atoms, reference-sequence positions, components or
  points through targets, together with reference sequences and the sequence
  maps that align chains to them. The set is queried by kind, type, tag,
  source, residue, atom or reference range, and `resolve` maps its targets to
  atoms of an OEMol, OEGraphMol or OEDesignUnit, reporting the targets that
  match nothing (or raising, in strict mode). `align_to_reference` aligns a
  chain to a reference sequence, `annotate_sequence_differences`,
  `annotate_chain_breaks` and `find_motifs` add annotations from the sequence,
  and `annotate_from_header` recovers reference sequences, helices and strands,
  disulfides, covalent links, missing residues and sites from mmCIF and PDB
  headers. A set attaches to a molecule or design unit with `set_annotations`
  and survives OEB and OEDU files, `mirror_to_atoms` tags the atoms with the
  annotation ids, and interaction annotations match OpenEye interaction hints.
  Sets read and write as versioned JSON (schema `vallis.annotations`) with
  options that filter by kind, type, tag and source and leave out references,
  maps or provenance. Python raises `ValueError` for invalid input and
  `IndexError` for an unknown id.
- New `select` module: PyMOL-style atom selection for OpenEye molecules, as C++
  `vallis::chem::select` and Python `vallis.chem.select`, ported from oeselect
  1.4.1 with the `OE` prefixes dropped (`OESelection` is `Selection`,
  `OESelect` is `Select`, `OEResidueSelector` is `ResidueSelector`,
  `OEHasResidueName` is `HasResidueName`, `OEHasAtomNameAdvanced` is
  `HasAtomName`). Python functions and methods are snake_case. `PredicateType`
  members are spelled as in C++ and now include `CAPPING`. `EvaluateSelection`
  and `CountSelection` are removed, because `select` and `count` do the same.
  The OEChem tags the tagger writes on atoms are renamed from `OESel_*` to
  `vallis_select_*`, which matters to code that reads them by name. The
  helper that returns an `OEAtomBondSet` to Python checks the SWIG type name
  of the object it wraps. Parse failures raise `ValueError`.
- `select`: `xor` combines its operands. Before, `A xor B` selected what `B`
  selects, and a chain of `xor`s selected its last operand (oeselect's fix
  a9c6fc8, which landed after the port's baseline).
- `mol_doctor check --annotate` writes the annotated file atomically, through a
  temporary file renamed into place, and replaces a symlink at its path
  instead of writing through it. A failure while annotating keeps the report
  written so far, and an annotation write error no longer drops report lines
  still in the buffer. The target's directory must be writable, because the
  temporary file is created beside it. Replacing the file gives it a new
  inode, so hard links to the old file and its owner are not kept.
- The summary table prints whole metric values below 1e15 in full instead of
  rounding them to six significant digits, and larger ones in exponent form. A
  metric that is not a finite number prints `n/a` instead of stopping the run.
- When a molecule's result cannot be recorded because it holds text that is
  not valid UTF-8, `mol_doctor check` says so instead of printing the JSON
  library's raw message.
- `vallis.chem.MolHealth.view.show_3d` accepts a retry with the same entry name
  after a failed add.
- `make_cli` rejects a default suite that is missing from the suite table with
  a clear message.
- SWIG argument conversion raises `TypeError` for an OpenEye object whose
  `this` is not a SWIG pointer, instead of crashing the interpreter.
- `VALLIS_MOLIO_REGISTER_FORMAT` can be used more than once in one translation
  unit.
- `make_cli` rejects a bare string for `default_suites`.
- `check_wheel.py manifest` reports an unreadable wheel, a non-UTF-8
  `entry_points.txt` and unexpected files under `vallis/chem/_sdk/`.
- The grid-returning SWIG wrapper raises `TypeError` for a `this` that is not
  a SWIG pointer, or is a SWIG pointer of another type, and a missing `this`
  raises `AttributeError` instead of `SystemError`.
- A cached extension load sets the module as an attribute of the `vallis.chem`
  package, so `vallis.chem._MolIO_ext` no longer raises `AttributeError`.
- Wheel builds no longer write into the checkout's `python/vallis/chem/`
  directory.

## 0.1.0

First release of vallis-chem. It is a fresh import of two projects, without
their histories:

- oeio 0.7.6 (commit 9bfde6c) becomes the `MolIO` module, `vallis.chem.MolIO`
  in Python and `Vallis::MolIO` in C++.
- oehealth 0.4.0 (commit 31aa4dc), its framework, generic checks and ligand
  checks, becomes the `MolHealth` module, `vallis.chem.MolHealth` and
  `Vallis::MolHealth`. The protein checks and protein suites moved to
  vallis-bio.

Changes from the sources:

- One shared library, `libvallis_chem`, replaces `liboeio.a` and
  `liboehealth.a`, and OpenEye is linked as shared libraries from the
  `openeye-toolkits` wheel. One SWIG extension per module
  (`_MolIO_ext`, `_MolHealth_ext`) is written beside it.
- Public headers moved to `vallis/chem/MolIO/` and `vallis/chem/MolHealth/`;
  header guards, macros and CMake options use the `VALLIS_MOLIO_*`,
  `VALLIS_MOLHEALTH_*` and `VALLIS_CHEM_*` prefixes; the version macros are
  `VALLIS_CHEM_VERSION_*`, defined once in `vallis/chem/MolIO/version.h`.
- The format plugin entry-point group is `vallis.chem.MolIO.plugins`.
- mmCIF private categories are named `_vallis_*`. The `_oeio_*` categories
  written by oeio 0.7.x are not read: such a file still reads, but the data
  those categories carried is not restored.
- The command line is `mol_doctor` (`check` and `list`), built from tables of
  suites and assessments so that vallis-bio can add `structure_doctor`. Its
  default suite is `ligand_geometry`. It no longer offers
  `--completeness-severity`, which only the missing-atom and chain-break
  checks in vallis-bio read; `make_cli(..., completeness_option=True)` adds
  it, as `structure_doctor` does.
- The package provides `vallis.chem.get_include()`, `get_swig_dir()`,
  `get_cmake_dir()` and `get_library_dir()`, and every build stages an SDK for
  downstream libraries.
- The JSON report's version key `oehealth_version` is now `health_version`,
  and the annotation tags `oehealth_severity` and `oehealth_codes` are now
  `health_severity` and `health_codes`. The report's `schema_version` is now 3
  (oehealth wrote 2 with the old keys), so readers can tell the layouts apart.
  Tools that read reports or annotated files written by oehealth must look for
  the new names.
- The Allen table's PDF check reads `VALLIS_MOLHEALTH_ALLEN_PDF` instead of
  `OEHEALTH_ALLEN_PDF`.
- Decision records of oehealth whose subject is the framework, the generic
  checks or the ligand checks are in `docs/hyperpowers/decisions/`.
- Versions are managed with vrzn (`vrzn.toml`).
- Wheels ship `vallis/chem/` with the extensions, `libvallis_chem` and the SDK,
  use relative search paths only, and are checked by `scripts/check_wheel.py`.
