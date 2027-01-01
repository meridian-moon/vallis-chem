# Distance and clustering benchmark results

## vallis-chem against oecluster 5.30.0

Every case is within the limit of 5% slower. The slowest is `leiden-matrix`, at
1.010 times oecluster's time. `k_medoids-matrix` was 5.6% slower at first and
was fixed (see below). The table is one pass over all cases on the build with
the fix. Within a case, the slowest call of a library took at most 1.27 times as
long as its fastest.

Each library ran in its own process with 8 threads and the same inputs. After one
discarded call each, the two took turns, call by call. The ratio is vallis-chem's
median over oecluster's, so below 1 vallis-chem is faster. Load is the one-minute
load average when the case started. For every case the two libraries returned the
same result: fingerprint distances, labels and other integers are identical, other
floating-point values agree within a relative 1e-12, and ROCS scores within 1e-6.

| Case | Items | oecluster (s) | vallis-chem (s) | Ratio | Calls | Load |
|---|---:|---:|---:|---:|---:|---:|
| `pdist-fingerprint` | 10,000 | 0.229 | 0.214 | 0.938 | 7 | 5.2 |
| `pdist-descriptor` | 10,000 | 0.460 | 0.389 | 0.846 | 7 | 5.2 |
| `pdist-mcs` | 100 | 0.916 | 0.919 | 1.003 | 7 | 6.1 |
| `pdist-rocs` | 12 | 1.698 | 1.685 | 0.992 | 7 | 6.4 |
| `pdist-rmsd` | 400 | 1.102 | 1.101 | 1.000 | 7 | 5.4 |
| `butina-matrix` | 25,000 | 0.249 | 0.244 | 0.981 | 7 | 6.9 |
| `butina-comparison` | 10,000 | 0.564 | 0.544 | 0.964 | 7 | 6.6 |
| `dbscan-matrix` | 25,000 | 0.240 | 0.236 | 0.986 | 7 | 7.3 |
| `dbscan-comparison` | 10,000 | 0.559 | 0.539 | 0.964 | 7 | 7.6 |
| `hdbscan-matrix` | 8,000 | 0.182 | 0.181 | 0.996 | 7 | 8.0 |
| `hdbscan-comparison` | 5,000 | 0.205 | 0.197 | 0.959 | 7 | 8.0 |
| `agglomerative-matrix` | 8,000 | 0.173 | 0.166 | 0.957 | 7 | 7.6 |
| `agglomerative-comparison` | 5,000 | 0.163 | 0.148 | 0.910 | 7 | 7.2 |
| `agglomerative-average-matrix` | 5,000 | 0.206 | 0.199 | 0.968 | 7 | 7.2 |
| `k_medoids-matrix` | 2,500 | 0.375 | 0.369 | 0.984 | 7 | 6.9 |
| `k_medoids-comparison` | 1,000 | 1.564 | 1.551 | 0.992 | 7 | 6.7 |
| `sphere_exclusion-matrix` | 28,000 | 0.210 | 0.198 | 0.940 | 7 | 6.6 |
| `sphere_exclusion-comparison` | 10,000 | 0.611 | 0.571 | 0.935 | 7 | 6.7 |
| `jarvis_patrick-matrix` | 20,000 | 0.261 | 0.262 | 1.005 | 7 | 6.7 |
| `jarvis_patrick-comparison` | 10,000 | 0.578 | 0.555 | 0.960 | 7 | 6.7 |
| `leiden-matrix` | 15,000 | 0.240 | 0.242 | 1.010 | 7 | 6.5 |
| `leiden-comparison` | 10,000 | 0.609 | 0.584 | 0.959 | 7 | 6.5 |
| `bitbirch` | 30,000 | 0.236 | 0.227 | 0.962 | 7 | 7.6 |
| `bitbirch_recluster` | 30,000 | 0.355 | 0.347 | 0.979 | 7 | 7.1 |
| `bitbirch_refine` | 30,000 | 0.239 | 0.229 | 0.956 | 7 | 7.3 |
| `murcko` | 15,000 | 0.213 | 0.183 | 0.861 | 7 | 7.8 |

Earlier passes, all on the build with the fix:

- A full pass ran at load averages of 14 to 24. In it, the calls of the HDBSCAN
  and agglomerative cases spread by up to 2.4 times.
- `agglomerative-average-matrix` gave 1.138 in that pass, which the protocol
  counts as a miss. It was not profiled, because every later measurement of it
  was below 1: 0.945, 0.943, 0.973, and 0.968 in the table.
- `hdbscan-comparison` gave 0.978 to 1.031 with 21 calls.
- With 101 calls each, the five HDBSCAN and agglomerative cases gave 0.915 to
  0.989. The highest upper end of their 95% bootstrap ranges was 0.996.

The table's pass ran later, on a quieter machine. That its result would stand
was decided before it ran.

### `k_medoids-matrix`: 5.6% slower, fixed

Before the fix the ratio was 1.058 with 7 calls and 1.056 with 21. A profile
(macOS `sample`) has the time in the loops that read one distance per pair from
the matrix, in the BUILD initialization and the swap passes. `dense_distance`
found each value with `pair_to_condensed_unchecked`, whose formula cannot
overflow for any number of items but takes a halving, a parity test and a select
more than oecluster's.

A matrix in memory cannot have enough items for a shorter formula to overflow, so
`dense_distance` now uses one. It reads the same values. The case then took 0.985
times oecluster's time (21 calls, in a repeat after the earlier full pass).

The access path alone was timed by two throwaway programs, which are not in the
repository. Each reads every ordered pair of a matrix in a loop on one thread, as
`knn_graph`, sphere exclusion and the core distances do, and takes the median of
21 alternating timings. The values are vallis-chem's time over oecluster's. There
is one run before the fix. After it, program A ran three times and program B
once.

| Program | Items | Before the fix | After the fix |
|---|---:|---:|---:|
| A | 2,500 | 1.054 | 0.964 to 0.977 |
| A | 12,000 | 1.119 | 0.981 to 0.991 |
| B | 2,000 | not recorded | 0.960 |
| B | 12,000 | not recorded | 0.980 |

### Environment and command

Apple M3 Max, 14 cores, 36 GB, macOS 26.7.3. Before the work started, at 09:22,
`uptime` showed load averages of 3.68, 3.67 and 3.77. Python 3.12.16, NumPy
2.5.5, OpenEye Toolkits 2026.1.0. oecluster 5.30.0 (commit 186b2e2) with oefp
0.3.0, and vallis-chem 0.10.0 with this branch's `distance` and `cluster` as a
wheel from `scripts/build_python.py`, all built with `CMAKE_BUILD_TYPE=Release`
(`-O3 -DNDEBUG`). Measured on 2026-12-30: the table from 11:28 to 11:32, the
earlier passes from 10:12 to 10:35 and from 11:19 to 11:22. The inputs are those
of the baseline below.

```bash
<vallis-env>/bin/python benchmarks/cluster/bench_against_oecluster.py \
  --oecluster <oecluster-env>/bin/python --vallis <vallis-env>/bin/python \
  --sdf <path to the 100k SDF> 2>/dev/null
```

`--case` picks cases and `--runs` sets the number of calls: 7 for the table, and
7, 21 or 101 in the earlier passes.

## oecluster 5.30.0 baseline

A first record of oecluster's speed, taken before the port into `distance` and
`cluster`. The machine was busy with other work, so use these figures to size
the cases, not to judge the port: the port is judged by measuring both
libraries again in alternation, above.

Each row is the median of 7 calls after a discarded one, with 8 threads. Load
is the one-minute load average when the case started.

| Case | Items | Median (s) | Fastest (s) | Slowest (s) | Load |
|---|---:|---:|---:|---:|---:|
| `pdist-fingerprint` | 10,000 | 0.260 | 0.255 | 0.267 | 36.9 |
| `pdist-descriptor` | 10,000 | 0.500 | 0.483 | 0.518 | 36.9 |
| `pdist-mcs` | 100 | 1.048 | 1.002 | 1.315 | 36.2 |
| `pdist-rocs` | 12 | 1.742 | 1.739 | 1.766 | 38.1 |
| `pdist-rmsd` | 400 | 1.206 | 1.177 | 1.259 | 33.4 |
| `butina-matrix` | 25,000 | 0.274 | 0.271 | 0.275 | 31.8 |
| `butina-comparison` | 10,000 | 0.604 | 0.581 | 0.611 | 30.4 |
| `dbscan-matrix` | 25,000 | 0.254 | 0.252 | 0.257 | 29.7 |
| `dbscan-comparison` | 10,000 | 0.613 | 0.583 | 0.618 | 28.3 |
| `hdbscan-matrix` | 8,000 | 0.354 | 0.296 | 0.496 | 27.3 |
| `hdbscan-comparison` | 5,000 | 0.462 | 0.360 | 0.578 | 27.3 |
| `agglomerative-matrix` | 8,000 | 0.312 | 0.197 | 0.379 | 26.2 |
| `agglomerative-comparison` | 5,000 | 0.377 | 0.249 | 0.444 | 26.7 |
| `agglomerative-average-matrix` | 5,000 | 0.327 | 0.274 | 0.425 | 25.2 |
| `k_medoids-matrix` | 2,500 | 0.394 | 0.388 | 0.397 | 25.2 |
| `k_medoids-comparison` | 1,000 | 1.661 | 1.654 | 1.666 | 25.3 |
| `sphere_exclusion-matrix` | 28,000 | 0.222 | 0.217 | 0.224 | 23.4 |
| `sphere_exclusion-comparison` | 10,000 | 0.658 | 0.635 | 1.457 | 22.6 |
| `jarvis_patrick-matrix` | 20,000 | 0.301 | 0.285 | 0.309 | 23.5 |
| `jarvis_patrick-comparison` | 10,000 | 0.645 | 0.634 | 0.658 | 24.0 |
| `leiden-matrix` | 15,000 | 0.272 | 0.258 | 0.279 | 24.9 |
| `leiden-comparison` | 10,000 | 0.675 | 0.664 | 0.681 | 25.6 |
| `bitbirch` | 30,000 | 0.276 | 0.256 | 0.301 | 26.5 |
| `bitbirch_recluster` | 30,000 | 0.385 | 0.381 | 0.444 | 25.8 |
| `bitbirch_refine` | 30,000 | 0.261 | 0.250 | 0.281 | 27.1 |
| `murcko` | 15,000 | 0.234 | 0.227 | 0.244 | 25.5 |

What is timed:

- `pdist-*` is `pdist(items, name)`, which includes building the comparison:
  fingerprints, descriptors, or ROCS's overlay of each molecule on itself.
- `*-matrix` clusters a finished Morgan Tanimoto matrix, whose computation is
  not timed.
- `*-comparison` clusters molecules without a matrix, so it includes their
  fingerprints. Of the agglomerative linkages only single has this form.
- `bitbirch*` takes a batch of 2048-bit Morgan fingerprints and `murcko` takes
  molecules. Neither has a second form.

Inputs, none of whose preparation is timed:

- Fingerprint, descriptor and clustering cases take the first records of the
  dataset in `benchmarks/fingerprint/dataset.md`.
- `pdist-mcs` takes the first molecules of `tests/data/cluster/molecules.smi`.
  60 molecules from the start of ChEMBL took 14 seconds.
- `pdist-rocs` takes the first molecules of `tests/data/cluster/conformers.sdf`,
  up to 5 conformers each. Its time falls little with more threads at this
  size: 15 molecules took 1.8 s with 1 thread and 1.9 s with 8.
- `pdist-rmsd` takes 400 poses of one molecule, made from its 5 conformers with
  seeded noise.
- MCS and ROCS use a `chunk_size` of 32 and 8 pairs. At the default of 256 their
  few pairs would fill too few chunks to use 8 threads.

Environment: Apple M3 Max, 14 cores, 36 GB, macOS 26.7.3; Python 3.12.16, NumPy
2.5.5, OpenEye Toolkits 2026.1.0; oecluster at commit 186b2e2 and oefp 0.3.0,
both built with `CMAKE_BUILD_TYPE=Release`. Measured on 2026-12-27, 21:19 to
21:21, with the script as it was in commit c3f3e44, which timed one library:

```bash
<oecluster-env>/bin/python benchmarks/cluster/bench_against_oecluster.py \
  --library oecluster --case all --runs 7 --sdf <path to the 100k SDF> 2>/dev/null
```
