# Distance and clustering benchmark results

## vallis-chem against oecluster 5.30.0

Every case is within the limit of 5% slower. The slowest is `hdbscan-comparison`,
at 1.031 times oecluster's time. `k_medoids-matrix` was 5.6% slower at first and
was fixed (see below); the table is from the build with the fix.

Each library ran in its own process with 8 threads and the same inputs. After one
discarded call each, the two took turns, call by call. The ratio is vallis-chem's
median over oecluster's, so below 1 vallis-chem is faster. Load is the one-minute
load average when the case started. For every case the two libraries returned the
same result: fingerprint distances, labels and other integers are identical, other
floating-point values agree within a relative 1e-12, and ROCS scores within 1e-6.

| Case | Items | oecluster (s) | vallis-chem (s) | Ratio | Calls | Load |
|---|---:|---:|---:|---:|---:|---:|
| `pdist-fingerprint` | 10,000 | 0.240 | 0.227 | 0.945 | 7 | 14.5 |
| `pdist-descriptor` | 10,000 | 0.474 | 0.407 | 0.858 | 7 | 15.4 |
| `pdist-mcs` | 100 | 0.994 | 0.988 | 0.994 | 7 | 15.5 |
| `pdist-rocs` | 12 | 1.752 | 1.773 | 1.012 | 7 | 15.3 |
| `pdist-rmsd` | 400 | 1.353 | 1.378 | 1.019 | 7 | 14.4 |
| `butina-matrix` | 25,000 | 0.292 | 0.282 | 0.963 | 7 | 23.2 |
| `butina-comparison` | 10,000 | 0.684 | 0.656 | 0.959 | 7 | 23.7 |
| `dbscan-matrix` | 25,000 | 0.282 | 0.280 | 0.994 | 7 | 22.4 |
| `dbscan-comparison` | 10,000 | 0.684 | 0.657 | 0.961 | 7 | 22.4 |
| `hdbscan-matrix` | 8,000 | 0.258 | 0.256 | 0.992 | 21 | 7.9 |
| `hdbscan-comparison` | 5,000 | 0.292 | 0.302 | 1.031 | 21 | 8.0 |
| `agglomerative-matrix` | 8,000 | 0.205 | 0.197 | 0.960 | 21 | 8.8 |
| `agglomerative-comparison` | 5,000 | 0.205 | 0.202 | 0.987 | 21 | 8.7 |
| `agglomerative-average-matrix` | 5,000 | 0.257 | 0.242 | 0.943 | 21 | 9.0 |
| `k_medoids-matrix` | 2,500 | 0.385 | 0.379 | 0.985 | 21 | 7.3 |
| `k_medoids-comparison` | 1,000 | 1.652 | 1.634 | 0.989 | 7 | 20.6 |
| `sphere_exclusion-matrix` | 28,000 | 0.221 | 0.207 | 0.939 | 7 | 19.4 |
| `sphere_exclusion-comparison` | 10,000 | 0.699 | 0.666 | 0.952 | 7 | 18.7 |
| `jarvis_patrick-matrix` | 20,000 | 0.336 | 0.340 | 1.013 | 7 | 18.2 |
| `jarvis_patrick-comparison` | 10,000 | 0.687 | 0.652 | 0.950 | 7 | 18.4 |
| `leiden-matrix` | 15,000 | 0.282 | 0.276 | 0.980 | 7 | 19.0 |
| `leiden-comparison` | 10,000 | 0.633 | 0.604 | 0.954 | 7 | 18.8 |
| `bitbirch` | 30,000 | 0.251 | 0.246 | 0.983 | 7 | 18.2 |
| `bitbirch_recluster` | 30,000 | 0.372 | 0.369 | 0.992 | 7 | 16.9 |
| `bitbirch_refine` | 30,000 | 0.275 | 0.262 | 0.951 | 7 | 14.8 |
| `murcko` | 15,000 | 0.226 | 0.191 | 0.843 | 7 | 14.8 |

Cases measured more than once:

- Another session was running tests on the machine at the time of the first pass
  over the final build. In six cases, the HDBSCAN and agglomerative ones and
  `k_medoids-matrix`, the slowest call of a library took 1.5 to 4.3 times as long
  as its fastest. `agglomerative-average-matrix` came out at 1.138. All six were
  measured again with 21 calls and gave 0.945 to 0.992.
- The load was still uneven, so the five HDBSCAN and agglomerative cases were
  measured once more with 21 calls. The table has this last measurement, 0.943 to
  1.031. Their slowest call still took 1.2 to 2.0 times as long as their fastest.

### `k_medoids-matrix`: 5.6% slower, fixed

Before the fix the ratio was 1.058 with 7 calls and 1.056 with 21. A profile
(macOS `sample`) has the time in the loops that read one distance per pair from
the matrix, in the BUILD initialization and the swap passes. `dense_distance`
found each value with `pair_to_condensed_unchecked`, whose formula cannot
overflow for any number of items but takes a halving, a parity test and a select
more than oecluster's.

A matrix in memory cannot have enough items for a shorter formula to overflow, so
`dense_distance` now uses one. It reads the same values. The case then took 0.985
times oecluster's time (21 calls).

The access path alone, every ordered pair of a matrix read in a loop on one
thread, as `knn_graph`, sphere exclusion and the core distances do (median of 21
calls, alternating; the range covers several runs):

| Items | Before the fix | After the fix |
|---:|---:|---:|
| 2,500 | 1.05 to 1.08 | 0.96 to 0.98 |
| 12,000 | 1.07 to 1.15 | 0.98 to 0.99 |

### Environment and command

Apple M3 Max, 14 cores, 36 GB, macOS 26.7.3, with a constant background load of
about 3.7 cores. Python 3.12.16, NumPy 2.5.5, OpenEye Toolkits 2026.1.0.
oecluster 5.30.0 (commit 186b2e2) with oefp 0.3.0, and vallis-chem 0.10.0 with
this branch's `distance` and `cluster` as a wheel from `scripts/build_python.py`,
all built with `CMAKE_BUILD_TYPE=Release` (`-O3 -DNDEBUG`). Measured on
2026-12-30, 10:12 to 10:35. The inputs are those of the baseline below.

```bash
<vallis-env>/bin/python benchmarks/cluster/bench_against_oecluster.py \
  --oecluster <oecluster-env>/bin/python --vallis <vallis-env>/bin/python \
  --sdf <path to the 100k SDF> 2>/dev/null
```

`--case` picks cases and `--runs 21` sets the number of calls for the repeats.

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
