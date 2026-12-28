# Distance and clustering benchmark results

## oecluster 5.30.0 baseline

A first record of oecluster's speed, taken before the port into `distance` and
`cluster`. The machine was busy with other work, so use these figures to size
the cases, not to judge the port: the port is judged by measuring both
libraries again in alternation.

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
21:21.

```bash
<oecluster-env>/bin/python benchmarks/cluster/bench_against_oecluster.py \
  --library oecluster --case all --runs 7 --sdf <path to the 100k SDF> 2>/dev/null
```
