# Fingerprint integration benchmark results

## oefp 0.3.0 baseline

Measured with `benchmarks/fingerprint/oefp_baseline.py --runs 3`; each figure is
the median of 3 runs. This is the baseline that Task 26 compares vallis-chem
against, on the same dataset, prefixes and machine.

| Measure | Wall s (median) | CPU s (median) | Molecules | Runs |
|---|---:|---:|---:|---:|
| `parse_only` | 3.145 | 3.109 | 100,000 | 3 |
| `file_to_morgan2048_batch` | 12.132 | 12.037 | 100,000 | 3 |
| `morgan2048_from_molecules` | 7.835 | 7.757 | 100,000 | 3 |
| `morgan2048_pdist_jaccard_threads1` | 6.265 | 6.219 | 10,000 | 3 |
| `morgan2048_cdist_jaccard_threads1` | 12.592 | 12.464 | 1,000 | 3 |
| `morgan2048_pdist_jaccard_threads0` | 0.654 | 8.410 | 10,000 | 3 |
| `morgan2048_cdist_jaccard_threads0` | 1.341 | 16.782 | 1,000 | 3 |
| `mordred_batch_build` | 103.655 | 859.290 | 240 | 3 |
| `rdkit_batch_build` | 18.237 | 150.418 | 240 | 3 |
| `rdkit_pdist_euclidean_threads1` | 153.921 | 151.215 | 9,986 | 3 |
| `rdkit_cdist_euclidean_threads1` | 29.559 | 29.453 | 1,000 | 3 |
| `rdkit_pdist_euclidean_threads0` | 15.117 | 186.141 | 9,986 | 3 |
| `rdkit_cdist_euclidean_threads0` | 3.433 | 37.171 | 1,000 | 3 |

Wall is elapsed time; CPU is user plus system time of the process over all
threads (CPU well above wall means the measure ran multi-threaded).

Measure definitions:

- `parse_only`: Read every record with OEReadMolecule, no compute
- `file_to_morgan2048_batch`: Read file in Python into a list, then `OEFPBatch.from_molecules` (Morgan r=2, 2048 bits)
- `morgan2048_from_molecules`: `OEFPBatch.from_molecules` on molecules already in memory
- `*_pdist_*` and `*_cdist_*`: `oefp.pdist` and `oefp.cdist` with Jaccard
  (Morgan) or Euclidean (descriptors, `missing="ignore"`). `threads1` is
  `num_threads=1`; `threads0` is `num_threads=0`, oefp's default thread count.
- Morgan `pdist` covers the first 10,000 molecules; Morgan `cdist` is the first
  1,000 molecules against all 100,000. RDKit descriptor `pdist` covers the
  descriptor batch (the first 10,000 records minus the 14 on the skip list,
  9,986 molecules, 49,855,105 pairs); RDKit descriptor `cdist` is its first
  1,000 rows against the whole batch. The batch is built once, untimed, with
  `RDKitDescriptorSource`. Mordred has no distance rows: a Mordred batch of
  that size is out of reach (34 of the first 2,000 records alone exceed 60 s),
  and the 240-record Mordred distances are not a distance baseline, so they
  were dropped.
- `*_batch_build`: `DescriptorCalculator.calculate_batch` on the prefix, with
  oefp's default internal threading (all 14 cores; CPU/wall is 8.6 for Mordred
  and 8.5 for RDKit). These rows are not the thread-scaling baseline: 240
  records are too few chunks for vallis-chem to spread out (see the prefix
  rule), and the wall time is set by a few slow molecules.
- `parse_only`, `file_to_morgan2048_batch` and `morgan2048_from_molecules` run
  single-threaded (CPU equals wall): oefp's Python-side read loop and
  `from_molecules` did not use multiple threads.

### Environment

- Machine: Apple M3 Max, 14 cores, arm64
- OS: macOS 26.7.3 (Darwin 25.6.0)
- Date: 2026-12-18 (descriptor distance rows; the other rows were rerun in the same invocation)
- oefp: 0.3.0 at commit df00397 (venv `oefp-df00397/.venv`), Python 3.12.16
- OpenEye toolkits 2026.1.0 (`oechem` 20260726), RDKit 2026.9.3, NumPy 2.5.5
- vallis-chem commit: 462f96b (branch `fingerprint-integration`; the benchmark
  script and this file are added on top of it)
- Dataset: first 100,000 records of ChEMBL 37 SDF, SHA-256
  `1cf0f89e45f245821a6ffcc3185a61737e8e432c7f422edab62130bb6835d411`
  (see `benchmarks/fingerprint/dataset.md`)

### Prefix rule

Measures always use the first N records in file order: 100,000 for parsing and
Morgan builds, 10,000 for Morgan `pdist`, 1,000 queries for Morgan `cdist`, and
240 for the Mordred and RDKit builds, and the skip-listed RDKit batch above for descriptor `pdist` and `cdist`. Task 26 must use the same
prefixes and measure definitions for the same-dataset comparison against the
rows above.

Why 240: record index 244 (0-based; CHEMBL439119, 84 heavy atoms) hangs both
the RDKit and the Mordred calculator (no result after 15 minutes, single
molecule per call), so no batch that includes it can finish. That is why the
earlier 400- and 500-record runs stalled. Any prefix has to stay below index
244; 240 keeps the first 240 records (indices 0-239). vallis-chem carries the
same descriptor code, so Task 26 must expect the same hang if it goes past
that record. Other very large molecules are slow rather than hung (see
`dataset.md`).

Thread-scaling test (vallis-chem only, spec target: Mordred and RDKit at least
5x faster at 8 threads than at 1): run it on the same 240-record prefix with
`BuildOptions.chunk_size` set to 8 (30 chunks) and record the chunk size beside
the numbers. With the default chunk size of 256 the prefix is a single chunk
and cannot scale; 16 chunks of 256 would need 4,096 records, which the hang at
index 244 rules out. A single-threaded run of the prefix should take about 12
minutes for Mordred (summed per-molecule cost 695 s) and 2 minutes for RDKit
(129 s). The wall time is bounded below by the slowest molecule (index 80,
CHEMBL438541, about 78 s for Mordred, 15 s for RDKit), so 8 threads cannot
beat about 9x for Mordred even with perfect balance; the 5x target is still
reachable. oefp's descriptor rows above are at oefp's own default threading and
are not the scaling baseline.

### Descriptor distance batch

`benchmarks/fingerprint/descriptor_skip.tsv` lists the 14 records among the
first 10,000 whose single-molecule RDKit computation exceeded 30 s (or failed);
Task 26 must use that file (`oefp_baseline.py --skip-records`, default
location) so both sides time the same 9,986 molecules. The list was built with

```bash
<oefp-venv>/bin/python benchmarks/fingerprint/build_skip_list.py \
  --sdf <path to the 100k SDF> --out benchmarks/fingerprint/descriptor_skip.tsv
```

(30 s timeout per molecule, 8 workers, one molecule per call, worker killed on
timeout; 346 s wall). Skipped (index, ChEMBL ID) pairs are in `dataset.md`.

The full invocation takes about 45 minutes. The smoke run on the 1,000-record
prefix (`--runs 1`) takes about 4.5 minutes.
