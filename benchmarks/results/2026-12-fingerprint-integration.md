# Fingerprint integration benchmark results

## oefp 0.3.0 baseline

Measured with `benchmarks/fingerprint/oefp_baseline.py --runs 3`; each figure is
the median of 3 runs. This is the baseline that Task 26 compares vallis-chem
against, on the same dataset, prefixes and machine.

| Measure | Wall s (median) | CPU s (median) | Molecules | Runs |
|---|---:|---:|---:|---:|
| `parse_only` | 3.153 | 3.120 | 100,000 | 3 |
| `file_to_morgan2048_batch` | 12.213 | 12.158 | 100,000 | 3 |
| `morgan2048_from_molecules` | 8.248 | 8.226 | 100,000 | 3 |
| `morgan2048_pdist_jaccard_threads1` | 6.367 | 6.347 | 10,000 | 3 |
| `morgan2048_cdist_jaccard_threads1` | 12.795 | 12.760 | 1,000 | 3 |
| `morgan2048_pdist_jaccard_threads0` | 0.674 | 8.407 | 10,000 | 3 |
| `morgan2048_cdist_jaccard_threads0` | 1.398 | 17.377 | 1,000 | 3 |
| `mordred_batch_build` | 102.736 | 754.052 | 200 | 3 |
| `mordred_pdist_euclidean_threads1` | 0.430 | 0.428 | 200 | 3 |
| `mordred_cdist_euclidean_threads1` | 0.864 | 0.861 | 200 | 3 |
| `mordred_pdist_euclidean_threads0` | 0.079 | 0.485 | 200 | 3 |
| `mordred_cdist_euclidean_threads0` | 0.162 | 0.990 | 200 | 3 |
| `rdkit_batch_build` | 18.254 | 132.299 | 200 | 3 |
| `rdkit_pdist_euclidean_threads1` | 0.059 | 0.059 | 200 | 3 |
| `rdkit_cdist_euclidean_threads1` | 0.118 | 0.118 | 200 | 3 |
| `rdkit_pdist_euclidean_threads0` | 0.011 | 0.071 | 200 | 3 |
| `rdkit_cdist_euclidean_threads0` | 0.021 | 0.141 | 200 | 3 |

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
  1,000 molecules against all 100,000. Descriptor `pdist` and `cdist` cover the
  first 200 molecules against themselves.
- `*_batch_build`: `DescriptorCalculator.calculate_batch` on the prefix, with
  oefp's default internal threading (14 cores here; CPU/wall is about 7).
- `parse_only`, `file_to_morgan2048_batch` and `morgan2048_from_molecules` run
  single-threaded (CPU equals wall): oefp's Python-side read loop and
  `from_molecules` did not use multiple threads.

### Environment

- Machine: Apple M3 Max, 14 cores, arm64
- OS: macOS 26.7.3 (Darwin 25.6.0)
- Date: 2026-12-17
- oefp: 0.3.0 at commit df00397 (venv `oefp-df00397/.venv`), Python 3.12.16
- OpenEye toolkits 2026.1.0 (`oechem` 20260726), RDKit 2026.9.3, NumPy 2.5.5
- vallis-chem commit: 3c92eb6 (branch `fingerprint-integration`; the benchmark
  script and this file are added on top of it)
- Dataset: first 100,000 records of ChEMBL 37 SDF, SHA-256
  `1cf0f89e45f245821a6ffcc3185a61737e8e432c7f422edab62130bb6835d411`
  (see `benchmarks/fingerprint/dataset.md`)

### Prefix rule

Measures always use the first N records in file order: 100,000 for parsing and
Morgan builds, 10,000 for Morgan `pdist`, 1,000 queries for Morgan `cdist`, and
200 for Mordred and RDKit (build, `pdist`, `cdist`). Task 26 must use exactly
the same prefixes and the same measure definitions.

The descriptor prefixes are 200 because larger ones did not finish: the oefp
RDKit batch on the first 400 records ran for about seven minutes without
finishing (200 take about 20 s), and a 3-run Mordred measure on the first 500
records had not finished after 37 minutes (about 17 minutes expected). A slow
molecule among records 201-500 is suspected but was not isolated. The full
invocation takes about 30 minutes.
