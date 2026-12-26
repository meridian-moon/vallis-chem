# Fingerprint benchmark dataset

The fingerprint benchmarks use the first 100,000 records of the ChEMBL 37 SDF
release. The SDF files are never committed.

- Source: https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_37.sdf.gz
  (`latest` pointed at release 37, file dated 2026-05-29, 888 MB).
- Dataset: `/Users/johnss51/Data/benchmarks/chembl/chembl_37_first100k.sdf`
  (256,803,402 bytes, 100,000 records).
- SHA-256: `1cf0f89e45f245821a6ffcc3185a61737e8e432c7f422edab62130bb6835d411`
- The downloaded `.gz` was not kept: the extraction below streams it and stops
  after the 100,000th record.
- Smoke-test prefix: `/Users/johnss51/Data/benchmarks/chembl/chembl_37_first1k.sdf`
  (first 1,000 records of the dataset, made with the same awk program and 1000).

## Extraction

```bash
curl -sL https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_37.sdf.gz \
  | gunzip -c \
  | awk '{print} /^\$\$\$\$/ {n++; if (n==100000) exit}' \
  > chembl_37_first100k.sdf
```

Record count check: `grep -c '^\$\$\$\$' chembl_37_first100k.sdf` prints `100000`.
(`gunzip` reports a broken pipe once `awk` exits; that is expected.) If `latest`
has moved past release 37, download `.../ChEMBLdb/releases/chembl_37/chembl_37.sdf.gz`
instead and compare the SHA-256.

## Measurement prefixes

Descriptor builds are far slower than fingerprint builds, so some measures run
on a fixed prefix of the dataset, always the first N records in file order:

| Measure | Records |
|---|---|
| Parse-only, file to Morgan-2048 build, Morgan-2048 build from molecules | 100,000 |
| Fingerprint `pdist` | first 10,000 |
| Fingerprint `cdist` | first 1,000 queries against all 100,000 |
| Mordred and RDKit descriptor builds | first 240 |
| RDKit descriptor `pdist` | first 10,000 minus the 14 skip-list records (9,986) |
| RDKit descriptor `cdist` | first 1,000 rows of that batch against the whole batch |
| Mordred `pdist`, `cdist` | not measured (see below) |

Descriptor builds are limited by one molecule. Record index 244 (0-based,
CHEMBL439119, 84 heavy atoms) hangs both the oefp RDKit and Mordred
calculators: a single-molecule call made no progress for 15 minutes and was
killed. Any batch that reaches it never finishes, which is what stalled the
earlier 400- and 500-record runs. The descriptor prefix is therefore the first
240 records, always stopping below index 244, so the build rows need no skip
list. Only the descriptor distance batch skips records (see below).

vallis-chem carried the same descriptor code and hung on the same molecule until
0.5.0, which computes it. The prefix stays at 240 records and the skip list keeps
its 14 records, because recorded results use them and oefp still needs both.

Per-molecule cost (oefp 0.3.0, one molecule per call, first 2,000 records,
60 s limit; scratch script and raw TSVs are not in the repo). The RDKit and
Mordred runs behind this table went at the same time, so each one's times
include the other's load:

| | Median | p95 | Max | Over 10 s | Timed out at 60 s |
|---|---:|---:|---:|---:|---:|
| RDKit | 0.051 s | 2.2 s | 60 s (limit) | 34 | 2 (index 244, 1528) |
| Mordred | 0.27 s | 11.7 s | 60 s (limit) | 114 | 34 |

Cost grows steeply with size. Almost all molecules over 10 s have 160 to 460
heavy atoms (macrocycles and peptides); the only small one is index 244. Excluding
the molecules over 10 s or timing out, the mean falls from 0.66 to 0.33 s per
molecule for RDKit and from 2.8 to 0.85 s for Mordred, so the cost is a heavy
tail rather than a general slowness. Besides index 244, the RDKit timeout at
index 1528 (CHEMBL606169, 457 heavy atoms) and the Mordred timeouts are slow
molecules, not shown to hang: Mordred index 80 (CHEMBL438541, 325 heavy atoms)
finished in 78 s with a 15 minute limit, and RDKit finishes index 80 in 15 s.
Index 1528 was not retried with a longer limit.

Mordred timeouts (60 s) by index (ChEMBL ID, heavy atoms): 80 (CHEMBL438541,
325), 244 (CHEMBL439119, 84, hangs), 292 (CHEMBL440443, 340), 365
(CHEMBL529226, 299), 570 (CHEMBL526360, 321), 872, 996, 1005, 1057, 1089, 1104,
1124, 1141, 1180, 1213, 1310, 1329, 1349, 1385, 1402, 1427, 1442, 1458, 1460,
1464, 1509, 1528, 1534, 1650, 1740, 1753, 1828, 1927, 1930.

On the 240-record prefix a single-threaded descriptor run costs about 695 s
for Mordred and 129 s for RDKit (sums of the per-molecule times, with index 80
counted at its measured 78 s for Mordred). These sums, and the per-molecule
costs above, come from a Debug build of oefp; in Release, vallis-chem takes
42.4 s and 8.8 s (`benchmarks/results/2026-12-fingerprint-integration.md`).
Descriptor builds on all 100,000 records are not attempted.

oefp's descriptor batch build uses its default threading (all 14 cores; CPU time
over wall time is about 8.5). Those rows are what oefp does by default; they
are not a scaling baseline. The vallis-chem thread-scaling comparison (spec:
Mordred and RDKit at least 5x faster at 8 threads than at 1) needs at least 16
chunks: with the default `BuildOptions.chunk_size` of 256 that means 4,096
records, which the hang at index 244 rules out, so it runs on the same 240
records with `chunk_size` 8 (30 chunks), and the chunk size is recorded with the
result. The slowest molecule bounds the speed-up (Mordred index 80 at about 78 s
against 695 s in total). For RDKit the same bound makes the threading ceiling
about 8x (index 80 at 15 s against 129 s in total).

The SHA-256 of the smoke prefix `chembl_37_first1k.sdf` is
`27fefb6b5bfd94831f3c80e63309b0a92f6bb56ecc01242d0f7d4755ebeb8d37`.

## RDKit descriptor skip list

Descriptor distances need a descriptor batch of the first 10,000 records, which
the hang at index 244 and other very slow molecules rule out unless they are
excluded. `descriptor_skip.tsv` lists every record among the first 10,000 whose
single-molecule RDKit descriptor computation (oefp 0.3.0) took more than 30 s or
failed. It was built by `build_skip_list.py` (one molecule per call in a worker
that is killed on timeout, 8 workers at once, 346 s wall), and is the fixed
exclusion set for the benchmarks, including Task 26. Timings near the 30 s limit
depend on load, which is why the list is recorded instead of recomputed.

vallis-chem 0.5.0 finishes every one of these records with RDKit, and all but
index 4592 with Mordred, within the same 30 s limit. Seconds per molecule for
all columns of a source, in a Release build with one process per molecule and
source and four at once; "before" is the same build without the ring search fix:

| Index | RDKit | RDKit before | Mordred | Mordred before |
|---:|---:|---:|---:|---:|
| 244 | 0.04 | over 30 | 0.47 | over 30 |
| 1124 | 3.0 | 3.1 | 16.4 | 17.6 |
| 1509 | 1.9 | 3.3 | 10.3 | 10.3 |
| 1528 | 4.5 | over 30 | 25.7 | over 30 |
| 1930 | 0.69 | 1.9 | 3.8 | 4.9 |
| 2109 | 2.5 | 5.8 | 14.1 | 17.4 |
| 2248 | 0.04 | over 30 | 1.4 | over 30 |
| 2249 | 0.03 | over 30 | 1.4 | over 30 |
| 2300 | 0.03 | over 30 | 1.4 | over 30 |
| 2332 | 0.04 | over 30 | 1.6 | over 30 |
| 2402 | 0.04 | over 30 | 1.6 | over 30 |
| 2648 | 0.04 | over 30 | 0.43 | over 30 |
| 2967 | 0.75 | 8.2 | 4.0 | 11.3 |
| 4592 | 7.1 | 7.0 | over 30 (41 alone) | over 30 |

| Index (0-based) | ChEMBL ID |
|---:|---|
| 244 | CHEMBL439119 |
| 1124 | CHEMBL559353 |
| 1509 | CHEMBL1085459 |
| 1528 | CHEMBL606169 |
| 1930 | CHEMBL604989 |
| 2109 | CHEMBL1099238 |
| 2248 | CHEMBL1185343 |
| 2249 | CHEMBL1185344 |
| 2300 | CHEMBL1185285 |
| 2332 | CHEMBL1185860 |
| 2402 | CHEMBL1185048 |
| 2648 | CHEMBL410784 |
| 2967 | CHEMBL1207478 |
| 4592 | CHEMBL3143741 |

The 240-record Mordred and RDKit build rows are unchanged: they are the build
baseline. Mordred distance rows were dropped: a Mordred batch of 10,000 records
is impractical (34 of the first 2,000 records time out at 60 s), and distances on
240 Mordred records are not the distance baseline.
