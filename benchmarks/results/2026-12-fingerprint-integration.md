# Fingerprint integration benchmark results

## vallis-chem against the spec's targets

Every figure is the median of 3 runs on the dataset, prefixes and machine of
the oefp baseline below. The descriptor build rows were measured again after
the build pipeline's reader window was widened (commit f14ceed, see "Reader
window change" below). The oefp-relative rows (file to Morgan at 1 thread,
`pdist` and `cdist`) were measured again from f14ceed against a Release build
of oefp df00397, back to back with it (see "oefp comparison: Release against
Release" below). Every other row is from commit 0d6d1fe.

| Measure | Target | Measured | Result |
|---|---|---|---|
| File to Morgan-2048 batch, 1 thread | at least as fast as oefp's path (Release oefp: 5.071 s) | 3.143 s (`from_reader`, 1 worker), 0.62x oefp's time | met |
| File to Morgan-2048 batch, 1/2/4/8 threads, with and without `ReaderConfig.num_threads` | best setting at least 80% of the parse-only ceiling (3.035 s) | best 3.041 s (2 workers), 99.8% | met |
| File to Mordred `descriptor::Batch`, 8 threads against 1 | at least 5x | 42.087 s against 7.434 s, 5.66x (`chunk_size` 8, 240 records; 4.76x before the window change) | met |
| File to RDKit `descriptor::Batch`, 8 threads against 1 | at least 5x | 8.575 s against 1.566 s, 5.48x (`chunk_size` 8, 240 records; 4.87x before the window change) | met |
| `ToArrow` of `fingerprint::Batch`, 100,000 rows against 100 | at most 2x | 5.04 us against 5.05 us, 1.00x | met |
| `ToArrow` of `SparseBatch`, 100,000 rows against 100 | at most 2x | 4.97 us against 4.91 us, 1.01x | met |
| `ToArrow` of `CountBatch`, 100,000 rows against 100 | at most 2x | 5.18 us against 5.12 us, 1.01x | met |
| `ToArrow` of a 100,000-row Mordred batch against a `memcpy` of its validity bytes | at most 2x | 68.1 ms against 3.09 ms, 22.1x | **missed** here; met since by repeated exports, 0.02x (see "Descriptor `ToArrow` with cached export buffers" at the end) |
| Parquet write of that batch against pyarrow writing `pa.table(batch)` | within 10% | 2.052 s against 1.948 s, +5.3% | met |
| `pdist`, `cdist` on fingerprint and descriptor batches | within 5% of oefp | Release against Release, all 8 rows within 5% or faster; the slowest is single-threaded Morgan `pdist`, +2.7% (0.770 s against 0.750 s; -1.3% in a second pass) | met |
| Wheel size | none (reported) | 2,466,419 bytes on main, 6,140,849 bytes here (+3.67 MB) | no target |

**Build types of the oefp comparisons.** The first oefp baseline (Task 3,
"oefp 0.3.0 baseline, Debug build" at the end of this file) came from a
**Debug** build of oefp, while vallis-chem was measured from a Release wheel,
so those comparisons were not like for like. oefp df00397 was then built in
Release and measured again, back to back with vallis-chem. The Release
against Release table below is the oefp comparison of record; the Release
against Debug table ("Superseded: `pdist` and `cdist` against the Debug oefp
baseline") and the "Superseded: Debug against Debug" table are kept for the
record only. The single-threaded descriptor costs in `dataset.md` (695 s for
Mordred and 129 s for RDKit on the prefix) are Debug oefp figures; in Release
vallis-chem takes 42.4 s and 8.8 s.

### oefp comparison: Release against Release

oefp 0.3.0 at commit df00397, built with `CMAKE_BUILD_TYPE=Release`
(`-O3 -DNDEBUG`, from its `CMakeCache.txt` and `flags.make`), against the
vallis-chem Release wheel from f14ceed. oefp ran `oefp_baseline.py`, then
vallis-chem ran `bench_from_reader.py` and `bench_kernels.py`, one after the
other in one session (2026-12-20, 20:21 to 20:28), on the same dataset,
prefixes and machine; each figure is the median of 3 runs. The whole sequence
was then run a second time (20:28 to 20:35) to see how much the margins move
between sessions. The verdict uses pass 1 and holds in both passes.

| Measure | Target | vallis-chem s | oefp s | vallis-chem / oefp | Pass 2: vallis-chem / oefp s | Pass 2 ratio | Result |
|---|---|---:|---:|---:|---:|---:|---|
| File to Morgan-2048, 1 thread (vallis-chem `from_reader_morgan2048_t1_rt0`; oefp `file_to_morgan2048_batch`) | at least as fast as oefp | 3.143 | 5.071 | 0.620 | 3.042 / 5.206 | 0.584 | met |
| `morgan2048_pdist_jaccard_threads1` | within 5% of oefp | 0.770 | 0.750 | 1.027 (+2.7%) | 0.750 / 0.760 | 0.987 | met |
| `morgan2048_cdist_jaccard_threads1` | within 5% of oefp | 1.525 | 1.518 | 1.005 (+0.5%) | 1.506 / 1.508 | 0.999 | met |
| `morgan2048_pdist_jaccard_threads0` | within 5% of oefp | 0.071 | 0.108 | 0.657 | 0.069 / 0.070 | 0.986 | met |
| `morgan2048_cdist_jaccard_threads0` | within 5% of oefp | 0.151 | 0.163 | 0.926 | 0.150 / 0.153 | 0.980 | met |
| `rdkit_pdist_euclidean_threads1` | within 5% of oefp | 19.369 | 19.648 | 0.986 | 19.076 / 21.017 | 0.908 | met |
| `rdkit_cdist_euclidean_threads1` | within 5% of oefp | 3.841 | 4.020 | 0.955 | 3.811 / 4.079 | 0.934 | met |
| `rdkit_pdist_euclidean_threads0` | within 5% of oefp | 1.868 | 2.101 | 0.889 | 1.861 / 2.134 | 0.872 | met |
| `rdkit_cdist_euclidean_threads0` | within 5% of oefp | 0.450 | 0.679 | 0.663 | 0.449 / 0.706 | 0.636 | met |

Rows without a target, for context (pass 1, pass 2 in parentheses):

| Measure | vallis-chem s | oefp s | vallis-chem / oefp |
|---|---:|---:|---:|
| Parse only (`parse_only_oereadmolecule`; oefp `parse_only`) | 3.016 (3.114) | 2.984 (3.116) | 1.011 (0.999) |
| oefp's path in vallis-chem (`file_to_morgan2048_python_read`; oefp `file_to_morgan2048_batch`) | 5.013 (4.915) | 5.071 (5.206) | 0.989 (0.944) |
| Morgan-2048 from molecules, 1 thread (`morgan2048_from_molecules_threads1`; oefp `morgan2048_from_molecules`) | 1.030 (1.026) | 1.107 (1.137) | 0.930 (0.902) |
| Best file to Morgan-2048 setting / parse-only ceiling | 3.064 s, 98.4% (3.000 s, 103.8%) | | |

- In Release the single-threaded Morgan kernels run at the same speed in both
  libraries (within 3% either way), and the descriptor rows are 1% to 34%
  (36% in pass 2) faster in vallis-chem (most in default-threaded `cdist`). The 7.4x to 9.1x
  margins against the Debug baseline were the build type.
- The file-to-Morgan margin is real but smaller than first recorded: 0.62x
  oefp's time (was 0.26x against Debug). It comes from reading in C++ and
  overlapping the read with the fingerprinting, not from faster fingerprints:
  oefp's own path, run through vallis-chem, takes the same time as in oefp.
- The default-threaded Morgan rows take 0.07 to 0.16 s, so a few milliseconds
  of scheduling move them by several percent: oefp's `pdist` took 0.108 s in
  pass 1 and 0.070 s in pass 2. The single-threaded rows are the stable ones.
- oefp's pass 2 `rdkit_pdist_euclidean_threads1` has wall 21.017 s against
  CPU 20.174 s, so something else briefly took the core; the pass 1 figure
  (wall 19.648, CPU 19.621) is the cleaner one.
- No oefp-relative target is missed, so nothing was profiled.

### Environment

- Machine: Apple M3 Max, 14 cores (10 performance, 4 efficiency), 36 GB RAM, arm64
- OS: macOS 26.7.3 (25G342, Darwin 25.6.0)
- Date: 2026-12-20
- vallis-chem commit: 0d6d1fe (branch `fingerprint-integration`; the benchmark
  scripts and this section are committed on top of it and do not change the
  library). The reader window rows, the Morgan rerun and the Release against
  Release oefp comparison are from f14ceed, built and installed the same way.
- Build type: Release (`CMAKE_BUILD_TYPE=Release`, `-O3 -DNDEBUG`), static
  Arrow from `build/arrow-prefix`
- Python 3.12.16, OpenEye Toolkits 2026.1.0 (`oechem` 20260726), pyarrow
  26.0.1, NumPy 2.5.5, RDKit 2026.9.3
- Dataset: first 100,000 records of ChEMBL 37, SHA-256
  `1cf0f89e45f245821a6ffcc3185a61737e8e432c7f422edab62130bb6835d411`
  (`benchmarks/fingerprint/dataset.md`)

How the Release build was made and run: `git archive 0d6d1fe` was extracted
into a scratch directory and built there with
`python scripts/build_python.py --openeye-root <OpenEye C++ SDK>`, with
`CMAKE_ARGS=-DVALLIS_ARROW_PREFIX=<worktree>/build/arrow-prefix` so the wheel
links the same static Arrow as the development build. The interpreter was a
scratch venv (Python 3.12.16, `scikit-build-core` 1.2.1, SWIG 4.5.1 from PyPI,
`delocate`, plus the packages above). The wheel
(`vallis_chem-0.1.0-cp311-abi3-macosx_26_0_arm64.whl`) was installed into that
venv with `uv pip install --no-deps`, and every script was run from the
worktree root as `<scratch venv>/bin/python benchmarks/<dir>/<script>.py`.
Only the script's own directory is added to `sys.path`, so the worktree's
editable Debug build under `python/` is not imported. No other benchmark or
build ran at the same time.

After the measured runs the scripts had lint-only edits (`functools.partial`
in place of default-argument lambdas, formatting, one annotation for mypy);
each was rerun on the 1,000-record smoke file afterwards.

Commands (OEChem's stereo warnings go to stderr and were discarded):

```bash
python benchmarks/fingerprint/bench_from_reader.py --sdf <100k SDF> --runs 3
python benchmarks/similarity/bench_kernels.py --sdf <100k SDF> --runs 3
python benchmarks/io/bench_tables.py --sdf <100k SDF> --runs 3
python benchmarks/descriptor/bench_from_reader.py --sdf <100k SDF> --source mordred --threads 1 --runs 3
python benchmarks/descriptor/bench_from_reader.py --sdf <100k SDF> --source mordred --threads 8,0 --runs 3
python benchmarks/descriptor/bench_from_reader.py --sdf <100k SDF> --source rdkit --threads 1,8,0 --runs 3
# after the window change (f14ceed)
python benchmarks/descriptor/bench_from_reader.py --sdf <100k SDF> --source mordred --threads 1,8 --runs 3
python benchmarks/descriptor/bench_from_reader.py --sdf <100k SDF> --source rdkit --threads 1,8 --runs 3
python benchmarks/fingerprint/bench_from_reader.py --sdf <100k SDF> --runs 3
# Release against Release (f14ceed), twice, each pass in this order
<Release oefp venv>/bin/python benchmarks/fingerprint/oefp_baseline.py --sdf <100k SDF> --runs 3
python benchmarks/fingerprint/bench_from_reader.py --sdf <100k SDF> --runs 3
python benchmarks/similarity/bench_kernels.py --sdf <100k SDF> --runs 3
```

### File to Morgan-2048 batch

`benchmarks/fingerprint/bench_from_reader.py`. Folded binary Morgan, radius 2,
2048 bits, default `chunk_size` 256. `t<T>` is `threads=T` workers; `rt<R>` is
`ReaderConfig.num_threads = R` on the `io.Reader`.

| Measure | Wall s | CPU s | Molecules |
|---|---:|---:|---:|
| `parse_only_oereadmolecule` (oefp's parse-only measure) | 3.035 | 3.018 | 100,000 |
| `parse_only_io_reader_rt0` (`io.Reader.read_into` loop) | 3.126 | 3.123 | 100,000 |
| `parse_only_io_reader_rt4` | 3.130 | 3.126 | 100,000 |
| `parse_only_oemolithread` (OEChem's threaded reader, for reference) | 3.060 | 3.359 | 100,000 |
| `file_to_morgan2048_python_read` (oefp's path: read in Python, then `from_molecules`, 1 worker) | 4.995 | 5.514 | 100,000 |
| `morgan2048_from_molecules_threads1` | 1.009 | 1.527 | 100,000 |
| `from_reader_morgan2048_t1_rt0` | 3.144 | 4.145 | 100,000 |
| `from_reader_morgan2048_t2_rt0` | 3.041 | 4.074 | 100,000 |
| `from_reader_morgan2048_t4_rt0` | 3.046 | 4.090 | 100,000 |
| `from_reader_morgan2048_t8_rt0` | 3.047 | 4.108 | 100,000 |
| `from_reader_morgan2048_t1_rt4` | 3.060 | 4.082 | 100,000 |
| `from_reader_morgan2048_t2_rt4` | 3.062 | 4.101 | 100,000 |
| `from_reader_morgan2048_t4_rt4` | 3.056 | 4.104 | 100,000 |
| `from_reader_morgan2048_t8_rt4` | 3.064 | 4.114 | 100,000 |

- The parse-only ceiling is the fastest parse-only setting, the Python
  `OEReadMolecule` loop at 3.035 s. The best build, 2 workers, takes 3.041 s,
  so it runs at 99.8% of the ceiling's throughput; every setting is at or
  above 96.5%.
- The build is bound by the single reader thread: Morgan itself takes 1.0 s
  for 100,000 molecules on one worker, so more workers do not shorten it.
  Faster builds need faster parsing, which is the spec's deferred parallel
  parsing. Because the 80% target is met, the `BACKLOG.md` item for it was not
  added.
- `ReaderConfig.num_threads` has no effect: `rt0` and `rt4` are the same
  within noise because io's OEChem source (`src/io/oechem_handler.cpp`) never
  reads the field; it opens a plain `oemolistream` either way. The spec's
  premise that it "turns on OEChem's own threaded parsing" does not hold in
  the current code. OEChem's own `oemolithread`, timed directly, is no faster
  than `oemolistream` on this file either (3.060 s).
- After the reader window change (f14ceed) the same script gives the same
  picture: parse-only ceiling 2.945 s, builds 2.990 to 3.015 s at every
  worker count and `num_threads` setting (best 2.990 s, 98.5% of the
  ceiling). The machine ran about 2% faster in this session, parse-only
  included, so the window change cost the Morgan build nothing measurable.

| Measure, after the window change | Wall s | CPU s |
|---|---:|---:|
| `parse_only_oereadmolecule` | 2.945 | 2.934 |
| `from_reader_morgan2048_t1_rt0` | 3.015 | 4.028 |
| `from_reader_morgan2048_t2_rt0` | 3.002 | 4.020 |
| `from_reader_morgan2048_t4_rt0` | 3.004 | 4.024 |
| `from_reader_morgan2048_t8_rt0` | 3.009 | 4.034 |
| `from_reader_morgan2048_t1_rt4` | 2.997 | 4.010 |
| `from_reader_morgan2048_t2_rt4` | 2.990 | 4.009 |
| `from_reader_morgan2048_t4_rt4` | 2.997 | 4.017 |
| `from_reader_morgan2048_t8_rt4` | 2.996 | 4.020 |

### Mordred and RDKit descriptor builds

`benchmarks/descriptor/bench_from_reader.py`: `Calculator.calculate_batch` on
an `io.Reader` over the first 240 records (copied byte for byte into a
temporary file), `chunk_size` 8 (30 chunks), as `dataset.md` prescribes.
`t0` is the default thread count (14), for comparison with oefp's default
threading.

After the reader window change (f14ceed, 3 chunks per worker):

| Measure | Wall s | CPU s | Rows | Speed-up over 1 thread |
|---|---:|---:|---:|---:|
| `mordred_from_reader_t1_chunk8` | 42.087 | 42.068 | 240 | |
| `mordred_from_reader_t8_chunk8` | 7.434 | 43.651 | 240 | 5.66x |
| `rdkit_from_reader_t1_chunk8` | 8.575 | 8.594 | 240 | |
| `rdkit_from_reader_t8_chunk8` | 1.566 | 9.049 | 240 | 5.48x |

Before the window change (0d6d1fe, 2 chunks per worker):

| Measure | Wall s | CPU s | Rows | Speed-up over 1 thread |
|---|---:|---:|---:|---:|
| `mordred_from_reader_t1_chunk8` | 42.425 | 42.410 | 240 | |
| `mordred_from_reader_t8_chunk8` | 8.914 | 43.407 | 240 | 4.76x |
| `mordred_from_reader_t0_chunk8` | 7.982 | 48.300 | 240 | 5.32x |
| `rdkit_from_reader_t1_chunk8` | 8.773 | 8.783 | 240 | |
| `rdkit_from_reader_t8_chunk8` | 1.803 | 9.144 | 240 | 4.87x |
| `rdkit_from_reader_t0_chunk8` | 1.604 | 10.103 | 240 | 5.47x |

oefp's default-threading rows took 103.655 s for Mordred and 18.237 s for
RDKit on the same records in the Debug build, and 5.832 s and 1.178 s in the
Release build (pass 1; 5.802 s and 1.190 s in pass 2). Right after the
Release passes, vallis-chem at the default 14 threads (f14ceed, `chunk_size`
8) took 5.847 s (CPU 48.734 s) for Mordred and 1.147 s (CPU 10.403 s) for
RDKit, 1.003x and 0.974x oefp's time. There is no target for this row.

#### Before the window change: Mordred 4.76x and RDKit 4.87x at 8 threads (target 5x)

Profile: each of the 240 molecules was timed alone on one thread (sums 42.8 s
for Mordred and 9.9 s for RDKit, matching the one-thread builds), the build's
scheduling was simulated from those times, and the 8-thread Mordred build was
sampled with macOS `sample` (14 s).

- The workers are idle, not slow. CPU time at 8 threads is only 2% (Mordred)
  and 4% (RDKit) above the one-thread figure, so contention costs little.
- The idle time comes from the reader's window: the reader stayed at most
  `2 * threads` (16) chunks ahead of the in-order appends
  (`src/detail/build_pipeline.cpp`). Chunk 10 holds record 80
  (CHEMBL438541, 325 atoms, 4.6 s of Mordred and 0.9 s of RDKit, the slowest
  molecule), so chunk 26 and later cannot be read until chunk 10 is appended,
  and the other workers run dry. Simulating that rule with the measured
  per-molecule times predicts 8.74 s for Mordred (measured 8.914 s) and
  4.90x; without the window, chunks handed out in order to the first free
  worker would finish in 7.37 s, 5.81x (RDKit: 5.36x with the window, 5.86x
  without; measured 4.87x). Smaller chunks make it worse under the window
  (chunk size 1: 2.3x for Mordred) because 16 chunks then cover fewer records.
- Where the Mordred CPU time goes: 85% of the busy samples are in
  `detail::symmetric_eigensystem_jacobi` (`src/detail/linear_algebra.cpp`),
  called from `compute_matrix_eigenvalue_values` and one Mordred group
  lambda. Jacobi sweeps grow as the cube of the atom count, which is why a
  few large molecules (250 to 325 atoms, 2 to 4.6 s each) make up the tail
  that the window then exposes.

Candidate fixes, most payoff first (not measured): (1) bound the reader by
queued or in-flight chunks rather than by distance from the oldest unappended
chunk, or widen the window, so one slow chunk does not stop the reader (the
simulation gives 5.8x for this input); (2) replace the Jacobi eigensolver with
a tridiagonal (Householder plus QR) or divide-and-conquer symmetric solver,
which cuts the cost of the large molecules and so the tail itself; (3) at the
default 14 threads both builds already exceed 5x (5.32x and 5.47x).

#### Reader window change

Fix (1) was taken: the reader may now run `CHUNKS_AHEAD_PER_THREAD * threads`
chunks ahead of the in-order appends, with `CHUNKS_AHEAD_PER_THREAD = 3`
(`src/detail/build_pipeline.cpp`). To choose it, a scratch Release wheel of
3d4e231 (the library of 0d6d1fe) that read the multiplier from an
environment variable timed the 8-thread builds at several windows in one
session; the speed-ups below use that session's 1-thread times (Mordred
44.107 s, RDKit 8.972 s), which ran about 2-4% slower than the recorded ones.

| Chunks per worker (window at 8 threads) | Mordred 8 threads, s | Mordred speed-up | RDKit 8 threads, s | RDKit speed-up |
|---|---:|---:|---:|---:|
| 2 (16), the old bound | 9.062 | 4.87x | 1.822 | 4.92x |
| 3 (24) | 7.817 | 5.64x | 1.609 | 5.58x |
| 4 (32) | 7.639 | 5.77x | 1.568 | 5.72x |
| 8 (64) | 7.544 | 5.85x | 1.561 | 5.75x |

3 is the smallest multiplier that meets 5x for both. The prefix has 30 chunks
of 8, so a window of 32 or more never binds on it (4 and 8 match the
simulation's unbounded 5.81x); 24 still binds, and the simulation gives 5.76x
for it. The memory bound grows by half: at most `3 * threads` chunks are
queued, being computed or waiting to be appended, and finished chunks hold
rows rather than molecules. The final wheel built from f14ceed gives the
numbers in the table above, 5.66x and 5.48x.

### `ToArrow` export

`benchmarks/io/bench_tables.py`. One `batch.__arrow_c_stream__()` call (the
C++ `ToArrow` plus its PyCapsule), averaged over many calls per run;
`pa.table(batch)` adds pyarrow's import, for reference.

| Measure | 100 rows, us | 100,000 rows, us | Ratio |
|---|---:|---:|---:|
| `fingerprint.Batch` `ToArrow` | 5.05 | 5.04 | 1.00 |
| `fingerprint.Batch` `pa.table` | 9.22 | 8.95 | 0.97 |
| `SparseBatch` `ToArrow` | 4.91 | 4.97 | 1.01 |
| `SparseBatch` `pa.table` | 8.82 | 8.91 | 1.01 |
| `CountBatch` `ToArrow` | 5.12 | 5.18 | 1.01 |
| `CountBatch` `pa.table` | 9.94 | 9.92 | 1.00 |
| Mordred `descriptor.Batch` `ToArrow` (1,826 columns) | 8,217.86 | 68,093.02 | 8.3 |
| `memcpy` of the Mordred validity bytes (rows x 1,826) | 2.46 | 3,087.95 | |
| 16 float and int columns, `ToArrow` | 59.63 | 994.13 | 16.7 |
| 16 bool and string columns, `ToArrow` | 67.75 | 5,418.85 | 80.0 |

The descriptor batches of 100,000 rows repeat the 240-row Mordred batch (and
a 100-row batch for the 16-column pairs) through pyarrow and
`Batch.from_arrow`; computing Mordred on 100,000 records is out of reach.

Bool and string columns are packed into new buffers on every export (bit-packed
bools, string offsets and characters), so their export cost grows with the row
count: 16 bool and string columns take 5.4 ms at 100,000 rows against 1.0 ms
for 16 float and int columns, whose values are shared without copying. The
float and int export still grows with the row count (16.7x from 100 to 100,000
rows) because every column's validity bitmap is also packed on each export.

#### Missed: descriptor `ToArrow` against `memcpy` (22.1x, target 2x)

Profile (macOS `sample`, 10 s at 1 ms intervals, of a loop calling
`__arrow_c_stream__()` on the 100,000-row Mordred batch; symbols resolved
against the unstripped build-tree `libvallis_chem.dylib`):

- About 85% of the samples are in two loops inlined into
  `descriptor::Batch::ToArrow`, splitting roughly evenly (3,257 and 3,221 of
  7,597 samples). By the code, these are `pack_validity` in
  `src/descriptor/arrow.cpp`: one pass counts the zero flags, a second sets one
  bit per byte. Each reads all 182.6 MB of validity flags a byte at a time,
  about 7 GB/s together, against 59 GB/s for the `memcpy`; the loops are bound
  by per-byte work, not memory bandwidth.
- About 14% (1,060 samples) is `table_metadata`, which serializes all 1,826
  definitions to JSON with nlohmann on every export. It is a fixed cost of
  about 8 ms per call, and it is almost all of the 100-row export (5,992 of
  6,102 samples in a 100-row profile), which is why the 100-row Mordred export
  takes 8.2 ms against 5 us for a fingerprint batch.
- Malloc and free of the per-column bitmaps and JSON nodes make up most of
  the rest.

Candidate fixes, most payoff first (not measured): (1) pack each column's
validity in one pass, 8 flags per step (a 64-bit load and a multiply, or NEON)
with the null count taken from popcounts, which attacks the 85%; (2) cache the
schema JSON on the schema, which is immutable, to remove the 8 ms fixed cost;
(3) keep packed validity in the batch's storage so an export only points at
it, which makes the export independent of the row count but costs memory and
changes `Append`. Meeting 2x needs the 52 ms of packing cut to about 6 ms.

This miss was left for after phase 1. The export buffers and the schema JSON are
cached since; "Descriptor `ToArrow` with cached export buffers" at the end of
this file has the new figures.

### Parquet write

`benchmarks/io/bench_tables.py`, the 100,000-row Mordred batch, zstd, 65,536
rows per row group.

| Measure | Wall s | File bytes |
|---|---:|---:|
| `io.write_table(path, batch)` | 2.052 | 9,864,432 |
| `pyarrow.parquet.write_table(pa.table(batch), path)` (table built beforehand) | 1.948 | 9,814,459 |
| `io.write_table(path, pa.table(batch))` | 1.903 | 9,864,432 |

vallis-chem is 5.3% slower than pyarrow on the batch, within the 10% target.
Writing the same pyarrow table through `io.write_table` takes 1.903 s, so the
writers are equal and the gap is the export (about 0.07 s per write, the
`ToArrow` cost above, which Parquet writing pays once per file). The repeated
rows compress far better than real data would, for both writers alike.

### Superseded: `pdist` and `cdist` against the Debug oefp baseline

Superseded by "oefp comparison: Release against Release" above; kept for the
record. The oefp column is the Debug baseline, so the ratios mostly measure
the build type.

`benchmarks/similarity/bench_kernels.py`, on the inputs of the oefp baseline.
oefp's figures are from the Debug baseline table at the end of this file.

| Measure | vallis-chem wall s | CPU s | oefp wall s | oefp / vallis-chem |
|---|---:|---:|---:|---:|
| `morgan2048_pdist_jaccard_threads1` | 0.771 | 0.765 | 6.265 | 8.1 |
| `morgan2048_cdist_jaccard_threads1` | 1.527 | 1.525 | 12.592 | 8.2 |
| `morgan2048_pdist_jaccard_threads0` | 0.072 | 0.940 | 0.654 | 9.1 |
| `morgan2048_cdist_jaccard_threads0` | 0.158 | 2.036 | 1.341 | 8.5 |
| `rdkit_pdist_euclidean_threads1` | 19.489 | 19.464 | 153.921 | 7.9 |
| `rdkit_cdist_euclidean_threads1` | 3.874 | 3.868 | 29.559 | 7.6 |
| `rdkit_pdist_euclidean_threads0` | 1.907 | 23.411 | 15.117 | 7.9 |
| `rdkit_cdist_euclidean_threads0` | 0.461 | 4.590 | 3.433 | 7.4 |

The RDKit distance batch held 9,986 molecules (14 skipped by
`descriptor_skip.tsv`), 213 columns; it was built once, untimed, in 26.5 s.
A Jaccard `pdist` of 300 molecules matches SciPy's `jaccard` on the unpacked
bits exactly (maximum difference 0.0), so the speed is not from computing
something else.

### Superseded: Debug against Debug

Superseded by "oefp comparison: Release against Release" above; kept for the
record. In Release, single-threaded Morgan `pdist` and `cdist` are within 5%
of oefp (+2.7% and +0.5%), so the Debug gap below does not carry over.

To compare like for like with the recorded oefp numbers, the Morgan measures
were also run with the worktree's development install (`.venv`, an editable
install of `build/debug`, `CMAKE_BUILD_TYPE=Debug`, flags `-g`), the same
build type as the oefp baseline. RDKit descriptor kernels were not rerun in
Debug (about 10 minutes per `pdist` run).

| Measure | vallis-chem Debug wall s | oefp Debug wall s | vallis-chem / oefp |
|---|---:|---:|---:|
| `parse_only_oereadmolecule` | 2.993 | 3.145 | 0.95 |
| `file_to_morgan2048_python_read` (oefp: `file_to_morgan2048_batch`) | 11.374 | 12.132 | 0.94 |
| `from_reader_morgan2048_t1_rt0` | 7.493 | 12.132 | 0.62 |
| `morgan2048_from_molecules_threads1` | 7.487 | 7.835 | 0.96 |
| `morgan2048_pdist_jaccard_threads1` | 6.675 | 6.265 | 1.065 |
| `morgan2048_cdist_jaccard_threads1` | 13.479 | 12.592 | 1.070 |
| `morgan2048_pdist_jaccard_threads0` | 0.632 | 0.654 | 0.97 |
| `morgan2048_cdist_jaccard_threads0` | 1.263 | 1.341 | 0.94 |

In Debug, the file-to-Morgan target still holds (7.493 s against 12.132 s),
but the single-threaded Morgan `pdist` and `cdist` are 6.5% and 7.0% slower
than oefp, outside the 5% target, while the default-threaded ones are faster.
Unoptimized code is a poor guide to optimized code, so this neither confirmed
nor ruled out a Release miss; the Release build of oefp df00397 above settled
it (no miss).

### Wheel size

Both wheels were built with `python scripts/build_python.py` (Release,
delocated, macOS arm64, `cp311-abi3`) from `git archive` extractions in a
scratch directory; neither the main checkout nor another worktree was used.

| Wheel | Commit | Bytes | Unpacked bytes |
|---|---|---:|---:|
| main, `vallis_chem-0.3.0-cp311-abi3-macosx_26_0_arm64.whl` | 4fede41 | 2,466,419 | 7,059,612 |
| this branch, `vallis_chem-0.1.0-cp311-abi3-macosx_26_0_arm64.whl` | 0d6d1fe | 6,140,849 | 18,833,029 |

The wheel grows by 3.67 MB (2.5x). Most of it is `libvallis_chem.dylib`,
14.8 MB unpacked here against 2.8 MB on main: the static Arrow and Parquet
libraries and the fingerprint, descriptor and similarity code. The version
numbers differ because this branch has not had its version bump yet.

## oefp 0.3.0 baseline, Release build

Measured with `benchmarks/fingerprint/oefp_baseline.py --runs 3` against a
Release build of oefp df00397 on 2026-12-20; each figure is the median of 3
runs. This is the oefp baseline of record. Pass 2 is the same invocation run
again about seven minutes later (after the vallis-chem runs of pass 1).

| Measure | Wall s | CPU s | Pass 2 wall s | Pass 2 CPU s | Molecules |
|---|---:|---:|---:|---:|---:|
| `parse_only` | 2.984 | 2.974 | 3.116 | 3.105 | 100,000 |
| `file_to_morgan2048_batch` | 5.071 | 5.063 | 5.206 | 5.198 | 100,000 |
| `morgan2048_from_molecules` | 1.107 | 1.106 | 1.137 | 1.137 | 100,000 |
| `morgan2048_pdist_jaccard_threads1` | 0.750 | 0.750 | 0.760 | 0.759 | 10,000 |
| `morgan2048_cdist_jaccard_threads1` | 1.518 | 1.516 | 1.508 | 1.506 | 1,000 |
| `morgan2048_pdist_jaccard_threads0` | 0.108 | 1.189 | 0.070 | 0.913 | 10,000 |
| `morgan2048_cdist_jaccard_threads0` | 0.163 | 2.058 | 0.153 | 2.039 | 1,000 |
| `mordred_batch_build` | 5.832 | 51.209 | 5.802 | 52.063 | 240 |
| `rdkit_batch_build` | 1.178 | 11.100 | 1.190 | 11.148 | 240 |
| `rdkit_pdist_euclidean_threads1` | 19.648 | 19.621 | 21.017 | 20.174 | 9,986 |
| `rdkit_cdist_euclidean_threads1` | 4.020 | 4.017 | 4.079 | 4.043 | 1,000 |
| `rdkit_pdist_euclidean_threads0` | 2.101 | 23.856 | 2.134 | 23.806 | 9,986 |
| `rdkit_cdist_euclidean_threads0` | 0.679 | 4.870 | 0.706 | 4.880 | 1,000 |

Measure definitions and the prefix rule are those of the Debug baseline below.

### Environment and build

- Machine, OS, Python, OpenEye Toolkits, NumPy and dataset: as in the Debug
  baseline below; pyarrow 25.0.1 (oefp pins `pyarrow>=25,<26`)
- oefp: 0.3.0 at commit df00397, extracted with
  `git -C <oefp checkout> archive df00397 | tar -x` into a fresh scratch
  directory (the oefp checkout was only read)
- Build: a scratch `CMakeUserPresets.json` inheriting oefp's `default` preset
  (Release) with `OEFP_BUILD_TESTS=OFF`, the OpenEye C++ SDK, the scratch
  venv's interpreter and Homebrew SWIG 4.5.1; `cmake --preset local` and
  `cmake --build build -j 12` with Apple clang 21.0.0. `CMakeCache.txt`:
  `CMAKE_BUILD_TYPE=Release`, `CMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG`; the
  library's and extension's `flags.make` both compile with `-O3 -DNDEBUG`.
  vallis-chem's wheel uses the same build type and flags.
- Install: `uv pip install -e python/` into a Python 3.12.16 venv in the
  extraction; `oefp._oefp` resolves to the Release build's `_oefp.so`.
- vallis-chem commit for the comparison: f14ceed (the scratch wheel); the
  results file is committed on top of it.

## oefp 0.3.0 baseline, Debug build (superseded)

Superseded by the Release baseline above: this baseline came from a Debug
build of oefp, so comparisons against it are not like for like. Kept for the
record.

Measured with `benchmarks/fingerprint/oefp_baseline.py --runs 3`; each figure is
the median of 3 runs. This was the baseline that Task 26 first compared
vallis-chem against, on the same dataset, prefixes and machine.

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
- oefp build type: Debug (the Task 1 extraction's `build-debug`, installed editable; noted in Task 26, see "Build types of the oefp comparisons" at the top)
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

## Descriptor `ToArrow` with cached export buffers (2026-12-23)

A descriptor batch now packs its validity bitmaps, bool bits and strings on its
first export and keeps them until a row is appended, and a schema keeps its
JSON. Validity is packed eight flags per step. The target (at most 2x a
`memcpy` of the validity bytes) is measured on repeated exports of an unchanged
batch, and is **met**: 0.02x.

| Measure | Before | After | Second pass of after |
|---|---:|---:|---:|
| Mordred, 100,000 rows, repeated export | 69.67 ms | 0.070 ms | 0.074 ms |
| Mordred, 100,000 rows, first export | 69.88 ms | 17.67 ms | 18.29 ms |
| `memcpy` of its 182.6 MB of validity bytes | 3.10 ms | 3.21 ms | 3.37 ms |
| Repeated export / `memcpy` (target at most 2x) | 22.5x | 0.02x | 0.02x |
| First export / `memcpy` (no target) | 22.5x | 5.5x | 5.4x |
| Mordred, 100 rows, repeated export | 8.34 ms | 0.070 ms | 0.067 ms |
| Mordred, 100 rows, first export | 8.45 ms | 8.63 ms | 8.57 ms |
| 16 float and int columns, 100,000 rows, repeated export | 1,010.8 us | 2.2 us | 2.3 us |
| 16 float and int columns, 100,000 rows, first export | 1,059.8 us | 171.2 us | 165.9 us |
| 16 bool and string columns, 100,000 rows, repeated export | 5,542.0 us | 2.3 us | 2.2 us |
| 16 bool and string columns, 100,000 rows, first export | 5,474.8 us | 3,345.5 us | 3,468.8 us |

- A repeated export reads no validity bytes, so its time no longer depends on
  the row count: what is left is describing 1,826 columns and copying the
  schema JSON into the stream's metadata. The ratio to `memcpy` therefore says
  that the work is skipped, not that packing is faster than a copy.
- A program that exports each batch once gets the first-export figures. About
  8 ms of the Mordred first export is the schema JSON, as the 100-row first
  export shows, and is paid once per schema, not once per batch. The rest,
  about 9 ms, is packing (about 61 ms before).
- The first export of a 100-row batch of 16 columns is no faster: 78 us before
  against 200 and 86 us after for float and int columns, and 75 us against 77
  and 93 us for bool and string columns. These are medians of five single calls
  on a loaded machine, so they show no gain rather than a measured loss.
- The batch keeps the packed buffers. For the Mordred batch they are at most
  22.8 MB (one bit per value, less the columns without a missing value) beside
  1.6 GB of values and validity bytes.

"Before" is commit 7690f2b and "after" the change that adds this section, each
built as a Release wheel with `scripts/build_python.py` as under "Environment"
at the top and installed in turn into one scratch venv (Python 3.12.16,
pyarrow 27.0.0, NumPy 2.5.5, OpenEye Toolkits 2026.1.0), on the same machine
and dataset. The order was after, before, after. Every figure is the median of
5 runs; a first export is one call on a newly built batch per run. No other
build or test of this project ran meanwhile, but the machine was not idle (load
average 9 to 17 on 14 cores), which the `memcpy` rows show at up to 9%. Only
the descriptor groups were run:

```bash
python benchmarks/io/bench_tables.py --sdf <100k SDF> --runs 5 --only packed
python benchmarks/io/bench_tables.py --sdf <100k SDF> --runs 5 --only mordred
```
