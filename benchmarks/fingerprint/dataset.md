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
| Mordred build, `pdist`, `cdist` (prefix against itself) | first 200 |
| RDKit descriptor build, `pdist`, `cdist` (prefix against itself) | first 200 |

Mordred in oefp 0.3.0 needs about 0.5 s per molecule (internally threaded over
14 cores), so 100,000 molecules would take roughly 14 hours per run. Larger
prefixes did not work on this dataset: the oefp RDKit batch on the first 400
records ran for about seven minutes without finishing (200 records take about
20 s), and the Mordred batch on the first 500 records had not finished three
runs after 37 minutes (about 17 minutes expected). A slow molecule among records
201-500 is suspected but was not isolated. Both prefixes are therefore 200. The
same prefixes apply to the vallis-chem comparison. The SHA-256 of the smoke
prefix `chembl_37_first1k.sdf` is
`27fefb6b5bfd94831f3c80e63309b0a92f6bb56ecc01242d0f7d4755ebeb8d37`.
