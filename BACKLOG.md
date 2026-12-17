# Backlog

- Draw findings on alternate conformers other than A in 3D (from oehealth's backlog, 2026-11-30): 3Dmol.js loads only blank and conformer-A records from PDB text, and cnotebook 5.2.0 (the newest as of 2026-12-17) passes no option to load every alternate location, so `vallis.chem.MolHealth.view.show_3d` cannot draw findings on conformers B and later and counts them in its "not drawn" warning. Once cnotebook passes the option, drop the exclusion from `show_3d` and extend its alternate-location test to conformer B
- Exercise vallis-bio's cached `libvallis_bio` resolving `libvallis_chem` when the two cache keys differ (unconfirmed on macOS); vallis-chem's own alias-cache load path is covered by `tests/python/test_runtime_alias_cache.py`. A failure needs a vallis-chem patch release
