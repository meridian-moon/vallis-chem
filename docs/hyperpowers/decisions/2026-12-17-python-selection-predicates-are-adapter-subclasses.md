# Python selection predicates are adapter subclasses of OEUnaryAtomPred

OpenEye functions such as `mol.GetAtoms(pred)` and `oechem.OECount(mol, pred)` accept only instances of OpenEye's own `oechem.OEUnaryAtomPred`, a SWIG class from a different SWIG runtime than vallis-chem's, so a vallis SWIG class cannot be passed to them. `vallis.chem.select`'s four predicate classes (`Select`, `ResidueSelector`, `HasResidueName`, `HasAtomName`) are therefore thin Python adapters, as in oeselect: on first use each creates a subclass of itself and `OEUnaryAtomPred`, holds the SWIG object, forwards `__call__` to it and implements OpenEye's `CreateCopy`. This is an exception to the rule that Python uses the SWIG classes without a wrapper layer, limited to classes OpenEye must accept as atom predicates; functions in vallis-chem that take a predicate unwrap the adapter to its SWIG object. Returning the C++ predicate as a native OpenEye proxy by pointer swap was rejected: it avoids the per-atom Python call, but depends on OpenEye's undocumented SWIG layout, risks double frees, and the object returned lacks `Select`'s own methods. Evaluating once into `OEIsAtomMember` or `OEAtomMatchResidue` was rejected because it turns a live predicate into a snapshot and swaps in OpenEye's residue matching rules. The cost is one Python call per atom when a predicate is passed to an OEChem function; `select`, `count`, `selector_set` and `atom_bond_set` run entirely in C++.

## Addendum (2026-12-22)

The adapter's cost is now measured, with `benchmarks/select/bench_predicates.py`. The selection is `"protein and name CA"` over `tests/data/1IGT.pdb`, the largest PDB in `tests/data` by atom count (12,956 atoms; the next, `tests/data/mmcif/1l2y.pdb.gz`, has 11,552). Each measure builds its predicate inside the timed region and reports the median of 5 runs. The machine is an Apple M3 Max (14 cores), macOS 26.7.3 on arm64, Python 3.12.16, OpenEye Toolkits 20260726, vallis-chem 0.4.0.

| Measure | Median wall s | Atoms per second |
| --- | --- | --- |
| `oechem.OECount(mol, select.Select(mol, s))` | 0.025275 | 512,604 |
| `list(mol.GetAtoms(select.Select(mol, s)))` | 0.028554 | 453,731 |
| `OECount` with an `OEIsAtomMember` from `select.atom_bond_set(mol, s)` | 0.002362 | 5,484,506 |
| `GetAtoms` with an `OEIsAtomMember` from `select.atom_bond_set(mol, s)` | 0.003074 | 4,214,704 |

The adapter takes 10.7 times as long as the snapshot for `OECount` and 9.3 times as long for `GetAtoms`. A whole-molecule pass through the adapter costs about 25 to 29 ms for a 13,000-atom structure, so the adapter is not a bottleneck for one selection on one structure; it matters only for a caller that runs many selections or many structures through OpenEye functions.

The decision rejected a native proxy for three reasons: it depends on OpenEye's undocumented SWIG layout, it risks double frees, and the object returned lacks `Select`'s own methods. Commit 535d4a8 (verify the OpenEye class and ownership before swapping a SWIG pointer) addresses the first two in part, not in full:

- Double frees: the grid and atom-bond-set pointer-swap wrappers now refuse, with `TypeError` and before deleting or replacing anything, an object whose SWIG `own` flag is clear. This removes the double-free risk for those wrappers. A predicate proxy would need the same check in its own wrapper.
- SWIG layout: every pointer read from an OpenEye proxy now checks the SWIG type record of its `this` against an allowlist of mangled class names, and `_vallis_is_swig_pointer` requires the type to hold `ptr`, `ty` and `own`. A rebound module class or spoofed metadata raises `TypeError` instead of casting the wrong object. The dependence on OpenEye's layout remains, but a layout or class mismatch now fails loudly and does not cast a wrong pointer.
- Missing methods: not changed. A native proxy still would not carry `Select`'s own methods.

So Task 20 removes the double-free risk and narrows the layout risk; it does not remove the third. The adapter design stands. A native proxy is worth building when a caller needs the throughput, with the ownership and class checks applied in its wrapper, and the missing-methods cost accepted or handled by returning the proxy next to the `Select`.
