# Changelog

## Unreleased

- New `annotation` module: structure annotations as C++
  `vallis::chem::annotation` and Python `vallis.chem.annotation`. An
  `AnnotationSet` holds typed annotations (site, region, segment, variant,
  missing, connection and interaction classes, and the plain `Annotation`), each
  pointing at residues, atoms, reference-sequence positions, components or
  points through targets, together with reference sequences and the sequence
  maps that align chains to them. The set is queried by kind, type, tag,
  source, residue, atom or reference range, and `resolve` maps its targets to
  atoms of an OEMol, OEGraphMol or OEDesignUnit, reporting the targets that
  match nothing (or raising, in strict mode). `align_to_reference` aligns a
  chain to a reference sequence, `annotate_sequence_differences`,
  `annotate_chain_breaks` and `find_motifs` add annotations from the sequence,
  and `annotate_from_header` recovers reference sequences, helices and strands,
  disulfides, covalent links, missing residues and sites from mmCIF and PDB
  headers. A set attaches to a molecule or design unit with `set_annotations`
  and survives OEB and OEDU files, `mirror_to_atoms` tags the atoms with the
  annotation ids, and interaction annotations match OpenEye interaction hints.
  Sets read and write as versioned JSON (schema `vallis.annotations`) with
  options that filter by kind, type, tag and source and leave out references,
  maps or provenance. Python raises `ValueError` for invalid input and
  `IndexError` for an unknown id.
- New `select` module: PyMOL-style atom selection for OpenEye molecules, as C++
  `vallis::chem::select` and Python `vallis.chem.select`, ported from oeselect
  1.4.1 with the `OE` prefixes dropped (`OESelection` is `Selection`,
  `OESelect` is `Select`, `OEResidueSelector` is `ResidueSelector`,
  `OEHasResidueName` is `HasResidueName`, `OEHasAtomNameAdvanced` is
  `HasAtomName`). Python functions and methods are snake_case. `PredicateType`
  members are spelled as in C++ and now include `CAPPING`. `EvaluateSelection`
  and `CountSelection` are removed, because `select` and `count` do the same.
  The OEChem tags the tagger writes on atoms are renamed from `OESel_*` to
  `vallis_select_*`, which matters to code that reads them by name. The
  helper that returns an `OEAtomBondSet` to Python checks the SWIG type name
  of the object it wraps. Parse failures raise `ValueError`.
- `select`: `xor` combines its operands. Before, `A xor B` selected what `B`
  selects, and a chain of `xor`s selected its last operand (oeselect's fix
  a9c6fc8, which landed after the port's baseline).
- `mol_doctor check --annotate` writes the annotated file atomically, through a
  temporary file renamed into place, and replaces a symlink at its path
  instead of writing through it. A failure while annotating keeps the report
  written so far, and an annotation write error no longer drops report lines
  still in the buffer. The target's directory must be writable, because the
  temporary file is created beside it. Replacing the file gives it a new
  inode, so hard links to the old file and its owner are not kept.
- The summary table prints whole metric values below 1e15 in full instead of
  rounding them to six significant digits, and larger ones in exponent form. A
  metric that is not a finite number prints `n/a` instead of stopping the run.
- When a molecule's result cannot be recorded because it holds text that is
  not valid UTF-8, `mol_doctor check` says so instead of printing the JSON
  library's raw message.
- `vallis.chem.MolHealth.view.show_3d` accepts a retry with the same entry name
  after a failed add.
- `make_cli` rejects a default suite that is missing from the suite table with
  a clear message.
- SWIG argument conversion raises `TypeError` for an OpenEye object whose
  `this` is not a SWIG pointer, instead of crashing the interpreter.
- `VALLIS_MOLIO_REGISTER_FORMAT` can be used more than once in one translation
  unit.
- `make_cli` rejects a bare string for `default_suites`.
- `check_wheel.py manifest` reports an unreadable wheel, a non-UTF-8
  `entry_points.txt` and unexpected files under `vallis/chem/_sdk/`.
- The grid-returning SWIG wrapper raises `TypeError` for a `this` that is not
  a SWIG pointer, or is a SWIG pointer of another type, and a missing `this`
  raises `AttributeError` instead of `SystemError`.
- A cached extension load sets the module as an attribute of the `vallis.chem`
  package, so `vallis.chem._MolIO_ext` no longer raises `AttributeError`.
- Wheel builds no longer write into the checkout's `python/vallis/chem/`
  directory.

## 0.1.0

First release of vallis-chem. It is a fresh import of two projects, without
their histories:

- oeio 0.7.6 (commit 9bfde6c) becomes the `MolIO` module, `vallis.chem.MolIO`
  in Python and `Vallis::MolIO` in C++.
- oehealth 0.4.0 (commit 31aa4dc), its framework, generic checks and ligand
  checks, becomes the `MolHealth` module, `vallis.chem.MolHealth` and
  `Vallis::MolHealth`. The protein checks and protein suites moved to
  vallis-bio.

Changes from the sources:

- One shared library, `libvallis_chem`, replaces `liboeio.a` and
  `liboehealth.a`, and OpenEye is linked as shared libraries from the
  `openeye-toolkits` wheel. One SWIG extension per module
  (`_MolIO_ext`, `_MolHealth_ext`) is written beside it.
- Public headers moved to `vallis/chem/MolIO/` and `vallis/chem/MolHealth/`;
  header guards, macros and CMake options use the `VALLIS_MOLIO_*`,
  `VALLIS_MOLHEALTH_*` and `VALLIS_CHEM_*` prefixes; the version macros are
  `VALLIS_CHEM_VERSION_*`, defined once in `vallis/chem/MolIO/version.h`.
- The format plugin entry-point group is `vallis.chem.MolIO.plugins`.
- mmCIF private categories are named `_vallis_*`. The `_oeio_*` categories
  written by oeio 0.7.x are not read: such a file still reads, but the data
  those categories carried is not restored.
- The command line is `mol_doctor` (`check` and `list`), built from tables of
  suites and assessments so that vallis-bio can add `structure_doctor`. Its
  default suite is `ligand_geometry`. It no longer offers
  `--completeness-severity`, which only the missing-atom and chain-break
  checks in vallis-bio read; `make_cli(..., completeness_option=True)` adds
  it, as `structure_doctor` does.
- The package provides `vallis.chem.get_include()`, `get_swig_dir()`,
  `get_cmake_dir()` and `get_library_dir()`, and every build stages an SDK for
  downstream libraries.
- The JSON report's version key `oehealth_version` is now `health_version`,
  and the annotation tags `oehealth_severity` and `oehealth_codes` are now
  `health_severity` and `health_codes`. The report's `schema_version` is now 3
  (oehealth wrote 2 with the old keys), so readers can tell the layouts apart.
  Tools that read reports or annotated files written by oehealth must look for
  the new names.
- The Allen table's PDF check reads `VALLIS_MOLHEALTH_ALLEN_PDF` instead of
  `OEHEALTH_ALLEN_PDF`.
- Decision records of oehealth whose subject is the framework, the generic
  checks or the ligand checks are in `docs/hyperpowers/decisions/`.
- Versions are managed with vrzn (`vrzn.toml`).
- Wheels ship `vallis/chem/` with the extensions, `libvallis_chem` and the SDK,
  use relative search paths only, and are checked by `scripts/check_wheel.py`.
