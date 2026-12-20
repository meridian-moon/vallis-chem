# vallis-chem

Molecule I/O and molecule health checks on the
[OpenEye Toolkits](https://www.eyesopen.com/), as one C++ library
(`libvallis_chem`) with Python bindings built with SWIG. Molecules created
with `openeye.oechem` in Python pass to C++ without serialization.

vallis-chem provides two modules in the `vallis.chem` package:

- **io** reads and writes molecular file formats with range-based readers,
  RAII writers and pipeline operators, and lets you register new format
  handlers from your own libraries.
- **health** assesses molecule health. Its assessments report atom
  clashes, invalid valence, coincident or duplicated atoms and non-finite
  coordinates, and, for small molecules, bond lengths against Allen et al.
  (1987) and aromatic rings and conjugated groups that are not planar.
  Assessments combine into suites, every result serializes to JSON, and
  findings can be located, annotated onto the molecule and drawn.

The `mol_doctor` command runs the assessments on structure files. The package
also ships a build SDK, so that other libraries (vallis-bio, which adds the
protein checks) compile against vallis-chem and share its single copy of the
library.

vallis-chem starts at version 0.1.0 and is built from oeio 0.7.6 and the
chemistry half of oehealth 0.4.0. See [CHANGELOG.md](CHANGELOG.md).

## Install from PyPI

PyPI has wheels for Python 3.11 and newer on Linux (x86_64, aarch64), macOS
(arm64) and Windows (x86_64). OpenEye publishes their `openeye-toolkits`
dependency only on its own package index, so install it from that index alone
first, then install vallis-chem from PyPI:

```bash
pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
pip install vallis-chem
```

`--upgrade` replaces an older `openeye-toolkits` already in the environment.

## Prerequisites

- OpenEye C++ SDK (headers; the libraries come from the Python wheel below)
- OpenEye Python Toolkits (`openeye-toolkits`), installed in the interpreter
  that builds and runs vallis-chem. vallis-chem links the shared libraries
  that wheel ships, and configuring fails when it is not found.
- CMake >= 3.26
- SWIG >= 4.4.1 (4.5.1 is what the repositories are built with; 4.4.0 generates
  stable-ABI wrappers that do not compile against Python 3.13 or newer)
- Python >= 3.11
- patchelf on Linux, so editable builds can add the OpenEye library
  directories to the extensions' RPATH

## Install and build

### 1. Create the environment

Each checkout has its own virtual environment. Install `openeye-toolkits` into
it from OpenEye's package index alone, then pytest and the command line
dependencies (click, rich, rich-click) from PyPI:

```bash
uv venv --python 3.12
uv pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
uv pip install pytest click rich rich-click
```

Configure through a `CMakeUserPresets.json` (gitignored) that inherits a
tracked preset and points `Python3_EXECUTABLE` at the virtual environment's
interpreter. The tracked presets carry no machine paths; they read
`OPENEYE_ROOT` and `Python3_EXECUTABLE` from the environment when the user
presets do not set them.

```json
{
    "version": 6,
    "configurePresets": [
        {
            "name": "local",
            "inherits": "debug",
            "cacheVariables": {
                "OPENEYE_ROOT": "/path/to/openeye/toolkits",
                "Python3_EXECUTABLE": "${sourceDir}/.venv/bin/python"
            }
        }
    ],
    "buildPresets": [
        { "name": "local", "configurePreset": "local" }
    ]
}
```

```bash
cmake --preset local
cmake --build --preset local
```

The build writes the extensions (`_io_ext`, `_health_ext`), their SWIG
proxies and `libvallis_chem` into `python/vallis/chem/`, and stages the SDK in
`python/vallis/chem/_sdk/`. Build in release mode with the `release` preset.

Install the Python package for development. The editable install puts
`python/` on the path, where the build placed the extensions, so build first.
`editable_mode=compat` is required because `python/pyproject.toml` builds with
setuptools, whose default editable mode installs an import-hook finder instead
of a path entry. Python imports through that finder, but mypy and other static
tools cannot follow it and do not find the PEP 420 `vallis` namespace package
at all, which breaks type checking in vallis-bio. Compat mode writes a
plain `.pth` entry for `python/`, which every tool reads, and the `python/`
directories of both checkouts then form the one `vallis` namespace.

```bash
uv pip install --config-settings editable_mode=compat -e python/
```

### 2. Run the tests

```bash
ctest --test-dir build/debug --output-on-failure
.venv/bin/python -m pytest tests/python -q
```

### 3. Rebuild

Rebuilding vallis-chem refreshes `libvallis_chem` and `_sdk/` in place.
vallis-bio, which links the shared library, needs a rebuild only when
vallis-chem's headers or `.i` files change.

### CMake options

| Option | Default | Description |
|--------|---------|-------------|
| `VALLIS_CHEM_BUILD_TESTS` | ON | Build the C++ tests |
| `VALLIS_CHEM_BUILD_PYTHON` | ON | Build the Python SWIG bindings |
| `VALLIS_CHEM_BUILD_BENCHMARKS` | OFF | Build the benchmarks |
| `VALLIS_CHEM_UNIVERSAL2` | OFF | Build a macOS universal2 binary |
| `VALLIS_CHEM_USE_STABLE_ABI` | ON | Use the Python stable ABI (abi3) |

## io

### Supported formats

The built-in OEChem handler opens every extension the OpenEye Toolkits read or
write, so formats OEChem adds later open without a change to io. Extensions
match case-insensitively, and each has a `.gz` variant. Common ones:

| Format | Extensions | Direction |
|--------|------------|-----------|
| SDF / MDL Mol | `.sdf`, `.sd`, `.mol`, `.mdl` | read, write |
| OEBinary | `.oeb`, `.oez` | read, write |
| SMILES | `.smi`, `.ism`, `.can`, `.usm`, `.cxsmiles` | read, write |
| MOL2 | `.mol2`, `.mol2h`, `.syb` | read, write |
| PDB | `.pdb`, `.ent` | read, write |
| mmCIF / CIF | `.cif`, `.mmcif` | read, write (io native; small-molecule CIF reads through OEChem) |
| CSV, JSON, XYZ, InChI | `.csv`, `.json`, `.xyz`, `.inchi` | read, write |
| MDL RDF, ISIS sketch | `.rdf`, `.rd`, `.skc` | read only |
| Formula, SLN, InChIKey, MOPAC | `.mf`, `.sln`, `.inchikey`, `.mopac` | write only |
| Gaussian CUBE | `.cube`, `.cub` | read, write |
| FCHK | `.fchk`, `.fch` | read only |

Opening a read-only format for writing, or a write-only format for reading,
raises `FormatError`.

The io module reads and writes mmCIF with its own handler. Besides the standard
categories it writes private `_vallis_*` categories for data the standard
ones cannot hold (bonds, PDB records no adapter decoded, structure flags), and
only when needed. **The `_oeio_*` categories written by oeio 0.7.x are not
read**: such a file still reads, but the bonds and PDB records those
categories carried are not restored. Set `format = OEFormat::MMCIF` to use
OEChem's mmCIF reader and writer instead.

### Python

Molecules are read into `OEMol` (multi-conformer) by default. Choose another
type with `as_type`, or hand a molecule to `read_into`.

```python
from openeye import oechem
from vallis.chem import io

# Default: multi-conformer OEMol
for mol in io.read("tests/data/STI_ideal.sdf"):
    print(mol.GetTitle(), mol.NumConfs())

# A different type for iteration
with io.read("tests/data/STI_ideal.sdf") as reader:
    for mol in reader.as_type(oechem.OEGraphMol):
        print(mol.GetTitle(), mol.NumAtoms())

# Zero-copy read into one reused buffer; tell() is the byte position of the
# next record (None for formats that do not track one)
mol = oechem.OEMol()
with io.read("tests/data/STI_ideal.sdf") as reader:
    while reader.read_into(mol):
        print(mol.GetTitle(), reader.tell())
```

Writing, filtering and transforming compose:

```python
big = io.filter(io.read("input.sdf"), lambda mol: mol.NumAtoms() > 10)
prepared = io.transform(big, lambda mol: oechem.OEAddExplicitHydrogens(mol))
with io.write("prepared.sdf") as writer:
    for mol in prepared:
        writer.append(mol)
```

Reading and writing take a `ReaderConfig` or `WriterConfig` for input and
output flavors, the format and the thread count. Single molecules convert to
and from `bytes` and `str` without touching the filesystem:

```python
mol = oechem.OEGraphMol()
oechem.OESmilesToMol(mol, "CCO")

blob = io.to_bytes(mol)               # OEB bytes
same = io.from_bytes(blob)            # -> OEMol
text = io.to_string(mol, "sdf")
same = io.from_string(text, "sdf")
```

`io.formats()` lists the registered format handlers.

### C++

```cpp
#include "vallis/chem/io.h"

using namespace vallis::chem;

for (auto& mol : io::read("molecules.oeb")) {
    std::cout << mol.GetTitle() << " " << mol.NumConfs() << "\n";
}

// filter and transform take a Reader and return one; the pipe operator
// streams the result into a writer
io::transform(
    io::filter(io::read("input.sdf"),
                  [](const OEChem::OEMolBase& mol) { return mol.NumAtoms() > 10; }),
    [](OEChem::OEMolBase& mol) { OEChem::OEAddExplicitHydrogens(mol); }
) | io::write("output.sdf");
```

### Registering format plugins

A plugin implements a `Source` (reading), a `Sink` (writing) and a
`FormatHandler` that ties them together, then registers the handler at file
scope:

```cpp
#include "vallis/chem/io/format_registry.h"

VALLIS_IO_REGISTER_FORMAT(myformat::MyHandler)
```

Python packages add handlers through the `vallis.chem.io.plugins`
entry-point group; `vallis.chem.io` loads them when it is imported.

## health

Every assessment takes a molecule as given: nothing is added or changed. The
valence check needs implicit hydrogen counts, which OpenEye's readers assign
by default.

```python
from openeye import oechem
from vallis.chem import health

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1A6M.pdb"), mol)

result = health.ligand_geometry_suite().run(mol)
for child in result.children:
    print(child.assessment, [(m.name, m.value) for m in child.metrics])
    for finding in child.findings:
        print("   ", finding.message)

report = result.to_dict()  # the same content as health.to_json(result)
```

The same in C++:

```cpp
#include "vallis/chem/health.h"

OEChem::OEGraphMol mol;
OEChem::oemolistream stream("tests/data/1A6M.pdb");
OEChem::OEReadMolecule(stream, mol);
const vallis::chem::health::Result result =
    vallis::chem::health::ligand_geometry_suite()->Run(mol);
std::cout << vallis::chem::health::to_json(result) << std::endl;
```

Each assessment also runs on its own, for example
`health.ClashAssessment().run(mol)`, and takes an options struct where it
has settings (`ClashOptions`, `AtomIntegrityOptions`,
`LigandBondLengthOptions`, `LigandPlanarityOptions`). The assessments are:

- `clashes`: non-bonded atom pairs that overlap by more than a threshold. A
  hydrogen bonded to N or O paired with an N or O atom uses a hydrogen-bond
  contact distance instead of Bondi radii, and pairs involving metals are not
  assessed.
- `valence`: atoms whose valence is invalid for their element and charge.
- `atom_integrity`: atoms closer than 0.5 angstroms, atom names repeated within
  a residue, and non-finite coordinates, all errors.
- `ligand_bond_lengths`: each bond of a small molecule against the first
  matching row of the Allen et al. (1987) table, with
  Z = (observed - d) / sqrt(sigma^2 + slop^2), slop 0.02 angstroms, a warning
  at |Z| 4 and an error at 10.
- `ligand_planarity`: a least-squares plane through each aromatic ring of five
  or six atoms, each non-aromatic double bond between C, N, O and S, and each
  amide-like group, with the heavy atoms bonded to it; a warning at 0.10 and an
  error at 0.25 angstroms from the plane.

`ligand_geometry_suite()` runs the two ligand checks on every residue that
is not a standard amino acid, not an amino acid or nucleic acid in OEBio's
residue categories, and has at least two heavy atoms that are not metals.
Both ligand checks match on a copy of the small molecules drawn with QuacPac's
`OEHypervalentNormalization`, so the health module links OEQuacPac and needs a licence
that covers it. A measurement that cannot be computed, such as an angle at two
coincident atoms or any value from a non-finite coordinate, is skipped and not
counted; `atom_integrity` reports its cause. The protein checks and the
protein suites live in vallis-bio.

On Windows, OpenEye's headers pull in `windows.h`, which defines an `ERROR`
macro. The health headers protect themselves from it, so including them is
safe in any order. C++ code that itself names `vallis::chem::health::Status::ERROR`
or `Severity::ERROR` after including `windows.h` must define `NOGDI` or
`#undef ERROR` first. Python users are unaffected.

### Locating findings

Every finding says what it refers to and why each atom is listed.
`finding.kind` is one of `FindingKind_ATOM`, `BOND`, `ANGLE`, `TORSION`,
`CONTACT`, `LINK`, `GROUP` and `RESIDUE`. Each atom reference has a `role`:
`AtomRole_SUBJECT` for an atom at fault, `AtomRole_CONTEXT` for an atom that
locates the problem without being at fault, and `AtomRole_PARTNER` for the
nearest candidate partner of an atom. Atom references also carry `alt_loc`.
The JSON report (schema version 2) has the same fields.

`FindingIndex` collects the findings of a result tree and looks them up by
location:

```python
index = health.FindingIndex(result)
for located in index.for_residue("A", 45):
    print(located.assessment, located.finding.message)
worst_atoms = index.atom_severities()      # one entry per subject atom
worst_residues = index.residue_severities()
```

`annotate_molecule` writes each atom's worst severity onto the molecule the
result came from: 0 for an atom that is the subject of no finding, else 1, 2 or
3 for INFO, WARNING or ERROR. The code goes to the B-factor and to the generic
data tags `health_severity` (an integer) and `health_codes` (the finding
codes, comma-separated). `AnnotationOptions` turns either off, or with
`by_residue` gives every atom its residue's worst severity. Every atom the
result names is checked against the molecule first, and a mismatch raises
`ValueError` without writing anything.

```python
health.annotate_molecule(mol, result)
oechem.OEWriteMolecule(oechem.oemolostream("annotated.pdb"), mol)
```

In PyMOL, `spectrum b, blue_white_red, minimum=0, maximum=3` colours the
written file by severity. The generic data tags are visible to
`openeye.oechem` only when vallis-chem is linked against the shared OpenEye
libraries, as it always is here.

The optional `vallis.chem.health.view` module draws findings in cnotebook's
3D viewer and in OEDepict depictions. It needs cnotebook, which the `view`
extra installs:

```bash
uv pip install "vallis-chem[view]"
```

```python
from vallis.chem.health import view

view.show_3d(mol, result)                  # C3D viewer, coloured by severity
view.depict_2d(ligand, ligand_result)      # OE2DMolDisplay with highlights
view.depict_2d(complex_mol, result, residue=("A", 201))
```

## Fingerprints and descriptors from files

`fingerprint.Batch.from_reader` and `descriptor.Calculator.calculate_batch`
build a batch straight from an `io` reader. The build runs in C++ on worker
threads with the GIL released, and the rows come out in input order.

```python
from vallis.chem import descriptor, fingerprint, io

# A file: the reader is consumed by the build
batch = fingerprint.Batch.from_reader(
    io.read("tests/data/STI_ideal.sdf"), fingerprint.MorganGenerator()
)

# Any iterable of molecules works too
mols = list(io.read("tests/data/STI_ideal.sdf"))
batch = fingerprint.Batch.from_reader(mols, fingerprint.MorganGenerator())

# The same for descriptors
calc = descriptor.Calculator([descriptor.PropertySource()])
table = calc.calculate_batch(io.read("tests/data/STI_ideal.sdf"))
```

Both take `threads` (0 uses one per hardware thread), `chunk_size` and
`on_error`. With `on_error="skip"` (the default) a record that fails is left
out and one OpenEye warning lists the skipped records, so a batch can have
fewer rows than the input. `record_indices()` gives each row's source
position, which realigns the rows with the input:

```python
batch = fingerprint.Batch.from_reader(  # mixed.cif: any file whose record 1 fails
    io.read("mixed.cif"), fingerprint.MorganGenerator(), threads=4
)
kept = batch.record_indices()    # e.g. [0, 2] when record 1 failed
```

With `on_error="raise"` the build raises `vallis.chem.BuildError`, a
`RuntimeError` whose `record_index` is the failing record with the lowest
index:

```python
from vallis.chem import BuildError

try:
    fingerprint.Batch.from_reader(
        io.read("mixed.cif"), fingerprint.MorganGenerator(), on_error="raise"
    )
except BuildError as err:
    print(err.record_index)      # 1
```

For lenient formats such as SDF, OEChem skips a malformed record without
reporting it. Record indices count the records OEChem returned, so a record it
silently skips takes no index, and the indices after it are one lower than the
record's position in the file.

## Command line

Installing the package installs the `mol_doctor` command, which runs the
assessments on structure files without writing Python. `python -m
vallis.chem.health.cli` runs the same command. `mol_doctor list` names the
suites and assessments it can run; `mol_doctor check` assesses every molecule of
every file it is given, in any format OEChem reads.

```bash
mol_doctor list
mol_doctor check tests/data/STI_ideal.sdf                      # summary table
mol_doctor check tests/data/1A6M.pdb --findings                # and a table of findings
mol_doctor check tests/data/STI_ideal.sdf --format json -o report.json
mol_doctor check tests/data/1A6M.pdb tests/data/1IEP.pdb --format csv --min-severity error
mol_doctor check tests/data/1A6M.pdb --assessment clashes --assessment valence
mol_doctor check tests/data/1A6M.pdb --annotate annotated.pdb
```

By default each molecule runs the `ligand_geometry` suite under one root suite
named `mol_doctor`. A suite with nothing to check reports NOT_APPLICABLE.
`--suite NAME` and `--assessment NAME`, each repeatable, run those instead,
and `--altloc` keeps every alternate location of a PDB file.

`--format` chooses the report, written to standard output or to `-o PATH`:

- `table` (the default): one row per molecule and assessment with its status,
  finding counts (INFO/WARNING/ERROR) and metrics; `--findings` adds one row
  per finding. Colour is used only on a terminal.
- `json`: one document, `{"health_version", "schema_version", "molecules"}`.
  Each molecule is `{"source", "index", "title", "result"}`, where `source` is
  the path as given, `index` the molecule's 0-based position in its file, and
  `result` the `to_json` object of the root suite.
- `jsonl`: the same molecule records, one per line, written as each molecule
  finishes.
- `csv`: one row per finding, with its residue, its subject and partner atoms
  (as `A GLU 23 CD`), and the observed, expected and deviation values.

`--min-severity` filters the findings table and the CSV; the JSON formats
always hold every finding, so giving it with `--format json` or `jsonl`, or
with the table format without `--findings`, is a usage error (exit status 2).
`--annotate PATH` also writes each molecule with the severity code of each atom
(0 to 3, as `annotate_molecule` writes it) in the B-factor column, and
`--by-residue` gives every atom its residue's worst severity. The path must end
in `.pdb`, `.ent`, `.cif` or `.oeb`, optionally followed by `.gz`, because
other formats drop the B-factor.
The directory of PATH must be writable, because the file is written to a
temporary file beside PATH and renamed into place. The replaced file has a new
inode, so hard links to the old file are not kept; on Windows the file takes
the directory's ACL, so a custom per-file ACL is not kept.

The exit status is 0 when no molecule's root status is FAIL or ERROR, and 1
when one is; `--fail-on warn` makes WARN fail too. It is 2 for a usage or
input problem, which takes precedence: an unknown name, an input that cannot
be read, a molecule without 3D coordinates (reported on standard error and
skipped), an output path that names an input, or a failed write.

## SDK for downstream libraries

Every build fills `python/vallis/chem/_sdk/` with vallis-chem's public headers,
its `.i` files and a CMake package, so another library can link
`libvallis_chem` and `%import` its SWIG interfaces. The package's path helpers
return the directories:

| Function | Returns |
|----------|---------|
| `vallis.chem.get_include()` | the public C++ headers (`#include <vallis/chem/...>`) |
| `vallis.chem.get_swig_dir()` | the SWIG interface files, for `-I` and `%import "health.i"` |
| `vallis.chem.get_cmake_dir()` | the directory holding `VallisChemConfig.cmake` |
| `vallis.chem.get_library_dir()` | the directory holding the shared `libvallis_chem` |

The first three raise `FileNotFoundError` when vallis-chem has not been built.
A consuming CMake project finds the package with
`find_package(VallisChem <vallis.chem.__version__> EXACT CONFIG REQUIRED PATHS <get_cmake_dir()>
NO_DEFAULT_PATH)` and links the imported target `VallisChem::vallis_chem`. The
match is exact: a library built against one vallis-chem version works only with
that version.

## Project layout

```
include/vallis/chem/io/          io public headers (version.h holds the version macros)
include/vallis/chem/health/      health public headers
src/io/, src/health/             Library sources
swig/                            io.i, health.i, openeye_typemaps.i
python/vallis/chem/              The Python package and its build outputs
tests/cpp/, tests/python/        GoogleTest and pytest suites
```

## Adding a module

A module (`io`, `health`) is a C++ namespace `vallis::chem::<module>` built into
`libvallis_chem`, one SWIG extension and one Python subpackage. Its name appears
in each of these places, all of which a new module must be added to:

- `CMakeLists.txt`: the `VALLIS_CHEM_MODULES` list, a
  `VALLIS_CHEM_<module>_SOURCES` list beside the others, the `.i` file in the
  `vallis_chem_sdk` target's copy list and the `_<module>_python` target in its
  `add_dependencies` line.
- `swig/<module>.i`, declaring `%module(package="vallis.chem") _<module>`, and
  in `swig/CMakeLists.txt` an `openeye_add_swig_module(NAME _<module> ...)` call
  with `-interface _<module>_ext` and the matching
  `set_target_properties(_<module>_python PROPERTIES OUTPUT_NAME _<module>_ext
  ...)`.
- `include/vallis/chem/<module>.h` (the umbrella header),
  `include/vallis/chem/<module>/` and `src/<module>/` for the headers and
  sources.
- `python/vallis/chem/<module>/__init__.py`, the subpackage that re-exports the
  proxy `_<module>`, and the extension name `_<module>_ext` in the `_prepare`
  list of `python/vallis/chem/__init__.py`.
- `python/pyproject.toml`: the subpackage (and any of its subpackages) in
  `[tool.setuptools] packages`.
- `pyproject.toml`: `_<module>_python` in `[tool.scikit-build] build.targets`,
  the generated `python/vallis/chem/_<module>.py` in ruff's `extend-exclude`
  and mypy's `exclude`, and `vallis.chem._<module>` in the mypy override that
  skips generated modules.
- `.gitignore`: the generated `python/vallis/chem/_<module>.py`.
- Tests: `add_subdirectory(<module>)` in `tests/cpp/CMakeLists.txt` with a
  `tests/cpp/<module>/CMakeLists.txt`, and `tests/python/<module>/`.
- Optionally, `scripts/lint_cpp.sh`'s `lint_dirs` and the `.clang-tidy` `HeaderFilterRegex`, to lint its C++.

## License

MIT
