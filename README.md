# vallis-chem

Molecule I/O and molecule health checks on the
[OpenEye Toolkits](https://www.eyesopen.com/), as one C++ library
(`libvallis_chem`) with Python bindings built with SWIG. Molecules created
with `openeye.oechem` in Python pass to C++ without serialization.

vallis-chem provides four modules in the `vallis.chem` package:

- **MolIO** reads and writes molecular file formats with range-based readers,
  RAII writers and pipeline operators, and lets you register new format
  handlers from your own libraries.
- **MolHealth** assesses molecule health. Its assessments report atom
  clashes, invalid valence, coincident or duplicated atoms and non-finite
  coordinates, and, for small molecules, bond lengths against Allen et al.
  (1987) and aromatic rings and conjugated groups that are not planar.
  Assessments combine into suites, every result serializes to JSON, and
  findings can be located, annotated onto the molecule and drawn.
- **select** evaluates PyMOL-style selection strings such as `ligand around 5`
  against OpenEye molecules, as atom predicates, indices, residue selectors
  and atom-bond sets.
- **annotation** records what is known about a structure (sites, regions,
  variants, connections, interactions, missing residues and more) as an
  `AnnotationSet` that can be queried, resolved to atoms of a molecule or
  design unit, attached to the molecule, read from the file header and written
  as JSON.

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

The build writes the extensions (`_MolIO_ext`, `_MolHealth_ext`, `_select_ext`, `_annotation_ext`), their SWIG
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

## MolIO

### Supported formats

The built-in OEChem handler opens every extension the OpenEye Toolkits read or
write, so formats OEChem adds later open without a MolIO change. Extensions
match case-insensitively, and each has a `.gz` variant. Common ones:

| Format | Extensions | Direction |
|--------|------------|-----------|
| SDF / MDL Mol | `.sdf`, `.sd`, `.mol`, `.mdl` | read, write |
| OEBinary | `.oeb`, `.oez` | read, write |
| SMILES | `.smi`, `.ism`, `.can`, `.usm`, `.cxsmiles` | read, write |
| MOL2 | `.mol2`, `.mol2h`, `.syb` | read, write |
| PDB | `.pdb`, `.ent` | read, write |
| mmCIF / CIF | `.cif`, `.mmcif` | read, write (MolIO native; small-molecule CIF reads through OEChem) |
| CSV, JSON, XYZ, InChI | `.csv`, `.json`, `.xyz`, `.inchi` | read, write |
| MDL RDF, ISIS sketch | `.rdf`, `.rd`, `.skc` | read only |
| Formula, SLN, InChIKey, MOPAC | `.mf`, `.sln`, `.inchikey`, `.mopac` | write only |
| Gaussian CUBE | `.cube`, `.cub` | read, write |
| FCHK | `.fchk`, `.fch` | read only |

Opening a read-only format for writing, or a write-only format for reading,
raises `FormatError`.

MolIO reads and writes mmCIF with its own handler. Besides the standard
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
from vallis.chem import MolIO

# Default: multi-conformer OEMol
for mol in MolIO.read("tests/data/STI_ideal.sdf"):
    print(mol.GetTitle(), mol.NumConfs())

# A different type for iteration
with MolIO.read("tests/data/STI_ideal.sdf") as reader:
    for mol in reader.as_type(oechem.OEGraphMol):
        print(mol.GetTitle(), mol.NumAtoms())

# Zero-copy read into one reused buffer; tell() is the byte position of the
# next record (None for formats that do not track one)
mol = oechem.OEMol()
with MolIO.read("tests/data/STI_ideal.sdf") as reader:
    while reader.read_into(mol):
        print(mol.GetTitle(), reader.tell())
```

Writing, filtering and transforming compose:

```python
big = MolIO.filter(MolIO.read("input.sdf"), lambda mol: mol.NumAtoms() > 10)
prepared = MolIO.transform(big, lambda mol: oechem.OEAddExplicitHydrogens(mol))
with MolIO.write("prepared.sdf") as writer:
    for mol in prepared:
        writer.append(mol)
```

Reading and writing take a `ReaderConfig` or `WriterConfig` for input and
output flavors, the format and the thread count. Single molecules convert to
and from `bytes` and `str` without touching the filesystem:

```python
mol = oechem.OEGraphMol()
oechem.OESmilesToMol(mol, "CCO")

blob = MolIO.to_bytes(mol)               # OEB bytes
same = MolIO.from_bytes(blob)            # -> OEMol
text = MolIO.to_string(mol, "sdf")
same = MolIO.from_string(text, "sdf")
```

`MolIO.formats()` lists the registered format handlers.

### C++

```cpp
#include "vallis/chem/MolIO/MolIO.h"

using namespace Vallis;

for (auto& mol : MolIO::read("molecules.oeb")) {
    std::cout << mol.GetTitle() << " " << mol.NumConfs() << "\n";
}

// filter and transform take a MolRange and return one; the pipe operator
// streams the result into a writer
MolIO::transform(
    MolIO::filter(MolIO::read("input.sdf"),
                  [](const OEChem::OEMolBase& mol) { return mol.NumAtoms() > 10; }),
    [](OEChem::OEMolBase& mol) { OEChem::OEAddExplicitHydrogens(mol); }
) | MolIO::write("output.sdf");
```

### Registering format plugins

A plugin implements a `MolSource` (reading), a `MolSink` (writing) and a
`FormatHandler` that ties them together, then registers the handler at file
scope:

```cpp
#include "vallis/chem/MolIO/format_registry.h"

VALLIS_MOLIO_REGISTER_FORMAT(myformat::MyHandler)
```

Python packages add handlers through the `vallis.chem.MolIO.plugins`
entry-point group; MolIO loads them when it is imported.

## MolHealth

Every assessment takes a molecule as given: nothing is added or changed. The
valence check needs implicit hydrogen counts, which OpenEye's readers assign
by default.

```python
from openeye import oechem
from vallis.chem import MolHealth

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1A6M.pdb"), mol)

result = MolHealth.make_ligand_geometry_suite().Run(mol)
for child in result.children:
    print(child.assessment, [(m.name, m.value) for m in child.metrics])
    for finding in child.findings:
        print("   ", finding.message)

report = result.to_dict()  # the same content as MolHealth.to_json(result)
```

The same in C++:

```cpp
#include "vallis/chem/MolHealth/MolHealth.h"

OEChem::OEGraphMol mol;
OEChem::oemolistream stream("tests/data/1A6M.pdb");
OEChem::OEReadMolecule(stream, mol);
const Vallis::MolHealth::AssessmentResult result =
    Vallis::MolHealth::make_ligand_geometry_suite()->Run(mol);
std::cout << Vallis::MolHealth::to_json(result) << std::endl;
```

Each assessment also runs on its own, for example
`MolHealth.ClashAssessment().Run(mol)`, and takes an options struct where it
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

`make_ligand_geometry_suite()` runs the two ligand checks on every residue that
is not a standard amino acid, not an amino acid or nucleic acid in OEBio's
residue categories, and has at least two heavy atoms that are not metals.
Both ligand checks match on a copy of the small molecules drawn with QuacPac's
`OEHypervalentNormalization`, so MolHealth links OEQuacPac and needs a licence
that covers it. A measurement that cannot be computed, such as an angle at two
coincident atoms or any value from a non-finite coordinate, is skipped and not
counted; `atom_integrity` reports its cause. The protein checks and the
protein suites live in vallis-bio.

On Windows, OpenEye's headers pull in `windows.h`, which defines an `ERROR`
macro. MolHealth's headers protect themselves from it, so including them is
safe in any order. C++ code that itself names `Vallis::MolHealth::Status::ERROR`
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
index = MolHealth.FindingIndex(result)
for located in index.ForResidue("A", 45):
    print(located.assessment, located.finding.message)
worst_atoms = index.AtomSeverities()      # one entry per subject atom
worst_residues = index.ResidueSeverities()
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
MolHealth.annotate_molecule(mol, result)
oechem.OEWriteMolecule(oechem.oemolostream("annotated.pdb"), mol)
```

In PyMOL, `spectrum b, blue_white_red, minimum=0, maximum=3` colours the
written file by severity. The generic data tags are visible to
`openeye.oechem` only when vallis-chem is linked against the shared OpenEye
libraries, as it always is here.

The optional `vallis.chem.MolHealth.view` module draws findings in cnotebook's
3D viewer and in OEDepict depictions. It needs cnotebook, which the `view`
extra installs:

```bash
uv pip install "vallis-chem[view]"
```

```python
from vallis.chem.MolHealth import view

view.show_3d(mol, result)                  # C3D viewer, coloured by severity
view.depict_2d(ligand, ligand_result)      # OE2DMolDisplay with highlights
view.depict_2d(complex_mol, result, residue=("A", 201))
```

## select

`select` parses PyMOL-style selection strings such as `protein and chain A` or
`ligand around 5` into predicate trees and evaluates them against OpenEye
molecules. A selection can be used as an OpenEye atom predicate, anywhere OEChem
accepts one, or turned into atom indices, residue selectors and atom-bond sets.
It was ported from oeselect 1.4.1; the language is unchanged.

### Python

```python
from openeye import oechem
from vallis.chem import select

mol = oechem.OEGraphMol()
with oechem.oemolistream("tests/data/6LU7.pdb") as ifs:
    oechem.OEReadMolecule(ifs, mol)

# Atom indices of the atoms matching a query
backbone_indices = select.select(mol, "backbone and chain A")

# Number of matching atoms
num_waters = select.count(mol, "water")

# A molecule-bound predicate for OpenEye functions
pred = select.Select(mol, "ligand around 5")
for atom in mol.GetAtoms(pred):
    print(atom.GetName())
num_selected = oechem.OECount(mol, pred)

# Parse and inspect a selection without a molecule
sele = select.parse("protein and ligand around 5")
print(sele.to_canonical())  # normalized form
print(sele.is_empty())  # False
```

Functions are snake_case and classes are PascalCase. A parse failure raises
`ValueError`. `Select`, `ResidueSelector`, `HasResidueName` and `HasAtomName`
are Python classes that OpenEye accepts as atom predicates, so `mol.GetAtoms(pred)`
makes one Python call per atom; use `select.select` or `select.count` when
you need only the result.

### C++

```cpp
#include <vallis/chem/select.h>
#include <oechem.h>

using namespace vallis::chem;

// Parse once, reuse across molecules
auto sele = select::Selection::Parse("protein and not backbone");

// Create a molecule-bound evaluator
select::Select sel(mol, sele);

// Compatible with OEChem's predicate interface
for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(sel); atom; ++atom) {
    std::cout << atom->GetName() << "\n";
}

// Or use OEChem counting functions directly
unsigned int n = OEChem::OECount(mol, sel);
```

A `Selection` is immutable and safe to share across threads. Each thread should
create its own `Select`, which keeps a per-molecule evaluation context with
lazily built caches. Two threads must not run selections on the same molecule at
the same time, because selecting tags the molecule's atoms (the component tagger
writes OEChem generic data on them).

### Residue selectors

In addition to selection strings, `select` provides residue selectors for
workflows that need stable residue-level identifiers. A `Selector` identifies
one residue using the format `NAME:NUMBER:ICODE:CHAIN`, such as `ALA:123: :A`.
The insertion-code field is a single space for residues without an insertion
code.

Use selector helpers to extract the residues matched by a normal selection,
store those residue IDs, and later reapply them as an OpenEye atom predicate.
Selector sets are returned in selector order: chain, residue number, insertion
code, then residue name.

#### Python

```python
from vallis.chem.select import (
    ResidueSelector,
    Select,
    Selector,
    get_selector_string,
    mol_to_selector_set,
    selector_set,
)

#################################################################
# Example 1: Using an existing selection
sele = Select(mol, "ligand around 5")
selectors = selector_set(sele)
for s in selectors:
    print(s.to_string())

#################################################################
# Example 2: Using a molecule and selection
selectors = selector_set(mol, "ligand around 5")
for s in selectors:
    print(s.to_string())

#################################################################
# Example 3: Parse from strings
selectors = selector_set("ALA:123: :A,GLY:124: :A")
for s in selectors:
    print(s.to_string())

# Alternative
s = Selector.from_string("ALA:123: :A")
print(s.name, s.residue_number, s.chain)

#################################################################
# Example 4: Use selectors as a predicate

# Match all atoms that belong to the selected residues.
residue_pred = ResidueSelector(selectors)
for atom in mol.GetAtoms(residue_pred):
    print(atom.GetName())

#################################################################
# Example 5: Selectors from an entire molecule
all_residues = mol_to_selector_set(mol)
```

#### C++

```cpp
#include <vallis/chem/select.h>

using namespace vallis::chem;

// Extract Selector objects for residues with atoms matching a selection.
std::set<select::Selector> active_site =
    select::selector_set(mol, "ligand around 5");

// Existing parsed selections are accepted too.
select::Selection selection = select::Selection::Parse("ligand around 5");
std::set<select::Selector> same_selectors =
    select::selector_set(mol, selection);

// Molecule-bound Select objects are accepted too.
select::Select selector(mol, "ligand around 5");
std::set<select::Selector> selector_residues =
    select::selector_set(selector);

// Parse one or more selectors. Commas, semicolons, tabs, and newlines are accepted.
std::set<select::Selector> selectors =
    select::parse_selector_set("ALA:123: :A,GLY:124: :A");

// Use selectors as an OpenEye-compatible atom predicate.
select::ResidueSelector residue_sel(active_site);
for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(residue_sel); atom; ++atom) {
    std::cout << atom->GetName() << "\n";
}

// Convert atoms or residues back to selector strings.
select::Selector one = select::Selector::FromString("ALA:123: :A");
std::string residue_id = one.ToString();

OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms();
if (atom) {
    std::string atom_selector = select::get_selector_string(*atom);
}
```

### Atom/bond sets

`atom_bond_set` materializes a selection into an OpenEye `OEAtomBondSet`: every
selected atom plus every bond whose begin and end atoms are *both* selected.
Bonds with only one selected endpoint are excluded. The set holds pointers into
the molecule, so the molecule must outlive it.

#### Python

```python
from vallis.chem.select import Select, atom_bond_set, parse

# From a molecule and selection string
abset = atom_bond_set(mol, "ligand")
print(abset.NumAtoms(), abset.NumBonds())

# From a parsed selection
abset = atom_bond_set(mol, parse("protein and chain A"))

# From a molecule-bound Select
pred = Select(mol, "ligand around 5")
abset = atom_bond_set(pred)
```

#### C++

```cpp
#include <vallis/chem/select.h>

using namespace vallis::chem;

// From a molecule and selection string
OEChem::OEAtomBondSet abset = select::atom_bond_set(mol, "ligand");

// From a parsed selection
select::Selection sele = select::Selection::Parse("protein and chain A");
OEChem::OEAtomBondSet abset2 = select::atom_bond_set(mol, sele);

// From a molecule-bound Select
select::Select selector(mol, "ligand around 5");
OEChem::OEAtomBondSet abset3 = select::atom_bond_set(selector);
```

### Selection language reference

#### Atom Properties

| Keyword             | Syntax                        | Examples                                |
|---------------------|-------------------------------|-----------------------------------------|
| `name`              | Atom name (glob patterns)     | `name CA`, `name C*`, `name CA+CB+N`    |
| `resn`              | Residue name (glob patterns)  | `resn ALA`, `resn AL*`                  |
| `resi`              | Residue number                | `resi 42`, `resi 1-100`, `resi > 50`    |
| `chain`             | Chain identifier              | `chain A`                               |
| `elem`              | Element symbol                | `elem C`, `elem Fe`                     |
| `index`             | Atom index (zero-based)       | `index 0`, `index 0-99`, `index >= 100` |
| `id` / `serial`     | Atom serial number            | `id 42`, `id 1-100`, `id > 50`          |
| `alt`               | Alternate location            | `alt A`                                 |
| `b` / `bfactor`     | B-factor (temperature factor) | `b > 30.0`, `b 20.0-50.0`               |
| `frag` / `fragment` | Fragment number               | `frag 1`, `frag 1-3`                    |

#### Component Types

| Keyword            | Description                                                |
|--------------------|------------------------------------------------------------|
| `protein`          | Atoms in standard amino acid residues                      |
| `ligand`           | Atoms in unrecognized residues (default classification)    |
| `water`            | Water molecules (HOH, WAT, H2O, and variants)              |
| `solvent`          | Water and common solvents (DMS, GOL, PEG, and others)      |
| `organic`          | Carbon-containing atoms excluding protein and nucleic acid |
| `backbone` / `bb`  | Protein backbone atoms (N, CA, C, O)                       |
| `sidechain` / `sc` | Protein sidechain atoms (excludes N, CA, C, O, OXT)        |
| `metal` / `metals` | Metal ions (Li, Na, Mg, K, Ca, Fe, Zn, Cu, and others)     |
| `capping` / `caps` | Terminal capping groups (ACE, NME)                          |

#### Atom Types

| Keyword                                       | Description                            |
|-----------------------------------------------|----------------------------------------|
| `heavy`                                       | Non-hydrogen atoms (atomic number > 1) |
| `hydrogen` / `h`                              | All hydrogen atoms                     |
| `polar_hydrogen` / `polar_hydrogens` / `polarh` | Hydrogens bonded to N, O, or S         |
| `nonpolar_hydrogen` / `nonpolar_hydrogens` / `apolarh` | Hydrogens bonded to C                  |

#### Secondary Structure

| Keyword | Description                           |
|---------|---------------------------------------|
| `helix` | Alpha helix residues                  |
| `sheet` | Beta sheet residues                   |
| `turn`  | Turn residues                         |
| `loop`  | Residues not in helix, sheet, or turn |

#### Distance Operators

| Keyword             | Description                                                            |
|---------------------|------------------------------------------------------------------------|
| `<sele> around <r>` | Atoms within *r* angstroms of reference selection, excluding reference |
| `<sele> expand <r>` | Atoms within *r* angstroms of reference selection, including reference |
| `<sele> beyond <r>` | Atoms farther than *r* angstroms from reference selection              |

#### Expansion Operators

| Keyword          | Description                                              |
|------------------|----------------------------------------------------------|
| `byres <sele>`   | Expand to complete residues containing any matching atom |
| `bychain <sele>` | Expand to complete chains containing any matching atom   |

#### Logical Operators

Operator precedence from highest to lowest: `not`, `and`, `or`, `xor`. Parentheses override precedence.

| Operator | Aliases | Description         |
|----------|---------|---------------------|
| `not`    | `!`     | Logical negation    |
| `and`    | `&`     | Logical conjunction |
| `or`     | `\|`    | Logical disjunction |
| `xor`    | `^`     | Exclusive or        |

#### Special Keywords

| Keyword | Description        |
|---------|--------------------|
| `all`   | Matches every atom |
| `none`  | Matches no atoms   |

#### Hierarchical Macro Syntax

The `//chain/resi/name` syntax provides compact selections. Omitted fields act as wildcards:

```
//A//CA      chain A, any residue, atom name CA
//A/42/      chain A, residue 42, all atoms
///100/      any chain, residue 100, all atoms
//A/42/CA    chain A, residue 42, atom name CA
```

#### Multi-value Syntax

The `+` separator allows matching multiple values in a single keyword:

```
name CA+CB+N       atoms named CA, CB, or N    equal to: (name CA or name CB or name N)
resn ALA+GLY+VAL   residues ALA, GLY, or VAL   equal to: (resn ALA or resn GLY or resn VAL)
```

## annotation

`annotation` keeps what is known about a structure in an `AnnotationSet`: typed
annotations (`SiteAnnotation`, `RegionAnnotation`, `VariantAnnotation`,
`ConnectionAnnotation`, `InteractionAnnotation`, `MissingAnnotation`,
`SegmentAnnotation` and the plain `Annotation`), each pointing at residues,
atoms, reference-sequence positions, components or points through targets. A set
also holds reference sequences and the maps that align a chain to them. It is
queried, resolved to atoms of an OpenEye molecule or design unit, attached to
the molecule, filled from the mmCIF or PDB header and read and written as JSON.

### Python

```python
from pathlib import Path

from openeye import oechem

from vallis.chem.annotation import (
    ANNOTATION_IDS_TAG,
    AnnotationSet,
    AtomKey,
    JsonWriteOptions,
    MirrorOptions,
    ReferenceSequence,
    ResidueKey,
    ResolveOptions,
    SiteAnnotation,
    StringVector,
    align_to_reference,
    annotate_from_header,
    get_annotations,
    mirror_to_atoms,
    resolve,
    set_annotations,
)

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1crn.pdb"), mol)

# Build a catalytic site: the catalytic cysteine and its sulfur atom
cys = ResidueKey()
cys.chain = "A"
cys.number = 3
cys.name = "CYS"
sg = AtomKey()
sg.residue = cys
sg.atom_name = "SG"
annotations = AnnotationSet()
site_id = annotations.Add(SiteAnnotation.Catalytic(cys, sg))  # "a1"

# Query by kind and type, residue or atom. Results are typed copies.
sites = annotations.find(kind="site", type="catalytic")
on_residue = annotations.ForResidue(cys)
on_atom = annotations.ForAtom(sg)
assert len(sites) == len(on_residue) == len(on_atom) == 1

# Resolve the targets to atoms; targets that match nothing are reported
resolution = resolve(annotations, mol)
atoms = resolution.AtomsFor(site_id)  # AtomPosition list; .index is the atom index
print([a.index for a in atoms])
for unresolved in resolution.Unresolved():
    print(unresolved.annotation_id, unresolved.reason)  # e.g. "no residue A:999"
options = ResolveOptions()
options.strict = True  # resolve(annotations, mol, options) raises ValueError instead
resolve(annotations, mol, options)

# Attach the set to the molecule
set_annotations(mol, annotations)
assert get_annotations(mol).to_json() == annotations.to_json()

# Mirror the annotation ids onto the atoms of the sites
mirror = MirrorOptions()
mirror.kinds = StringVector(["site.catalytic"])
mirror_to_atoms(mol, annotations, mirror)
marked = [a for a in mol.GetAtoms() if a.HasData(ANNOTATION_IDS_TAG)]
assert len(marked) == 6  # CYS 3: N, CA, C, O, CB, SG

# JSON, with options that filter what is written
write_options = JsonWriteOptions()
write_options.kinds = StringVector(["site"])
write_options.indent = 2
text = annotations.to_json(write_options)
back = AnnotationSet.from_json(annotations.to_json())
assert len(back) == 1

# Annotate from the header of a structure file
header_mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/6LU7.pdb"), header_mol)
from_header = AnnotationSet()
ids = annotate_from_header(header_mol, from_header)
covalent = from_header.find(kind="connection", type="covalent")
assert ids and covalent

# Align a chain to a reference sequence held by the set
fasta = Path("tests/data/sequences/P0DTD1.fasta").read_text().splitlines()
reference = ReferenceSequence()
reference.id = "UniProtKB:P0DTD1"
reference.sequence = "".join(line for line in fasta if not line.startswith(">"))
from_header.AddReference(reference)
chain_map = align_to_reference(from_header, "UniProtKB:P0DTD1", header_mol, "A")
assert chain_map.ConstructToReference(1) == 3264
```

The Python example is assembled from `tests/python/annotation`: building the
site from `test_json.py`, queries from `test_set.py`, resolution, strict mode,
attaching and the atom mirror from `test_attach_resolve.py`, the header from
`test_header.py` and the alignment from `test_sequences.py`.

### C++

```cpp
#include <vallis/chem/annotation.h>
#include <oechem.h>

using namespace vallis::chem::annotation;

OEChem::OEGraphMol mol;
// ... read 1crn.pdb into mol

// Build a catalytic site
ResidueKey cys;
cys.chain = "A";
cys.number = 3;
cys.name = "CYS";
AtomKey sg;
sg.residue = cys;
sg.atom_name = "SG";
AnnotationSet set;
set.Add(SiteAnnotation::Catalytic(cys, sg));

// Query
const std::vector<Annotation> sites = set.OfKind(KIND_SITE);
const std::vector<Annotation> on_residue = set.ForResidue(cys);
const std::vector<Annotation> on_atom = set.ForAtom(sg);
Query q;
q.tags_any = {"kinase", "missing"};
const std::vector<Annotation> tagged = set.Find(q);

// Resolve the targets to atom positions
const Resolution resolution = resolve(set, mol);
for (const AtomPosition& position : resolution.AtomsFor("a1")) {
    // position.index is the atom index in mol
}
for (const UnresolvedTarget& u : resolution.Unresolved()) {
    // u.annotation_id and u.reason, e.g. "no residue A:999"
}

// Attach the set to the molecule and read it back
set_annotations(mol, set);
const AnnotationSet attached = get_annotations(mol);

// Mirror the annotation ids onto the atoms
MirrorOptions mirror;
mirror.kinds = {"site.catalytic", "region"};
mirror_to_atoms(mol, set, mirror);

// JSON, with options
JsonWriteOptions options;
options.kinds = {"site"};
options.indent = 2;
const std::string text = to_json(set, options);
const AnnotationSet restored = from_json(text);

// Annotate from the header of an mmCIF or PDB structure
OEChem::OEGraphMol header_mol;
// ... read 6LU7.pdb into header_mol
AnnotationSet from_header;
const std::vector<std::string> ids = annotate_from_header(header_mol, from_header);

// Align a chain to a reference sequence held by the set
ReferenceSequence reference;
reference.id = "UniProtKB:P0DTD1";
reference.sequence = polyprotein;  // read from a FASTA file
from_header.AddReference(reference);
const SequenceMap chain_map = align_to_reference(from_header, "UniProtKB:P0DTD1", header_mol, "A");
const int first = chain_map.ConstructToReference(1);  // 3264 for chain A of 6LU7
```

The C++ calls come from `tests/cpp/annotation`: the site and the attach and
mirror calls from `test_attach.cpp`, queries from `test_query.cpp`, resolution
from `test_resolve.cpp`, the JSON options from `test_json.cpp`, the header from
`test_header.cpp` and the alignment from `test_align.cpp`.

## Command line

Installing the package installs the `mol_doctor` command, which runs the
assessments on structure files without writing Python. `python -m
vallis.chem.MolHealth.cli` runs the same command. `mol_doctor list` names the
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
| `vallis.chem.get_swig_dir()` | the SWIG interface files, for `-I` and `%import "MolHealth.i"`, `%import "select.i"` or `%import "annotation.i"` |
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
include/vallis/chem/MolIO/       MolIO public headers (version.h holds the version macros)
include/vallis/chem/MolHealth/   MolHealth public headers
include/vallis/chem/select/      select public headers (select.h includes them all)
include/vallis/chem/annotation/  annotation public headers (annotation.h includes them all)
src/MolIO/, src/MolHealth/,
src/select/, src/annotation/     Library sources
swig/                            MolIO.i, MolHealth.i, select.i, annotation.i, openeye_typemaps.i
python/vallis/chem/              The Python package and its build outputs
tests/cpp/, tests/python/        GoogleTest and pytest suites
```

## Adding a module

A module (`MolIO`, `MolHealth`, `select`, `annotation`) is a C++ namespace
(`Vallis::<Module>`; `select` and `annotation` use `vallis::chem::<module>`) built into
`libvallis_chem`, one SWIG extension and one Python subpackage. Its name appears
in each of these places, all of which a new module must be added to:

- `CMakeLists.txt`: the `VALLIS_CHEM_MODULES` list, a
  `VALLIS_CHEM_<Module>_SOURCES` list beside the others, the `.i` file in the
  `vallis_chem_sdk` target's copy list and the `_<Module>_python` target in its
  `add_dependencies` line.
- `swig/<Module>.i`, declaring `%module(package="vallis.chem") _<Module>`, and
  in `swig/CMakeLists.txt` an `openeye_add_swig_module(NAME _<Module> ...)` call
  with `-interface _<Module>_ext` and the matching
  `set_target_properties(_<Module>_python PROPERTIES OUTPUT_NAME _<Module>_ext
  ...)`.
- `include/vallis/chem/<Module>/` and `src/<Module>/` for the headers and
  sources.
- `python/vallis/chem/<Module>/__init__.py`, the subpackage that re-exports the
  proxy `_<Module>`, and the extension name `_<Module>_ext` in the `_prepare`
  list of `python/vallis/chem/__init__.py`.
- `python/pyproject.toml`: the subpackage (and any of its subpackages) in
  `[tool.setuptools] packages`.
- `pyproject.toml`: `_<Module>_python` in `[tool.scikit-build] build.targets`,
  the generated `python/vallis/chem/_<Module>.py` in ruff's `extend-exclude`
  and mypy's `exclude`, and `vallis.chem._<Module>` in the mypy override that
  skips generated modules.
- `.gitignore`: the generated `python/vallis/chem/_<Module>.py`.
- Tests: `add_subdirectory(<Module>)` in `tests/cpp/CMakeLists.txt` with a
  `tests/cpp/<Module>/CMakeLists.txt`, and `tests/python/<Module>/`.
- Optionally, `scripts/lint_cpp.sh`'s `lint_dirs` and the `.clang-tidy` `HeaderFilterRegex`, to lint its C++.

## License

MIT
