# vallis-chem

Molecule I/O, molecule health checks, atom selection, structure annotations,
fingerprints, descriptors, similarity, distance matrices, clustering, density
grids, desalting, residue tables and matched molecular pair analysis on the
[OpenEye Toolkits](https://www.eyesopen.com/), as one C++ library
(`libvallis_chem`, with the matched pair store in a second,
`libvallis_chem_mmpa_store`) with Python bindings built with SWIG. Molecules
created with `openeye.oechem` in Python pass to C++ without serialization.

vallis-chem provides fourteen modules in the `vallis.chem` package:

- **io** reads and writes molecular file formats with range-based readers,
  RAII writers and pipeline operators, and lets you register new format
  handlers from your own libraries. It renames and removes chains with the
  header records that name them, and builds biological assemblies and
  symmetry mates.
- **health** assesses molecule health. Its assessments report atom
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
  design unit, attached to the molecule, read from the file header, written as
  JSON and rewritten when residues are renumbered.
- **fingerprint** generates RDKit-compatible Morgan, atom pair and
  topological torsion fingerprints (dense binary, sparse binary and counted)
  and stores them in batches.
- **descriptor** computes Mordred-compatible and RDKit-compatible named
  descriptors, OpenEye molecular properties, and kallisto atom and bond
  descriptors, alone or merged through one calculator.
- **similarity** compares fingerprints and descriptor rows with scalar,
  query-to-batch (`cdist`) and SciPy-compatible condensed (`pdist`) kernels.
- **distance** computes the distance matrix of a set of molecules, or between
  two sets, from fingerprints, descriptors, shape overlays (ROCS), coordinates
  (RMSD) or maximum common substructures, in memory, sparse or on disk.
- **cluster** clusters molecules from a distance matrix, a comparison,
  fingerprints or scaffolds with ten algorithms, and scores, tunes and
  combines the results. Both are imported from oecluster 5.30.0.
- **grid** reads and writes CCP4 and MRC density maps as `OESkewGrid`
  objects, keeps their origin and symmetry records, interpolates density
  (periodically for a map that tiles space) and combines maps. It is imported
  from maptitude 0.6.5.
- **desalt** removes salt and solvent components from molecules, using
  patterns compiled into the library. It is imported from oedesalt 0.1.3.
- **geometry** finds the points near a position with a uniform grid
  (`NeighborGrid`), superposes one set of points on another
  (`superpose_points`) and measures the solvent-accessible areas of spheres
  (`solvent_accessible_areas`).
- **hierarchy** groups a molecule's atoms into residues (`ResidueTable`) and
  looks them up by residue key, chain, atom name, residue selector and distance;
  `ResidueRenumbering` maps old residue keys to new ones.
- **mmpa** finds matched molecular pairs with four methods, summarizes and
  predicts property changes by transform, with Kramer uncertainty statistics,
  finds and ranks matched molecular series, and saves analyses to a DuckDB
  store. It is imported from oemmpa 6.0.0.

Fingerprint and descriptor batches are built from io readers on worker
threads, keep each molecule's title and record index, and export to Arrow
without copying their numeric storage (descriptor validity, bool and string
columns are packed on the first export and kept); io reads and writes them as
Parquet and Arrow IPC files.

The `mol_doctor` command runs the assessments on structure files, `mol_distance`
writes distance matrices, `mol_cluster` clusters them, and `mol_mmpa` runs
matched pair analyses of SMILES and property files. The package also ships
a build SDK, so that other libraries (vallis-bio, which adds the
protein checks) compile against vallis-chem and share its single copy of the
library.

vallis-chem is built from oeio 0.7.6, the chemistry half of oehealth
0.4.0, oeselect 1.4.1, oefp 0.3.0, maptitude 0.6.5, oedesalt 0.1.3,
oecluster 5.30.0 and oemmpa 6.0.0. oefp's names map to vallis-chem's in
[`docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv`](docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv),
oecluster's in
[`docs/hyperpowers/specs/2026-12-27-cluster-port-api-map.tsv`](docs/hyperpowers/specs/2026-12-27-cluster-port-api-map.tsv),
and oemmpa's in
[`docs/hyperpowers/specs/2026-12-24-mmpa-port-api-map.tsv`](docs/hyperpowers/specs/2026-12-24-mmpa-port-api-map.tsv).
See [CHANGELOG.md](CHANGELOG.md).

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

pyarrow is optional. vallis-chem carries its own private Arrow C++ and hands
tables over through the Arrow PyCapsule interface (`__arrow_c_stream__`), so
any pyarrow from version 14 on and polars read its batches and tables, and
neither is a dependency.

## Prerequisites

- OpenEye C++ SDK (headers; the libraries come from the Python wheel below)
- OpenEye Python Toolkits (`openeye-toolkits`), installed in the interpreter
  that builds and runs vallis-chem. vallis-chem links the shared libraries
  that wheel ships, and configuring fails when it is not found.
- CMake >= 3.26
- Boost headers, for the Maestro reader and writer (`brew install boost`,
  `dnf install boost-devel`); no Boost library is linked
- SWIG >= 4.4.1 (4.5.1 is what the repositories are built with; 4.4.0 generates
  stable-ABI wrappers that do not compile against Python 3.13 or newer)
- Python >= 3.11
- patchelf on Linux, so editable builds can add the OpenEye library
  directories to the extensions' RPATH
- Network access for the first build in a new build directory, which
  downloads Apache Arrow C++ 26.0.1 and compiles it as a static library (this
  takes several minutes). Set `VALLIS_ARROW_PREFIX` to a directory that
  already holds that build (for example `build/arrow-prefix`) to reuse it. The
  build is reused only when the `vallis-arrow-options.txt` it left there matches
  what this configure would build (Arrow release, options, compiler versions,
  macOS deployment target); otherwise Arrow is rebuilt into that directory, and
  the configure output says why.
- Network access also for DuckDB 1.5.4, which the first build in a new build
  directory downloads and compiles as a static library for the mmpa store. Set
  `VALLIS_DUCKDB_PREFIX` to a directory that already holds that build to reuse
  it; a prefix that holds DuckDB 1.5.4 is used as it is.

## Install and build

### 1. Create the environment

Each checkout has its own virtual environment. Install `openeye-toolkits` into
it from OpenEye's package index alone, then numpy, the command line
dependencies (click, rich, rich-click) and pytest from PyPI. The conformance
tests also use pyarrow, polars, RDKit, SciPy and scikit-learn, and skip what
is not installed; none of them is a runtime dependency. The mmpa tests also use
pandas and the `duckdb` package.

```bash
uv venv --python 3.12
uv pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
uv pip install numpy click rich rich-click pytest
uv pip install pyarrow polars rdkit scipy scikit-learn   # optional, for the tests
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

The build writes the extensions (`_io_ext`, `_health_ext`, `_select_ext`,
`_annotation_ext`, `_fingerprint_ext`, `_descriptor_ext`, `_similarity_ext`,
`_distance_ext`, `_cluster_ext`, `_grid_ext`, `_desalt_ext`, `_geometry_ext`,
`_hierarchy_ext`, `_mmpa_ext`), their SWIG proxies, `libvallis_chem` and
`libvallis_chem_mmpa_store` into `python/vallis/chem/`, and stages the SDK in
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

Bare `mypy` needs `--python-executable .venv/bin/python` to see numpy, click,
rich and pytest.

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
| `VALLIS_ARROW_PREFIX` | `<build>/_deps/arrow-install` | Install prefix of the private static Arrow; a build there is reused when its `vallis-arrow-options.txt` matches, and otherwise replaced |
| `VALLIS_DUCKDB_PREFIX` | `<build>/_deps/duckdb-install` | Install prefix of the private static DuckDB; a build of the pinned version there is used as it is |

The `tsan` preset builds the C++ tests with ThreadSanitizer into `build/tsan`
(`-fsanitize=thread -g`, no Python bindings). Like `debug`, it needs a user
preset that inherits it and sets `OPENEYE_ROOT` and `Python3_EXECUTABLE`, as the
`local` example above does; with one named `local-tsan`:

```bash
cmake --preset local-tsan
cmake --build --preset local-tsan --target vallis_chem_select_tests
ctest --test-dir build/tsan -R 'Tagger' --output-on-failure
```

ThreadSanitizer checks vallis-chem's own code only. The OpenEye libraries are
not instrumented, so a race inside them stays invisible to it.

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
| Maestro | `.mae`, `.mae.gz`, `.maegz` | read, write (see "Maestro files") |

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
output flavors and the format. Single molecules convert to and from `bytes` and
`str` without touching the filesystem:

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

#### Renumbering residues

`io::structure::renumber_residues` gives the residues of a `Structure`, and the
header records that name them, the numbers of a
`hierarchy::ResidueRenumbering`. It does not change a molecule: change the
residue data of the atoms yourself, the same way, and then
`io::structure::write_header` replaces the header data (PDB data pairs and
mmCIF block) of the molecule and its conformers.

```cpp
#include <oechem.h>

#include "vallis/chem/hierarchy.h"
#include "vallis/chem/io/structure/oemol_bridge.h"
#include "vallis/chem/io/structure/renumber.h"

using namespace vallis::chem;

OEChem::OEGraphMol mol;
// ... read 1crn.pdb into mol

// Add 100 to every residue number. The map takes every residue of the molecule,
// changed or not; set polymer to false for waters and ligands.
const hierarchy::ResidueTable table(mol);
std::vector<hierarchy::RenumberedResidue> residues;
for (const hierarchy::Residue& residue : table.Residues()) {
    hierarchy::RenumberedResidue entry{residue.key, residue.key};
    entry.to.number += 100;
    residues.push_back(entry);
}
const hierarchy::ResidueRenumbering renumbering(residues);

io::structure::Structure s = io::structure::from_oemol(mol);
const std::vector<io::structure::DroppedRecord> dropped =
    io::structure::renumber_residues(s, renumbering);

for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
    residue.SetResidueNumber(residue.GetResidueNumber() + 100);
    OEChem::OEAtomSetResidue(&*atom, residue);
}
io::structure::write_header(s, mol);
```

A residue the molecule lacks, such as an unobserved one, moves with its
neighbors in the chain. A record that names a residue without a new number is
removed and returned in `dropped`; a `SITE` record loses only that residue, and a `SHEET` record only
that strand. It throws `std::invalid_argument`, and leaves the structure as it
was, when a residue with atoms has no new number, or when two residues of one
name that were apart would get one number in a model, or where one of them has
HET data. Old numbers stay in text, such as a `REMARK` other than 465 and 470,
in the mmCIF categories the library does not model
(`Structure::extra_categories`), and in the PDB records it keeps verbatim
(`Structure::extra_pdb_records`, `HET` excepted), which include a record family
the PDB reader could not decode.
[`renumber.h`](include/vallis/chem/io/structure/renumber.h) gives every rule.

### Chains, assemblies and symmetry mates

`rename_chains` and `remove_chains` change the chains of a molecule in place,
in its atoms and in every header record that names a chain: SEQRES, DBREF,
SEQADV, MODRES, HET, HELIX, SHEET, SSBOND, LINK, CISPEP, SITE, REMARK 350, 465
and 470, the entities, and the mmCIF items kept beside them. A chain is named by
its whole id, `OEResidue::GetExtChainID()`, which is the author chain of an
mmCIF file; `""` is the chain of atoms without an id. Free text, mmCIF label
ids and the mmCIF categories that the library does not model keep the old
names; [`structure/chains.h`](include/vallis/chem/io/structure/chains.h) gives
every rule. A call that raises leaves the molecule as it was.

- `rename_chains(mol, names)` applies all new names at once, so
  `{"A": "B", "B": "A"}` swaps two chains. It raises `ValueError` for a chain
  the molecule lacks, a new name that is empty or has a comma, a colon, a
  semicolon, a quotation mark, white space or a control character, and a name
  that two chains would share.
- `remove_chains(mol, chains)` takes out the atoms and the records of the
  chains. SITE and SHEET lose only the residues or strands of a removed chain,
  every other record that names one goes, and so do an entity and an assembly
  that have no chain left. It raises `ValueError` for a chain the
  molecule lacks.
- An annotation set attached to the molecule names residues by chain, so
  `rename_chains` refuses to rename while one is attached, unless `attached` is
  `io.AttachedAnnotations_CLEAR`, which removes the set, or
  `io.AttachedAnnotations_REWRITE`, which replaces it by its
  `annotation.rename_chains` copy. `remove_chains` leaves the set as it is, and
  its residues of a removed chain are reported as unresolved.
- PDB records have one column for a chain. A molecule read from a PDB file gets
  an MMCIF block in its header when a chain gets a longer name, and its PDB data
  pairs leave out the records of that chain, so the block has every record under
  the right name and an mmCIF file keeps them all.

`list_assemblies(mol)` reads the biological assemblies of REMARK 350 or of
mmCIF's assembly categories, in the order of the file. Each has an id, what the
authors and software call it, and its parts: author chains and the operations
applied to them. An operation of mmCIF can be a product such as `(X0)(1-60)`,
which gives `X0-1` to `X0-60`, the right factor applied first. Where mmCIF gives
only part of an author chain to an assembly, such as the protein without its
ligand, the whole chain counts. Sub-assemblies of point, helical and
icosahedral entries are left out, as REMARK 350 leaves them out. The order is
lost in one case: a file that mixes assemblies REMARK 350 can express with ones
made by a product of operators gets its numeric assembly ids sorted when io's
own mmCIF reader reads it, which keeps the two kinds apart. Read by OEChem's
mmCIF reader, it keeps its order.

A range of operators such as `(1-60)` may hold no more integers than the file
defines operators, and an expression may give at most 100000 operations (2BUK
gives 60); a file with an expression beyond either raises `ValueError`, before
its operations are spelled out. This guards a file that `io.read` reads.
OEChem's own `oemolistream` spells out the ranges itself while it reads an mmCIF
file, so there a hostile range such as `(1-20000000)` takes some 1.3 GB before
vallis-chem sees the molecule.

`expand_assembly(mol, id="1")` builds an assembly as a new molecule, with a copy
of each of its chains for each different operation applied to it; chains the
molecule lacks are passed over. `symmetry_mates(mol, distance)` builds the
molecule and its crystal around it: the chains of `mol` unchanged, then a copy
of every whole chain of the crystal that has an atom within `distance`
angstroms of an atom of `mol`. Both leave `mol` unchanged and return an
`Expansion`: the new `molecule`, and in `copies` one `ChainCopy` for each of its
chains, in its order, with the new id (`chain`), the chain it is a copy of
(`source`), the operation (`operation`) and the `geometry.RigidTransform` that
moved it (`transform`).

- A copy has the atoms, bonds, charges, residue data, occupancies and B-factors
  of its source, with its anisotropic B-factors rotated. A bond between two
  chains is copied when one operation copies both. Atom serial numbers are
  counted anew.
- Atoms on a symmetry axis are copied like all others, so copies can lie on one
  another: assembly 3 of 4INS has three zinc ions at each of two places, each
  with an occupancy of 0.33, as wwPDB's assembly file has them. Count such atoms
  once where it matters, as for areas (see [geometry](#geometry)) or clashes.
  `symmetry_mates` leaves out only a copy that lies on its own chain, every atom
  within 0.2 angstroms of its source, such as an ion on an axis that is a chain
  of its own.
- The header of the new molecule describes it. Each record that names chains is
  there once for every operation that copied all of them, with the new names;
  helices, sheets and sites get new ids where theirs are taken, and label ids of
  copies follow the `-2` rule below. It lacks what is true of the input only:
  links to a symmetry mate, the crystal cell, the space group, ORIGX, SCALE,
  MTRIX, REMARK 290 and every assembly. So a second call would not copy the
  copies, and `symmetry_mates` refuses the new molecule. An annotation set
  attached to `mol` is not carried. Rows of mmCIF categories that the library
  keeps whole, such as `_pdbx_refine_tls_group`, are repeated the same way;
  anisotropic displacements in such rows hold for the frame of `mol`, so a copy
  that moves has none, and the TLS groups of a copy that moves keep their
  `refine_tls_id`, whose origin and tensors are those of the frame of `mol`.
- `expand_assembly` raises `ValueError` when the molecule has no assemblies or
  none with the id (the message lists the ids), an operation of the assembly is
  not defined in the file, or the molecule has none of its chains.
- `symmetry_mates` reads the cell and space group of CRYST1, or `_cell` and
  `_symmetry`, by gemmi's space-group tables, in the frame SCALE gives where it
  differs from the cell's. Its operations are all those of the space group, the
  centering included, with cell translations, and `ChainCopy.operation` is the
  triplet with the translation, such as `-y+1,x-y,z`. An improper operation, as
  in `P -1`, makes a mirror image, whose transform has determinant -1. Copies by
  non-crystallographic symmetry are not made: a file whose MTRIX records are not
  marked as given lacks those chains, and `expand_assembly` may build them. It
  raises `ValueError` for a molecule without a cell (or with the cell of 1
  angstrom of a structure without a crystal), an unknown space group, a cell
  that a lattice cannot have, a molecule without atoms, or a distance that is
  not finite and positive. It also refuses a search of more than 100000
  operations with cell translations, or more than 10000 copies of chains, which
  only a cell far smaller than the distance or the molecule calls for: 4INS makes
  54 copies at 5 angstroms, 1IGT 48 at 25 angstroms.

The copies of a chain are named in one of two ways:

- `names="numbered"` (`CopyNames::NUMBERED`, the default): the first copy of a
  chain keeps its id and the next ones are `A-2`, `A-3` and so on, as in
  wwPDB's assembly files. The copy by the identity is the first wherever its
  operation stands. A name that is taken is passed over, so a molecule with the
  chains `A` and `A-2` gets `A-3` for the second copy of `A`. An mmCIF file
  keeps these names.
- `names="short"` (`CopyNames::SHORT`): every chain has one character. A chain
  keeps its own when that has one character and is free, and the others get the
  free ones from A to Z, a to z and 0 to 9, in the order of the result. More
  than 62 chains raise `ValueError`.

PDB and Maestro files hold one character for a chain, so write the result to
them with `"short"`. OEChem's PDB writer gives a chain with a longer id a free
character of its own choosing, without a word (the `A-2` of assembly 5 of 4INS
becomes `C`), and as soon as one atom has a longer id it takes none of the PDB
data pairs, so the file has hardly any header. `OEWriteMolecule` gives the
molecule it writes those names as well; io's writers write a copy. A Maestro
file keeps the first character, so `A`, `A-2` and `A-3` become one chain `A`.
The same holds for a molecule whose chains `rename_chains` gave longer names.

#### Python

The examples run one after another on 4INS, insulin, which has a crystal, seven
assemblies, and zinc ions on its three-fold axis.

```python
from openeye import oechem
from vallis.chem import io, select

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/4INS.pdb"), mol)

for assembly in io.list_assemblies(mol)[2:4]:
    print(assembly.id, assembly.software_unit, assembly.parts)

# Assembly 3: chains A to D, each copied by operations 1, 2 and 3
dodecamer = io.expand_assembly(mol, "3")
for copy in dodecamer.copies[3:6]:
    print(copy.chain, copy.source, copy.operation)

# The zinc ions lie on the three-fold axis, so their copies coincide
for index in select.select(dodecamer.molecule, "elem Zn"):
    atom = dodecamer.molecule.GetAtom(oechem.OEHasAtomIdx(index))
    residue = oechem.OEAtomGetResidue(atom)
    x, y, z = dodecamer.molecule.GetCoords(atom)
    print(residue.GetExtChainID(), f"z={z:.2f}", f"occupancy={residue.GetOccupancy():.2f}")

# One character for each chain, for PDB and Maestro files
short = io.expand_assembly(mol, "3", names="short")
print("".join(copy.chain for copy in short.copies))

# Every chain of the crystal with an atom within 5 angstroms of the molecule
mates = io.symmetry_mates(mol, 5.0)
print(len(mates.copies), mates.copies[4].chain, mates.copies[4].operation)

# Rename and remove chains, in the atoms and in the header
io.rename_chains(mol, {"A": "A1", "B": "B1"})
io.remove_chains(mol, {"C", "D"})
print(oechem.OEHasMMCIFData(mol), [assembly.id for assembly in io.list_assemblies(mol)])
print(io.list_assemblies(mol)[0].parts)
```

```text
3 DODECAMERIC [AssemblyPart(chains=['A', 'B', 'C', 'D'], operations=['1', '2', '3'])]
4 HEXAMERIC [AssemblyPart(chains=['C', 'D'], operations=['1', '2', '3'])]
D D 1
A-2 A 2
B-2 B 2
B z=7.89 occupancy=0.33
D z=-8.04 occupancy=0.33
B-2 z=7.89 occupancy=0.33
D-2 z=-8.04 occupancy=0.33
B-3 z=7.89 occupancy=0.33
D-3 z=-8.04 occupancy=0.33
ABCDEFGHIJKL
58 A-2 x,y,z-1
True ['1', '3', '5', '6', '7']
[AssemblyPart(chains=['A1', 'B1'], operations=['1'])]
```

Assemblies 2 and 4 had only the chains C and D, so they went with them. The
names `A1` and `B1` gave the molecule an MMCIF block.

#### C++

The functions are in `vallis/chem/io.h`. `expand_assembly` and
`symmetry_mates` fill a result molecule, which must be another molecule than
`mol`, and return the copies; they throw `std::invalid_argument` where Python
raises `ValueError`. Two functions are C++ only: `crystal_symmetry` gives the
cell (`grid::UnitCell`), the space group, its operations (`grid::SymOp`, the
identity first) and the fractional frame, or nothing for a molecule without a
crystal; `symmetry_images` gives every image of an atom, under every operation
and cell translation but the identity, that lies within a distance of given
centers, images that fall on their own atom included. It refuses a search of
more than 100000 operations with cell translations, as `symmetry_mates` does,
and returns at most 1000000 images, refusing when there would be more.

```cpp
#include <oechem.h>
#include <vallis/chem/io.h>

#include <array>
#include <iostream>
#include <optional>
#include <string>

using namespace vallis::chem;

OEChem::OEGraphMol mol;
OEChem::oemolistream ifs("tests/data/4INS.pdb");
OEChem::OEReadMolecule(ifs, mol);

// Assembly 5 with one-character names, for a PDB file
OEChem::OEGraphMol hexamer;
for (const io::ChainCopy& copy : io::expand_assembly(mol, hexamer, "5", io::CopyNames::SHORT)) {
    std::cout << copy.chain << " is " << copy.source << " by " << copy.operation << "\n";
}

// The crystal, and the images of atoms within 2.2 angstroms of chain B's zinc ion
const std::optional<io::CrystalSymmetry> crystal = io::crystal_symmetry(mol);
std::cout << crystal->space_group << ", " << crystal->operations.size() << " operations\n";
const OEChem::OEAtomBase* zinc = mol.GetAtom(OEChem::OEHasAtomicNum(30));
std::array<double, 3> center{};
mol.GetCoords(zinc, center.data());
const auto trim = [](std::string text) {
    text.erase(0, text.find_first_not_of(' '));
    return text.substr(0, text.find_last_not_of(' ') + 1);
};
for (const io::SymmetryImage& image : io::symmetry_images(mol, {center}, 2.2)) {
    const OEChem::OEAtomBase* atom = mol.GetAtom(OEChem::OEHasAtomIdx(image.atom));
    const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    std::cout << trim(residue.GetName()) << " " << residue.GetResidueNumber() << " "
              << trim(atom->GetName()) << " (" << image.operation.ToString() << ")\n";
}

io::rename_chains(mol, {{"A", "C"}, {"C", "A"}});  // swap two chains
io::remove_chains(mol, {"D"});
for (const io::AssemblyInfo& assembly : io::list_assemblies(mol)) {
    std::cout << assembly.id << ":";
    for (const std::string& chain : assembly.parts.front().chains) std::cout << " " << chain;
    std::cout << "\n";
}
```

```text
A is A by 1
B is B by 1
C is A by 2
D is B by 2
E is A by 3
F is B by 3
H 3, 9 operations
HIS 10 NE2 (-y,x-y,z)
ZN 101 ZN (-y,x-y,z)
HOH 213 O (-y,x-y,z)
HIS 10 NE2 (-x+y,-x,z)
ZN 101 ZN (-x+y,-x,z)
HOH 213 O (-x+y,-x,z)
1: C B
2: A
3: C B A
4: A
5: C B
6: C B
7: C B A
```

The zinc ion lies on the three-fold axis, so two of its images fall on it, and
two images each of the NE2 of histidine 10 and of a water of chain B lie within
2.2 angstroms of it: the same atoms of three copies of the chain hold the ion.
Swapping `A` and `C` renamed them in REMARK 350, and removing `D` left every
assembly a chain.

### Maestro files

`io.read` and `io.write` handle Schrodinger Maestro files like any other
format. The classes below add the Maestro options: tag formatting, perception,
reader threads, conformer grouping and design units. Their config types are in
`vallis.chem.io.maestro`.

```python
from vallis.chem import io
from vallis.chem.io import maestro

cfg = maestro.ReaderConfig()
cfg.set_num_threads(4)
cfg.set_conf_test(io.CONF_TEST_ISOMERIC)
for mol in io.MaestroReader("poses.maegz", cfg):
    print(mol.GetTitle(), mol.NumConfs())

with io.MaestroWriter("out.mae") as writer:
    writer.write(mol)

# Conversion through the format registry
with io.write("out.sdf") as out:
    for mol in io.read("in.mae"):
        out.append(mol)
```

`MaestroReader` yields `OEGraphMol`, one per CT block, or `OEMol` when the
config's conformer test groups consecutive blocks into conformers. The writer
writes one CT block per conformer and runs no perception. A `.mae.gz` or
`.maegz` name writes gzip, and `maestro.WRITE_APPEND` (not available for gzip
names) appends to an existing file. `io.read_maestro`, `io.write_maestro` and
`io.read_maestro_design_unit` are the one-call forms.

`MaestroDesignUnitReader` reads each CT block as an `OEDesignUnit`, split into
protein, ligand, solvent and cofactors. `set_ligand_predicate`,
`set_solvent_predicate` and `set_cofactor_predicate` replace the default rules.
It reads on the calling thread and ignores the config's thread count and
conformer test.

```python
from openeye import oechem

for du in io.MaestroDesignUnitReader("prepared.mae"):
    ligand = oechem.OEGraphMol()
    du.GetLigand(ligand)
    print(ligand.NumAtoms())
```

In C++, the readers and the writer are `io::MaestroReader`, `io::MaestroWriter`
and `io::MaestroDesignUnitReader`, and their types are in `io::maestro`, all
through `vallis/chem/io.h`.

oemaestro's `oemaestro` command has no replacement command; convert files with
`io.read` and `io.write` as above.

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
The JSON report (schema version 3) has the same fields.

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
3D viewer and in OEDepict depictions. It needs cnotebook 5.3 or newer, which
the `view` extra installs:

```bash
uv pip install "vallis-chem[view]"
```

```python
from vallis.chem.health import view

view.show_3d(mol, result)                  # C3D viewer, coloured by severity
view.depict_2d(ligand, ligand_result)      # OE2DMolDisplay with highlights
view.depict_2d(complex_mol, result, residue=("A", 201))
```

`show_3d` shows every alternate location the molecule holds. Unless the input
flavor includes `OEIFlavor_PDB_ALTLOC`, OEChem's PDB reader drops every atom
whose alternate location is not blank, `A` or `1`.

## fingerprint

```python
from openeye import oechem
from vallis.chem import fingerprint, similarity

mol = oechem.OEGraphMol()
oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")  # aspirin

# An RDKit-compatible Morgan fingerprint
fp = fingerprint.morgan(mol, radius=2, num_bits=2048)
print(fp.popcount)
print(fp.words[:4])

print(similarity.compare(fp, fp, similarity.Metric.tanimoto()))
```

A generator object fixes the options once, for many molecules and for batch
builds:

```python
smiles = ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]
mols = []
for smi in smiles:
    m = oechem.OEGraphMol()
    oechem.OESmilesToMol(m, smi)
    mols.append(m)

generator = fingerprint.MorganGenerator(radius=2, num_bits=2048)
fps = [generator.fingerprint(m) for m in mols]
batch = fingerprint.Batch.from_fingerprints(fps)

# The same batch in one call
batch = fingerprint.Batch.from_molecules(mols, generator)
distances = similarity.pdist(batch, similarity.Metric.jaccard())
```

`Batch`, `SparseBatch` and `CountBatch` hold dense binary, sparse binary and
count fingerprints, and `CountBatch64` counts with 64-bit indices. Each has
`from_fingerprints`, `from_molecules` and `from_reader` (see "Fingerprints and
descriptors from files"), `titles()` and `record_indices()`, and read-only
numpy views of its storage (`Batch.words`, `SparseBatch.indices`,
`CountBatch.indices` and `counts`). A view is a snapshot: appending to the batch
afterwards copies the storage once and leaves the view as it was. The generators
are `MorganGenerator`, `AtomPairGenerator`, `TopologicalTorsionGenerator` and
`OpenEyeGenerator`; in C++ they derive from `fingerprint::Generator`, which batch
builds take. `Batch.take(indices)` returns the chosen rows of a dense batch, with
their titles and record indices.

`OpenEyeGenerator` makes OpenEye's own `"circular"`, `"tree"`, `"path"` and
`"maccs"` fingerprints. An option that is not given takes OpenEye's default, and a
value OEGraphSim would replace with one of its own is an error. These
fingerprints hold no counts, so a count batch refuses the generator:

```python
trees = fingerprint.OpenEyeGenerator("tree", num_bits=2048)
batch = fingerprint.Batch.from_molecules(mols, trees)
print(batch.take([2, 0]).record_indices())  # [2, 0]
```

A `CountBatch` built from molecules or a reader holds folded counts, or with
`unfolded=True` the counts of `morgan_sparse_count` or `atom_pair_sparse_count`.
The unfolded identifiers of topological torsions need 64 bits, so their counts
(`topological_torsion_sparse_count`) have a batch type of their own:

```python
torsions = fingerprint.CountBatch64.from_molecules(
    mols, fingerprint.TopologicalTorsionGenerator()
)
```

Sparse and counted fingerprints:

```python
folded_count = fingerprint.morgan_count(mol)
sparse_binary = fingerprint.morgan_sparse(mol)
atom_pair_count = fingerprint.atom_pair_sparse_count(mol)

print(folded_count.indices[:5])
print(folded_count.counts[:5])
print(sparse_binary.indices[:5])
print(atom_pair_count.total_count)
```

Morgan bit provenance:

```python
result = fingerprint.morgan_with_mapping(mol)
print(result.fingerprint.popcount)
print(result.mapping.bit_info())
```

OpenEye fingerprints convert both ways:

```python
from openeye import oegraphsim

ethanol = oechem.OEGraphMol()
oechem.OESmilesToMol(ethanol, "CCO")

oe_fp = oegraphsim.OEFingerPrint()
oegraphsim.OEMakeCircularFP(oe_fp, ethanol)

fp = fingerprint.from_openeye(oe_fp)
round_tripped = fingerprint.to_openeye(fp)
print(oegraphsim.OETanimoto(oe_fp, round_tripped))
```

The same in C++:

```cpp
#include "vallis/chem/fingerprint.h"
#include "vallis/chem/similarity.h"

#include <oechem.h>
#include <iostream>

using namespace vallis::chem;

int main() {
    OEChem::OEGraphMol mol_a;
    OEChem::OEGraphMol mol_b;
    OEChem::OESmilesToMol(mol_a, "c1ccccc1");
    OEChem::OESmilesToMol(mol_b, "c1ccc(O)cc1");

    fingerprint::MorganGenerator generator;
    fingerprint::Fingerprint fp_a = generator.Fingerprint(mol_a);
    fingerprint::Fingerprint fp_b = generator.Fingerprint(mol_b);

    std::cout << similarity::compare(fp_a, fp_b, similarity::Metric::Tanimoto()) << "\n";
    return 0;
}
```

| Family | Outputs | Notes |
|--------|---------|-------|
| Morgan | Folded binary, folded count, sparse binary, sparse count | Bit mapping is available for all Morgan outputs |
| Atom pair | Folded binary, folded count, sparse binary, sparse count | Topological: uses graph distances |
| Topological torsion | Folded binary, folded count, sparse binary, sparse count | |
| OpenEye | `OEFingerPrint` import and export | Numeric type metadata is kept when available |

Morgan computes ECFP-style fingerprints by default and FCFP-style ones with
`use_features=True` (Donor, Acceptor, Aromatic, Halogen, Basic, Acidic, as
RDKit defines them): `fingerprint.morgan(mol, radius=2)` is ECFP4 and
`fingerprint.morgan(mol, radius=2, use_features=True)` is FCFP4. All three
families encode chirality as RDKit does with `use_chirality=True`, read
directly from OpenEye molecules; OpenEye and RDKit represent some stereo
differently, so the encodings can differ.

## descriptor

Mordred-compatible named descriptors:

```python
from openeye import oechem
from vallis.chem import descriptor

mol = oechem.OEGraphMol()
oechem.OESmilesToMol(mol, "CCO")

row = descriptor.mordred(mol)
schema = row.schema

print(schema.schema_id)
print(row["MW"])
print(row["GeomDiameter"])  # None unless the input already has 3D coordinates

requires_3d = [
    definition.name
    for definition in schema.definitions
    if definition.prerequisites & descriptor.PREREQUISITE_COORDINATES_3D
]
print(len(requires_3d))
```

Descriptor calculation never generates 2D or 3D coordinates. A descriptor that
needs coordinates the molecule does not have is missing (`None` in Python).

RDKit-compatible named descriptors:

```python
aspirin = oechem.OEGraphMol()
oechem.OESmilesToMol(aspirin, "CC(=O)OC1=CC=CC=C1C(=O)O")

row = descriptor.rdkit(aspirin)
print(len(row.schema.names))    # 213 native RDKit 2D descriptors
print(row["MolWt"])             # 180.157...
print(row["TPSA"])              # 63.6
print(row["NumAromaticRings"])  # 1
print(row["MolLogP"])           # Wildman-Crippen SLogP
print(row["qed"])               # 0.550...
```

213 of RDKit's 2D descriptors are computed natively and match RDKit 2026.03.3
within per-descriptor tolerance tiers. RDKit is a test-time conformance
oracle, not a runtime dependency. Four of RDKit's 217 descriptors are left
out: three VSA bins that are always zero by construction (`SMR_VSA8`,
`SlogP_VSA9`, `EState_VSA11`) and `SPS` (`SpacialScore`), whose value depends
on RDKit's aromaticity perception, which differs from OpenEye's on some
conjugated ring systems.

A `Calculator` computes batches from one or more sources (`MordredSource`,
`RDKitSource`, `PropertySource`), optionally narrowed to some columns:

```python
smiles = ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]
mols = []
for smi in smiles:
    m = oechem.OEGraphMol()
    oechem.OESmilesToMol(m, smi)
    mols.append(m)

calc = descriptor.Calculator([descriptor.RDKitSource()])
batch = calc.calculate_batch(mols)
print(batch.size)               # 3
print(batch[0]["MolLogP"], batch[0]["NumHAcceptors"])
```

The Mordred and RDKit sources share many descriptor names (`BalabanJ`, `Chi0`
and `TPSA`, for example), so registering both whole raises a name-collision
error. Select the columns you want from one of them:

```python
calc = descriptor.Calculator([
    descriptor.PropertySource(),
    (descriptor.RDKitSource(), ["MolLogP", "TPSA", "qed"]),
])
print("MolLogP" in calc.schema.names)  # True
```

Sources merge by canonical identity, and the first registered source wins:

```python
calc = descriptor.Calculator([
    descriptor.MordredSource(),
    descriptor.PropertySource(),
])

# Mordred is registered first, so its MW and nHBAcc are kept and the
# property source's MolecularWeight and HBA, which mean the same, are
# dropped. XLogP has no Mordred equivalent and is kept.
print("MW" in calc.schema.names)               # True
print("MolecularWeight" in calc.schema.names)  # False
print("HBA" in calc.schema.names)              # False
print("XLogP" in calc.schema.names)            # True

batch = calc.calculate_batch(mols)
print(batch.size)
print(list(batch.schema.names)[:5])
```

A descriptor `Batch` reads as rows and columns:

```python
for row in batch:                  # rows as {name: value} dictionaries
    print(row["MW"], row["XLogP"])
print(batch[0]["MW"])

columns = batch.to_dict()          # {name: [value, ...]}
print(columns["MW"])
rows = batch.to_records()          # [{name: value}, ...]
print(rows[0]["MW"])

combined = batch + batch           # same schema, rows appended
print(combined.size)
```

kallisto atom and bond descriptors need molecules that already have 3D
coordinates:

```python
mol = oechem.OEGraphMol()
oechem.OEReadMolecule(
    oechem.oemolistream("tests/data/descriptor/kallisto_panel/ethane.sdf"), mol
)

# Per atom: coordination numbers (cn_erf, cn_cov, cn_exp), proximity (prox),
# EEQ partial charge (eeq), dynamic polarizability (alp) and van der Waals
# radii (vdw_rahm, vdw_truhlar)
atoms = descriptor.kallisto_atoms(mol)
print(atoms.atom_count)            # 8 atoms in ethane
print(atoms["eeq"])                # EEQ partial charges (e)
print(atoms.cn_erf)                # columns are attributes too

# Per directed bond: Sterimol L, B1 and B5
bonds = descriptor.kallisto_bonds(mol)
print(bonds.bond_count)            # 14 directed bonds in ethane
print(bonds["sterimol_L"])         # Bohr

print(descriptor.kallisto_atom_schema().names)
print(descriptor.kallisto_bond_schema().names)

L, B1, B5 = descriptor.kallisto_sterimol(mol, 0, 1)  # the C-C bond
print(f"Sterimol L={L:.3f} B1={B1:.3f} B5={B5:.3f}")

# Batches hold one segment per molecule
mols = []
for name in ["methane.sdf", "ethane.sdf", "methanethiol.sdf"]:
    m = oechem.OEGraphMol()
    oechem.OEReadMolecule(
        oechem.oemolistream(f"tests/data/descriptor/kallisto_panel/{name}"), m
    )
    mols.append(m)

atom_batch = descriptor.kallisto_atom_batch(mols)
bond_batch = descriptor.kallisto_bond_batch(mols)
print(len(atom_batch))                   # 3 segments
print(len(atom_batch[0]["eeq"]))         # 5 atoms in methane
print(len(bond_batch[1]["sterimol_L"]))  # 14 directed bonds in ethane
```

A molecule without 3D coordinates, or with an atom whose atomic number is
above 86, gives empty atom and bond results. Values are in kallisto's atomic
units: coordination numbers and proximity are dimensionless, EEQ charges are
in elementary charges (e), polarizabilities in cubic Bohr, and van der Waals
radii and Sterimol parameters in Bohr. The port reproduces kallisto 1.0.10's
parameter tables and numerical methods; kallisto is a test-time conformance
oracle, not a runtime dependency (https://github.com/AstraZeneca/kallisto).

| Family | Output | Notes |
|--------|--------|-------|
| Mordred-compatible | Named descriptor rows | The full Mordred 1.2.0 schema; values not implemented or not available are missing |
| RDKit-compatible | Named descriptor rows | 213 of RDKit's 2D descriptors, matched to RDKit within tolerance |
| OpenEye properties | Named descriptor rows | Molecular weights, atom counts, topological PSA, XLogP, Lipinski donors and acceptors, and others |
| Morgan | Counted integer-key rows | Unfolded Morgan environment identifiers |
| Atom pair | Counted string-key rows | Graph shortest-path distances; no coordinates needed |
| Topological torsion | Counted string-key rows | |
| kallisto | Per-atom and per-bond values | Coordination numbers, EEQ charges, polarizabilities, van der Waals radii, Sterimol; needs 3D coordinates |

## similarity

`compare` scores two fingerprints or descriptor rows, `cdist` compares every
row of one batch with every row of another, and `pdist` returns SciPy's
condensed pairwise form for one batch. The batch kernels run on a thread pool
(`num_threads`, 0 for the default).

```python
from openeye import oechem
from vallis.chem import descriptor, fingerprint, similarity

mols = []
for smi in ["c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"]:
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, smi)
    mols.append(mol)

a = fingerprint.morgan(mols[0])
b = fingerprint.morgan(mols[1])
print(similarity.compare(a, b, similarity.Metric.tanimoto()))

generator = fingerprint.MorganGenerator()
library = fingerprint.Batch.from_molecules(mols, generator)
query = fingerprint.Batch.from_molecules(mols[:1], generator)
print(similarity.cdist(query, library, similarity.Metric.tanimoto()))  # 1 x 3
print(similarity.pdist(library, similarity.Metric.jaccard(), num_threads=4))

# Descriptor batches compare numerically on the columns you name
rdkit = descriptor.Calculator([descriptor.RDKitSource()]).calculate_batch(mols)
print(similarity.pdist(rdkit, similarity.Metric.euclidean(), columns=["MolLogP", "TPSA"]))
```

`Metric` has binary set metrics (Tanimoto, Jaccard, Dice, Tversky and others)
and numeric distances (Euclidean, Manhattan, Minkowski, standardized
Euclidean, Mahalanobis, Canberra and others). `pdist` and `cdist` take any
fingerprint or descriptor batch, whichever extension built it. Both batches of
a `cdist` must be of the same type, so a `CountBatch64` does not compare with a
`CountBatch`; `compare` takes a `CountFingerprint64` with a `CountBatch64`.

To compare molecules without building a batch, and to cluster the result, see
[distance](#distance).

## distance

`pdist` compares every pair of a set and returns a `Matrix`; `cdist` compares
every item of one set with every item of another and returns a `CrossMatrix`.
Both take molecules, or an io reader, and the name of a comparison:

```python
from vallis.chem import distance, io

mols = list(io.read("tests/data/cluster/molecules.smi"))

dm = distance.pdist(mols, "fingerprint", metric="tanimoto")
print(dm)                     # Matrix(comparison='fingerprint', num_samples=500, num_pairs=124750)
print(dm.condensed[:4])       # SciPy's condensed form, without copying
print(dm.squareform().shape)  # (500, 500)
print(dm.labels[:2])          # ['CHEMBL81485', 'CHEMBL83658']

cross = distance.cdist(mols[:3], mols, "fingerprint", metric="tanimoto")
print(cross.matrix.shape)     # (3, 500)
```

| Comparison | Compares | Options (defaults) |
|------------|----------|--------------------|
| `"fingerprint"` | fingerprints of the [fingerprint](#fingerprint) module | `metric` (`"tanimoto"`), `fp_type` (`"morgan"`), `storage` (`"binary"`), `num_bits`, `radius`, `min_distance`, `max_distance`, `torsion_atom_count`, `use_chirality`, `atom_type`, `bond_type`, `p`, `tversky_alpha`, `tversky_beta` |
| `"descriptor"` | descriptors of the [descriptor](#descriptor) module | `metric` (`"standardized_euclidean"`), `sources` (`["openeye"]`), `columns`, `groups`, `variances`, `inverse_covariance`, `missing` (`"complete_case"`), `p` |
| `"rocs"` | overlaid shape and colour, for molecules with 3D coordinates | `score_type` (`"combo_norm"`), `color_ff_type` |
| `"rmsd"` | coordinates of one molecule's poses or conformers | `overlay` (`False`), `automorph` (`True`), `heavy_only` (`True`), `expand_conformers` (`True`) |
| `"mcs"` | the bonds of the maximum common substructure, as a Tanimoto | `search_mode` (`"approximate"`), `match_level` (`"default"`), `max_matches` (1024) |

`fp_type` is `"morgan"`, `"atom_pair"`, `"topological_torsion"`, or OpenEye's
`"circular"`, `"tree"`, `"path"` or `"maccs"`. An option that does not apply to
the chosen family is an error. `similarity=True` returns similarities; a metric
that has only one of the two forms refuses the other. `search_mode="exhaustive"`
finds a larger common substructure for some pairs, but not for all, and is often ten
to a thousand times slower.

The names are short for `FingerprintComparison`, `DescriptorComparison`,
`ROCSComparison`, `RMSDComparison` and `MCSComparison`. A comparison built
beforehand can be passed instead of its name, and scores single pairs:

```python
comparison = distance.FingerprintComparison(mols, fp_type="tree", num_bits=1024)
print(comparison.compare(0, 1))
dm = distance.pdist(mols, comparison)
```

`cdist` builds its comparison over both sets, so it takes a name or a class, not
a built object. Proteins are compared by vallis-bio's
`vallis.bio.compare.SuperposeComparison`, which `pdist` takes built and `cdist` as
a class.

Descriptors are standardized by the variances of the molecules given. To compare
several sets on one scale, compute the variances once and pass them on:

```python
stats = distance.descriptor_statistics(mols, sources=["rdkit"], columns=["MolLogP", "TPSA"])
dm = distance.pdist(
    mols[:50],
    "descriptor",
    sources=["rdkit"],
    columns=stats["columns"],
    variances=stats["variance"],
)
```

By default a molecule with a missing descriptor is left out of the matrix, and
`dm.params["excluded_items"]` lists it. `missing="propagate"` keeps it with NaN
distances. `missing="ignore"` compares the descriptors both molecules have, and
needs a metric that is not fitted to the set, such as `"euclidean"`.

A matrix also holds what is known of its values (`dm.facts`): whether they are
distances and satisfy the triangle inequality, and whether they are complete. The
[cluster](#cluster) module reads these before it clusters.

A matrix in memory holds n(n-1)/2 doubles, about 10 GB for 50,000 molecules. Large
sets have two other storages. `cutoff=` keeps only the distances up to a
value, in memory, and `output=` writes all of them to a memory-mapped file:

```python
near = distance.pdist(mols, "fingerprint", cutoff=0.4)
mapped = distance.pdist(mols, "fingerprint", output="distances.bin")
```

`to_file` saves a matrix with its labels, parameters and facts, and
`distance.load` reads it, also from a file that oecluster 5.30.0 wrote:

```python
dm.to_file("distances.npz")
same = distance.load("distances.npz")
```

The difference to [similarity](#similarity): `similarity.pdist` takes a batch
you have built and returns a plain array; `distance.pdist` takes molecules and
returns a matrix with its labels and facts, ready to cluster.

In C++:

```cpp
#include <vallis/chem/distance.h>

#include <oechem.h>
#include <deque>
#include <iostream>
#include <vector>

using namespace vallis::chem;

int main() {
    std::deque<OEChem::OEGraphMol> owned;
    std::vector<OEChem::OEMolBase*> mols;
    for (const char* smiles : {"c1ccccc1", "c1ccc(O)cc1", "CC(=O)O"}) {
        OEChem::OEMolBase& mol = owned.emplace_back();
        OEChem::OESmilesToMol(mol, smiles);
        mols.push_back(&mol);
    }

    distance::FingerprintOptions options;
    options.num_bits = 1024;
    distance::FingerprintComparison comparison(mols, options);
    distance::DenseStorage storage(mols.size());
    distance::pdist(comparison, storage);
    std::cout << storage.Get(0, 1) << "\n";
    return 0;
}
```

The rows of a `cdist` are the reference and its columns the fit set, which matters
for `"rocs"`: each reference searches the conformers of each fit molecule. `pdist`
scores both directions and keeps the better one.

## cluster

Ten clustering algorithms and the tools around them: quality reports,
representatives, activity scores, diverse subsets, parameter selection, stability
and consensus. This is `examples/cluster/quickstart.py`:

```python
from openeye import oechem

from vallis.chem import cluster, distance

MOLECULES = (
    ("benzene", "c1ccccc1"),
    ("toluene", "Cc1ccccc1"),
    ("phenol", "Oc1ccccc1"),
    ("ethanol", "CCO"),
    ("propanol", "CCCO"),
    ("acetic_acid", "CC(=O)O"),
)


def molecules_from_smiles(records):
    """Build titled OpenEye molecules from ``(title, smiles)`` records."""
    molecules = []
    for title, smiles in records:
        mol = oechem.OEGraphMol()
        if not oechem.OESmilesToMol(mol, smiles):
            raise ValueError(f"Could not parse SMILES for {title}: {smiles}")
        mol.SetTitle(title)
        molecules.append(mol)
    return molecules


def main():
    """Run a minimal clustering workflow."""
    molecules = molecules_from_smiles(MOLECULES)
    titles = [mol.GetTitle() for mol in molecules]

    dm = distance.pdist(
        molecules,
        "fingerprint",
        fp_type="morgan",
        metric="tanimoto",
        num_threads=1,
    )
    result = cluster.butina(dm, threshold=0.55)

    print(f"clusters: {len(result.clusters)}")
    print("representatives:")
    for cluster_id, members in enumerate(result.clusters):
        ranked = cluster.rank_representatives(members, dm, method="medoid")
        representative = ranked[0]
        member_titles = ", ".join(titles[index] for index in members)
        print(
            f"  cluster {cluster_id}: "
            f"size={len(members)} "
            f"medoid={titles[representative.member]} "
            f"radius={representative.metrics.cluster_radius:.3f} "
            f"members=[{member_titles}]"
        )


if __name__ == "__main__":
    main()
```

It prints:

```
clusters: 5
representatives:
  cluster 0: size=2 medoid=propanol radius=0.444 members=[propanol, ethanol]
  cluster 1: size=1 medoid=acetic_acid radius=0.000 members=[acetic_acid]
  cluster 2: size=1 medoid=phenol radius=0.000 members=[phenol]
  cluster 3: size=1 medoid=toluene radius=0.000 members=[toluene]
  cluster 4: size=1 medoid=benzene radius=0.000 members=[benzene]
```

The examples below use the 500 molecules and activities of the test data:

```python
import csv

from vallis.chem import cluster, distance, fingerprint, io

mols = list(io.read("tests/data/cluster/molecules.smi"))
with open("tests/data/cluster/activities.csv") as rows:
    activity = [float(row["pIC50"]) for row in csv.DictReader(rows)]
dm = distance.pdist(mols, "fingerprint")
```

### Algorithms

| Function | Clusters by | Main options | Works from |
|----------|-------------|--------------|------------|
| `butina` | neighbours within a threshold, largest group first | `threshold`, `reordering` | matrix or comparison |
| `dbscan` | density at a fixed radius | `eps`, `min_samples` | matrix or comparison |
| `hdbscan` | density over all radii | `min_cluster_size`, `min_samples`, `cluster_selection_method` | matrix or comparison |
| `agglomerative` | merging the closest groups | `n_clusters` or `distance_threshold`, `linkage` | matrix; with single linkage also a comparison |
| `k_medoids` | a fixed number of central members | `n_clusters`, `init` | matrix or comparison |
| `sphere_exclusion` | centres taken in a given order | `threshold`, `order`, `assignment` | matrix or comparison |
| `jarvis_patrick` | shared nearest neighbours | `k`, `kmin` | matrix, comparison or `KNNGraph` |
| `leiden` | communities of the shared-neighbour graph | `k`, `resolution`, `objective` | matrix, comparison or `KNNGraph` |
| `murcko` | identical Bemis-Murcko scaffolds | `scaffold` | molecules |
| `bitbirch`, `bitbirch_recluster`, `bitbirch_refine` | a BitBIRCH tree of fingerprints | `threshold` (a similarity), `branching_factor`, `merge_criterion` | `fingerprint.Batch` |

Each returns a `Result` with `labels` (one per item, -1 for noise), `clusters`
(the members of each) and `num_clusters`; the algorithms add what they know, such
as `probabilities` or `medoids`.

The distances come in three forms: a `distance.Matrix`, a built comparison, or the
items with the name of a comparison. The last two hold no matrix, which saves
memory on large sets and costs repeated comparisons:

```python
result = cluster.butina(dm, threshold=0.4)
same = cluster.butina(mols, threshold=0.4, comparison="fingerprint")
print(result.num_clusters, same.num_clusters)

noisy = cluster.hdbscan(dm, min_cluster_size=5)
print(noisy.num_clusters, sum(label == -1 for label in noisy.labels))

graph = cluster.knn_graph(dm, k=10)  # one graph for several runs
communities = cluster.leiden(graph, resolution=1.0)
shared = cluster.jarvis_patrick(graph, kmin=4)

batch = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator())
tree = cluster.bitbirch(batch, threshold=0.65)
scaffolds = cluster.murcko(mols)
```

ROCS needs a matrix in most algorithms: compute it with `pdist` first.

The functions that take distances refuse similarities. `butina`, `dbscan`,
`hdbscan`, `agglomerative` and `report` also refuse distances known to break the
triangle inequality, such as Dice; `allow_nonmetric=True` runs them anyway. A
matrix with a `cutoff` works with `butina`, `dbscan` and the neighbour graphs up to
that cutoff; the others need every pair.

### Reports and representatives

```python
report = cluster.report(result, dm, compute_per_cluster_records=True)
print(report)
print(report.records[0])

best = cluster.rank_representatives(result.clusters[0], dm, method="medoid")[0]
print(mols[best.member].GetTitle())

agreement = cluster.partition_agreement(result, noisy)
print(agreement.adjusted_rand_index)
```

`isim_report` scores a clustering from its fingerprints, in time linear in their
number. `compare_reports` sets reports side by side, and `scaffold_agreement`
compares a clustering with scaffold labels.

### Activities and diversity

`sar_coherence` tells how much of the variance of an activity a clustering
explains, `activity_landscape` measures activity cliffs, and `modelability` how
well the distances separate activity classes. `maxmin_select` picks a diverse
subset; `circles`, `vendi_score` and `logdet_diversity` score a set's diversity.

```python
print(cluster.sar_coherence(result, activity).omega_squared)
print(cluster.activity_landscape(dm, activity).cliff_density)

picks = cluster.maxmin_select(mols, count=20, comparison="fingerprint")
print(picks.indices)
print(cluster.vendi_score(dm).score)
```

### Choosing parameters, stability and consensus

A `Spec` is an algorithm with its options, to run on several inputs.
`select_parameter` runs one over a range of values and picks one by a quality
index, `stability` reruns one on random subsets, and `consensus` combines several
partitions into one:

```python
selection = cluster.select_parameter("butina", dm, "threshold", [0.3, 0.4, 0.5, 0.6])
print(selection.winner.value)  # 0.6

spec = cluster.Spec("butina", threshold=selection.winner.value)
stable = cluster.stability(spec, dm, resamples=20)
combined = cluster.consensus(stable, threshold=0.5)
print(combined.num_clusters)
```

### C++

```cpp
#include <vallis/chem/cluster.h>
#include <vallis/chem/distance.h>

#include <oechem.h>
#include <deque>
#include <iostream>
#include <vector>

using namespace vallis::chem;

int main() {
    std::deque<OEChem::OEGraphMol> owned;
    std::vector<OEChem::OEMolBase*> mols;
    for (const char* smiles : {"c1ccccc1", "Cc1ccccc1", "CCO", "CCCO"}) {
        OEChem::OEMolBase& mol = owned.emplace_back();
        OEChem::OESmilesToMol(mol, smiles);
        mols.push_back(&mol);
    }

    distance::FingerprintComparison comparison(mols, distance::FingerprintOptions{});
    distance::DenseStorage storage(mols.size());
    distance::pdist(comparison, storage);

    cluster::ButinaOptions options;
    options.distance_threshold = 0.55;
    const cluster::ButinaResult result = cluster::butina(storage, options);
    for (const cluster::Label label : result.Labels()) {
        std::cout << label << "\n";
    }
    return 0;
}
```

The functions that take distances have a form for a storage and most also one for a
comparison. `murcko` takes molecules, and the BitBIRCH functions a
`fingerprint::Batch`.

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
`on_error`. If the application gives `OESetMemPoolMode` a mode with neither the
`ThreadLocal` nor the `Mutexed` bit, OpenEye's memory pool is not thread-safe, and
a build runs on the calling thread and keeps the GIL whatever `threads` is.

With `on_error="skip"` (the default) a record that fails is left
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

## Tables

Every batch type (`fingerprint.Batch`, `SparseBatch`, `CountBatch`,
`CountBatch64`, `descriptor.Batch`, `AtomBatch`, `BondBatch`) is an Arrow
stream: it implements `__arrow_c_stream__`, and `from_arrow` rebuilds it from
any object that does. `io.write_table` and `io.read_table` write and read Parquet
(`.parquet`) and Arrow IPC (`.arrow`, `.feather`) files in C++, with the GIL
released, so tables need no pyarrow:

```python
from vallis.chem import descriptor, fingerprint, io

fps = fingerprint.Batch.from_reader(
    io.read("tests/data/STI_ideal.sdf"), fingerprint.MorganGenerator()
)
props = descriptor.Calculator([descriptor.PropertySource()]).calculate_batch(
    io.read("tests/data/STI_ideal.sdf")
)

io.write_table("descriptors.parquet", props)  # zstd by default
io.write_table("fingerprints.arrow", fps, compression="lz4")

again = descriptor.Batch.from_arrow(io.read_table("descriptors.parquet"))
print(again.titles(), again.record_indices())
```

pyarrow and polars read batches and table files directly:

```python
import polars as pl
import pyarrow as pa

table = pa.table(props)       # record_index, title, then one column per descriptor
frame = pl.from_arrow(pa.table(fps))
plain = pa.table(io.read_table("fingerprints.arrow"))
io.write_table("frame.parquet", frame)   # any __arrow_c_stream__ object
```

`io.read_table` returns a stream that can be consumed once. Every exported
table has one row per molecule and starts with `record_index` (uint64) and
`title` (large_string). Dense fingerprints are a `fixed_size_list<uint64>`
column of words, sparse and count fingerprints `large_list` columns, descriptor
values one float64, int64, bool or string column each, and kallisto atom and
bond batches one row per molecule with list columns. The fingerprint spec and
the descriptor schema are kept in the schema metadata under `vallis.*` keys, so
a round trip through a file is lossless. Batches of counted-key descriptor
rows cannot be exported.

Export does not copy fingerprint storage, titles, record indices, float64 and
int64 descriptor columns or kallisto lists: the Arrow buffers point at the
batch's memory and keep it alive. A descriptor or kallisto batch packs its
validity bitmaps, and its bool and string columns, on the first export and
keeps them for later exports until a row is appended: one bit per row (per atom
or bond in a kallisto batch) for each column with missing values and each bool
column, and the text plus 8 bytes per row for each string column. `from_arrow`
copies.

Tables written by oefp 0.3 read as plain tables, but `from_arrow` raises on
them, because they carry `oefp.*` metadata instead of `vallis.*`.

`io.write_table` replaces the file atomically and durably: it writes a
temporary file next to the target (the target's name plus 13 characters),
flushes it to disk and renames it into place, so a failed write or a crash
leaves the old file or the complete new one. On macOS that holds against a
crash of the process or the system, but not a power loss: `fsync` there does
not flush the drive's write cache. On POSIX, a directory that can be written
but not read, or a file system that cannot sync a directory, leaves the rename
itself not durable, and no error is raised. Any other failure to sync the
directory raises `FileError` after the new file is in place, saying that the
replacement may not survive a crash. The directory needs room for both copies
while the write runs.

The Arrow C stream carries no buffer sizes, so neither `from_arrow` nor
`io.write_table` can check a producer's buffers against the lengths it claims.
A producer whose buffers or metadata lengths are shorter than they claim is
undefined behaviour, as in Arrow's C Data Interface.

The same in C++:

```cpp
#include "vallis/chem/descriptor.h"
#include "vallis/chem/io.h"

using namespace vallis::chem;

descriptor::Calculator calc({descriptor::SourceEntry(std::make_shared<descriptor::PropertySource>())});
descriptor::Batch batch = calc.CalculateBatch(io::read("tests/data/STI_ideal.sdf"));
io::write_table("descriptors.parquet", batch.ToArrow());
descriptor::Batch again = descriptor::Batch::FromArrow(io::read_table("descriptors.parquet"));
```

## select

`select` parses PyMOL-style selection strings such as `protein and chain A` or
`ligand around 5` into predicate trees and evaluates them against OpenEye
molecules. A selection can be used as an OpenEye atom predicate, anywhere OEChem
accepts one, or turned into atom indices, residue selectors and atom-bond sets.
It was ported from oeselect 1.4.1; the language is unchanged, except that `xor`
combines its operands, where oeselect kept only the last one, and that a chain is
named by its whole id (see [Chain ids](#chain-ids)).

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
`ValueError`, and a `None` selection raises `TypeError`. `Select`,
`ResidueSelector`, `HasResidueName` and `HasAtomName`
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
writes OEChem generic data on them). The tagger registers its two OEChem tag IDs
once, under `std::call_once`, so the first selections on separate threads do not
depend on OpenEye's tag registry being thread-safe. The C++ tests that share
selections across threads run under ThreadSanitizer through the `tsan` preset
(see [CMake options](#cmake-options)).

### Residue selectors

In addition to selection strings, `select` provides residue selectors for
workflows that need stable residue-level identifiers. A `Selector` identifies
one residue using the format `NAME:NUMBER:ICODE:CHAIN`, such as `ALA:123: :A`.
The insertion-code field is a single space for residues without an insertion
code, the chain field is a single space for a blank chain, and the name field is
a single space for a residue without a name. The chain is OEChem's extended
chain id, so chains `AA` and `AB` stay apart.

An empty field is a wildcard:

| Selector | Matches |
|----------|---------|
| `ALA:123: :A` | ALA 123 of chain A, without an insertion code |
| `:300::` | residue 300 of every chain, whatever its name and insertion code |
| `:::AB` | every residue of chain AB |
| `ARG:::` | every ARG |
| `ALA:1: : ` | ALA 1 of the blank chain |
| ` :1: :A` | residue 1 of chain A, only if it has no name |

`Selector.matches` and `ResidueSelector` apply the wildcards, and compare names
without the spaces around them. Equality, order and hashing compare the fields
as they are, so `:300::` equals only `:300::`. An empty number sets
`any_residue_number`. The rule also holds for a `Selector` built in code: one
with an empty name, chain or insertion code, such as the name and chain of a
default-constructed `Selector`, matches any.

In a list, spaces before a selector are dropped, but spaces after it belong to
its chain field: `:300:: ,:301::` asks for residue 300 of the blank chain. A
blank name therefore cannot be written in a list, where ` :300::` matches any
name; pass a set of `Selector` objects instead.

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

# Wildcards
Selector.from_string(":123::").matches(s)  # True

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
| `chain`             | Whole chain identifier        | `chain A`, `chain A-2`, `chain "my id"` |
| `elem`              | Element symbol                | `elem C`, `elem Fe`                     |
| `index`             | Atom index (zero-based)       | `index 0`, `index 0-99`, `index >= 100` |
| `id` / `serial`     | Atom serial number            | `id 42`, `id 1-100`, `id > 50`          |
| `alt`               | Alternate location (a letter) | `alt A`                                 |
| `b` / `bfactor`     | B-factor (temperature factor) | `b > 30.0`, `b 20.0-50.0`               |
| `frag` / `fragment` | Fragment number               | `frag 1`, `frag 1-3`                    |

#### Chain ids

`chain`, `bychain`, `byres` and the chain field of `//chain/resi/name` compare
the whole chain id, `OEResidue::GetExtChainID()`, without the spaces around it.
So `chain A` does not take the atoms of a chain `AA` or `A-2`. Upper and lower
case differ.

An id is written as it is when it is a letter or digit followed by letters,
digits, `_` and `-`. Any other id goes in double quotes, such as `chain "my id"`
or `//"my id"/42/CA`, and `chain ""` takes the atoms without a chain id. An id
that contains a double quote cannot be written: there is no escape for it, and
the canonical text of a predicate made in C++ with such an id does not parse.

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

| Operator | Description         |
|----------|---------------------|
| `not`    | Logical negation    |
| `and`    | Logical conjunction |
| `or`     | Logical disjunction |
| `xor`    | Exclusive or        |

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
//A-2/42/CA  chain A-2, residue 42, atom name CA
//""/42/CA   atoms without a chain id, residue 42, atom name CA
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
    ANNOTATION_MIRROR_TAGS_TAG,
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
site_id = annotations.add(SiteAnnotation.catalytic(cys, sg))  # "a1"

# Query by kind and type, residue or atom. Results are typed copies.
sites = annotations.find(kind="site", type="catalytic")
on_residue = annotations.for_residue(cys)
on_atom = annotations.for_atom(sg)
assert len(sites) == len(on_residue) == len(on_atom) == 1
every = annotations.annotations()  # a list of all of them, as iteration gives
assert [a.get_id() for a in every] == [site_id]

# Resolve the targets to atoms; targets that match nothing are reported
resolution = resolve(annotations, mol)
atoms = resolution.atoms_for(site_id)  # AtomPosition list; .index is the atom index
print([a.index for a in atoms])
for unresolved in resolution.unresolved():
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
# The molecule records the names of the atom tags the mirror wrote
tags = mol.GetStringData(ANNOTATION_MIRROR_TAGS_TAG)
assert tags.split() == ["vallis.annotation_ids", "vallis.site.catalytic"]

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
from_header.add_reference(reference)
chain_map = align_to_reference(from_header, "UniProtKB:P0DTD1", header_mol, "A")
assert chain_map.construct_to_reference(1) == 3264
```

The Python example is assembled from `tests/python/annotation`: building the
site from `test_json.py`, queries from `test_set.py`, resolution, strict mode,
attaching and the atom mirror from `test_attach_resolve.py`, the header from
`test_header.py` and the alignment from `test_sequences.py`.

`mirror_to_atoms` lists the names of the atom tags it writes, sorted and separated
by spaces, in the molecule's string tag `ANNOTATION_MIRROR_TAGS_TAG`
(`vallis.annotation_mirror_tags`). The tag's name and format are public API, and
`clear_atom_mirror` uses it to remove the mirror.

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

### Renumbering

`renumber_residues` returns a copy of a set for a molecule whose residues were
renumbered; the set it is given does not change. It takes a
`hierarchy.ResidueRenumbering`, built from every residue of the molecule,
changed or not. A residue the molecule lacks, such as an unobserved one, moves
with its neighbors in the chain.

```python
from openeye import oechem

from vallis.chem import hierarchy
from vallis.chem.annotation import (
    AnnotationSet,
    ResidueKey,
    SiteAnnotation,
    renumber_residues,
)

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1crn.pdb"), mol)

cys = ResidueKey()
cys.chain = "A"
cys.number = 3
cys.name = "CYS"
annotations = AnnotationSet()
annotations.add(SiteAnnotation.binding([cys], "STI"))

# Add 100 to every residue number
table = hierarchy.ResidueTable(mol)
residues = []
for residue in table.residues():
    new_key = residue.key  # a copy
    new_key.number += 100
    residues.append(hierarchy.RenumberedResidue(residue.key, new_key))
renumbering = hierarchy.ResidueRenumbering(residues)

renumbered = renumber_residues(annotations, renumbering)
assert [t.residue.number for a in renumbered for t in a.get_targets()] == [103]
```

The keys rewritten are those of the targets and of the observed residues of the
sequence maps, in one component (`component=`, by default the empty one). Text
that holds residue numbers, such as a label or a string property, is not
rewritten. `renumber_residues` raises `ValueError`
(`std::invalid_argument`), naming the annotation or the map, when one would no
longer point at the same residues, for instance when a residue it names has no
new number.

## grid

`grid` reads and writes CCP4 and MRC density maps and samples them. A map is an
`openeye.oegrid.OESkewGrid` of float32 density, placed at the file's origin;
the symmetry operators travel beside it as text. The module was imported from
maptitude 0.6.5 (commit f21800c) without its history, and its numerical
behavior is unchanged. Grids must be axis-aligned (orthorhombic): a skewed one
raises `CellError`. Interpolation is trilinear, over the span of the nodes, and
returns a default value outside it. The periodic functions instead wrap the
point into a unit cell that must be a whole number of node intervals per edge.

### Python

```python
from vallis.chem import grid

# read_map returns a MapFile, a (grid, symops) tuple: the OESkewGrid and the
# file's symmetry operators as newline-separated triplets ("" if none)
density, symops = grid.read_map("tests/data/grid/1d26_2fofc.ccp4")
operators = grid.parse_symops(symops)  # list of SymOp, 8 for this map

params = grid.get_grid_params(density)  # per-axis dims, spacing and origin
print(params.x_dim, params.y_dim, params.z_dim)  # 49 49 25
cell = grid.get_unit_cell(density)  # a, b, c, alpha, beta, gamma

# Trilinear interpolation at a Cartesian point, in Angstroms
value = grid.interpolate_density(
    density, params.x_origin + 1.0, params.y_origin + 1.0, params.z_origin + 1.0
)
# Batches take a flat [x0, y0, z0, x1, ...] list, and the periodic forms wrap
# the point into the cell edges you pass
point = [params.x_origin, params.y_origin, params.z_origin]
values = grid.interpolate_density_batch(density, point, 1)

# scale_map changes its grid in place; combine_maps returns a new grid
other = grid.read_map("tests/data/grid/1d26_2fofc.ccp4").grid
grid.scale_map(other, 2.0)
assert grid.same_grid_geometry(density, other)
total = grid.combine_maps(density, other, grid.MapOp.ADD)

# write_map verifies the file by reading it back before it replaces the target
grid.write_map("total.ccp4", total, symops)
```

`read_map(path, tiebreak=grid.OriginSource.ORIGIN_RECORD)` chooses which header
record places the map when both the MRC2000 ORIGIN record and NxSTART are
nonzero. Errors are `GridError`, `CellError` and `SymOpError`, subclasses of
`grid.Error`. `grid.SymOp` and `grid.UnitCell` are the symmetry operator and
unit-cell types, and `parse_symop` parses a single triplet such as
`"-x,y+1/2,-z"`.

### C++

```cpp
#include <oegrid.h>
#include <vallis/chem/grid.h>

#include <memory>
#include <vector>

using namespace vallis::chem::grid;

MapFile map = read_map("tests/data/grid/1d26_2fofc.ccp4");  // grid and symops
const std::vector<SymOp> operators = SymOp::ParseAll(map.symops);

const GridParams gp = get_grid_params(*map.grid);
const double value = interpolate_density(*map.grid, gp.x_origin + 1.0, gp.y_origin + 1.0,
                                         gp.z_origin + 1.0);

scale_map(*map.grid, 2.0);  // in place
// combine_maps returns a heap grid that the caller owns
std::unique_ptr<OESystem::OESkewGrid> total(
    combine_maps(*map.grid, *map.grid, MapOp::ADD));

write_map("total.ccp4", *total, map.symops);
```

Functions throw `GridError`, `CellError` or `SymOpError` (each derived from
`std::runtime_error`; `grid/error.h`) on failure. The headers are `grid/grid.h`,
`grid/grid_ops.h`, `grid/map_io.h`, `grid/symop.h` and `grid/unit_cell.h`.

## desalt

`desalt` removes counterions, salts and crystallization solvents from a
molecule and leaves the compound of interest. The salt and solvent patterns are
compiled into the library, so there are no data files to ship or configure. The
module was imported from oedesalt 0.1.3.

The matching rules:

- A disconnected component is removed only when one pattern matches all of its
  heavy atoms. A chlorine bound to your molecule is never taken for a chloride
  counterion, and a component with no heavy atom, such as a lone proton, is
  kept.
- The bundled patterns carry no formal charges and match charged and neutral
  forms alike: `[Na]` matches `Na+`, and you do not need charged input.
- Only salts are removed by default. Water and other solvents stay unless you
  ask for them with `strip_solvents`.
- A molecule with a single component is returned unchanged, even when it looks
  like a salt former (pyridine, tosylic acid, a fatty acid): on its own it is
  the compound of interest. `aggressive` removes it too.
- Components are only removed. Nothing is neutralized or reprotonated, and no
  last component is held back, so the result is empty when every component
  matches.

The result keeps the input's title, SD data and generic data. For an `OEMol`,
that is the molecule's own data followed by the active conformer's, so SD data
read from a file, which OEChem stores on the conformer, is kept. Data on other
conformers is not included. When every component matched, only the title remains.

### Python

```python
from openeye import oechem
from vallis.chem import desalt

desalter = desalt.Desalter()

mol = oechem.OEGraphMol()
oechem.OESmilesToMol(mol, "CC(=O)Oc1ccccc1C(=O)O.Cl")  # aspirin . HCl

result = desalter.desalt(mol)
print(oechem.OEMolToSmiles(result.mol))  # CC(=O)Oc1ccccc1C(=O)O
print(result.stripped_names)  # ['Halides']
```

`desalt` takes any OpenEye molecule and does not modify it. It returns a
`DesaltResult`: `mol` is a new `OEGraphMol`, which holds a single conformer,
and `stripped_names` lists the name of the pattern that removed each component.

The settings are fixed when a `Desalter` is built, so build one and reuse it.
`pattern_count` and `aggressive` report them.

```python
desalt.Desalter()                     # bundled salts; solvents stay
desalt.Desalter(strip_solvents=True)  # also the bundled solvents
desalt.Desalter(aggressive=True)      # also single-component molecules
desalt.Desalter(salt_file="my_salts.smarts")  # your salts instead of the bundled ones
desalt.Desalter(salt_file="my_salts.smarts", solvent_file="my_solvents.smarts")
```

`salt_file` and `solvent_file` take a `str`, `bytes` or `os.PathLike` path. A
`solvent_file` replaces the bundled solvents and implies `strip_solvents=True`;
an empty string adds no solvents. Without a `salt_file`, the bundled salts are
used with your solvents.

`PatternFileError` means a pattern file could not be opened, or its path names a
directory or holds an embedded NUL. `InvalidPatternError` means a SMARTS line
failed to parse, and its message names the file and line. Both are subclasses of
`DesaltError`. `TypeError` means a file argument is not a path or its name is
not valid UTF-8, or the argument of `desalt` is not a molecule.

### C++

```cpp
#include <oechem.h>
#include <vallis/chem/desalt.h>

using namespace vallis::chem::desalt;

OEChem::OEGraphMol mol;
OEChem::OESmilesToMol(mol, "CC(=O)Oc1ccccc1C(=O)O.Cl");  // aspirin . HCl

const Desalter desalter = Desalter::WithBundledPatterns();
const DesaltResult result = desalter.Desalt(mol);  // result.mol, result.stripped_names
```

`WithBundledPatterns(strip_solvents = false, aggressive = false)` uses the
compiled-in patterns, and `Desalter::FromFiles(salt_path, solvent_path = "",
aggressive = false)` reads your own. To combine the two, load the sets with
`load_salt_patterns(path)`, `bundled_salt_patterns()` or
`bundled_solvent_patterns()`, join them and pass them to the `Desalter`
constructor. Pattern-file problems throw `PatternFileError` or
`InvalidPatternError`, both derived from `DesaltError`. The headers are
`desalt/desalter.h` and `desalt/error.h`.

### Pattern files

A pattern file holds one pattern per line: a SMARTS, then whitespace, then a
display name, which may be left out. Blank lines and lines starting with `//`
or `#` are ignored. Patterns are tried in file order, salts before solvents,
and the first that matches names the component.

```text
// my_salts.smarts
[F,Cl,Br,I]        Halides
[Li,Na,K,Rb,Cs]    Alkali metals
C(=O)O             Formic acid / formate
```

A formal charge in a pattern restricts what it matches, so write `[Na]`, not
`[Na+]`.

## geometry

`geometry` holds `NeighborGrid`, a uniform grid of cubic cells over a set of
points, for neighbor search. It is built once from the points and a cell size
(a finite positive number, usually close to the distance you will search), and
`candidates(center, reach)` returns the indices of the points in the cells that
overlap the cube of half-width `reach` around `center`. The indices are in
increasing order and hold every point within `reach`; they may hold others, so
test the exact distance. Points with a non-finite coordinate are left out. A
center with a non-finite coordinate, or a reach that is negative or not finite,
returns nothing.

`superpose_points(reference, mobile, weights)` finds the rotation and
translation that bring the `mobile` points closest to the `reference` points
(Kabsch's method). The two lists hold the same number of points, in the same
order, and neither is changed: the result holds the motion, to apply to any
point, and the RMSD that is left. The motion never reflects: a set and its
mirror image are brought as close as a rotation can bring them. The weights are
optional, one for each pair of points. Only their ratios count, a pair of weight
0 has no influence, and the RMSD is weighted too.

One point, two points and points on a line are superposed as well, but they do
not fix the whole rotation. For two points, or points on a line, the turn about
the line is arbitrary: it is the same for the same input, but can change with
its last digits, so do not apply such a motion to points off the line. One point
gives a translation only.

`solvent_accessible_areas` gives the solvent-accessible area of spheres by
Shrake and Rupley's method, in square angstroms for lengths in angstroms. The
probe radius, 1.4 by default, is added to every radius. Each sphere measured
carries `point_count` points (960 by default) spread evenly over it, and its
area is the share of them that no other sphere covers; a point exactly on
another sphere is not covered. Every sphere covers the others, and `targets`
chooses the ones measured, all by default. Two spheres with different
alternate location codes never cover each other, and one without a code takes
part with every code: it is measured once with each code of the spheres that
overlap it, and gets the largest of these areas. A sphere whose center or
radius is not finite covers nothing, and its area is NaN. The function knows
spheres only, so the radii of atoms are yours to choose, and so is what counts:
copies of an atom that lie on one another, as in an assembly or among
symmetry mates, cover part of each other.

### Python

```python
from vallis.chem import geometry

points = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (20.0, 0.0, 0.0)]  # or an (n, 3) array
grid = geometry.NeighborGrid(points, cell_size=4.0)
near = grid.candidates((0.0, 0.0, 0.0), reach=4.0)  # [0, 1], a list of int
```

A bad cell size, points that are not an `(n, 3)` array of numbers or a center
that is not three numbers raise `ValueError`.

```python
reference = [(10.0, 5.0, 0.0), (10.0, 6.0, 0.0), (8.0, 5.0, 0.0), (10.0, 5.0, 3.0)]
mobile = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 2.0, 0.0), (0.0, 0.0, 3.5)]

fit = geometry.superpose_points(reference, mobile)
round(fit.rmsd, 3)  # 0.212
[round(x, 3) for x in fit.transform.apply(mobile[1])]  # [9.978, 6.015, -0.124]

# Leave the last pair, which does not match, out of the fit
fit = geometry.superpose_points(reference, mobile, weights=[1, 1, 1, 0])
round(fit.rmsd, 3)  # 0.0
moved = fit.transform.apply(mobile[3])
[round(x, 3) for x in moved]  # [10.0, 5.0, 3.5]
fit.transform.inverse().apply(moved)  # mobile[3] again, within rounding
```

`fit.transform` is a `RigidTransform`, with `rotation` (three rows) and
`translation` as lists; it moves a point to `rotation * point + translation`.
Each access to `fit.transform` returns a copy, as do `rotation` and
`translation`, so changing one leaves `fit` as it was. `superpose_points` raises
`ValueError` when there are no points, the lists differ in length, a coordinate
or weight is not a finite number, a weight is negative, all weights are 0 or the
coordinates are too large to compute with.

The area of the zinc ion of chain B of 4INS, alone, in its hexamer, and in its
hexamer with the copies of the ion that lie on it left out:

```python
from openeye import oechem
from vallis.chem import geometry, io, select

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/4INS.pdb"), mol)
RADII = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "Zn": 1.39}


def zinc_area(molecule, spheres):
    """The area of chain B's zinc ion among the atoms that `spheres` selects."""
    indices = select.select(molecule, spheres)
    atoms = [molecule.GetAtom(oechem.OEHasAtomIdx(i)) for i in indices]
    centers = [molecule.GetCoords(atom) for atom in atoms]
    radii = [RADII[oechem.OEGetAtomicSymbol(atom.GetAtomicNum())] for atom in atoms]
    codes = [oechem.OEAtomGetResidue(atom).GetAlternateLocation() for atom in atoms]
    zinc = indices.index(select.select(molecule, "chain B and elem Zn")[0])
    areas = geometry.solvent_accessible_areas(
        centers, radii, alternate_locations=codes, targets=[zinc]
    )
    return round(float(areas[0]), 1)


print(zinc_area(mol, "not water"))
hexamer = io.expand_assembly(mol, "5").molecule
print(zinc_area(hexamer, "not water"))
print(zinc_area(hexamer, "not water and not (elem Zn and not chain B)"))
```

```text
59.4
5.2
15.7
```

Three histidines of the hexamer hold the ion. Its two copies lie on it and
cover part of it, so count such atoms
once. Centers that are not an `(n, 3)` array of numbers, radii or codes that
differ from them in number, a code longer than one character, a target that is
not the index of a sphere, no points or more than 1,000,000, a probe radius
that is negative or not finite, or a radius that is negative or too large raise
`ValueError`.

### C++

```cpp
#include <vallis/chem/geometry.h>

#include <array>
#include <cstddef>
#include <vector>

using vallis::chem::geometry::NeighborGrid;

const std::vector<std::array<double, 3>> points{{0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}};
const NeighborGrid grid(points, 4.0);
const std::vector<std::size_t> near = grid.Candidates({0.0, 0.0, 0.0}, 4.0);  // {0, 1}
```

The constructor throws `std::invalid_argument` for a bad cell size.

```cpp
using vallis::chem::geometry::PointSuperposition;
using vallis::chem::geometry::superpose_points;

const std::vector<std::array<double, 3>> reference{
    {10.0, 5.0, 0.0}, {10.0, 6.0, 0.0}, {8.0, 5.0, 0.0}, {10.0, 5.0, 3.0}};
const std::vector<std::array<double, 3>> mobile{
    {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 3.5}};

const PointSuperposition all = superpose_points(reference, mobile);  // all.rmsd is 0.212
const PointSuperposition fit = superpose_points(reference, mobile, {1.0, 1.0, 1.0, 0.0});
const std::array<double, 3> moved = fit.transform.Apply(mobile[3]);  // {10.0, 5.0, 3.5}
const std::array<double, 3> back = fit.transform.Inverse().Apply(moved);  // mobile[3]
```

`superpose_points` throws `std::invalid_argument` where Python raises
`ValueError`.

```cpp
#include <vallis/chem/geometry/sasa.h>

#include <cstdio>
#include <vector>

using vallis::chem::geometry::SasaSphere;
using vallis::chem::geometry::solvent_accessible_areas;

const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.7}, {{2.0, 0.0, 0.0}, 1.5, 'A'}};
const std::vector<double> areas = solvent_accessible_areas(spheres, {0, 1}, 1.4);
std::printf("%.1f %.1f\n", areas[0], areas[1]);
```

```text
85.5 65.5
```

`SasaSphere` holds a center, a radius without the probe and an alternate
location code (`' '` for none). The targets are indices into the spheres, and
`point_count` is the last argument, `SASA_POINT_COUNT` (960) by default.
`solvent_accessible_areas` throws `std::invalid_argument` where Python raises
`ValueError`.

## hierarchy

`hierarchy` holds `ResidueKey`, which names a residue by chain, number and
insertion code, and `ResidueTable`, the residues of a molecule. The table
groups atoms by the chain, number, insertion code and name of their OEChem
residue data, and orders the residues by their first atom index (file order for
PDB and mmCIF input). The chain is OEChem's extended chain id, so chains `AA`
and `AB` stay apart. Atoms without residue data form one residue with an empty
key.

Each `Residue` has its `key`, its `atom_indices` (alternate locations
included), the `alt_locs` its atoms use (sorted, blank left out) and its
`alternate_residues`: the residues at the same position with another name, such
as SER and PRO at residue 22 of crambin (PDB entry 1CBN). OEChem's PDB reader
keeps only one alternate location unless it is given the `ALTLOC` flavor.

The table copies what it needs and keeps no reference to the molecule. After a
change to the molecule's atoms or residue data, build a new table.

### Python

```python
from openeye import oechem
from vallis.chem import hierarchy

mol = oechem.OEGraphMol()
with oechem.oemolistream("tests/data/1CBN.pdb") as stream:
    flavor = oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC
    stream.SetFlavor(oechem.OEFormat_PDB, flavor)
    oechem.OEReadMolecule(stream, mol)

table = hierarchy.ResidueTable(mol)
residues = table.residues()  # a list of Residue
table.chains()  # ["A"]

key = hierarchy.ResidueKey()
key.chain = "A"
key.number = 22
[residues[i].key.name for i in table.find(key)]  # ["SER", "PRO"]

key.name = "PRO"
index = table.find_named(key)  # an int, or None
table.find_atoms(index, "CA")  # the atom indices, one per alternate location

# Residues by selector and by distance
from vallis.chem.select import Selector, parse_selector_set

hierarchy.select_residues(table, Selector.from_string("PRO:22: :A"))  # [index]
hierarchy.select_residues(table, parse_selector_set(":1::,:2::"))  # [0, 1]
hierarchy.selector_of(key).to_string()  # "PRO:22: :A"

query = residues[index].atom_indices
hierarchy.residues_near(table, mol, query, 4.0)  # without the query's own residue
options = hierarchy.NearOptions()
options.exclude_residues_of_query = False
hierarchy.residues_near(table, mol, query, 4.0, options)
```

`ResidueKey` equality ignores the name, so `find` returns every residue at a
position; `find_named` also needs the name to match. A key can be in a dict or a
set, where the name does not count either; do not change it there. Every result
is a copy: changing a returned list or key does not change the table, and a
`Residue` stays valid after its table is gone. `find_atoms` raises `IndexError`
for an index the table does not have.

`select_residues` takes a [residue selector](#residue-selectors) or a set of
them, wildcards included, and returns residue indices in table order. A
selector's insertion code is upper-cased first, as the table's keys are, so
`GLY:52:a:A` finds residue 52A; `select.ResidueSelector` compares the code as it
is.

`residues_near` returns the residues with an atom within a radius (inclusive, in
angstroms) of any of the given atoms. By default it measures to the heavy atoms
of the residues it searches and leaves out every residue that holds a query
atom; `NearOptions` changes either. The query atoms are all used as given,
hydrogens included. It raises `ValueError` for a negative or non-finite radius,
for a query atom or a table atom that the molecule does not have, and for a
molecule without coordinates, such as one read from SMILES. OEChem places the
atoms of such a molecule at the origin, so a molecule of dimension 0 with every
atom at the origin counts as one without coordinates.

### C++

```cpp
#include <vallis/chem/hierarchy.h>

#include <cstddef>
#include <optional>

using vallis::chem::hierarchy::ResidueKey;
using vallis::chem::hierarchy::ResidueTable;

const ResidueTable table(mol);
const std::optional<std::size_t> index = table.FindNamed(ResidueKey{"A", 22, ' ', "PRO", ""});
if (index) {
    const auto atoms = table.FindAtoms(*index, "CA");
    const auto near = vallis::chem::hierarchy::residues_near(
        table, mol, table.Residues()[*index].atom_indices, 4.0);
}
const auto chain_a = vallis::chem::hierarchy::select_residues(
    table, vallis::chem::select::Selector::FromString(":::A"));
```

`FindAtoms` throws `std::out_of_range` for an index the table does not have, and
`residues_near` throws `std::invalid_argument` for the bad input listed above.
`annotation::ResidueKey` is the same type.

## mmpa

`mmpa` is matched molecular pair analysis. It finds the pairs of molecules that
differ by one change at one to three attachment points, groups them by that
change (the transform, written as SMIRKS such as `[*:1]C>>[*:1]O`), summarizes
the property differences of each transform, predicts the effect of a transform
on a new molecule, and finds matched molecular series. Analyses can be saved to
a DuckDB file, whose tables follow mmpdb's database (compounds, properties,
rules, environments, constants and pairs) and also hold the series.

The module was imported from oemmpa 6.0.0 (commit `9a6e2e1`). The pairs,
transforms, environments and series it finds are oemmpa's, and oemmpa's mmpdb
and RDKit parity suite runs unchanged. The analysis is compiled into
`libvallis_chem`; the store is a second shared library,
`libvallis_chem_mmpa_store`, which holds a private copy of DuckDB 1.5.4.

An `Analyzer` runs one of four methods, named when it is created:

| Method | Finds pairs by |
|--------|----------------|
| `fragmentation` (the default) | cutting one to three non-ring single bonds of each molecule with mmpdb's cut rules and matching the fragments; the only method that enumerates series by itself |
| `dmcss` | the disconnected maximum common substructure of each pair of molecules |
| `oemedchem` | OpenEye OEMedChem's matched pair analyzer |
| `wizepairz` | WizePairZ (Warner et al., *J. Chem. Inf. Model.* 2010, 50, 1350-1357): a maximum common substructure with unspecified cores, kept when it holds at least 90% of the larger molecule's heavy atoms (`configure_wizepairz(identity_fraction=...)`), and environment SMIRKS for radii 1 to 4 (`max_environment_radius`, at most 5) |

An `Analyzer` desalts every molecule added to it with desalt's bundled salt
patterns. `configure_desalting`, `configure_desalting_from_files` and
`clear_desalting` change that, and `get_stripped_names(id)` names the patterns
that removed something.

### Python

```python
from vallis.chem import mmpa

analyzer = mmpa.Analyzer()  # the fragmentation method
analyzer.add_molecule("Cc1ccccc1", "tol")
analyzer.add_molecule("Oc1ccccc1", "phenol")
analyzer.add_property("tol", "pIC50", 6.0)
analyzer.add_property("phenol", "pIC50", 7.0)
analyzer.analyze()

pairs = analyzer.get_pairs()  # a MatchedPairList with one pair in each direction
len(pairs)  # 2
pairs[0].get_transform_smiles()  # "[*:1]C>>[*:1]O"
pairs[0].property_delta("pIC50")  # 1.0
pairs[0].to_dict()  # source_id, target_id, constant, transform, cut_count and more
analyzer.get_summary().to_dict()
# {'method': 'fragmentation', 'molecules': 2, 'pairs': 2, 'transforms': 2,
#  'series': 1, 'properties': ['pIC50']}
```

`add_molecule` takes a SMILES or an OpenEye molecule and returns its ID; without
one it makes up `molecule_1`, `molecule_2` and so on, never an ID already given.
Molecules also come from files and dataframes:

```python
analyzer = mmpa.Analyzer("dmcss")
analyzer.add_molecules_from_smiles_file("tests/data/mmpa/mmpa_smiles.smi")
analyzer.add_properties_from_csv_file(
    "tests/data/mmpa/mmpa_properties.csv", "id", ["pIC50", "logD"]
)
analyzer.analyze(threads=4)

import pandas as pd

frame = pd.DataFrame({
    "smiles": ["Cc1ccccc1", "Oc1ccccc1", "Nc1ccccc1", "not a smiles"],
    "id": ["tol", "phenol", "aniline", "bad"],
    "pIC50": [6.0, 7.0, 6.5, 5.0],
})
analyzer = mmpa.analyze_dataframe(frame, smiles="smiles", id="id", properties=["pIC50"])
report = analyzer.get_load_report()
report.get_rejected_count()  # 1
report.get_errors()[0].message  # "invalid SMILES: not a smiles"
```

A row that cannot be read is recorded in the load report and the others load.
`analyze(threads=None)` reads the worker count from
`VALLIS_MMPA_ANALYZE_THREADS`, or uses one. `configure_fragmentation` changes
the fragmentation settings, all or nothing: an omitted keyword keeps its value,
and `None` clears `max_heavy_atoms` or `max_rotatable_bonds`.

The queries chain, and each step returns a new query over the same pairs or
transforms. Their filters, SMARTS matches and rankings run in C++:

```python
analyzer = mmpa.Analyzer()
values = {
    "c1ccccc1": {"C": 5.0, "O": 6.0, "N": 6.5, "F": 7.0},
    "c1ccncc1": {"C": 5.2, "O": 6.1, "N": 6.8, "F": 7.3, "Cl": 7.9},
    "c1ccsc1": {"C": 4.8, "O": 5.5, "F": 6.4, "Cl": 7.1},
}
for core, row in values.items():
    for group, pic50 in row.items():
        analyzer.add_property(analyzer.add_molecule(group + core), "pIC50", pic50)
analyzer.analyze()

# Pairs in which pIC50 rises and the source group is a methyl, with the delta
improving = analyzer.query_pairs().with_delta("pIC50").improves("pIC50")
improving.where_from_matches("[CH3]").to_dicts()[0]["pIC50_delta"]  # 1.0

objective = mmpa.Objective(property_name="pIC50", direction="higher")
best = analyzer.query_transforms(objective).improves().top(3)
best.get_statistics()[0].transform  # "[*:1]C>>[*:1]Cl"

products = analyzer.generate("Cc1ccccc1", objective=objective, min_evidence=2)
products.to_dicts()[0]["smiles"]  # "c1ccc(cc1)Cl"
opportunity = analyzer.find_opportunities("Cc1ccccc1", objective=objective)
opportunity
# Opportunity(molecule_id='Cc1ccccc1', source_smiles='Cc1ccccc1', rules=5, pairs=14, products=5)
```

`find_opportunities` returns one `Opportunity`: the improving transforms for the
molecule, the observed pairs that support them and the products they make.

#### Statistics and Kramer uncertainty

`compute_transform_statistics` gives each transform's count, mean, standard
deviation, quartiles, skewness, kurtosis, paired t and p-value, with the
arithmetic the store uses. Given an `ExperimentalUncertainty`, each row also
gets the uncertainty statistics of Kramer et al., *J. Med. Chem.* 2014, 57,
3786-3802, in its `kramer` field: the minimum significant difference, whether
the mean reaches it, confidence limits, q-values and the share of the observed
variance that experimental error accounts for. The quantiles are computed in
C++, so SciPy is not needed.

```python
analyzer = mmpa.Analyzer()
for smiles, cid, pic50 in [
    ("Cc1ccccc1", "tol", 6.0), ("Oc1ccccc1", "phenol", 7.0),
    ("Cc1ccccn1", "mpy", 5.0), ("Oc1ccccn1", "hpy", 8.0),
]:
    analyzer.add_molecule(smiles, cid)
    analyzer.add_property(cid, "pIC50", pic50)
analyzer.analyze()

# sigma_exp is known here; from_replicate_groups and from_measurements estimate it
uncertainty = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.5})
statistics = mmpa.compute_transform_statistics(
    analyzer.get_transforms(), "pIC50", uncertainty=uncertainty
)
row = statistics["[*:1]C>>[*:1]O"]
row.count, row.avg  # (2, 2.0)
row.kramer.significant  # True
row.kramer.minimum_significant_difference  # 0.97998...

mmpa.predict_transform_delta(statistics, "[*:1]C>>[*:1]O").predicted_delta  # 2.0
```

`predict_transform_delta` raises `KeyError` for a transform with no row, as
every lookup that finds nothing does (an unknown molecule ID, a property the
uncertainty does not cover).

#### The store

```python
store = analyzer.save("analysis.duckdb")  # a DuckDBStore; the file is created
store.get_summary().to_dict()["pairs"]  # 4: one direction of each pair, as mmpdb stores them
store.get_rule_environment_statistics("pIC50")  # a RuleEnvironmentStatisticsList

# Predict phenol's pIC50 from toluene's, through the rule environments of C>>O
prediction = mmpa.predict_query_property_delta(
    store, "Oc1ccccc1", "Cc1ccccc1", "pIC50", value=6.0
)
prediction.transform, prediction.predicted_value  # ("[*:1]C>>[*:1]O", 7.0)
```

`save` writes the molecules, properties, pairs, rule environments and series in
one transaction. An analysis with series goes only into an empty store, so
rebuild a store rather than add to it. `mmpa.open_store(path,
read_only=True)` opens a saved store, and several processes can read it at once.
`predict_query_property_delta` and `find_query_environments` select rule
environments with a `RuleSelection` or its fields as keywords.

The store's DuckDB is built into `libvallis_chem_mmpa_store` with its symbols
hidden, so the `duckdb` Python package, of any version, can be imported in the
same process. `mmpa.duckdb_library_version()` gives the version the store uses.
Stores keep oemmpa's `dataset.oemmpa_schema_version` column, so a store written
by oemmpa 6.0.0 opens here and one written here opens in oemmpa 6.0.0.

#### Series

A matched molecular series is a set of molecules that share a constant part
and differ at one place. The fragmentation method enumerates them; an MCS
method does so with `series=True` through an extra fragmentation pass. The
store answers three series queries: `rank_next_substituents` (Matsy) ranks the
groups to make next, `find_similar_series` finds series whose groups order like
the query's, and `series_network` connects similar series.

```python
analyzer = mmpa.Analyzer()
for core, row in values.items():  # the values of the query example above
    for group, pic50 in row.items():
        analyzer.add_property(analyzer.add_molecule(group + core), "pIC50", pic50)
analyzer.analyze()
store = analyzer.save("series.duckdb")

series = store.get_series(mmpa.SeriesSelection(min_series_length=4))
[s.get_constant_smiles() for s in series]
# ['[*:1]c1ccccc1', '[*:1]c1ccncc1', '[*:1]c1ccsc1']

query = {"[*:1]C": 5.0, "[*:1]O": 6.0, "[*:1]F": 7.0}
ranking = mmpa.rank_next_substituents(
    store, "pIC50", "higher", rgroups=query, support_ladder=(2, 1)
)
ranking.to_dicts()[0]
# {'rgroup': '[*:1]Cl', 'rgroup_num_heavies': 1, 'wins': 2, 'support': 2, 'fraction': 1.0}
mmpa.find_similar_series(store, "pIC50", rgroups=query).to_dicts()[0]["spearman"]  # 1.0
len(mmpa.series_network(store, "pIC50").to_dicts())  # 6 edges
```

#### Lists, tables and errors

Results come in lists such as `MatchedPairList`, `TransformList`,
`TransformStatisticsList` and `SeriesList`. They take `len`, indexing and `for`,
and their elements are copies: changing one leaves the list as it was. `for`
copies the elements out in blocks (16, then twice as many each time up to
4096), one C++ call per block, so reading the first few elements of a long
list is cheap. The lists hold no C++ iterator, as in every vallis-chem module,
so appending to a list while iterating over it is safe, and the loop reaches
the appended elements. The lists and the query and series results have
`to_dicts()`, `to_dataframe("pandas")` or `to_dataframe("polars")`, a notebook
preview and the Arrow PyCapsule interface, so `pyarrow.table(pairs)` and
`polars.DataFrame(pairs)` read them. Importing `vallis.chem.mmpa` imports no
OpenEye module, pandas, polars, RDKit or SciPy; RDKit is needed only by the
R-group helpers (`rgroup_smiles_to_smarts` and the others).

Errors from the C++ code are subclasses of `MMPAError`: `AnalysisStateError`
(a query before `analyze`), `DuplicateIdError`, `InvalidMoleculeError`,
`InvalidQueryError` (also a `ValueError`), `MissingPropertyError`,
`FragmentationError` and its subclass `RingPerceptionError`,
`EnvironmentFingerprintError` and `StorageError`. An invalid argument raises
`ValueError`, and a lookup that finds nothing `KeyError`. Analysis, saving,
store reads, queries and statistics release the GIL.

### C++

```cpp
#include <vallis/chem/mmpa.h>
#include <vallis/chem/mmpa/duckdb_store.h>  // the store library

#include <iostream>
#include <tuple>

using namespace vallis::chem::mmpa;

Analyzer analyzer;  // fragmentation; desalts with the bundled salt patterns
for (const auto& [smiles, id, pic50] : {std::tuple{"Cc1ccccc1", "tol", 6.0},
                                        std::tuple{"Oc1ccccc1", "phenol", 7.0},
                                        std::tuple{"Cc1ccccn1", "mpy", 5.0},
                                        std::tuple{"Oc1ccccn1", "hpy", 8.0}}) {
    analyzer.AddProperty(analyzer.AddMolecule(smiles, id), "pIC50", pic50);
}

FragmentationUpdate update;  // empty fields keep their settings
update.max_cuts = 2;
update.max_heavy_atoms = -1;  // no limit
analyzer.ConfigureFragmentation(update);
analyzer.Analyze();

for (const MatchedPair& pair : analyzer.GetPairs()) {
    std::cout << pair.GetSourceExternalId() << " -> " << pair.GetTargetExternalId() << ' '
              << pair.GetTransformSmiles() << ' ' << pair.GetPropertyDelta("pIC50") << '\n';
}

const auto statistics = compute_transform_statistics(
    analyzer.GetTransforms(), "pIC50", 1, ExperimentalUncertainty::FromSigma(0.5, "pIC50"));
const Prediction prediction = predict_transform_delta(statistics, "[*:1]C>>[*:1]O");
// prediction.predicted_delta is 2.0, and prediction.kramer->significant is true

DuckDBStore store("analysis.duckdb");
store.SaveAnalyzer(analyzer);
```

`Analyzer::AddMolecule` returns the molecule's external ID, given or made up,
and the analyzer looks molecules up by it. `ConfigureFragmentation` takes a
`FragmentationUpdate` of `std::optional` fields and changes all of them or, when
one is refused, none. `SaveAnalyzer(analyzer)` stores both directions of each
pair; pass a `QueryOptions` with `SetSymmetric(false)` to store one, as Python's
`save` does unless it is given `index_mode="openeye-native"`. A lookup that
finds nothing throws `std::out_of_range`, and an invalid argument
`std::invalid_argument`; the module's own errors derive from `MMPAError`.

`vallis/chem/mmpa.h` includes every header but the store's. The store is in
`libvallis_chem_mmpa_store`, which links `libvallis_chem`; a CMake project that
uses it links the SDK target `VallisChem::vallis_chem_mmpa_store` (see
[SDK for downstream libraries](#sdk-for-downstream-libraries)), and one that does
not links `VallisChem::vallis_chem` alone and does not load DuckDB.

### mol_mmpa

The `mol_mmpa` command runs the common file-based analyses, writing
tab-separated tables to standard output or to `--output`.
`python -m vallis.chem.mmpa.cli` runs the same command.

```bash
mol_mmpa build --smiles tests/data/mmpa/mmpa_smiles.smi \
  --properties tests/data/mmpa/mmpa_properties.csv --property pIC50 \
  --output mmpa.duckdb
mol_mmpa list mmpa.duckdb                     # row counts of the store
mol_mmpa series --database mmpa.duckdb
mol_mmpa series-rank --database mmpa.duckdb --property pIC50 --direction higher \
  --rgroup '[*:1]C=6.0' --rgroup '[*:1]O=7.0'

# Without a store: statistics, one prediction and products
mol_mmpa refresh-stats --smiles tests/data/mmpa/mmpa_smiles.smi \
  --properties tests/data/mmpa/mmpa_properties.csv --property pIC50
mol_mmpa predict --smiles tests/data/mmpa/mmpa_smiles.smi \
  --properties tests/data/mmpa/mmpa_properties.csv --property pIC50 \
  --transform '[*:1]C>>[*:1]O'
mol_mmpa generate --smiles tests/data/mmpa/mmpa_smiles.smi \
  --properties tests/data/mmpa/mmpa_properties.csv --property pIC50 \
  --source Cc1ccccc1

mol_mmpa rgroup2smarts '*c1ccccc1O' '*F'      # R-group SMILES to cut SMARTS
```

`build` takes mmpdb's defaults for fragment filtering (`--max-heavies 100`,
`--max-rotatable-bonds 10`, `--max-variable-heavies 10`) and stores one
direction of each pair; `none` lifts a limit and `--symmetric` stores both
directions. `--method` chooses one of the four methods. Every input is desalted
unless `--no-desalt` is given, which also makes the results comparable with
mmpdb's. `series-similar` and `series-network` are the other series queries,
and `predict --sigma-exp pIC50=0.5` adds the Kramer statistics. `mol_mmpa
<command> --help` lists every option. The exit status is 2 for a usage or input
error.

### Moving from oemmpa

oemmpa 6.0.0's Python API was a layer of Python classes over its SWIG module.
vallis-chem has no such layer: the SWIG classes are the public classes, with
snake_case methods, and the results are SWIG structs and lists with `to_dict()`
or `to_dicts()`. There is no `import oemmpa` shim. The most used names:

| oemmpa 6.0.0 | vallis-chem |
|--------------|-------------|
| `import oemmpa`, `from oemmpa import Analyzer` | `from vallis.chem import mmpa`, `mmpa.Analyzer` |
| `Analyzer.pairs()`, `Analyzer.transforms()` | `get_pairs()`, `get_transforms()` |
| `PairResult`, `PairCollection`, `TransformCollection` | `MatchedPair`, `MatchedPairList`, `TransformList` |
| `Analyzer.add_molecules_from_file` | `add_molecules_from_smiles_file` |
| `analyze_dataframe`, which returned an `AnalysisResult` | `analyze_dataframe`, which returns the `Analyzer` |
| `AnalysisResult.pairs`, `AnalysisResult.transforms` | `Analyzer.query_pairs()`, `query_transforms(objective)` |
| `AnalysisResult.summary()`, a dict | `Analyzer.get_summary()`, an `AnalysisSummary` with `to_dict()` |
| `AnalysisResult.objective(...)`, `opportunities(...)` | `objective=` on `query_transforms`, `generate` and `find_opportunities`, which returns one `Opportunity` |
| the `oemmpa` command | `mol_mmpa` |
| C++ `OEMMPA::`, `<oemmpa/oemmpa.h>`, `OEMMPAError`, `Analyzer::SaveTo` | `vallis::chem::mmpa::`, `<vallis/chem/mmpa.h>`, `MMPAError`, `DuckDBStore::SaveAnalyzer` |

[`docs/hyperpowers/specs/2026-12-24-mmpa-port-api-map.tsv`](docs/hyperpowers/specs/2026-12-24-mmpa-port-api-map.tsv)
gives the vallis-chem name, or the reason for the removal, of every public C++
and Python name of oemmpa 6.0.0, and the [CHANGELOG](CHANGELOG.md) entry for
0.12.0 lists what behaves differently.

## Command line

Installing the package installs four commands: `mol_doctor`, `mol_distance`,
`mol_cluster` and `mol_mmpa`.

### mol_doctor

`mol_doctor` runs the assessments on structure files without writing Python. `python -m
vallis.chem.health.cli` runs the same command. `mol_doctor list` names the
suites and assessments it can run; `mol_doctor check` assesses every molecule of
every file it is given, in any format OEChem reads. `mol_mmpa` is described
under [mmpa](#mol_mmpa).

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

### mol_distance

`mol_distance` writes the distance matrix of the molecules in a file, or between
two files:

```bash
mol_distance tests/data/cluster/molecules.smi -o distances.npz --distance fingerprint
mol_distance tests/data/cluster/molecules.smi -o distances.csv --distance fingerprint \
    --distance-option fp_type=circular --distance-option num_bits=1024
mol_distance --describe rocs   # a distance's options, with types and defaults
```

`--distance` is `fingerprint`, `descriptor`, `rocs`, `rmsd` or `mcs`, and
`--metric` and `--distance-option KEY=VALUE` set the options of the
[distance](#distance) module. `--similarity` writes similarities and `--cutoff`
sets distances above a value to zero. A matrix written with `--cutoff` must be `.npz`
to be clustered: `mol_cluster` refuses the other formats.

The extension of `-o` picks the format: `.npz` keeps the titles, the parameters and
what is known of the values, `.npy` and `.bin` hold the bare numbers with a `.json`
file beside them, and `.csv` holds a labelled table. An existing file is replaced
only when the new one is complete. A molecule that is left out is named on standard
error, and so is a record of an SDF, `.oeb` or `.oez` file that could not be read, such
as a molecule without atoms. An `.oeb` or `.oez` file is refused when molecules after a
damaged record were lost, or may have been because its last record is damaged.

The exit status is 0 when the matrix was written, 2 for a usage or input problem and
1 for a failure while computing or writing.

For protein structures vallis-bio has the command `structure_distance`, with the
same options and formats.

### mol_cluster

`mol_cluster` clusters a `.npz`, `.npy` or `.bin` matrix that `mol_distance` or
vallis-bio's `structure_distance` wrote, or with `--distance` the molecules of a file:

```bash
mol_cluster algorithms           # the algorithms and which of them the command runs
mol_cluster algorithms butina    # one algorithm's options
mol_cluster cluster distances.npz --algorithm butina --set threshold=0.4 --output clusters.csv
mol_cluster cluster tests/data/cluster/molecules.smi --distance fingerprint \
    --algorithm hdbscan --set min_cluster_size=5 --output clusters.json
mol_cluster select-parameter distances.npz --algorithm butina \
    --parameter threshold --values 0.3,0.4,0.5
mol_cluster stability distances.npz --algorithm butina --set threshold=0.4 --resamples 20
mol_cluster consensus distances.npz --member 'butina;threshold=0.4' --member 'dbscan;eps=0.4'
```

`--set KEY=VALUE` sets an option of the algorithm. `--output` writes a `.csv` or
`.json` file; without it the command prints a table only. A molecule that the
distance leaves out keeps its row there, with the label -1. `bitbirch` and `murcko`
work from fingerprints or molecules rather than distances, so they run from Python
only.

The matrix is held in memory. For a set too large for that, use the Python functions
that cluster from a comparison or from fingerprints.

The exit status is 2 for a usage problem or molecules that cannot be used, and 1 for
a matrix file that cannot be used or a failure while computing or writing. `--traceback`
or `VALLIS_CLUSTER_CLI_TRACEBACK=1` shows the Python traceback of a failure.

## SDK for downstream libraries

Every build fills `python/vallis/chem/_sdk/` with vallis-chem's public headers,
its `.i` files and a CMake package, so another library can link
`libvallis_chem` and `%import` its SWIG interfaces. The package's path helpers
return the directories:

| Function | Returns |
|----------|---------|
| `vallis.chem.get_include()` | the public C++ headers (`#include <vallis/chem/...>`) |
| `vallis.chem.get_swig_dir()` | the SWIG interface files, for `-I` and `%import "health.i"`, `%import "select.i"`, `%import "annotation.i"`, `%import "grid.i"`, `%import "desalt.i"`, `%import "geometry.i"`, `%import "hierarchy.i"`, `%import "distance.i"`, `%import "cluster.i"` or `%import "mmpa.i"` |
| `vallis.chem.get_cmake_dir()` | the directory holding `VallisChemConfig.cmake` |
| `vallis.chem.get_library_dir()` | the directory holding the shared `libvallis_chem` and `libvallis_chem_mmpa_store` |

The first three raise `FileNotFoundError` when vallis-chem has not been built.
A consuming CMake project finds the package with
`find_package(VallisChem <vallis.chem.__version__> EXACT CONFIG REQUIRED PATHS <get_cmake_dir()>
NO_DEFAULT_PATH)` and links the imported target `VallisChem::vallis_chem`, or
`VallisChem::vallis_chem_mmpa_store` for the mmpa store, which brings
`VallisChem::vallis_chem` with it. The match is exact: a library built against one vallis-chem version works only with
that version.

Headers under a `detail/` directory are internal: they are in a `detail`
namespace and can change in any release. The SDK holds only those that a
consumer needs in order to compile:

| `detail/` headers in the SDK | Why |
|------------------------------|-----|
| `detail/{identity,lazy_cache,pool_mode,record_producer}.h`, `descriptor/detail/{batch_columns,build,mordred_intermediates}.h`, `distance/detail/pool_mode.h`, `fingerprint/detail/{build,count_rows}.h`, `io/detail/{arrow_abi,parse_util}.h`, `select/detail/{context,parser}.h` | a public header or an `.i` file in the SDK includes them, directly or through another header |
| `health/detail/{common,measure,row_span}.h` | vallis-bio's health assessments and tests include them |
| `geometry/detail/svd3.h` | vallis-bio's health assessments include it |
| `detail/sequence/{align,differences,fasta,identity,matrices,residue_codes}.h` | vallis-bio's sequence module publishes them |

The build leaves the other `detail/` headers out.
`cmake/sdk_withheld_headers.txt` lists them, and `tests/python/test_sdk.py`
fails when a new `detail/` header is neither in that list nor included by
anything the SDK holds.

## Project layout

```
include/vallis/chem/<module>.h   Umbrella header of each module
include/vallis/chem/<module>/    Public headers of io, health, select, annotation, fingerprint,
                                 descriptor, similarity, distance, cluster, grid, desalt,
                                 geometry, hierarchy, mmpa
                                 (io/version.h holds the version macros);
                                 detail/ directories hold internal headers
include/vallis/chem/build.h      BuildOptions, OnError and BuildError for batch builds
src/<module>/, src/detail/       Library sources; detail/ holds the build pipeline,
                                 Arrow export and helpers shared by the modules
src/mmpa_store/                  The mmpa store library, libvallis_chem_mmpa_store
swig/                            One .i file per module, and openeye_typemaps.i
cmake/VallisArrow.cmake          The private static Arrow build
cmake/VallisDuckDB.cmake         The private static DuckDB build, for the mmpa store
cmake/sdk_withheld_headers.txt   The internal headers the SDK leaves out
python/vallis/chem/              The Python package and its build outputs
tests/cpp/, tests/python/        GoogleTest and pytest suites, one directory per module
benchmarks/                      Benchmarks per module; results/ holds recorded runs
docs/site/                       The Sphinx documentation site
examples/                        A notebook (examples/fingerprint/getting_started.ipynb) and
                                 clustering scripts (examples/cluster/)
```

`src/detail/sequence/` and `include/vallis/chem/detail/sequence/` hold a
sequence library that annotation uses. It is internal to vallis-chem, which has
no public sequence module; vallis-bio publishes it.

## Documentation

`docs/site/` holds a Sphinx site with an installation page, a quickstart and
the Python and C++ API references. The Python pages come from the built
package, so build and install vallis-chem first (see
[Install and build](#install-and-build)); without it the site build stops and
says so. Install the site's requirements into the checkout's virtual
environment, then build it:

```bash
uv pip install -r docs/site/requirements.txt
make -C docs/site html
```

The pages are written to `docs/site/_build/html`. The C++ pages need
[Doxygen](https://www.doxygen.nl/) on `PATH` and are skipped without it.
`make -C docs/site check` builds the same pages and fails on any Sphinx
warning, and `make -C docs/site clean` removes everything the build wrote. Set
`VALLIS_DOCS_ONLINE=1` to link to the Python and NumPy documentation, which
needs a network.

## Adding a module

A module (`io`, `health`, `select`, `annotation`, `fingerprint`, `descriptor`,
`similarity`, `distance`, `cluster`, `grid`, `desalt`, `geometry`, `hierarchy`,
`mmpa`) is a C++ namespace `vallis::chem::<module>` built into `libvallis_chem`,
one SWIG extension and one Python subpackage. mmpa also has its store library,
`vallis_chem_mmpa_store`, which `CMakeLists.txt`, the SDK's CMake package and
the wheel checks name beside `vallis_chem`. A module's name appears in each of
these places, all of which a new module must be added to:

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
  `tests/cpp/<module>/CMakeLists.txt`, `tests/python/<module>/`, and the module
  list in `tests/python/health/test_extension_layout.py`.
- The lists `MODULES` and `COMPLETE` in `tests/python/test_check_wheel.py`, and
  `EXPECTED_BINARY_STEMS` in `tests/python/test_runtime_alias_cache.py`.
- The wheel checks: the module list in `scripts/check_wheel.py` and the import
  line in `.github/workflows/build-wheels.yml`.
- The documentation site: `PYTHON_MODULES` in `docs/site/conf.py`, a page
  `docs/site/python/<module>.rst`, and its entries in `docs/site/index.rst` and
  `docs/site/python/index.rst`.
- Optionally, `scripts/lint_cpp.sh`'s `lint_dirs` and the `.clang-tidy` `HeaderFilterRegex`, to lint its C++.

## License

MIT
