# Structure annotations: an annotation module in vallis-chem and a UniProtKB annotator in vallis-bio

## Goal

Give every OpenEye structure object a searchable set of annotations that say what its parts are: domains, motifs, catalytic and covalent sites with their reacting atoms, mutations, insertions, deletions, missing loops with their attachment points, fusion segments, header records, and context for interactions. Annotations refer to atoms, residues, residue ranges, positions in reference sequences, fragments, design-unit components and interactions. They carry typed values (numbers, strings, points, molecules, binary data with a MIME type) and optional provenance, are found through indexes without scanning atoms, travel inside `.oeb` and `.oedu` files, and serialize to JSON.

The data model and every annotation class live in a new vallis-chem module, `annotation`. vallis-bio gains an `annotation` module whose first annotator builds annotations from a UniProtKB entry, for the canonical sequence or a selected isoform, and annotates the structure's sequence differences from it.

## Scope

In scope:

- vallis-chem: the `annotation` module (C++, SWIG, Python): values, provenance, targets, the annotation classes and kind registry, `AnnotationSet` with its indexes and queries, reference sequences and sequence maps with a built-in aligner, sequence-difference and chain-break annotation, motif search, attaching to and resolving against molecules, multi-conformer molecules and design units, matching annotations to perceived interaction hints, annotations from mmCIF and PDB headers, and JSON reading and writing.
- vallis-bio: the `annotation` module (C++, SWIG, Python): a UniProtKB REST JSON parser, the UniProtKB annotator and its report, and a Python fetch helper.
- Tests, README and CHANGELOG entries, and a minor version bump in both repositories.

Out of scope:

- Annotators for other sources (SIFTS, Pfam, InterPro, PDBe). The registry and core functions are what such annotators would use.
- Drawing annotations in the view module, and command-line tools.
- Writing annotations into mmCIF files as categories. Attaching to the molecule carries them through `.oeb` and `.oedu`; mmCIF export is a later round.
- Changing MolHealth, StructureHealth or MolIO behaviour. The annotation module reads MolIO's `Structure` and does not change it.

## Global constraints

- C++17, CMake 3.26 or newer, SWIG 4.4.1 or newer, Python 3.11 or newer, OpenEye Toolkits 2026.1 linked shared, as in both repositories today.
- The annotation module is part of the single `libvallis_chem` and gets its own SWIG extension, `_annotation_ext`, beside `_MolIO_ext`, `_MolHealth_ext` and `_select_ext`. Its headers and `annotation.i` ship in the SDK, and vallis-bio `%import`s it, following the record "vallis-bio links a shared vallis-chem library".
- Names follow the record "Lowercase module names under vallis::chem" (which replaced the RDKit-style record on main during this work; renamed on 2026-12-18 at the user's choice): `vallis::chem::annotation`, `vallis.chem.annotation`, headers under `vallis/chem/annotation/`; `vallis::bio::annotation`, `vallis.bio.annotation`, headers under `vallis/bio/annotation/`.
- Annotation classes are named `<Kind>Annotation`. C++ classes and methods are PascalCase, free functions lower_snake_case, constants CAPITAL_SNAKE_CASE, variables lower_snake_case. Doxygen comments in reStructuredText-compatible form.
- Logic is C++ with thin Python bindings, following the record "C++ first". The UniProtKB fetch helper is the one Python-only part.
- nlohmann/json stays a private dependency, used only in `.cpp` files: vallis-chem already fetches it; vallis-bio fetches it the same way.
- Python reads fields and options by value (record "Python reads result fields and options by value"). No Python-visible object borrows a molecule (record "`StructureContext` is not exposed to Python").
- Tests never use the network. Fixtures are committed: PDB and mmCIF files from wwPDB (CC0) and UniProtKB JSON entries (CC BY 4.0, credited in `THIRD_PARTY_NOTICES.txt`).
- clang-format, clang-tidy, ruff and mypy cover all new code.
- vrzn owns the version strings. vallis-chem goes from 0.2.0 to 0.3.0 and vallis-bio from 0.1.0 to 0.2.0; vallis-bio's exact `vallis-chem==` pin in `pyproject.toml` (both places) is edited by hand to 0.3.0.
- Commits follow the repository owner's git rules and pass the staged-diff leak scan.

## Part 1: the annotation module in vallis-chem

### Values

`Value` holds exactly one of:

| Alternative | C++ type | Python type |
|---|---|---|
| bool | `bool` | `bool` |
| integer | `std::int64_t` | `int` |
| real | `double` | `float` |
| string | `std::string` | `str` |
| list | `std::vector<Value>` | `list` |
| point | `Point3` (`x`, `y`, `z` doubles) | `Point3` |
| molecule | `std::shared_ptr<const OEChem::OEMolBase>` | `oechem.OEMol` (a copy) |
| blob | `Blob` (`std::string bytes`, `std::string mime_type`) | `Blob` (`bytes`, `mime_type`) |

A molecule value is an immutable shared copy made when the value is set (`OEMol` copy of the caller's molecule), so copying a `Value` or an `Annotation` never copies a molecule, and a caller changing its own molecule afterwards does not change the value. In Python, setting a property converts native types (`True`, `3`, `8.3`, `"text"`, lists of these, `Point3`, any `OEMolBase`, `Blob`) and getting one returns the native type; a molecule comes back as a new `OEMol`.

### Provenance

`Provenance` has these optional fields, each empty or unset by default:

- `source`: the origin, such as `UniProtKB`, `mmCIF`, `PDB`, `user`.
- `source_version`: a release or entry version, such as `2026_04` or `entry 251`.
- `record_id`: the accession or entry id the annotation came from, such as `P00533` or `6LU7`.
- `evidence`: a list of evidence codes (UniProtKB's ECO ids, such as `ECO:0000269`).
- `references`: a list of `Reference` (`database`, `id`, optional `url`), such as `PubMed`, `12345`.
- `created_by`: the tool and version that made the annotation, such as `vallis-bio 0.2.0 UniProtAnnotator`.

### Targets

A `Target` says what an annotation points at and in which role. Every target has a `form`, a `role` and the form's fields.

Identifiers are copied values, following the record "Findings refer to atoms by copied identifiers, not OpenEye pointers":

- `ResidueKey`: `chain` (the extended chain id, `OEResidue::GetExtChainID()`, trimmed, following the record "Chain identifiers use OEChem's extended chain id"), `number` (author residue number), `insertion_code` (a space when none), `name` (residue name; may be empty), and `component` (a design-unit component tag; empty outside design units).
- `AtomKey`: a `ResidueKey` plus `atom_name` and `alt_loc` (a space when none).

The forms:

| Form | Fields | Example use |
|---|---|---|
| `ATOM` | `AtomKey`, optional `conformer` | the SG of a catalytic Cys |
| `RESIDUE` | `ResidueKey` | a binding residue |
| `RESIDUE_RANGE` | `chain`, `component`, begin and end (number, insertion code), inclusive | a helix in author numbering |
| `REFERENCE_RANGE` | `reference_id`, `begin`, `end` (1-based, inclusive; `begin == end + 1` is the empty range between positions `end` and `begin`, used for insertions), optional `chain` and `component`, optional `atom_name` (only when `begin == end`) | a UniProtKB domain; the SG of a disulfide position; the point of an insertion |
| `FRAGMENT` | a list of `AtomKey` or a list of `ResidueKey` | a ligand's warhead atoms |
| `COMPONENT` | `component` tag | a design unit's ligand |
| `INTERACTION` | `interaction_type` (the hint type name), `begin` and `end` lists of `AtomKey`, optional `conformer` | a hydrogen bond given extra context |
| `POINT` | `Point3`, optional `conformer` | an ideal attachment position |

Residue ranges order residues by number, then insertion code, with a blank insertion code before any letter (52, 52A, 52B, 53), the PDB convention. A chain whose author numbering is not monotonic in file order resolves a range by this order, not by file order; the documentation states this.

Roles are strings with defined constants: `SUBJECT` (default), `ANCHOR`, `REACTIVE_ATOM`, `PARTNER`, `CONTEXT`, `BEGIN`, `END`. Any other string is allowed.

A `conformer` is a 0-based index into the molecule's conformers in `GetConfs()` order, and is unset by default. Unset means the target holds for every conformer. A single-conformer molecule has only conformer 0. Atom identity is the same in every conformer, so a conformer index never changes which atoms a target names; it tells consumers which coordinates the annotation describes.

### Annotation

`Annotation` has:

- `id`: a string unique within its set; empty until added to a set that assigns one.
- `kind`: the class's kind string (see below) or any other string for a plain annotation.
- `type`: a subtype string within the kind; may be empty.
- `label`: a display name, such as `Protein kinase` or `C797`.
- `tags`: a set of strings.
- `provenance`: a `Provenance`.
- `properties`: string keys to `Value`, read and written with `GetProperty`, `SetProperty`, `HasProperty`, `RemoveProperty`, `PropertyNames`.
- `targets`: a list of `Target`, with `AddTarget`, `GetTargets`, `TargetsWithRole(role)`.

An annotation holds no pointer into a set or a molecule and is copyable. In Python, `ann.properties` is a mutable mapping view whose reads and writes call `GetProperty` and `SetProperty` on the annotation itself, so `ann.properties["pKa"] = 8.3` changes `ann`. `ann.tags` is a mutable set view in the same way.

### Annotation classes

A class is added only when its target shape or required fields differ from every existing class. A new meaning on an existing shape is a new `type` value. Subclasses add no data members: they add a fixed kind, typed accessors over properties and targets, named constructors and `Validate()`. A `static_assert` in each subclass's source file checks that its size equals `sizeof(Annotation)`. Each class has `static <Class> FromAnnotation(const Annotation&)`, which checks the kind, validates, and returns the typed copy.

| Class | Kind | Types (constants; other strings allowed) | Required | Typed accessors |
|---|---|---|---|---|
| `RegionAnnotation` | `region` | `domain`, `repeat`, `zinc_finger`, `motif`, `region`, `coiled_coil`, `compositional_bias`, `transmembrane`, `intramembrane`, `topological_domain`, `signal_peptide`, `transit_peptide`, `propeptide`, `chain`, `peptide`, `disordered`, `helix`, `strand`, `turn` | at least one `SUBJECT` target of form `REFERENCE_RANGE`, `RESIDUE_RANGE` or `FRAGMENT` (of residues) | `region_type`; for motifs, `pattern` |
| `SegmentAnnotation` | `segment` | `reference`, `expression_tag`, `linker`, `fusion_partner` | one `SUBJECT` target, either a `RESIDUE_RANGE` in author numbering (whose ends may be unobserved residues, as DBREF gives them) or a `REFERENCE_RANGE` on an `entity:` reference; for type `reference` and `fusion_partner`, the source `reference_id`, `source_begin`, `source_end` properties | `source_reference`, `source_range`, `organism`, `taxon_id` |
| `SiteAnnotation` | `site` | `catalytic`, `covalent`, `binding`, `metal`, `modified_residue`, `ptm`, `glycosylation`, `lipidation`, `site` | at least one `SUBJECT` target of form `RESIDUE`, `ATOM` or `REFERENCE_RANGE` | `site_type`, `mechanism` (nucleophile, proton donor, ...), `reactive_atom`, `partner`, `ligand_name`, `ligand_id` |
| `ConnectionAnnotation` | `connection` | `disulfide`, `covalent`, `metal_coordination`, `cross_link` | exactly two `SUBJECT` targets of form `ATOM`, or of form `REFERENCE_RANGE` with `begin == end` | `connection_type`, `distance` |
| `VariantAnnotation` | `variant` | `substitution`, `insertion`, `deletion`, `delins` | at least one `SUBJECT` target: a `REFERENCE_RANGE` for the replaced reference positions (an empty range for an insertion) whenever the reference position is known, and `RESIDUE` targets for the observed structure residues; `reference_residues` and `observed_residues` (one-letter strings; either may be empty) properties; `origin`. The reference need not be in the set (a header SEQADV names a UniProtKB accession the set may not hold), so the range is indexed and searchable even when it cannot be resolved | `variant_type`, `origin`, `reference_range`, `reference_residues`, `observed_residues`; flanking residues of an insertion or deletion as `ANCHOR` targets |
| `MissingAnnotation` | `missing` | `residues`, `atoms` | for `residues`: `segment_position` (`n_terminal`, `internal`, `c_terminal`), `length` (integer, or unset when unknown), and the anchors that exist; for `atoms`: one `RESIDUE` target and `atom_names` | `missing_type`, `length`, `segment_position`, `anchors` |
| `InteractionAnnotation` | `interaction` | the hint type name | exactly one `SUBJECT` target of form `INTERACTION` | `interaction_type`, `note` |

Origins for `VariantAnnotation`: `engineered`, `natural`, `conflict`, `mutagenesis`, `isoform`, `species_difference`, `unclassified`.

Missing residues: the `SUBJECT` is a `REFERENCE_RANGE` when the missing positions are known in some reference (an entity sequence or UniProtKB). `ANCHOR` targets are the flanking residues' attachment atoms: the `C` atom of the residue before the gap and the `N` atom of the residue after it, as `ATOM` targets; a terminal segment has one anchor.

Named constructors cover common cases, for example `SiteAnnotation::Catalytic(residue, reactive_atom)`, `SiteAnnotation::Covalent(residue, reactive_atom, partner_atom)`, `RegionAnnotation::Domain(reference_id, begin, end, label)`, `VariantAnnotation::Substitution(reference_id, position, from, to, origin)`, `MissingAnnotation::Residues(...)`. The plan lists each class's constructors; every class has at least one that produces a valid annotation from its required fields.

A plain `Annotation` with any kind not in the table is valid with no required fields. Kinds used by this round outside the table: `cis_peptide` (header CISPEP), `uniprot_feature` (UniProtKB features with no class mapping).

### Kind registry

`KindRegistry` is a process-wide singleton, like MolIO's format registry, mapping a kind string to its validator. The seven classes register themselves. Other libraries may register more kinds; registering a kind twice throws `std::logic_error`. `AnnotationSet::Add` and `Replace` run the kind's validator and throw `std::invalid_argument` naming the annotation id and the failed rule. In Python, every annotation returned from a set or from `from_json` is converted to its registered Python class (through `FromAnnotation`), so `isinstance(ann, SiteAnnotation)` works; an unregistered kind comes back as `Annotation`.

### AnnotationSet

`AnnotationSet` owns annotations, reference sequences and sequence maps.

- `Add(annotation)` returns the id. An empty id is replaced by the next free `a<N>` (N a positive integer without leading zeros). Ids of that form are reserved for generated ids: `Add` and `Replace` reject a caller-given id of that form with `std::invalid_argument`, and only `from_json` and `Merge` place them, as they restore or move ids the set generated. A given id that is already used throws `std::invalid_argument`.
- `Remove(id)` and `Replace(annotation)` (matched by id) throw `std::out_of_range` for an unknown id.
- `Get(id)` returns a copy; `Get<T>(id)` in C++ returns the typed copy through `T::FromAnnotation`.
- Iteration returns copies in insertion order; `Size()`; Python supports `len()`, iteration and `in` (by id).
- `AddReference(ReferenceSequence)`, `GetReference(id)`, `References()`. A reference id already in the set throws `std::invalid_argument` unless every field (sequence, description, organism, taxon id, provenance) is equal, in which case the call does nothing.
- `AddSequenceMap(SequenceMap)`, `GetSequenceMaps(reference_id)`, `GetSequenceMap(reference_id, chain, component = "")`. A map's identity is (reference id, component, chain); adding a map whose identity is taken throws `std::invalid_argument` unless its runs and residues are equal, in which case the call does nothing. `identity` and `coverage` are derived from the runs, the residues and the reference, are recomputed when a map is built or read, and are never compared. A map's reference must already be in the set.
- `Merge(other)` adds another set's references, then maps, then annotations, in that order and each in the other set's order, with the same rules for references and maps. An incoming id of the reserved `a<N>` form that is already used is renumbered to the next free `a<N>`; any other incoming id that is already used throws `std::invalid_argument`. A throwing merge leaves the set unchanged.

Annotations are stored by value. Editing an annotation obtained from a set changes only the copy; `Replace` writes it back. Const methods are safe to call from several threads at once; edits are not.

### Indexes and queries

Every index is updated on `Add`, `Remove` and `Replace`, so no query reads atoms or residues:

- kind; kind and type together; tag; provenance source.
- residue key (component, chain, number, insertion code) for `RESIDUE`, `ATOM`, `FRAGMENT` targets; atom key (residue key, atom name, alternate location) for `ATOM` and atom `FRAGMENT` targets. Atom targets are also indexed under their residue.
- residue ranges: a sorted interval list per (component, chain).
- reference ranges: a sorted interval list per reference id.
- interaction key: the type name with the sorted begin and end atom keys.

A residue query also looks up the residue's position in every sequence map that covers its chain and returns the reference-range annotations overlapping that position. Residue names are not part of the index key; a query that gives a name filters on it.

`Query` combines optional criteria, all of which must hold: `kind`, `type`, `tags_all`, `tags_any`, `source`, `residue`, `atom`, `chain`, `reference_id` with `reference_begin` and `reference_end` (overlap), `label_contains` (case-sensitive substring; scans annotations, never atoms). `Find(query)` returns copies in insertion order. Shortcuts: `ForResidue(ResidueKey)`, `ForAtom(AtomKey)`, `ForAtom(const OEAtomBase&)` (reads the atom's residue data and name), `ForResidue(const OEAtomBase&)`, `OfKind(kind, type = "")`, `WithTag(tag)`, `ForInteraction(const OEInteractionHint&)`. Python adds `set.find(kind=..., type=..., tags=..., ...)` keyword arguments that build a `Query`.

### Reference sequences and sequence maps

`ReferenceSequence` has `id` (unique in the set, by convention `UniProtKB:<accession>`, `UniProtKB:<accession>-<n>` for an isoform, `entity:<entity id>` for a header sequence), `sequence` (one-letter codes, upper case, `X` for unknown), and optional `description`, `organism`, `taxon_id` and `provenance`. Positions are 1-based.

`SequenceMap` links one reference to one chain of one component (the component is empty outside design units). It stores the alignment as ordered runs, each `MATCH` (reference and construct positions advance together), `REFERENCE_ONLY` or `CONSTRUCT_ONLY`, plus, for each construct position, the observed `ResidueKey` or none. It also records `identity` (identical aligned columns over aligned columns) and `coverage` (aligned construct positions over construct positions, after removing construct positions the header marks as expression tags). Lookups: `ReferenceToResidue(position)` by binary search over runs; `ResidueToReference(ResidueKey)` through a hash table built on construction; `ReferenceToConstruct` and `ConstructToReference`.

The construct of a chain is:

- with a full entity sequence in the header (SEQRES or `_entity_poly_seq`, read through MolIO's `from_oemol`): that sequence, with observed residues placed by `label_seq_id`;
- otherwise: the chain's observed polymer residues in order.

Building a map:

- `align_to_reference(set, reference_id, mol, chain, options)` (and an `OEDesignUnit` overload taking a component tag) builds the construct, aligns it, adds the map to the set and returns it. `AlignmentOptions`: `min_identity` (default 0.9), `min_coverage` (default 0.5), `gap_open` (default 10), `gap_extend` (default 1). Below either threshold it throws `std::invalid_argument` with the identity and coverage reached, so a short conserved fragment cannot pass on identity alone.
- `sequence_map_from_pairs(reference_id, chain, pairs, component = "")` builds a map from explicit (reference position, `ResidueKey`) pairs, for callers with an external mapping such as SIFTS. Each code comes from the residue name (`X` for a name that is not an amino acid, nucleotides included); maps read from JSON keep their stored codes.

The aligner is a semi-global Needleman-Wunsch with affine gaps (Gotoh) and BLOSUM62: end gaps on the reference cost nothing, so a construct can lie anywhere inside a longer reference; end gaps on the construct cost as internal gaps. Ties break by preferring, in order, match, then a gap in the construct, then a gap in the reference, so equal inputs always give the same alignment. Residues align by their one-letter code; a modified residue uses its parent (from MODRES, or from a fixed table of common modified residues such as MSE to MET, since OEBio's residue data has no parent lookup), and an unknown residue is `X`, scoring as BLOSUM62's X.

### Annotating sequence differences, chain breaks and motifs

`annotate_sequence_differences(set, map, options)` walks a map and adds:

- a `SegmentAnnotation` of type `reference` for each maximal run of `MATCH` columns, with the source range in the reference;
- a `VariantAnnotation` of type `substitution` for each aligned column whose residues differ, `insertion` for each internal `CONSTRUCT_ONLY` run, `deletion` for each internal `REFERENCE_ONLY` run in the alignment's span, and `delins` where a reference-only run and a construct-only run are adjacent. Each carries its `REFERENCE_RANGE` subject on the map's reference, with the map's chain and component. Origin is `options.origin` (default `unclassified`). Leading and trailing reference-only columns are outside the construct and get no annotation;
- a `MissingAnnotation` of type `residues` for each run of construct positions with no observed residue, with its reference range (when aligned), length, segment position and anchors.

Construct-only runs at the ends are `SegmentAnnotation`s of type `expression_tag` when the header's SEQADV marks them as expression tags, and `insertion` variants otherwise.

Annotations from different sources or calls are kept side by side, not merged: a missing loop read from the header and the same loop found by `annotate_sequence_differences` against UniProtKB are two annotations with different provenance, and callers filter by `source`. `annotate_chain_breaks` is the one exception, below.

`annotate_chain_breaks(set, mol)` adds a `MissingAnnotation` of type `residues` with unknown length for each pair of consecutive amino-acid residues in a chain that are not joined by a C-N bond, skipping pairs already covered by a missing-residues annotation in the set. It is for structures with no header and no reference.

`find_motifs(set, pattern, options)` searches the set's reference sequences, or a chain's construct sequence given as `options.chain`, for a pattern and adds a `RegionAnnotation` of type `motif` per match, with the pattern as a property. A match in a reference sequence gets a `REFERENCE_RANGE` subject on that reference. A match in a chain's construct gets a `FRAGMENT` subject listing the observed residues it covers, which does not depend on author numbering being monotonic; when the construct is an `entity:` reference it also gets that `REFERENCE_RANGE`; and when some matched positions are unobserved it gets `partially_observed = true`. A construct match with no observed residue and no entity reference is not added. `options.component` selects the component for a design unit. A pattern is PROSITE syntax (`C-x(2,4)-C-x(3)-[LIVMFYWC]`) when `options.syntax` is `PROSITE` (default) or an ECMAScript regular expression when it is `REGEX`. Matches may overlap.

### Annotations from mmCIF and PDB headers

`annotate_from_header(mol, set)` calls MolIO's `from_oemol(mol)` and adds, each with provenance source `mmCIF` when the molecule carries an OEChem MMCIF block and `PDB` otherwise, and `record_id` the entry id:

| Header data (`MolIO::structure::Structure`) | Annotations |
|---|---|
| polymer entities with a full sequence | a `ReferenceSequence` `entity:<id>` per entity, and a sequence map per strand built from `label_seq_id` without alignment |
| `dbrefs` | a `SegmentAnnotation` per DBREF, with the database and accession as its source reference, the database range as its source range, and the author residue range as its subject. When the chain's DBREFs name two or more distinct accessions, each of that chain's segments has type `fusion_partner` and the tag `fusion`; otherwise type `reference` |
| `seqadvs` | a `VariantAnnotation` per record, origin from the conflict text compared case-insensitively (mmCIF gives it in lower case, PDB in upper case): `ENGINEERED MUTATION` and `ENGINEERED` to `engineered`, `CONFLICT` to `conflict`, `VARIANT` to `natural`, `DELETION` to a `deletion` variant, `INSERTION` to an `insertion` variant, `EXPRESSION TAG` to a `SegmentAnnotation` of type `expression_tag`, `LINKER` to type `linker`, any other text to `unclassified` with the text kept as read in a `conflict` property |
| `missing_residues` | contiguous runs per chain and model become `MissingAnnotation`s of type `residues`, with the reference range in `entity:<id>` when known |
| `missing_atoms` | a `MissingAnnotation` of type `atoms` per residue |
| `helices`, `sheets` | `RegionAnnotation`s of type `helix` and `strand` over residue ranges |
| `connections` | `ConnectionAnnotation`s: `disulf` to `disulfide`, `covale` to `covalent`, `metalc` to `metal_coordination`, with the distance when given; a record whose partner lies in a symmetry mate (operator other than identity) is skipped, since targets cannot name a symmetry operator |
| `modres` | a `SiteAnnotation` of type `modified_residue` with the standard residue name |
| `sites` | a `SiteAnnotation` of type `binding` for each SITE whose description names a binding residue, else type `site`, with the evidence and description |
| `cispeps` | a plain `Annotation` of kind `cis_peptide` with the angle |

A molecule with no header (`Metadata::headerless`) adds nothing and is not an error.

### Attaching to OpenEye objects

`set_annotations(obj, set)`, `get_annotations(obj)` and `clear_annotations(obj)` have overloads for `OEChem::OEMolBase` (which covers `OEMol` and multi-conformer molecules) and `OEBio::OEDesignUnit`. The set is stored under the generic data tag `vallis.annotations` as one string holding the set's full JSON (every annotation, reference, map and value; molecules as base64 OEB). `get_annotations` on an object without the tag returns an empty set. Setting replaces any earlier value. A probe on OpenEye Toolkits 2026.1.0 (2026-12-17) wrote a 200 KB string with non-ASCII characters and newlines this way to an `.oedu` file (a 6LU7 design unit with protein and ligand components) and to `.oeb` files (a single-conformer and a multi-conformer molecule), and read each back identical.

Interaction hints get no attachment overloads. `OEInteractionHintContainer` gives out its perceived hints as `const`, and generic data on a hint cannot be set through a `const` pointer, so a set attached to a hint copy would not reach the container's hint. Context for an interaction is an `InteractionAnnotation` in the set, found from a hint through the interaction key (see Resolving against a structure).

For a multi-conformer molecule, annotations belong to the molecule; a target's `conformer` names a conformer as defined under Targets.

`mirror_to_atoms(mol, set, options)` is an optional one-way copy for tools that read per-atom data. It writes, on each resolved atom, the string generic data `vallis.annotation_ids` (space-separated ids) and a boolean tag `vallis.<kind>` or `vallis.<kind>.<type>` for each kind and type in `options.kinds`. It never reads them back; the set stays the source of truth. `clear_atom_mirror(mol)` removes these tags.

### Resolving against a structure

`resolve(set, mol, options)` makes one pass over the molecule's atoms and returns a `Resolution` value holding plain values. An atom position is an `AtomPosition`: `component` (tag, empty for a molecule), `index` (the atom index) and `conformer` (copied from the target, -1 when the target names none):

- `AtomsFor(annotation_id)`: atom positions covered by the annotation's targets (all roles), and `AtomsFor(annotation_id, role)`;
- `AnnotationsOn(position)`, with an `AnnotationsOn(atom_index)` shortcut for molecules: ids of annotations covering the atom, a hash-table lookup;
- `Unresolved()`: a list of (annotation id, target index, reason).

Range targets resolve to every atom of every residue in the range; `REFERENCE_RANGE` targets resolve through the set's sequence maps for the reference (all mapped chains, or the target's chain); a residue key with a name must match the residue's name; `POINT` and `COMPONENT` targets resolve to nothing on a molecule; a `conformer` at or beyond the molecule's conformer count makes the target unresolved with the reason `conformer out of range`. A `REFERENCE_RANGE` target with a component resolves only through maps of that component. By default unresolved targets are reported. With `options.strict` the first one throws `std::invalid_argument` naming the annotation and target.

`resolve(set, du, options)` for a design unit reads atoms through `GetTaggedComponents`, and each `AtomPosition` holds the component tag and the atom index within that component's molecule. A target with a component tag resolves only within that component, a target without one in every component, and a `COMPONENT` target to every atom of the component.

For interactions, `annotations_for_hint(set, hint)` returns the annotations whose interaction key matches the hint (type name and the atom keys of its begin and end fragments), and `find_hint(container, annotation)` returns the hint in an `OEInteractionHintContainer` that an `InteractionAnnotation` describes, or none. `interaction_target(hint)` builds the target for a perceived hint. All three take `const` hints and containers, so they work on the hints a container gives out.

### JSON

A document is one object:

```json
{
  "schema": "vallis.annotations",
  "schema_version": 1,
  "references": [ { "id": "UniProtKB:P00533", "sequence": "MRPSG...", "organism": "Homo sapiens", "taxon_id": 9606, "provenance": { } } ],
  "sequence_maps": [ { "reference_id": "UniProtKB:P00533", "chain": "A", "component": "", "identity": 0.99, "coverage": 1.0, "runs": [ ["MATCH", 696, 1, 320] ], "residues": [ ["A", 696, " ", "GLY"], null ] } ],
  "annotations": [ { "id": "a1", "kind": "site", "type": "catalytic", "label": "C797", "tags": [], "provenance": { }, "properties": { }, "targets": [ { "form": "RESIDUE", "role": "SUBJECT", "chain": "A", "number": 797, "insertion_code": " ", "name": "CYS", "component": "" }, { "form": "ATOM", "role": "REACTIVE_ATOM", "chain": "A", "number": 797, "insertion_code": " ", "name": "CYS", "component": "", "atom_name": "SG", "alt_loc": " " } ] } ]
}
```

A run is `[type, reference_begin, construct_begin, length]`, with `null` for the position a run type does not advance. `residues` lists each construct position's observed residue or `null`.

Values use plain JSON where it is unambiguous: `true`/`false`, strings, lists. An integer is written without a decimal point or exponent and reads back as an integer; a finite real is always written with a decimal point or exponent and reads back as a real. Other values are objects with a `$type` key:

- `{"$type": "real", "value": "NaN"}` (also `"Infinity"`, `"-Infinity"`);
- `{"$type": "point", "xyz": [x, y, z]}`;
- `{"$type": "molecule", "mime": "<type>", "encoding": "base64" | "text", "data": "..."}` with MIME type `chemical/x-openeye-oeb` (base64), `chemical/x-daylight-smiles`, `chemical/x-mdl-sdfile`, `chemical/x-mmcif` or `chemical/x-pdb` (text);
- `{"$type": "blob", "mime": "<type>", "encoding": "base64", "data": "..."}`;
- a molecule or blob the writer leaves out: `{"$type": "molecule", "omitted": true, "mime": "<type>"}` (or `"blob"`).

A property value that is a JSON object without `$type` is an error.

`JsonWriteOptions`:

- `kinds`, `types`, `tags_any`, `tags_exclude`, `sources`: filters on annotations; empty means no filter. References and maps are written whatever the filters.
- `include_molecules` (default true), `molecule_format` (`OEB` default, `SMILES`, `SDF`, `MMCIF`, `PDB`), `include_blobs` (default true).
- `include_references`, `include_sequence_maps`, `include_provenance` (each default true).
- `indent` (default -1, compact; a non-negative value pretty-prints).

Entry points: `to_json(set, options)`, `from_json(text)`, `write_json(path, set, options)`, `read_json(path)`; Python `AnnotationSet.to_json(options=None)` and `AnnotationSet.from_json(text)`. `from_json` throws `std::invalid_argument` (Python `ValueError`) for a `schema` other than `vallis.annotations`, a `schema_version` above 1, an unknown `$type`, or a missing required field, naming the JSON path. A molecule read from SMILES, SDF, mmCIF or PDB keeps what that format holds; only OEB is exact. Attaching to an OpenEye object always writes the full form with default options.

### Python package

`vallis.chem.annotation` exposes the SWIG classes and functions with the Python conveniences named above: native property values, `properties` and `tags` views, typed results from sets and `from_json`, `find(**criteria)`, and iteration. It ships type stubs or inline annotations that mypy accepts in the same way as the existing modules.

## Part 2: the annotation module in vallis-bio

### UniProtKB entries

`UniProtEntry::FromJson(text)` parses an entry in the format of `https://rest.uniprot.org/uniprotkb/<accession>.json` and keeps:

- `accession`, `entry_name` (UniProtKB id), `entry_version`, `sequence_version`, `protein_name` (recommended full name), `gene_names`, `organism` (scientific name), `taxon_id`, `sequence`;
- `features`: each with `type` (UniProtKB's display type, such as `Domain`, `Active site`), `begin`, `end`, `begin_modifier` and `end_modifier` (`EXACT`, `UNKNOWN`, `OUTSIDE`, `UNSURE`), `description`, `feature_id`, `evidences` (ECO code, source database, source id), and for binding sites `ligand_name` and `ligand_id` (ChEBI);
- `isoforms` from the ALTERNATIVE PRODUCTS comment: isoform id (`P00533-2`), names, and whether it is the displayed (canonical) sequence.

Malformed JSON or a missing accession or sequence throws `std::invalid_argument` naming the JSON path. Unknown fields are ignored.

### UniProtAnnotator

`UniProtAnnotator(UniProtAnnotatorOptions)` with `Annotate(mol, canonical, isoform = none, set = none)` and an `OEDesignUnit` overload (protein component). It returns an `AnnotationResult` holding the `AnnotationSet` (the caller's set when given, else a new one) and a `UniProtAnnotationReport`.

`UniProtAnnotatorOptions`:

- `feature_types`: UniProtKB types to convert; empty means all.
- `chains`: chains to annotate; empty means every protein chain.
- `min_identity` and `min_coverage`: passed to alignment (defaults 0.9 and 0.5).
- `annotate_differences` (default true).
- `infer_reactive_atoms` (default true).

Steps:

1. Add the canonical sequence as reference `UniProtKB:<accession>` and, when an isoform entry is given, the isoform as `UniProtKB:<isoform accession>`. The selected reference is the isoform when given, else the canonical. An isoform entry whose accession is not listed in the canonical entry's isoforms throws `std::invalid_argument`. Selecting the isoform the canonical entry marks `Displayed` (such as `P00533-1`) is the same as selecting the canonical sequence: no second reference is added. Isoform entries carry no features of their own (confirmed for `P00533-2`), so features always come from the canonical entry.
2. For each chain, call `align_to_reference` against the selected reference. A chain below `min_identity`, or with no protein residues, is skipped and reported with the identity reached.
3. Convert features. UniProtKB gives feature positions on the canonical sequence. With an isoform selected, positions are carried to the isoform through an alignment of the isoform to the canonical sequence in which canonical residues beyond either end of the isoform cost nothing (semi-global, canonical as reference); a feature partly inside an isoform-specific region keeps its mapped part and gets the property `partial = true`; a feature with no mapped position is not converted and is reported.
4. With `annotate_differences`, call `annotate_sequence_differences` for each aligned chain's map. A substitution at a residue where the set already holds a header `VariantAnnotation` takes that annotation's origin. When the structure's source organism (entity SOURCE `ORGANISM_TAXID`, read through `from_oemol`) is known and differs from the entry's taxon id, otherwise unclassified substitutions get origin `species_difference`.

Every annotation gets provenance: source `UniProtKB`, `source_version` the entry version, `record_id` the accession, the feature's evidence codes, PubMed references from evidences whose source is PubMed, and `created_by` `vallis-bio <version> UniProtAnnotator`. Feature targets are `REFERENCE_RANGE` targets on the selected reference, so features keep their full extent, and resolve to residues through the maps.

Feature mapping:

| UniProtKB type | Annotation |
|---|---|
| Domain, Repeat, Zinc finger, Motif, Region, Coiled coil, Compositional bias, Transmembrane, Intramembrane, Topological domain, Signal, Transit peptide, Propeptide, Chain, Peptide | `RegionAnnotation`, type from the table in Part 1 (Signal to `signal_peptide`, Region with description `Disordered` to `disordered`) |
| Helix, Beta strand, Turn | `RegionAnnotation` of type `helix`, `strand`, `turn` |
| Active site | `SiteAnnotation` of type `catalytic`; `mechanism` from the description (the first of `Proton donor/acceptor`, `Nucleophile`, `Proton donor`, `Proton acceptor`, `Charge relay system` that the description starts with, else the description) |
| Binding site | `SiteAnnotation` of type `binding`, with `ligand_name` and `ligand_id` |
| Site | `SiteAnnotation` of type `site` |
| Modified residue, Lipidation, Glycosylation | `SiteAnnotation` of type `modified_residue`, `lipidation`, `glycosylation` |
| Disulfide bond | `ConnectionAnnotation` of type `disulfide`; two `REFERENCE_RANGE` targets with `atom_name` `SG` |
| Cross-link | `ConnectionAnnotation` of type `cross_link` with the description; two one-position targets without atom names |
| Natural variant, Mutagenesis, Sequence conflict, Alternative sequence | `VariantAnnotation` on the reference with origin `natural`, `mutagenesis`, `conflict`, `isoform`, residues parsed from the alternative-sequence fields |
| any other type | plain `Annotation` of kind `uniprot_feature`, type the UniProtKB type, with begin, end and description |

A location with a modifier other than `EXACT` is kept and gets `location_uncertain = true`; an `UNKNOWN` begin or end with no position is not converted and is reported.

Reactive atoms: with `infer_reactive_atoms`, an active site whose mechanism is `Nucleophile` on Cys, Ser, Thr, Tyr or Lys gets a `REACTIVE_ATOM` target (`REFERENCE_RANGE` with `atom_name` SG, OG, OG1, OH or NZ) and `reactive_atom_inferred = true`.

`UniProtAnnotationReport` lists aligned chains (chain, reference id, identity, coverage), skipped chains (chain, reason), and features not converted (feature id or type and position, reason).

### Fetch helper

`vallis.bio.annotation.fetch_uniprot_entry(accession, cache_dir=None, refresh=False, timeout=30.0) -> str` returns entry JSON text from `https://rest.uniprot.org/uniprotkb/<accession>.json` with `urllib.request`, which reads the standard proxy environment variables. Accessions are checked against UniProtKB's accession pattern, with an optional `-<n>` isoform suffix, before any request. With `cache_dir`, the text is stored as `<cache_dir>/<accession>.json` and read from there unless `refresh` is true; the cache never expires on its own. HTTP and network failures raise `UniProtFetchError` with the accession, the HTTP status when there is one, and the reason. `load_uniprot_entry(accession, **kwargs)` returns the parsed `UniProtEntry`.

A request on 2026-12-17 confirmed the isoform form: `https://rest.uniprot.org/uniprotkb/P00533-2.json` returned an entry with `primaryAccession` `P00533-2`, its own 405-residue sequence, and no features. The canonical entry's ALTERNATIVE PRODUCTS comment names its displayed isoform `P00533-1` with `isoformSequenceStatus` `Displayed`.

## Stages

The plan runs these stages in order. Each ends with its tests passing and is committed before the next starts. The two storage and retrieval assumptions were probed before this spec was approved (see Attaching to OpenEye objects and Fetch helper), so no stage waits on them.

1. vallis-chem module scaffold (CMake target sources, SWIG extension, Python package, SDK staging) with `Value`, `Provenance`, `Target`, `Annotation` and their Python conversions.
2. The seven classes, named constructors and the kind registry.
3. `AnnotationSet`, its indexes, `Query` and `Merge`.
4. JSON reading and writing with `JsonWriteOptions`.
5. Reference sequences, sequence maps and the aligner.
6. `annotate_sequence_differences`, `annotate_chain_breaks` and `find_motifs`.
7. Attaching, `mirror_to_atoms`, resolution, and interaction matching.
8. `annotate_from_header`, starting with a test that checks the header data `from_oemol` recovers from each fixture.
9. vallis-chem README, CHANGELOG and version 0.3.0.
10. vallis-bio annotation scaffold against the vallis-chem 0.3.0 SDK, the exact `vallis-chem==0.3.0` pin, and `UniProtEntry`.
11. `UniProtAnnotator` and its report.
12. The fetch helper, then vallis-bio README, CHANGELOG, THIRD_PARTY_NOTICES and version 0.2.0.

## Testing

C++ tests use GoogleTest and Python tests pytest, in each repository's existing layout.

Part 1:

- Values: each alternative round-trips through `Value` and JSON; integers and reals keep their type; non-finite reals; molecule values are independent of the caller's molecule.
- Classes: each class's `Validate()` accepts its required shape and rejects each missing field; named constructors give valid annotations; `FromAnnotation` refuses another kind; the size check.
- Set and indexes: reference and map identity rules (a same-id reference differing only in organism or provenance throws; maps differing only in recomputed identity or coverage cannot occur), the reserved `a<N>` id form, and every `Merge` collision case; add, remove, replace and merge keep every index correct (checked against a brute-force scan over a generated set of a few thousand annotations); each `Query` criterion; residue queries find reference-range annotations through maps.
- Aligner: hand-checked small alignments; a short high-identity fragment rejected on coverage; a construct inside a much longer reference (6LU7's Mpro chain inside P0DTD1); deterministic ties; modified residues aligned as their parents; identity below threshold throws.
- Differences and breaks: substitution, insertion, deletion, delins, missing internal and terminal segments, expression tags; anchors name the right C and N atoms; chain breaks on a structure with a removed loop and no header.
- Motifs: PROSITE translation and regex matches, overlapping matches.
- Header annotations: 6LU7 (the DBREF to P0DTD1 3264-3569 and the covalent LINK from Cys145 SG to the inhibitor's PJE C20); committed mmCIF and PDB fixtures with missing residues, an engineered mutation (SEQADV) and an expression tag; a fusion entry with DBREFs to two accessions (such as 2RH1, beta-2 adrenergic receptor with T4 lysozyme); connections, MODRES, helices, sheets and SITE records; a headerless molecule adds nothing.
- Attaching: set, get and clear on `OEMol`, a multi-conformer molecule and an `OEDesignUnit`; `.oeb` and `.oedu` file round trips keep the set exactly; `mirror_to_atoms`.
- Resolution: every target form, names that do not match, strict mode, design-unit components (including the same chain id in two components), conformer indices in and out of range, and `annotations_for_hint` and `find_hint` against hints perceived on 6LU7.
- JSON: lossless round trip with default options; each `JsonWriteOptions` filter and format; omitted molecules and blobs; each reader error names its path.
- Python: native values, `properties` and `tags` views, typed results, `find`, ownership (an annotation or `Resolution` outlives its set and molecule), mypy over the package.

Part 2:

- Parser: committed entries (a small protein, an enzyme with active sites and disulfides, one with isoforms and an alternative-sequence feature); malformed inputs.
- Annotator: 6LU7 against P0DTD1 (construct inside the polyprotein, the catalytic Cys145 with an inferred SG); an isoform selected, with partial and unmapped features; a structure with an engineered mutation whose origin comes from the header; a species difference against an ortholog's entry; skipped chains; the report.
- Fetch helper: `urlopen` monkeypatched for success, HTTP error, timeout and cache use; no test opens a connection.

Fixtures are chosen in the plan; each states which requirement it tests. UniProtKB fixtures are trimmed to the fields the parser reads only if the trimmed file stays valid REST JSON.

## Decisions

- **Typed annotation classes over one common record.** Every annotation is one `Annotation` record (id, kind, type, label, tags, provenance, properties, targets); `<Kind>Annotation` subclasses add typed accessors, named constructors and validation but no data, so one JSON serializer and one set of indexes serve every kind, and an unregistered kind round-trips as a plain `Annotation`. Rejected: normalized tables with typed handles into the set (compact, but a handle dangles once Python collects its set, the failure the by-value rule prevents, and editing is awkward); a property graph of annotations and structure nodes (the most to build and validate, and every requirement fits role-tagged targets). Recorded in `decisions/2026-12-17-typed-annotation-classes-over-one-common-record.md`.
- **Seven general classes, with meaning in an open type string.** A class is added only when the target shape or required fields differ; a new meaning on an existing shape is a new `type` value, and kind and type are indexed together. Substitutions, insertions, deletions and delins share one edit model (a reference range replaced by observed residues). Rejected: about seventeen classes, one per meaning (catalytic site, covalent site, mutation, insertion, deletion, ...), which adds SWIG wrappers, documentation and tests per class and makes every new meaning a code change. Recorded in `decisions/2026-12-17-seven-general-annotation-classes-with-open-types.md`.
- **Sequence positions are named in reference sequences, through two-layer maps.** Sets hold reference sequences and per-chain maps that separate the construct (the entity's full sequence when the header has it) from the observed residues, so missing loops, deletions and insertions are distinguished and features keep their extent outside the model. Rejected: structure numbering only (features mostly outside the model lose their extent, and UniProtKB numbering is lost). Recorded in `decisions/2026-12-17-sequence-positions-use-reference-sequences-and-two-layer-maps.md`.
- **A set attaches to an OpenEye object as one JSON string under `vallis.annotations`.** OEB and `.oedu` files keep string generic data with no custom handler (probed on OpenEye Toolkits 2026.1.0); the set's own JSON is lossless. Molecules and design units get attachment overloads; interaction hints do not, because a container gives out its hints as `const`, so interaction context is an `InteractionAnnotation` found through the interaction key. Per-atom tags are only an optional one-way mirror, since finding annotations through them would scan every atom. Rejected: per-atom or per-residue tags as the store (requirement 11); a custom `OEBase` subclass (needs an OpenEye data type handler to survive files); a standalone set only (annotations and structure would separate). Recorded in `decisions/2026-12-17-annotation-sets-attach-as-one-json-string.md`.
- **Resolution reports unresolved targets by default.** `resolve` returns a `Resolution` of plain integers and lists targets it cannot place; `strict` throws. This departs from MolHealth's record "Annotation refuses a molecule that does not match the result" because annotations are often carried to related structures (another construct, a prepared design unit), where a partial match is expected; writing MolHealth findings stays strict. Rejected: always throwing (one missing residue would make a whole UniProtKB set unusable on a construct). Recorded in `decisions/2026-12-17-annotation-resolution-reports-unresolved-targets.md`.
- **JSON schema version 1 with `$type` objects and MIME types.** Plain JSON for unambiguous values, `$type` objects for points, non-finite reals, molecules and blobs, and a MIME type on every embedded object; `chemical/x-openeye-oeb` is a vendor-style type because OEB has no registered one. Writer options filter and choose formats; attaching always writes the full form. Rejected: a MolHealth-style schema without typed values (reals and integers, and molecules in different formats, would be indistinguishable on reading). Recorded in `decisions/2026-12-17-annotation-json-uses-type-objects-and-mime-types.md`.
- **A built-in semi-global aligner.** Gotoh affine-gap Needleman-Wunsch with BLOSUM62 and free reference end gaps, with deterministic ties. Rejected: OEBio's `OEGetAlignment` (it aligns two molecules, so a UniProtKB sequence would first become a molecule, and it gives no control over end gaps). Easy to replace later; no record.
- **The UniProtKB annotator is C++; fetching is Python.** Follows "C++ first", so C++ pipelines can annotate too. Rejected: a Python annotator (C++ callers could not use it). Fetching stays in Python because HTTP, proxies and caching are simple there and need no new C++ dependency.
- **Annotations from the header are built from MolIO's `Structure`.** `from_oemol` already parses entities, DBREF, SEQADV, missing residues and atoms, connections, MODRES, SITE, helices, sheets and cis peptides. Rejected: reading OEChem's PDB data pairs again (duplicates MolIO's parser and misses mmCIF-only data).
- **Annotations are stored and returned by value.** Copies keep Python objects valid after their set is gone and keep edits from bypassing the indexes; molecules inside values are shared immutable copies, so copying is cheap. Rejected: returning references or shared pointers to stored annotations (dangling or unindexed edits from Python).

## Assumptions

- Assumption: MolIO's `from_oemol` recovers the header data listed above from molecules read by OEChem's mmCIF and PDB readers (both carry the PDB data pairs and the MMCIF block); validate via the header-annotation tests on the committed fixtures before writing the conversion.
