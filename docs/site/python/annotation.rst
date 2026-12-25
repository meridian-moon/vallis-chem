annotation
==========

``vallis.chem.annotation`` keeps what is known about a structure in an
:class:`~vallis.chem.annotation.AnnotationSet`. Each annotation points at
residues, atoms, positions of a reference sequence, components or points
through its targets. The set can be queried, resolved to atoms, attached to a
molecule and written as JSON.

Building and querying a set
---------------------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import annotation

   mol = oechem.OEGraphMol()
   oechem.OEReadMolecule(oechem.oemolistream("tests/data/1crn.pdb"), mol)

   # A catalytic cysteine and its sulfur atom
   cys = annotation.ResidueKey()
   cys.chain = "A"
   cys.number = 3
   cys.name = "CYS"
   sg = annotation.AtomKey()
   sg.residue = cys
   sg.atom_name = "SG"
   annotations = annotation.AnnotationSet()
   site_id = annotations.add(annotation.SiteAnnotation.catalytic(cys, sg))  # "a1"

   # Results are typed copies
   sites = annotations.find(kind="site", type="catalytic")
   on_residue = annotations.for_residue(cys)

Resolving to atoms
------------------

.. code-block:: python

   resolution = annotation.resolve(annotations, mol)
   print([a.index for a in resolution.atoms_for(site_id)])  # atom indices
   for unresolved in resolution.unresolved():
       print(unresolved.annotation_id, unresolved.reason)

Storing a set
-------------

.. code-block:: python

   # On the molecule
   annotation.set_annotations(mol, annotations)
   attached = annotation.get_annotations(mol)

   # As JSON
   text = annotations.to_json()
   back = annotation.AnnotationSet.from_json(text)

Annotating from a file header
-----------------------------

.. code-block:: python

   header_mol = oechem.OEGraphMol()
   oechem.OEReadMolecule(oechem.oemolistream("tests/data/6LU7.pdb"), header_mol)
   from_header = annotation.AnnotationSet()
   ids = annotation.annotate_from_header(header_mol, from_header)
   covalent = from_header.find(kind="connection", type="covalent")

The `README <https://github.com/meridian-moon/vallis-chem#annotation>`_ also
shows how to align a chain to a reference sequence and how to mark atoms with
the annotations on them.

Lists in Python
---------------

Some fields and arguments are typed C++ lists, for example
``annotation.StringVector(["site"])`` for the ``kinds`` of
:class:`~vallis.chem.annotation.JsonWriteOptions`. These classes, whose names end
in ``Vector``, take a list or tuple of their items and behave like Python lists.

Constants
---------

Kinds, types and roles are strings. Each constant's value is its name without
the prefix, in lower case; the roles keep their capitals. Other strings are
allowed too.

.. py:currentmodule:: vallis.chem.annotation

.. py:data:: KIND_REGION
             KIND_SEGMENT
             KIND_SITE
             KIND_CONNECTION
             KIND_INTERACTION
             KIND_VARIANT
             KIND_MISSING
             KIND_CIS_PEPTIDE
             KIND_UNIPROT_FEATURE

   Annotation kinds. All but the last two have a class of their own.

.. py:data:: KIND_CLASSES

   The class of each kind. :func:`register_kind_class` adds one.

.. py:data:: REGION_DOMAIN
             REGION_REPEAT
             REGION_ZINC_FINGER
             REGION_MOTIF
             REGION_REGION
             REGION_COILED_COIL
             REGION_COMPOSITIONAL_BIAS
             REGION_TRANSMEMBRANE
             REGION_INTRAMEMBRANE
             REGION_TOPOLOGICAL_DOMAIN
             REGION_SIGNAL_PEPTIDE
             REGION_TRANSIT_PEPTIDE
             REGION_PROPEPTIDE
             REGION_CHAIN
             REGION_PEPTIDE
             REGION_DISORDERED
             REGION_HELIX
             REGION_STRAND
             REGION_TURN

   Types of a :class:`RegionAnnotation`.

.. py:data:: SEGMENT_REFERENCE
             SEGMENT_EXPRESSION_TAG
             SEGMENT_LINKER
             SEGMENT_FUSION_PARTNER

   Types of a :class:`SegmentAnnotation`.

.. py:data:: SITE_CATALYTIC
             SITE_COVALENT
             SITE_BINDING
             SITE_METAL
             SITE_MODIFIED_RESIDUE
             SITE_PTM
             SITE_GLYCOSYLATION
             SITE_LIPIDATION
             SITE_SITE

   Types of a :class:`SiteAnnotation`.

.. py:data:: CONNECTION_DISULFIDE
             CONNECTION_COVALENT
             CONNECTION_METAL_COORDINATION
             CONNECTION_CROSS_LINK

   Types of a :class:`ConnectionAnnotation`.

.. py:data:: VARIANT_SUBSTITUTION
             VARIANT_INSERTION
             VARIANT_DELETION
             VARIANT_DELINS

   Types of a :class:`VariantAnnotation`.

.. py:data:: ORIGIN_ENGINEERED
             ORIGIN_NATURAL
             ORIGIN_CONFLICT
             ORIGIN_MUTAGENESIS
             ORIGIN_ISOFORM
             ORIGIN_SPECIES_DIFFERENCE
             ORIGIN_UNCLASSIFIED

   Origins of a :class:`VariantAnnotation`.

.. py:data:: MISSING_RESIDUES
             MISSING_ATOMS

   Types of a :class:`MissingAnnotation`.

.. py:data:: SEGMENT_N_TERMINAL
             SEGMENT_INTERNAL
             SEGMENT_C_TERMINAL

   Where in the chain the residues of a :class:`MissingAnnotation` are missing.

.. py:data:: ROLE_SUBJECT
             ROLE_ANCHOR
             ROLE_REACTIVE_ATOM
             ROLE_PARTNER
             ROLE_CONTEXT
             ROLE_BEGIN
             ROLE_END

   Roles of a :class:`Target`.

.. py:data:: TargetForm_ATOM
             TargetForm_RESIDUE
             TargetForm_RESIDUE_RANGE
             TargetForm_REFERENCE_RANGE
             TargetForm_FRAGMENT
             TargetForm_COMPONENT
             TargetForm_INTERACTION
             TargetForm_POINT

   Forms of a :class:`Target` (``target.form``).

.. py:data:: ValueKind_BOOL
             ValueKind_INTEGER
             ValueKind_REAL
             ValueKind_STRING
             ValueKind_LIST
             ValueKind_POINT
             ValueKind_MOLECULE
             ValueKind_BLOB

   Kinds of a :class:`Value` (``value.kind()``).

.. py:data:: AlignmentMode_SEMI_GLOBAL
             AlignmentMode_GLOBAL

   Modes of :func:`align_sequences`: whether the parts of the reference before
   and after the aligned sequence cost nothing or count as gaps.

.. py:data:: RunType_MATCH
             RunType_REFERENCE_ONLY
             RunType_CONSTRUCT_ONLY

   Types of a :class:`Run`: both sequences are aligned, or only one has residues.

.. py:data:: MotifSyntax_PROSITE
             MotifSyntax_REGEX

   How :func:`find_motifs` reads its pattern (``options.syntax``).

.. py:data:: MoleculeFormat_OEB
             MoleculeFormat_SMILES
             MoleculeFormat_SDF
             MoleculeFormat_MMCIF
             MoleculeFormat_PDB

   How molecule values are written to JSON (``options.molecule_format``).

.. py:data:: MIME_OEB
             MIME_SMILES
             MIME_SDF
             MIME_MMCIF
             MIME_PDB

   Media types of those formats.

.. py:data:: ANNOTATIONS_TAG

   Generic data tag under which :func:`set_annotations` attaches the set.

.. py:data:: ANNOTATION_IDS_TAG

   Atom tag in which :func:`mirror_to_atoms` writes the annotation ids.

.. py:data:: ANNOTATION_MIRROR_TAGS_TAG

   Molecule tag that names the atom tags :func:`mirror_to_atoms` wrote.

.. py:data:: ANNOTATION_JSON_SCHEMA
             ANNOTATION_JSON_SCHEMA_VERSION

   Name and version of the JSON layout.

API reference
-------------

``annotation.ResidueKey`` is :class:`vallis.chem.hierarchy.ResidueKey`, whose page
describes it.

.. automodule:: vallis.chem.annotation
   :members:
   :exclude-members: +ResidueKey
