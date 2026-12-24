health
======

``vallis.chem.health`` checks a molecule or a structure and reports what it
finds. An assessment takes the molecule as given: it adds and changes nothing.

Running checks
--------------

.. code-block:: python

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

Each assessment also runs on its own, for example
``health.ClashAssessment().run(mol)``. Those with settings take an options
object, such as :class:`~vallis.chem.health.ClashOptions`.

Locating findings
-----------------

:class:`~vallis.chem.health.FindingIndex` collects the findings of a result and
all its children, and looks them up by residue or atom:

.. code-block:: python

   index = health.FindingIndex(result)
   for located in index.for_residue("A", 45):
       print(located.assessment, located.finding.message)
   worst_atoms = index.atom_severities()      # one entry per subject atom
   worst_residues = index.residue_severities()

:func:`~vallis.chem.health.annotate_molecule` writes each atom's worst severity
to its B-factor and to generic data:

.. code-block:: python

   health.annotate_molecule(mol, result)
   oechem.OEWriteMolecule(oechem.oemolostream("annotated.pdb"), mol)

The optional ``vallis.chem.health.view`` module draws findings in cnotebook. It
needs the ``view`` extra: ``uv pip install "vallis-chem[view]"``. ``show_3d``
shows every alternate location the molecule holds.

Constants
---------

.. py:currentmodule:: vallis.chem.health

.. py:data:: Status_NOT_APPLICABLE
             Status_PASS
             Status_WARN
             Status_FAIL
             Status_ERROR

   Outcomes of an assessment (``result.status``), from best to worst.
   ``Status_ERROR`` means that a check in a suite raised an exception.

.. py:data:: Severity_INFO
             Severity_WARNING
             Severity_ERROR

   How serious a finding is (``finding.severity``).

.. py:data:: FindingKind_ATOM
             FindingKind_BOND
             FindingKind_ANGLE
             FindingKind_TORSION
             FindingKind_CONTACT
             FindingKind_LINK
             FindingKind_GROUP
             FindingKind_RESIDUE

   What a finding refers to (``finding.kind``).

.. py:data:: AtomRole_SUBJECT
             AtomRole_CONTEXT
             AtomRole_PARTNER

   Why a finding lists an atom (``atom.role``): it is at fault, it only locates
   the problem, or it is the other end of an interaction that should exist.

.. py:data:: JSON_SCHEMA_VERSION

   Version of the layout that :func:`to_json` writes.

.. py:data:: THRESHOLD_TOLERANCE

   Tolerance of threshold comparisons: a value reaches a threshold ``t`` when it
   is at least ``t - THRESHOLD_TOLERANCE``.

API reference
-------------

.. automodule:: vallis.chem.health
   :members:
