desalt
======

``vallis.chem.desalt`` removes counterions, salts and, on request,
crystallization solvents from a molecule. The patterns are compiled into the
library.

Desalting a molecule
--------------------

.. code-block:: python

   from openeye import oechem
   from vallis.chem import desalt

   desalter = desalt.Desalter()

   mol = oechem.OEGraphMol()
   oechem.OESmilesToMol(mol, "CC(=O)Oc1ccccc1C(=O)O.Cl")  # aspirin hydrochloride

   result = desalter.desalt(mol)
   print(oechem.OEMolToSmiles(result.mol))  # CC(=O)Oc1ccccc1C(=O)O
   print(result.stripped_names)  # ['Halides']

``desalt`` does not change the molecule it is given. A component is removed only
when one pattern matches all of its heavy atoms, and a molecule with a single
component is returned as it is unless the desalter is ``aggressive``. Nothing is
neutralized.

Choosing the patterns
---------------------

The settings are fixed when a :class:`~vallis.chem.desalt.Desalter` is made, so
make one and reuse it:

.. code-block:: python

   desalt.Desalter(strip_solvents=True)  # also the bundled solvents
   desalt.Desalter(aggressive=True)      # also single-component molecules
   desalt.Desalter(salt_file="my_salts.smarts")  # your salts, not the bundled ones

A pattern file holds one pattern per line: a SMARTS, whitespace and a display
name. The
`README <https://github.com/meridian-moon/vallis-chem#pattern-files>`_
describes the format and the matching rules.

API reference
-------------

.. automodule:: vallis.chem.desalt
   :members:
