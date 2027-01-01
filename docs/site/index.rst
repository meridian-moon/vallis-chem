vallis-chem
===========

vallis-chem is a C++ library with Python bindings, built on the
`OpenEye Toolkits <https://www.eyesopen.com/>`_. Molecules created with
``openeye.oechem`` in Python pass to C++ without serialization.

It has fourteen modules, each a subpackage of ``vallis.chem`` in Python and a
namespace of ``vallis::chem`` in C++:

io
   Reads and writes molecular file formats, with readers that iterate over
   molecules, writers, pipeline operators and support for new format handlers.
   Renames and removes chains with their header records, and builds biological
   assemblies and symmetry mates.

health
   Checks molecules for atom clashes, invalid valence, coincident or duplicated
   atoms, non-finite coordinates, and bond lengths and planarity of small
   molecules.

select
   Evaluates PyMOL-style selection strings such as ``ligand around 5`` against
   OpenEye molecules.

annotation
   Records what is known about a structure, such as sites, variants,
   connections and missing residues, in a set that can be queried, resolved to
   atoms, attached to the molecule and written as JSON.

fingerprint
   Generates RDKit-compatible Morgan, atom pair and topological torsion
   fingerprints and stores them in batches.

descriptor
   Computes Mordred-compatible and RDKit-compatible descriptors, OpenEye
   molecular properties, and kallisto atom and bond descriptors.

similarity
   Compares fingerprints and descriptor rows, one pair or whole batches at a
   time.

distance
   Computes the distance matrix of a set of molecules, or between two sets, from
   fingerprints, descriptors, shape overlays, coordinates or common substructures.

cluster
   Clusters molecules, and scores, tunes and combines the clusterings.

grid
   Reads and writes CCP4 and MRC density maps, interpolates density, and scales
   and combines maps.

desalt
   Removes counterions, salts and crystallization solvents from molecules.

geometry
   Finds the points near a position with a uniform grid, superposes one set of
   points on another, and measures the solvent-accessible areas of spheres.

hierarchy
   Groups a molecule's atoms into residues, looks residues up, and finds those
   near given atoms.

mmpa
   Finds matched molecular pairs, summarizes and predicts the property changes
   of each transform, finds and ranks matched molecular series, and saves
   analyses to a DuckDB file.

:doc:`python/index` has a page for each module, with examples and its public
classes and functions. :doc:`cpp-api/index` covers the C++ library. The
`README <https://github.com/meridian-moon/vallis-chem#readme>`_ describes the
command-line tools, the CMake options and how to add a module.

.. toctree::
   :caption: Getting started
   :maxdepth: 2

   getting-started/installation
   getting-started/quickstart

.. toctree::
   :caption: Reference
   :maxdepth: 2

   python/index
   cpp-api/index
