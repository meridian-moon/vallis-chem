cluster
=======

``vallis.chem.cluster`` groups molecules by their distances, fingerprints or
scaffolds, and scores, tunes and combines the results.

Clustering
----------

.. code-block:: python

   from vallis.chem import cluster, distance, fingerprint, io

   mols = list(io.read("tests/data/cluster/molecules.smi"))
   dm = distance.pdist(mols, "fingerprint")

   result = cluster.butina(dm, threshold=0.4)
   print(result.num_clusters)  # 148
   print(result.labels[:5])    # one label per molecule, -1 for noise
   print(result.clusters[0])   # the members of the first cluster

The distances come from a :class:`vallis.chem.distance.Matrix`, from a built
comparison, or from the items and the name of a comparison. The last two hold no
matrix, and compare the pairs again when they need them:

.. code-block:: python

   same = cluster.butina(mols, threshold=0.4, comparison="fingerprint")

BitBIRCH clusters a fingerprint batch, and ``murcko`` the molecules themselves:

.. code-block:: python

   batch = fingerprint.Batch.from_molecules(mols, fingerprint.MorganGenerator())
   tree = cluster.bitbirch(batch, threshold=0.65)  # a similarity
   scaffolds = cluster.murcko(mols)

The functions that take distances refuse similarities, except ``representative``,
``rank_representatives`` and ``select_representatives``: these do not check, and pick
the wrong members from a matrix of similarities. ``butina``, ``dbscan``,
``hdbscan``, ``agglomerative`` and ``report`` also refuse distances known to break
the triangle inequality, such as Dice, unless ``allow_nonmetric=True``.

Reports and representatives
---------------------------

.. code-block:: python

   report = cluster.report(result, dm)
   print(report.silhouette)

   best = cluster.rank_representatives(result.clusters[0], dm, method="medoid")[0]
   print(mols[best.member].GetTitle())

Activities and diversity
------------------------

.. code-block:: python

   import csv

   with open("tests/data/cluster/activities.csv") as rows:
       activity = [float(row["pIC50"]) for row in csv.DictReader(rows)]

   print(cluster.sar_coherence(result, activity).omega_squared)
   print(cluster.activity_landscape(dm, activity).cliff_density)

   picks = cluster.maxmin_select(mols, count=20, comparison="fingerprint")
   print(picks.indices)
   print(cluster.vendi_score(dm).score)

Parameters, stability and consensus
-----------------------------------

.. code-block:: python

   selection = cluster.select_parameter("butina", dm, "threshold", [0.3, 0.4, 0.5, 0.6])
   spec = cluster.Spec("butina", threshold=selection.winner.value)

   stable = cluster.stability(spec, dm, resamples=20)
   combined = cluster.consensus(stable, threshold=0.5)
   print(combined.num_clusters)

API reference
-------------

.. automodule:: vallis.chem.cluster
   :members:
