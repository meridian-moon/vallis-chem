mmpa
====

``vallis.chem.mmpa`` is matched molecular pair analysis. It finds the pairs of
molecules that differ by one change at one to three attachment points, groups
them by that change (the transform, written as SMIRKS such as
``[*:1]C>>[*:1]O``), summarizes the property differences of each transform,
predicts the effect of a transform on a new molecule, and finds matched
molecular series. Analyses can be saved to a DuckDB file whose tables follow
mmpdb's database. The module was imported from oemmpa 6.0.0, and the
`README <https://github.com/meridian-moon/vallis-chem#moving-from-oemmpa>`_
maps oemmpa's names to these.

Finding pairs
-------------

.. code-block:: python

   from vallis.chem import mmpa

   analyzer = mmpa.Analyzer()  # the fragmentation method
   analyzer.add_molecule("Cc1ccccc1", "tol")
   analyzer.add_molecule("Oc1ccccc1", "phenol")
   analyzer.add_property("tol", "pIC50", 6.0)
   analyzer.add_property("phenol", "pIC50", 7.0)
   analyzer.analyze()

   pairs = analyzer.get_pairs()  # one pair in each direction
   print(len(pairs))  # 2
   print(pairs[0].get_transform_smiles())  # [*:1]C>>[*:1]O
   print(pairs[0].property_delta("pIC50"))  # 1.0
   print(analyzer.get_summary().to_dict())

An :class:`~vallis.chem.mmpa.Analyzer` runs one of four methods, named when it
is made: ``fragmentation`` (the default) cuts non-ring single bonds with
mmpdb's rules, ``dmcss`` uses the disconnected maximum common substructure of
each pair, ``oemedchem`` uses OpenEye OEMedChem's matched pair analyzer, and
``wizepairz`` uses WizePairZ. It desalts every molecule added to it with the
patterns of :doc:`desalt`, unless ``clear_desalting`` turns that off.

``add_molecule`` takes a SMILES or an OpenEye molecule and returns its ID.
Molecules and properties also come from files and dataframes:

.. code-block:: python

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
   print(analyzer.get_load_report().get_rejected_count())  # 1

A row that cannot be read goes into the load report, and the others load.

Queries
-------

The queries chain, and each step returns a new query over the same pairs or
transforms. Their filters, SMARTS matches and rankings run in C++:

.. code-block:: python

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

   # Pairs in which pIC50 rises and the source group is a methyl
   improving = analyzer.query_pairs().with_delta("pIC50").improves("pIC50")
   print(improving.where_from_matches("[CH3]").to_dicts()[0]["pIC50_delta"])  # 1.0

   objective = mmpa.Objective(property_name="pIC50", direction="higher")
   best = analyzer.query_transforms(objective).improves().top(3)
   print(best.get_statistics()[0].transform)  # [*:1]C>>[*:1]Cl

   products = analyzer.generate("Cc1ccccc1", objective=objective, min_evidence=2)
   print(products.to_dicts()[0]["smiles"])  # c1ccc(cc1)Cl

:meth:`~vallis.chem.mmpa.Analyzer.find_opportunities` returns one
:class:`~vallis.chem.mmpa.Opportunity`: the improving transforms for a
molecule, the observed pairs that support them and the products they make.

Statistics and Kramer uncertainty
---------------------------------

:func:`~vallis.chem.mmpa.compute_transform_statistics` gives each transform's
count, mean, standard deviation, quartiles, skewness, kurtosis, paired t and
p-value. Given an :class:`~vallis.chem.mmpa.ExperimentalUncertainty`, each row
also gets the uncertainty statistics of Kramer et al., *J. Med. Chem.* 2014,
57, 3786-3802, in its ``kramer`` field. SciPy is not needed.

.. code-block:: python

   analyzer = mmpa.Analyzer()
   for smiles, cid, pic50 in [
       ("Cc1ccccc1", "tol", 6.0), ("Oc1ccccc1", "phenol", 7.0),
       ("Cc1ccccn1", "mpy", 5.0), ("Oc1ccccn1", "hpy", 8.0),
   ]:
       analyzer.add_molecule(smiles, cid)
       analyzer.add_property(cid, "pIC50", pic50)
   analyzer.analyze()

   uncertainty = mmpa.ExperimentalUncertainty.from_sigma({"pIC50": 0.5})
   statistics = mmpa.compute_transform_statistics(
       analyzer.get_transforms(), "pIC50", uncertainty=uncertainty
   )
   row = statistics["[*:1]C>>[*:1]O"]
   print(row.count, row.avg)  # 2 2.0
   print(row.kramer.significant)  # True

   print(mmpa.predict_transform_delta(statistics, "[*:1]C>>[*:1]O").predicted_delta)  # 2.0

The store
---------

.. code-block:: python

   store = analyzer.save("analysis.duckdb")  # a DuckDBStore; the file is created
   print(store.get_summary().to_dict()["pairs"])  # 4: one direction of each pair

   # Predict phenol's pIC50 from toluene's, through the rule environments of C>>O
   prediction = mmpa.predict_query_property_delta(
       store, "Oc1ccccc1", "Cc1ccccc1", "pIC50", value=6.0
   )
   print(prediction.transform, prediction.predicted_value)  # [*:1]C>>[*:1]O 7.0

``save`` writes the molecules, properties, pairs, rule environments and series
in one transaction. :func:`~vallis.chem.mmpa.open_store` opens a saved store,
and with ``read_only=True`` several processes can read it at once. The store's
DuckDB is built into ``libvallis_chem_mmpa_store`` with its symbols hidden, so
the ``duckdb`` Python package, of any version, can be imported in the same
process.

Series
------

A matched molecular series is a set of molecules that share a constant part and
differ at one place. The store answers three series queries:
:func:`~vallis.chem.mmpa.rank_next_substituents` ranks the groups to make next,
:func:`~vallis.chem.mmpa.find_similar_series` finds series whose groups order
like the query's, and :func:`~vallis.chem.mmpa.series_network` connects similar
series.

.. code-block:: python

   analyzer = mmpa.Analyzer()
   for core, row in values.items():  # the values of the query example
       for group, pic50 in row.items():
           analyzer.add_property(analyzer.add_molecule(group + core), "pIC50", pic50)
   analyzer.analyze()
   store = analyzer.save("series.duckdb")

   series = store.get_series(mmpa.SeriesSelection(min_series_length=4))
   print([s.get_constant_smiles() for s in series])

   query = {"[*:1]C": 5.0, "[*:1]O": 6.0, "[*:1]F": 7.0}
   ranking = mmpa.rank_next_substituents(
       store, "pIC50", "higher", rgroups=query, support_ladder=(2, 1)
   )
   print(ranking.to_dicts()[0]["rgroup"])  # [*:1]Cl

Lists and tables
----------------

Results come in lists such as :class:`~vallis.chem.mmpa.MatchedPairList`,
:class:`~vallis.chem.mmpa.TransformList` and
:class:`~vallis.chem.mmpa.SeriesList`. They take ``len``, indexing and ``for``,
and their elements are copies. The lists and the query and series results have
``to_dicts()``, ``to_dataframe("pandas")`` or ``to_dataframe("polars")``, a
notebook preview and the Arrow PyCapsule interface, so ``pyarrow.table(pairs)``
and ``polars.DataFrame(pairs)`` read them.

Errors from the C++ code are subclasses of
:class:`~vallis.chem.mmpa.MMPAError`. An invalid argument raises ``ValueError``,
and a lookup that finds nothing ``KeyError``.

The ``mol_mmpa`` command builds a store from SMILES and property files and
queries it; the
`README <https://github.com/meridian-moon/vallis-chem#mol_mmpa>`_ describes it.

API reference
-------------

.. automodule:: vallis.chem.mmpa
   :members:
   :undoc-members:
