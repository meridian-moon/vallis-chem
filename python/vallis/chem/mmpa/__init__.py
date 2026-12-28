"""vallis.chem.mmpa - matched molecular pair analysis.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_mmpa_ext`` extension loads.
The analysis code is compiled into ``libvallis_chem`` and the DuckDB store into
``libvallis_chem_mmpa_store``. Importing this module imports no ``openeye``
module, nor pandas, polars, RDKit, SciPy or the ``duckdb`` package.

The classes are the SWIG classes of the C++ API, with Python method names in
snake_case. Errors raised by the C++ code are subclasses of :class:`MMPAError`;
:class:`InvalidQueryError` is also a :class:`ValueError`.

Example::

    from vallis.chem import mmpa

    analyzer = mmpa.Analyzer()
    analyzer.add_molecule("Cc1ccccc1", "toluene")
    analyzer.add_molecule("Oc1ccccc1", "phenol")
    analyzer.analyze()
"""

from vallis.chem._mmpa import (
    KRAMER_FIELDS,
    AnalysisStateError,
    AnalysisSummary,
    Analyzer,
    DatabaseSummary,
    DeltaStatistics,
    DuckDBStore,
    DuplicateIdError,
    EnvironmentFingerprintError,
    ExperimentalUncertainty,
    FragmentationError,
    FragmentationSettings,
    FragmentationUpdate,
    GeneratedProduct,
    GeneratedProductList,
    GenerateOptions,
    InvalidMoleculeError,
    InvalidQueryError,
    KramerConfig,
    KramerResult,
    LoadError,
    LoadReport,
    MatchedPair,
    MatchedPairList,
    MissingPropertyError,
    MMPAError,
    MoleculeRecord,
    Objective,
    Opportunity,
    OpportunityOptions,
    PairQuery,
    Prediction,
    QueryEnvironment,
    QueryEnvironmentList,
    QueryEnvironmentMatch,
    QueryEnvironmentMatchList,
    QueryOptions,
    ReplicateSettings,
    RingPerceptionError,
    RuleEnvironmentPrediction,
    RuleEnvironmentStatistics,
    RuleEnvironmentStatisticsList,
    RuleSelection,
    ScoringOptions,
    Series,
    SeriesList,
    SeriesNetworkRequest,
    SeriesNetworkResult,
    SeriesSelection,
    SeriesSimilarityRequest,
    SeriesSimilarityResult,
    SmilesFileOptions,
    StorageError,
    SubstituentRankingRequest,
    SubstituentRankingResult,
    Transform,
    TransformList,
    TransformQuery,
    TransformStatistics,
    TransformStatisticsList,
    annotate_kramer_statistics,
    apply_pair_transform,
    apply_transform_smirks,
    apply_variable_transform,
    build_variable_transform_smirks,
    compute_query_environments,
    compute_transform_statistics,
    find_query_environments,
    find_similar_series,
    find_transform_environments,
    generate_products,
    generate_products_from_rule_environments,
    open_store,
    predict_property_delta,
    predict_query_property_delta,
    predict_rule_environment_delta,
    predict_transform_delta,
    rank_next_substituents,
    series_network,
)
from vallis.chem.mmpa._loading import analyze, analyze_dataframe
from vallis.chem.mmpa._rgroup import (
    read_rgroup_file,
    rgroup_smiles_to_smarts,
    rgroups_to_recursive_smarts,
)

# oemmpa's alias. It shadows the builtin within this module only.
open = open_store


def duckdb_library_version() -> str:
    """Return the version of the DuckDB library the store links.

    The store's queries run on this library, which is built into
    ``libvallis_chem_mmpa_store``, so it is the version that matters, not that
    of any ``duckdb`` Python package in the environment.

    :returns: The linked library's version string, for example ``v1.5.4``.
    """
    return str(DuckDBStore.get_library_version())


# Exactly the top-level names the API map gives this package, sorted.
__all__ = [  # noqa: RUF022
    "AnalysisStateError",
    "AnalysisSummary",
    "Analyzer",
    "DatabaseSummary",
    "DeltaStatistics",
    "DuckDBStore",
    "DuplicateIdError",
    "EnvironmentFingerprintError",
    "ExperimentalUncertainty",
    "FragmentationError",
    "FragmentationSettings",
    "FragmentationUpdate",
    "GenerateOptions",
    "GeneratedProduct",
    "GeneratedProductList",
    "InvalidMoleculeError",
    "InvalidQueryError",
    "KRAMER_FIELDS",
    "KramerConfig",
    "KramerResult",
    "LoadError",
    "LoadReport",
    "MMPAError",
    "MatchedPair",
    "MatchedPairList",
    "MissingPropertyError",
    "MoleculeRecord",
    "Objective",
    "Opportunity",
    "OpportunityOptions",
    "PairQuery",
    "Prediction",
    "QueryEnvironment",
    "QueryEnvironmentList",
    "QueryEnvironmentMatch",
    "QueryEnvironmentMatchList",
    "QueryOptions",
    "ReplicateSettings",
    "RingPerceptionError",
    "RuleEnvironmentPrediction",
    "RuleEnvironmentStatistics",
    "RuleEnvironmentStatisticsList",
    "RuleSelection",
    "ScoringOptions",
    "Series",
    "SeriesList",
    "SeriesNetworkRequest",
    "SeriesNetworkResult",
    "SeriesSelection",
    "SeriesSimilarityRequest",
    "SeriesSimilarityResult",
    "SmilesFileOptions",
    "StorageError",
    "SubstituentRankingRequest",
    "SubstituentRankingResult",
    "Transform",
    "TransformList",
    "TransformQuery",
    "TransformStatistics",
    "TransformStatisticsList",
    "analyze",
    "analyze_dataframe",
    "annotate_kramer_statistics",
    "apply_pair_transform",
    "apply_transform_smirks",
    "apply_variable_transform",
    "build_variable_transform_smirks",
    "compute_query_environments",
    "compute_transform_statistics",
    "duckdb_library_version",
    "find_query_environments",
    "find_similar_series",
    "find_transform_environments",
    "generate_products",
    "generate_products_from_rule_environments",
    "open",
    "open_store",
    "predict_property_delta",
    "predict_query_property_delta",
    "predict_rule_environment_delta",
    "predict_transform_delta",
    "rank_next_substituents",
    "read_rgroup_file",
    "rgroup_smiles_to_smarts",
    "rgroups_to_recursive_smarts",
    "series_network",
]
