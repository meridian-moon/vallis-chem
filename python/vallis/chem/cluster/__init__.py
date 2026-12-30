"""vallis.chem.cluster - clustering of distance matrices and comparisons.

Every clustering function takes the distances in one of three forms: a
:class:`vallis.chem.distance.Matrix`; a built
:class:`vallis.chem.distance.Comparison`, scored pair by pair without storing
a matrix; or a sequence of items with ``comparison=`` naming the comparison
to build, whose options go in the remaining keywords. A comparison built by
another extension, such as vallis-bio's, is accepted as one built by
:mod:`vallis.chem.distance`.

:func:`butina` and :func:`dbscan` assume a metric and refuse distances known
not to be one unless ``allow_nonmetric=True``. :func:`sphere_exclusion`,
:func:`jarvis_patrick` and :func:`leiden` need distances that can be ranked,
and report the caller's positions when a comparison drops items (descriptor
rows with missing values), listing those items in ``excluded``.
:func:`knn_graph` builds the neighbor graph that :func:`jarvis_patrick` and
:func:`leiden` also accept. :func:`hdbscan` and :func:`agglomerative` assume a
metric too; :func:`agglomerative` clusters a comparison only with single
linkage. :func:`k_medoids` needs comparable distances but no metric.

:func:`murcko` clusters molecules by scaffold, and :func:`murcko_scaffolds`
returns each molecule's scaffold. :func:`bitbirch`, :func:`bitbirch_recluster`
and :func:`bitbirch_refine` take a :class:`vallis.chem.fingerprint.Batch` and
return its centroids as one.

Each result is a :class:`Result`: ``labels`` is one writable numpy ``intp``
array per result, ``clusters`` a tuple of member tuples. A result can be
built by hand from labels and clusters, and pickles and copies, except a
:func:`bitbirch` result, whose centroids and native owner do not pickle.

:func:`report` scores a clustering against its distances, in the same three
forms, and :func:`isim_report` against binary fingerprints in time linear in
their number; :func:`compare_reports` sets reports side by side.
:func:`partition_agreement` and :func:`scaffold_agreement` score two labelings
of the same items. :func:`representative`, :func:`rank_representatives` and
:func:`select_representatives` choose members of one cluster. These functions
read a result's ``labels`` and ``clusters`` as Python holds them, so an edited
label counts. :class:`Report` and :class:`ISimReport` are read-only; they,
:class:`PartitionAgreement`, :class:`Representative` and
:class:`RepresentativeMetrics` pickle and copy.

:func:`sar_coherence` scores how much of an activity's variance a clustering
explains, reading a result's labels as Python holds them;
:func:`activity_landscape` and :func:`modelability` score an activity or
class annotation against the distances, in the same three forms.
:func:`maxmin_select` picks a diverse subset, :func:`circles` counts the
#Circles packing, and :func:`vendi_score` and :func:`logdet_diversity` score
a set's diversity; each reports the caller's positions when a comparison
drops items. Their results pickle and copy; :class:`ClusterActivity` and
:class:`ClassConcordance` are the row tables' NamedTuples.

:func:`select_parameter` sweeps one keyword of a clustering :class:`Spec` and
picks a value by a validity index; :func:`stability` reruns a spec on
resamples drawn by :meth:`vallis.chem.distance.Matrix.take` or
:meth:`vallis.chem.fingerprint.Batch.take`, a seed drawing the subsets
oecluster drew; and :func:`consensus` combines a sweep, a stability run or
any sequence of partitions into a :class:`ConsensusResult`, a :class:`Result`
that carries its co-association matrix.

Errors raised by the C++ code are those of :mod:`vallis.chem.distance`.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_cluster_ext`` extension
loads. It imports neither ``openeye.oechem`` nor SciPy.
"""

# _cluster is imported before vallis.chem.distance, so importing this module
# first loads _cluster_ext first, and the import orders the cross-extension
# tests run stay distinct.
from vallis.chem._cluster import (
    ActivityLandscape,
    AgglomerativeOptions,
    AgglomerativeResult,
    BitBirchOptions,
    BitBirchReclusteringOptions,
    BitBirchRefinementOptions,
    BitBirchResult,
    ButinaOptions,
    ButinaResult,
    CirclesResult,
    ClassConcordance,
    ClusterActivity,
    DBSCANOptions,
    DBSCANResult,
    HDBSCANOptions,
    HDBSCANResult,
    ISimClusterRecord,
    ISimReport,
    ISimReportRequested,
    JarvisPatrickResult,
    KMedoidsOptions,
    KMedoidsResult,
    KNNGraph,
    LeidenResult,
    LogDetResult,
    MaxMinSelection,
    Modelability,
    MurckoResult,
    PartitionAgreement,
    PartitionAgreementRequested,
    Record,
    Report,
    ReportRequested,
    Representative,
    RepresentativeMetrics,
    RepresentativeOptions,
    RepresentativeWeights,
    Result,
    SARCoherence,
    SphereExclusionResult,
    VendiResult,
)
from vallis.chem.cluster._algorithms import (
    agglomerative,
    bitbirch,
    bitbirch_recluster,
    bitbirch_refine,
    butina,
    dbscan,
    hdbscan,
    jarvis_patrick,
    k_medoids,
    knn_graph,
    leiden,
    murcko,
    murcko_scaffolds,
    sphere_exclusion,
)
from vallis.chem.cluster._consensus import ConsensusRecord, ConsensusResult, consensus
from vallis.chem.cluster._diversity import (
    circles,
    logdet_diversity,
    maxmin_select,
    vendi_score,
)
from vallis.chem.cluster._parameter_selection import (
    ParameterSelection,
    Spec,
    SweepRow,
    select_parameter,
)
from vallis.chem.cluster._report import (
    ReportComparison,
    compare_reports,
    isim,
    isim_report,
    partition_agreement,
    rank_representatives,
    report,
    representative,
    scaffold_agreement,
    select_representatives,
)
from vallis.chem.cluster._sar import activity_landscape, modelability, sar_coherence
from vallis.chem.cluster._stability import Stability, StabilityRecord, stability

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    "butina",
    "dbscan",
    "hdbscan",
    "agglomerative",
    "k_medoids",
    "sphere_exclusion",
    "knn_graph",
    "jarvis_patrick",
    "leiden",
    "murcko",
    "murcko_scaffolds",
    "bitbirch",
    "bitbirch_recluster",
    "bitbirch_refine",
    "Result",
    "ButinaResult",
    "DBSCANResult",
    "HDBSCANResult",
    "AgglomerativeResult",
    "KMedoidsResult",
    "SphereExclusionResult",
    "KNNGraph",
    "JarvisPatrickResult",
    "LeidenResult",
    "MurckoResult",
    "BitBirchResult",
    "ButinaOptions",
    "DBSCANOptions",
    "HDBSCANOptions",
    "AgglomerativeOptions",
    "KMedoidsOptions",
    "BitBirchOptions",
    "BitBirchReclusteringOptions",
    "BitBirchRefinementOptions",
    "report",
    "compare_reports",
    "isim",
    "isim_report",
    "partition_agreement",
    "scaffold_agreement",
    "Report",
    "Record",
    "ReportRequested",
    "ReportComparison",
    "ISimReport",
    "ISimClusterRecord",
    "ISimReportRequested",
    "PartitionAgreement",
    "PartitionAgreementRequested",
    "representative",
    "rank_representatives",
    "select_representatives",
    "Representative",
    "RepresentativeMetrics",
    "RepresentativeOptions",
    "RepresentativeWeights",
    "sar_coherence",
    "activity_landscape",
    "modelability",
    "SARCoherence",
    "ClusterActivity",
    "ActivityLandscape",
    "Modelability",
    "ClassConcordance",
    "maxmin_select",
    "circles",
    "vendi_score",
    "logdet_diversity",
    "MaxMinSelection",
    "CirclesResult",
    "VendiResult",
    "LogDetResult",
    "Spec",
    "select_parameter",
    "ParameterSelection",
    "SweepRow",
    "stability",
    "Stability",
    "StabilityRecord",
    "consensus",
    "ConsensusResult",
    "ConsensusRecord",
]
