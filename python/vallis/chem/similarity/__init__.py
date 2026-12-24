"""vallis.chem.similarity - distances and similarities over fingerprints and descriptors.

:class:`Metric` names a formula (Euclidean, Tanimoto, Tversky and the rest);
:func:`compare`, :func:`cdist` and :func:`pdist` apply it to the fingerprints,
batches and descriptor rows that :mod:`vallis.chem.fingerprint` and
:mod:`vallis.chem.descriptor` build. All the vallis extensions share one SWIG
runtime, so their objects are passed to this module as they are.

``Metric`` is the SWIG class of the ``_similarity`` extension. This module adds
its properties and repr, and the comparison functions, which dispatch on the
input types and return numpy arrays that Python owns: the C++ kernels write
straight into a freshly allocated array, and no result refers into C++ storage.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the extension loads.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any, NoReturn

import numpy as np

from vallis.chem import _similarity, descriptor, fingerprint
from vallis.chem._presentation import row_is_schema_backed
from vallis.chem._similarity import (
    KernelOptions,
    Metric,
    MissingPolicy_IGNORE_MISSING,
    MissingPolicy_PROPAGATE,
)
from vallis.chem.descriptor import _address, _numeric_matrix_for

__all__ = ["Metric", "cdist", "compare", "pdist"]

# ============================================================================
# Metric presentation
# ============================================================================


def _enum_names(prefix: str) -> dict[int, str]:
    # SWIG flattens a C++ enum class into module constants such as
    # MetricName_BRAY_CURTIS; oefp's names are the lowercased suffixes.
    return {
        value: name[len(prefix) :].lower()
        for name, value in vars(_similarity).items()
        if name.startswith(prefix)
    }


_METRIC_NAMES = _enum_names("MetricName_")
_METRIC_TYPES = _enum_names("MetricType_")
_METRIC_SPACES = _enum_names("MetricSpace_")


def _metric_init(self: Any, *args: Any, **kwargs: Any) -> None:
    raise TypeError(
        "Metric objects are created by Metric factory methods such as "
        "Metric.euclidean(), Metric.jaccard(), or Metric.tanimoto()."
    )


def _metric_repr(self: Any) -> str:
    if self.name == "tversky":
        return (
            f"Metric(name={self.name!r}, type={self.type!r}, "
            f"alpha={self.alpha}, beta={self.beta})"
        )
    return f"Metric(name={self.name!r}, type={self.type!r})"


def _minkowski(p: float = 2.0, weights: Sequence[float] | None = None) -> Any:
    """Create a Minkowski distance metric.

    :param p: Exponent.
    :param weights: Optional weight per dimension.
    :returns: A :class:`Metric`.
    """
    if weights is None:
        return Metric._minkowski(float(p))
    return Metric._minkowski(float(p), [float(value) for value in weights])


def _seuclidean(variances: Sequence[float]) -> Any:
    """Create a standardized Euclidean distance metric (alias of ``standardized_euclidean``).

    :param variances: Variance per dimension.
    :returns: A :class:`Metric`.
    """
    return Metric.standardized_euclidean(variances)


Metric.__init__ = _metric_init
Metric.__repr__ = _metric_repr
Metric.minkowski = staticmethod(_minkowski)
Metric.seuclidean = staticmethod(_seuclidean)
Metric.name = property(
    lambda self: _METRIC_NAMES.get(self._name(), "unknown"), doc="Metric formula name."
)
Metric.type = property(
    lambda self: _METRIC_TYPES.get(self._type(), "unknown"),
    doc="Whether the metric returns ``'distance'`` or ``'similarity'`` values.",
)
Metric.space = property(
    lambda self: _METRIC_SPACES.get(self._space(), "unknown"),
    doc="Vector space the metric is intended to compare.",
)
Metric.p = property(lambda self: float(self._p()), doc="Minkowski exponent.")
Metric.alpha = property(lambda self: float(self._alpha()), doc="Tversky alpha parameter.")
Metric.beta = property(lambda self: float(self._beta()), doc="Tversky beta parameter.")
Metric.weights = property(
    lambda self: tuple(float(value) for value in self._weights()),
    doc="Weighted Minkowski weights.",
)
Metric.variances = property(
    lambda self: tuple(float(value) for value in self._variances()),
    doc="Standardized Euclidean variances.",
)
Metric.inverse_covariance = property(
    lambda self: tuple(float(value) for value in self._inverse_covariance()),
    doc="Mahalanobis inverse covariance matrix in row-major order.",
)
Metric.is_symmetric = property(
    lambda self: bool(self._is_symmetric()),
    doc="""Whether the metric is symmetric in its two inputs.

    False only for Tversky with unequal ``alpha`` and ``beta``.
    """,
)
Metric.has_zero_self_distance = property(
    lambda self: bool(self._has_zero_self_distance()),
    doc="""Whether comparing a value with itself yields exactly zero.

    False for ``kulsinski`` and ``russell_rao``, whose self-distance is the
    fraction of dimensions that are zero in both inputs, and for the similarity
    metrics, whose self-comparison is 1.0 rather than 0.0. Callers that treat
    similarities and distances differently should consult :attr:`type` first.

    Metrics whose behavior depends on their parameters report the property that
    holds when those parameters are valid: ``standardized_euclidean`` assumes
    finite, strictly positive variances; ``mahalanobis`` assumes a symmetric
    positive semidefinite inverse covariance; ``haversine`` assumes radian
    latitude and longitude within their valid ranges. Those preconditions are
    not checked when the metric is constructed.
    """,
)
Metric.satisfies_triangle_inequality = property(
    lambda self: bool(self._satisfies_triangle_inequality()),
    doc="""Whether the metric satisfies the triangle inequality.

    False for ``dice`` and ``bray_curtis``, for ``minkowski`` with an exponent
    below 1.0, and for the similarity metrics. The parameter-dependent metrics
    carry the preconditions documented on :attr:`has_zero_self_distance`.
    """,
)

# ============================================================================
# Argument handling (oefp's messages, with vallis type names)
# ============================================================================

_DESCRIPTOR_MODES = {
    "count_overlap": descriptor.ComparisonMode_COUNT_OVERLAP,
    "exact_count": descriptor.ComparisonMode_EXACT_COUNT,
    "presence": descriptor.ComparisonMode_PRESENCE,
}


def _descriptor_mode_value(mode: str) -> int:
    try:
        return _DESCRIPTOR_MODES[mode]
    except (KeyError, TypeError):
        raise ValueError(f"Unknown descriptor comparison mode: {mode!r}.") from None


def _missing_policy_value(missing: str) -> int:
    normalized = missing.lower() if isinstance(missing, str) else missing
    if normalized == "propagate":
        return int(MissingPolicy_PROPAGATE)
    if normalized == "ignore":
        return int(MissingPolicy_IGNORE_MISSING)
    raise ValueError(
        f"Unknown descriptor missing-value policy: {missing!r}. "
        "Valid values are 'propagate' and 'ignore'."
    )


def _require_default_missing(missing: str) -> None:
    if not (isinstance(missing, str) and missing.lower() == "propagate"):
        raise TypeError(
            "missing= is ignored without columns=; provide columns= or use the default."
        )


def _require_default_mode_with_columns(descriptor_mode: str) -> None:
    if descriptor_mode != "count_overlap":
        raise TypeError(
            "descriptor_mode is ignored when columns= is given; omit it or use the "
            "legacy descriptor path."
        )


def _raise_schema_descriptor_compare_error() -> NoReturn:
    raise TypeError(
        "compare does not support schema-backed descriptors. For numeric "
        "comparison over schema-backed batches, call cdist or pdist with the "
        "columns= argument."
    )


def _require_matching_numeric_schemas(a: Any, b: Any) -> None:
    # Mirrors the C++ cdist overload, which rejects mismatched schema ids before
    # it resolves either selection. The type check runs first, because .schema
    # raises a different error on a legacy batch.
    for batch in (a, b):
        if not batch._is_schema_backed():
            raise TypeError("The columns= argument requires a schema-backed Batch.")
    if a.schema.schema_id != b.schema.schema_id:
        raise ValueError(
            "Descriptor batches must share a schema identifier for numeric comparison."
        )


def _kernel(num_threads: int, chunk_size: int) -> Any:
    return KernelOptions(int(num_threads), int(chunk_size))


def _snapshot(batch: Any) -> Any:
    """Return a copy of a batch that shares its storage, for a kernel to read.

    Fingerprint and descriptor batch storage is copy-on-write: while the
    snapshot holds it,
    an ``append`` on another thread copies the storage instead of moving it,
    so a kernel that reads the snapshot with the GIL released reads the batch
    as it was when the call started. The output is sized from the snapshot,
    so its size stays true for the call. (The native wrappers also copy the
    batches they are given while they hold the GIL.)
    """
    return batch._snapshot()


def _run_kernel(
    kind: str,
    query: Any,
    library: Any,
    out_shape: Callable[..., tuple[int, ...]],
    call: Callable[[tuple[Any, ...], int, int], Any],
) -> np.ndarray[Any, Any]:
    """Run one native batch kernel into a new float64 array that Python owns.

    The kernel reads snapshots (see :func:`_snapshot`) and the output is sized
    from them, so an ``append`` on another thread during the call reaches
    neither.

    :param kind: ``"compare"`` passes ``query`` as it is, since the native
        wrapper copies it before it releases the GIL; ``"cdist"`` reads a
        snapshot of ``query`` as well as of ``library``; ``"pdist"`` reads
        ``library`` alone.
    :param query: The query object (``"compare"``), the first batch
        (``"cdist"``), or ``None`` (``"pdist"``).
    :param library: The batch the kernel compares against.
    :param out_shape: Gives the output shape from the input batch sizes:
        ``len(library)`` for ``"compare"`` and ``"pdist"``, ``len(query)``
        and ``len(library)`` for ``"cdist"``.
    :param call: Calls the native ``_*_into_address`` function with the
        inputs, the output address and the output size.
    :returns: The output array.
    """
    if kind == "cdist":
        inputs: tuple[Any, ...] = (_snapshot(query), _snapshot(library))
        sizes: tuple[int, ...] = (len(inputs[0]), len(inputs[1]))
    elif kind == "compare":
        inputs = (query, _snapshot(library))
        sizes = (len(inputs[1]),)
    elif kind == "pdist":
        inputs = (_snapshot(library),)
        sizes = (len(inputs[0]),)
    else:
        raise ValueError(f"unknown kernel kind {kind!r}")
    output = np.empty(out_shape(*sizes), dtype=np.float64)
    call(inputs, _address(output), output.size)
    return output


# ============================================================================
# Comparison
# ============================================================================

_SCALAR_PAIRS = (
    (fingerprint.Fingerprint, fingerprint.Fingerprint),
    (fingerprint.CountFingerprint, fingerprint.CountFingerprint),
    (fingerprint.CountFingerprint64, fingerprint.CountFingerprint64),
    (fingerprint.SparseFingerprint, fingerprint.SparseFingerprint),
)
_QUERY_LIBRARY_PAIRS = (
    (fingerprint.Fingerprint, fingerprint.Batch),
    (fingerprint.CountFingerprint, fingerprint.CountBatch),
    (fingerprint.CountFingerprint64, fingerprint.CountBatch64),
    (fingerprint.SparseFingerprint, fingerprint.SparseBatch),
)
_FINGERPRINT_BATCHES = (
    fingerprint.Batch,
    fingerprint.CountBatch,
    fingerprint.CountBatch64,
    fingerprint.SparseBatch,
)


def _condensed_shape(size: int) -> tuple[int]:
    return (size * (size - 1) // 2,)


def compare(
    a: Any,
    b: Any,
    metric: Metric,
    *,
    descriptor_mode: str = "count_overlap",
    num_threads: int = 0,
    chunk_size: int = 256,
) -> float | np.ndarray[Any, Any]:
    """Compare one fingerprint or descriptor row with another, or with a batch.

    :param a: A fingerprint (dense, sparse, or count with 32-bit or 64-bit
        indices) or a legacy descriptor :class:`~vallis.chem.descriptor.Row`.
    :param b: An object of the same kind as ``a``, or a batch of that kind. The
        batch of a ``CountFingerprint64`` is a ``CountBatch64``.
    :param metric: Distance or similarity metric.
    :param descriptor_mode: Descriptor comparison mode (``"count_overlap"``,
        ``"exact_count"`` or ``"presence"``).
    :param num_threads: Thread-pool size for a batch; 0 selects a default.
    :param chunk_size: Work partition size for parallel execution.
    :returns: A float for two objects, or a float64 array of length
        ``len(b)`` for an object and a batch.
    :raises TypeError: For an unsupported pair of inputs, or a schema-backed
        descriptor row or batch.
    :raises ValueError: When the fingerprints' specs differ, the metric does
        not apply to the inputs, or ``descriptor_mode`` is unknown.
    """
    for left, right in _SCALAR_PAIRS:
        if isinstance(a, left) and isinstance(b, right):
            return float(_similarity._compare(a, b, metric))
    if isinstance(a, descriptor.Row) and isinstance(b, descriptor.Row):
        if row_is_schema_backed(a) or row_is_schema_backed(b):
            _raise_schema_descriptor_compare_error()
        return float(_similarity._compare(a, b, metric, _descriptor_mode_value(descriptor_mode)))
    # A legacy descriptor kernel takes the comparison mode after the metric.
    mode: tuple[int, ...] = ()
    if isinstance(a, descriptor.Row) and isinstance(b, descriptor.Batch):
        if row_is_schema_backed(a) or b._is_schema_backed():
            _raise_schema_descriptor_compare_error()
        mode = (_descriptor_mode_value(descriptor_mode),)
    elif not any(
        isinstance(a, query) and isinstance(b, library) for query, library in _QUERY_LIBRARY_PAIRS
    ):
        raise TypeError(
            "compare expects Fingerprint/Fingerprint, Fingerprint/Batch, "
            "CountFingerprint/CountFingerprint, CountFingerprint/CountBatch, "
            "CountFingerprint64/CountFingerprint64, CountFingerprint64/CountBatch64, "
            "SparseFingerprint/SparseFingerprint, SparseFingerprint/SparseBatch, "
            "Row/Row, or Row/descriptor Batch inputs."
        )
    options = _kernel(num_threads, chunk_size)
    return _run_kernel(
        "compare",
        a,
        b,
        lambda size: (size,),
        lambda inputs, address, size: _similarity._compare_into_address(
            *inputs, metric, *mode, address, size, options
        ),
    )


def cdist(
    a: Any,
    b: Any,
    metric: Metric,
    *,
    descriptor_mode: str = "count_overlap",
    num_threads: int = 0,
    chunk_size: int = 256,
    columns: Sequence[str] | None = None,
    missing: str = "propagate",
) -> np.ndarray[Any, Any]:
    """Return the cross-comparison matrix of two batches.

    :param a: First batch: a fingerprint ``Batch``, ``CountBatch``,
        ``CountBatch64`` or ``SparseBatch``, or a descriptor ``Batch``.
    :param b: Second batch, of the same type as ``a``.
    :param metric: Distance or similarity metric.
    :param descriptor_mode: Descriptor comparison mode (``"count_overlap"``,
        ``"exact_count"`` or ``"presence"``). Only the default is accepted
        with ``columns=``.
    :param num_threads: Thread-pool size; 0 selects a default.
    :param chunk_size: Work partition size for parallel execution.
    :param columns: Names of scalar descriptor columns to compare
        numerically. Requires schema-backed descriptor batches; when omitted,
        the legacy keyed descriptor path is used.
    :param missing: ``"propagate"`` (any missing value makes the pair NaN) or
        ``"ignore"`` (drop the dimension and rescale by the remaining weight
        mass), matched case-insensitively. Only the default is accepted
        without ``columns=``. Missing is a property of the validity mask, not
        of the value: a present NaN is dropped by neither policy and makes the
        pair NaN for every metric except Hamming, which counts it as a
        mismatch.
    :returns: A float64 array of shape ``(len(a), len(b))``.
    :raises TypeError: When the batch types differ or are unsupported,
        ``columns`` is given for fingerprint batches, a non-default
        ``descriptor_mode`` is given with ``columns=``, or a non-default
        ``missing=`` is given without ``columns=``.
    :raises ValueError: When the batches' specs or schemas differ, the metric
        does not apply to the inputs, or a policy or mode is unknown.
    """
    descriptor_pair = isinstance(a, descriptor.Batch) and isinstance(b, descriptor.Batch)
    if not (
        descriptor_pair
        or any(isinstance(a, kind) and isinstance(b, kind) for kind in _FINGERPRINT_BATCHES)
    ):
        raise TypeError(
            "cdist expects Batch/Batch, CountBatch/CountBatch, CountBatch64/CountBatch64, "
            "SparseBatch/SparseBatch, or descriptor Batch/descriptor Batch inputs."
        )

    if columns is not None:
        if not descriptor_pair:
            raise TypeError("The columns= argument is only valid for descriptor Batch inputs.")
        _require_default_mode_with_columns(descriptor_mode)
        missing_policy = _missing_policy_value(missing)
        _require_matching_numeric_schemas(a, b)
        names = list(columns)
        # The kernel reads these copies of the columns, not the batches.
        a_values, a_mask = _numeric_matrix_for(a, names)
        b_values, b_mask = _numeric_matrix_for(b, names)
        output = np.empty((a_values.shape[0], b_values.shape[0]), dtype=np.float64)
        _similarity._cdist_numeric_into_address(
            _address(a_values),
            _address(a_mask),
            a_values.shape[0],
            _address(b_values),
            _address(b_mask),
            b_values.shape[0],
            a_values.shape[1],
            metric,
            missing_policy,
            _address(output),
            output.size,
            _kernel(num_threads, chunk_size),
            # The resolved column list, so a rejection names the offending
            # column instead of its index.
            names,
        )
        return output

    _require_default_missing(missing)
    mode: tuple[int, ...] = ()
    if descriptor_pair:
        if a._is_schema_backed() or b._is_schema_backed():
            _raise_schema_descriptor_compare_error()
        mode = (_descriptor_mode_value(descriptor_mode),)
    options = _kernel(num_threads, chunk_size)
    return _run_kernel(
        "cdist",
        a,
        b,
        lambda rows, columns: (rows, columns),
        lambda inputs, address, size: _similarity._cdist_into_address(
            *inputs, metric, *mode, address, size, options
        ),
    )


def pdist(
    batch: Any,
    metric: Metric,
    *,
    descriptor_mode: str = "count_overlap",
    num_threads: int = 0,
    chunk_size: int = 256,
    columns: Sequence[str] | None = None,
    missing: str = "propagate",
) -> np.ndarray[Any, Any]:
    """Return SciPy-compatible condensed pairwise values of one batch.

    :param batch: A fingerprint ``Batch``, ``CountBatch``, ``CountBatch64`` or
        ``SparseBatch``, or a descriptor ``Batch``.
    :param metric: Distance or similarity metric.
    :param descriptor_mode: Descriptor comparison mode (``"count_overlap"``,
        ``"exact_count"`` or ``"presence"``). Only the default is accepted
        with ``columns=``.
    :param num_threads: Thread-pool size; 0 selects a default.
    :param chunk_size: Work partition size for parallel execution.
    :param columns: Names of scalar descriptor columns to compare
        numerically. Requires a schema-backed descriptor batch; when omitted,
        the legacy keyed descriptor path is used.
    :param missing: ``"propagate"`` or ``"ignore"``; see :func:`cdist`.
    :returns: A float64 array of shape ``(n * (n - 1) // 2,)`` for ``n`` rows.
    :raises TypeError: When the batch type is unsupported, ``columns`` is
        given for a fingerprint batch, a non-default ``descriptor_mode`` is
        given with ``columns=``, or a non-default ``missing=`` is given
        without ``columns=``.
    :raises ValueError: When the metric does not apply to the batch, or a
        policy or mode is unknown.
    """
    is_descriptor = isinstance(batch, descriptor.Batch)
    if not (is_descriptor or isinstance(batch, _FINGERPRINT_BATCHES)):
        raise TypeError(
            "pdist expects a Batch, CountBatch, CountBatch64, SparseBatch, or descriptor "
            "Batch input."
        )

    if columns is not None:
        if not is_descriptor:
            raise TypeError("The columns= argument is only valid for a descriptor Batch.")
        _require_default_mode_with_columns(descriptor_mode)
        missing_policy = _missing_policy_value(missing)
        names = list(columns)
        # The kernel reads these copies of the columns, not the batch.
        values, mask = _numeric_matrix_for(batch, names)
        output = np.empty(_condensed_shape(values.shape[0]), dtype=np.float64)
        _similarity._pdist_numeric_into_address(
            _address(values),
            _address(mask),
            values.shape[0],
            values.shape[1],
            metric,
            missing_policy,
            _address(output),
            output.size,
            _kernel(num_threads, chunk_size),
            names,
        )
        return output

    _require_default_missing(missing)
    mode: tuple[int, ...] = ()
    if is_descriptor:
        if batch._is_schema_backed():
            _raise_schema_descriptor_compare_error()
        mode = (_descriptor_mode_value(descriptor_mode),)
    options = _kernel(num_threads, chunk_size)
    return _run_kernel(
        "pdist",
        None,
        batch,
        _condensed_shape,
        lambda inputs, address, size: _similarity._pdist_into_address(
            *inputs, metric, *mode, address, size, options
        ),
    )
