"""Presentation helpers shared by the fingerprint, descriptor and similarity packages.

Both packages put the same numpy views, Arrow methods and equality on their
SWIG classes. The helpers live here so neither package imports another
package's private names.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable
from typing import Any

import numpy as np


def storage_view(
    source: tuple[Any, tuple[int, ...]], dtype: type[np.generic]
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over a ``(StorageBuffer, shape)`` pair.

    The extensions' ``_*_view`` methods return the pair. The buffer is
    read-only and holds the storage it exposes, so the array (whose base it
    is) stays valid as long as it lives, never sees a later ``append``, and no
    write through it can reach the storage or the values the C++ object
    derives from it (popcounts, row offsets).

    :param source: The pair a ``_*_view`` method returns.
    :param dtype: The element type of the storage.
    :returns: A read-only array of the given shape.
    """
    buffer, shape = source
    return np.frombuffer(buffer, dtype=dtype, count=math.prod(shape)).reshape(shape)


def arrow_c_stream(self: Any, requested_schema: Any = None) -> Any:
    """Export the batch as an Arrow C stream PyCapsule, without copying.

    The columns are ``record_index`` (uint64) and ``title`` (large_string),
    then the batch's data; the package documentation gives each batch type's
    layout and schema metadata. The buffers point into the batch's storage
    and hold it, so a table made from the stream (``pyarrow.table(batch)``)
    stays valid after the batch is gone and is not changed by a later
    ``append``, which copies the storage first.

    :param requested_schema: ``None``, or an ``arrow_schema`` PyCapsule
        naming the same fields in the same order; the stream cannot be cast.
    :returns: A PyCapsule named ``"arrow_array_stream"``.
    :raises ValueError: For a batch with no Arrow layout (a legacy
        counted-key descriptor batch), or when the requested schema has other
        fields.
    """
    return self._to_arrow().__arrow_c_stream__(requested_schema)


def arrow_builder(build: Callable[[Any], Any], doc: str) -> Any:
    """Return a ``from_arrow`` class method that imports through ``build``.

    :param build: The extension function that builds the batch from an Arrow
        C stream PyCapsule.
    :param doc: The method's docstring.
    :returns: A ``classmethod``.
    """

    def from_arrow(cls: Any, source: Any, /) -> Any:
        export = getattr(source, "__arrow_c_stream__", None)
        if export is None:
            raise TypeError(
                f"from_arrow expects an object with __arrow_c_stream__, not {type(source)!r}"
            )
        return build(export())

    from_arrow.__doc__ = doc
    return classmethod(from_arrow)


def _batch_equals(self: Any, other: Any) -> Any:
    """Return whether two batches of one type hold the same data, titles and record indices."""
    if type(other) is not type(self):
        return NotImplemented
    return bool(self._equals(other))


def _batch_not_equals(self: Any, other: Any) -> Any:
    result = _batch_equals(self, other)
    return result if result is NotImplemented else not result


def install_equality(classes: Iterable[type]) -> None:
    """Give batch classes value equality through their ``_equals`` method.

    A batch equals only a batch of exactly its own type. Batches are mutable,
    so they are made unhashable.

    :param classes: The SWIG batch classes.
    """
    for cls in classes:
        cls.__eq__ = _batch_equals  # type: ignore[assignment]
        cls.__ne__ = _batch_not_equals  # type: ignore[assignment]
        cls.__hash__ = None  # type: ignore[assignment]


def row_is_schema_backed(row: Any) -> bool:
    """Return whether a descriptor row has a schema, rather than counted keys.

    :param row: A :class:`vallis.chem.descriptor.Row`.
    :returns: ``True`` for a schema-backed row.
    """
    return row._schema_ptr() is not None
