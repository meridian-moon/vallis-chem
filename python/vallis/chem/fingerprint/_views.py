"""Read-only numpy views over memory that a C++ object owns."""

from __future__ import annotations

import ctypes
import functools
import itertools
import weakref
from collections.abc import Callable, Sequence
from typing import Any

import numpy as np

_CTYPES_BY_DTYPE: dict[np.dtype[Any], Any] = {
    np.dtype(np.uint64): ctypes.c_uint64,
    np.dtype(np.uint32): ctypes.c_uint32,
    np.dtype(np.uint8): ctypes.c_uint8,
    np.dtype(np.int64): ctypes.c_int64,
    np.dtype(np.float64): ctypes.c_double,
}

# Name of the instance attribute that records an owner's live views. SWIG
# proxies refuse new attributes through __setattr__, so it is written to the
# instance dictionary directly.
_EXPORTS_ATTRIBUTE = "_vallis_exports"
_export_ids = itertools.count()


def _exports(owner: Any) -> weakref.WeakValueDictionary[int, np.ndarray[Any, Any]]:
    """Return the live-view registry of ``owner``, creating it on first use."""
    registry: weakref.WeakValueDictionary[int, np.ndarray[Any, Any]] = vars(owner).setdefault(
        _EXPORTS_ATTRIBUTE, weakref.WeakValueDictionary()
    )
    return registry


def readonly_array_from_address(
    owner: Any,
    address: int,
    shape: Sequence[int],
    dtype: np.dtype[Any] | type[np.generic],
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over ``address`` that keeps ``owner`` alive.

    The array shares memory with ``owner``: nothing is copied, and the array
    holds a reference to ``owner`` so the memory outlives every view of it.
    The array sits on a read-only buffer, so ``setflags(write=True)`` raises
    ValueError: the C++ object caches derived values (popcounts, row offsets)
    that a write would invalidate.

    The array is also recorded on ``owner``; methods wrapped with
    :func:`refuse_while_exported` raise BufferError until every view derived
    from it has been released.

    :param owner: The object whose storage ``address`` points into.
    :param address: Address of the first element, from a ``*_data_address`` method.
    :param shape: Shape of the view.
    :param dtype: Element type, one of uint64, uint32, uint8, int64 and float64.
    :returns: A read-only array of ``shape`` over the owner's memory.
    :raises ValueError: When a non-empty view is requested at address 0.
    """
    normalized_dtype = np.dtype(dtype)
    c_type = _CTYPES_BY_DTYPE[normalized_dtype]
    normalized_shape = tuple(int(dimension) for dimension in shape)
    size = 1
    for dimension in normalized_shape:
        size *= dimension
    if size == 0:
        # An empty vector may report address 0, which ctypes cannot wrap; an
        # empty bytes buffer is read-only in the same way.
        buffer = memoryview(b"")
    else:
        if address == 0:
            raise ValueError("Cannot create a non-empty array view from a null address.")
        c_buffer = (c_type * size).from_address(int(address))
        # The ctypes buffer keeps the owner alive, and the read-only memoryview
        # numpy holds keeps the ctypes buffer alive.
        c_buffer._vallis_owner = owner
        buffer = memoryview(c_buffer).toreadonly()

    # numpy only lets WRITEABLE be switched back on when the base buffer is
    # writable, which a read-only memoryview is not.
    flat = np.frombuffer(buffer, dtype=normalized_dtype, count=size)
    # Every view derived from the returned array, including slices of it, has
    # ``flat`` as its base, so ``flat`` lives exactly as long as some view does.
    _exports(owner)[next(_export_ids)] = flat
    return flat.reshape(normalized_shape)


def has_live_views(owner: Any) -> bool:
    """Return whether any view created over ``owner`` is still alive."""
    registry = vars(owner).get(_EXPORTS_ATTRIBUTE)
    return registry is not None and len(registry) > 0


def refuse_while_exported(cls: type, name: str) -> None:
    """Make ``cls.name`` raise BufferError while a view of the instance is alive.

    This follows ``bytearray``, which cannot be resized while a buffer export
    exists: the method may reallocate the storage a view points into, and the
    view would then read freed memory.

    :param cls: The class whose method is replaced.
    :param name: The name of a method that may reallocate the instance's storage.
    """
    method: Callable[..., Any] = getattr(cls, name)
    operation = f"{cls.__name__}.{name}"

    @functools.wraps(method)
    def guarded(self: Any, *args: Any, **kwargs: Any) -> Any:
        if has_live_views(self):
            raise BufferError(
                f"{operation}() cannot resize storage while numpy views of it are alive; "
                "copy the views you need and release them first."
            )
        return method(self, *args, **kwargs)

    setattr(cls, name, guarded)
