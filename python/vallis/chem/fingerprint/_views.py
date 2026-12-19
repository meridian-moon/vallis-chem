"""Read-only numpy views over memory that a C++ object owns."""

from __future__ import annotations

import ctypes
import functools
import itertools
import weakref
from collections.abc import Callable, Sequence
from typing import Any

import numpy as np

# PyMemoryView_FromMemory (stable ABI since 3.3) wraps raw memory in a
# memoryview that has no exporter behind it: with PyBUF_READ the memoryview is
# read-only and its ``obj`` is None. A memoryview over a ctypes array would leave
# that writable array reachable as ``obj``, and numpy builds arrays over the
# exporter rather than the memoryview, so callers could write through it and
# invalidate the popcounts and row offsets the C++ object caches. A private
# prototype is used instead of setting argtypes on ``ctypes.pythonapi``'s shared
# function object, which other code may configure differently.
_PYBUF_READ = 0x100
_memoryview_from_memory = ctypes.PYFUNCTYPE(
    ctypes.py_object, ctypes.c_void_p, ctypes.c_ssize_t, ctypes.c_int
)(("PyMemoryView_FromMemory", ctypes.pythonapi))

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


def _keep_alive(owner: Any) -> None:
    """Do nothing; the finalizer that calls this holds ``owner`` until then."""


def readonly_array_from_address(
    owner: Any,
    address: int,
    shape: Sequence[int],
    dtype: np.dtype[Any] | type[np.generic],
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over ``address`` that keeps ``owner`` alive.

    The array shares memory with ``owner``: nothing is copied, and ``owner``
    stays alive until the array and every view derived from it are gone. The
    array sits on a read-only memoryview with no exporter behind it, so neither
    ``setflags(write=True)`` nor anything reachable through ``base`` or
    ``memoryview.obj`` gives write access: the C++ object caches derived values
    (popcounts, row offsets) that a write would invalidate.

    The array is also recorded on ``owner``; methods wrapped with
    :func:`refuse_while_exported` raise BufferError until every view derived
    from it has been released.

    :param owner: The object whose storage ``address`` points into.
    :param address: Address of the first element, from a ``*_data_address`` method.
    :param shape: Shape of the view.
    :param dtype: Element type of the storage.
    :returns: A read-only array of ``shape`` over the owner's memory.
    :raises ValueError: When a non-empty view is requested at address 0.
    """
    normalized_dtype = np.dtype(dtype)
    normalized_shape = tuple(int(dimension) for dimension in shape)
    size = 1
    for dimension in normalized_shape:
        size *= dimension
    if size == 0:
        # An empty vector may report address 0; an empty bytes buffer avoids
        # wrapping a null pointer and is read-only in the same way.
        buffer = memoryview(b"")
    else:
        if address == 0:
            raise ValueError("Cannot create a non-empty array view from a null address.")
        buffer = _memoryview_from_memory(
            int(address), size * normalized_dtype.itemsize, _PYBUF_READ
        )

    flat = np.frombuffer(buffer, dtype=normalized_dtype, count=size)
    # Every view derived from the returned array, including slices of it, has
    # ``flat`` as its base, so ``flat`` lives exactly as long as some view does.
    # The memoryview cannot reference ``owner``, so the finalizer holds it
    # instead, until ``flat`` is collected.
    weakref.finalize(flat, _keep_alive, owner)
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
