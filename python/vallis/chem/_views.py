"""Read-only numpy views over memory that a C++ object owns.

Used by the descriptor package; the fingerprint package's views sit on a
native buffer that holds copy-on-write storage instead. Each extension issues
export tokens for its own objects (``_export_token``, from
``swig/view_exports.i``), so callers pass that function in.
"""

from __future__ import annotations

import ctypes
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


def _keep_alive(token: Any) -> None:
    """Do nothing; the finalizer that calls this holds ``token`` until then."""


def readonly_array_from_address(
    export_token: Callable[[Any], Any],
    owner: Any,
    layout: Callable[[], tuple[int, Sequence[int]]],
    dtype: np.dtype[Any] | type[np.generic],
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over storage of ``owner`` that keeps it alive.

    The array shares memory with ``owner``: nothing is copied, and ``owner``
    stays alive until the array and every view derived from it are gone. The
    array sits on a read-only memoryview with no exporter behind it, so neither
    ``setflags(write=True)`` nor anything reachable through ``base`` or
    ``memoryview.obj`` gives write access: the C++ object caches derived values
    (popcounts, row offsets) that a write would invalidate.

    The array also holds an export token of ``owner`` from the extension, so
    the wrappers that reallocate or free ``owner``'s storage (a batch's
    ``append``, the ``delete_*`` functions) raise BufferError until every view
    derived from it has been released. ``layout`` is called only once the
    token is held, so no append on another thread can move the storage between
    reading its address and protecting it.

    :param export_token: The ``_export_token`` function of the extension that
        wraps ``owner``.
    :param owner: The wrapped object whose storage the view reads.
    :param layout: Returns the address of the first element, from a
        ``*_data_address`` method, and the shape of the view.
    :param dtype: Element type of the storage.
    :returns: A read-only array of ``shape`` over the owner's memory.
    :raises ValueError: When a non-empty view is requested at address 0.
    :raises TypeError: When the extension does not wrap ``owner``'s type.
    """
    token = export_token(owner)
    address, shape = layout()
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
    # The memoryview cannot reference anything, so the finalizer holds the
    # token until ``flat`` is collected. The token holds ``owner`` alive and
    # counts as a live export in the extension until it is released.
    # atexit=False: releasing tokens at exit while views live would let
    # earlier-registered atexit handlers resize storage under those views.
    weakref.finalize(flat, _keep_alive, token).atexit = False
    return flat.reshape(normalized_shape)
