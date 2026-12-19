"""Read-only numpy views over memory that a C++ object owns."""

from __future__ import annotations

import ctypes
from collections.abc import Sequence
from typing import Any

import numpy as np

_CTYPES_BY_DTYPE: dict[np.dtype[Any], Any] = {
    np.dtype(np.uint64): ctypes.c_uint64,
    np.dtype(np.uint32): ctypes.c_uint32,
    np.dtype(np.uint8): ctypes.c_uint8,
    np.dtype(np.int64): ctypes.c_int64,
    np.dtype(np.float64): ctypes.c_double,
}


def readonly_array_from_address(
    owner: Any,
    address: int,
    shape: Sequence[int],
    dtype: np.dtype[Any] | type[np.generic],
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over ``address`` that keeps ``owner`` alive.

    The array shares memory with ``owner``: nothing is copied, and the array
    holds a reference to ``owner`` so the memory outlives every view of it.
    Writes through the view are refused because the C++ object caches
    derived values (popcounts, row offsets) that a write would invalidate.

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
        # An empty vector may report address 0, which ctypes cannot wrap.
        array = np.empty(normalized_shape, dtype=normalized_dtype)
        array.setflags(write=False)
        return array
    if address == 0:
        raise ValueError("Cannot create a non-empty array view from a null address.")

    buffer = (c_type * size).from_address(int(address))
    # The array's base is this ctypes buffer, so the buffer, and through it the
    # owner, lives as long as any view derived from the array.
    buffer._vallis_owner = owner
    array = np.ctypeslib.as_array(buffer).reshape(normalized_shape)
    array.setflags(write=False)
    return array
