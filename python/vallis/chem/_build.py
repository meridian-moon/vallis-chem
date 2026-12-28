"""Shared pieces of the batch builds that read an io reader or an iterable.

The fingerprint and descriptor extensions raise :class:`BuildError` from C++ by
importing this module, so both raise the one class that :mod:`vallis.chem`
exports. The helpers turn the Python arguments of ``from_reader`` and
``calculate_batch`` into the values their extension functions take.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from numbers import Integral
from typing import Any

__all__ = ["BuildError"]

# The extension functions take these counts as 64-bit unsigned integers.
_MAX_COUNT = 2**64 - 1

# The docstring paragraphs every batch builder shares, indented for a
# docstring whose body starts at four spaces.
BUILD_DOC = """
    The build runs in C++ on ``threads`` worker threads with the GIL released,
    and the rows come out in input order whatever the thread count.

    An :class:`vallis.chem.io.Reader` is read by the C++ build itself: each
    row's record index is the record's position in the input, continuing from
    any records already read from the reader. The reader is left after the
    last record the build read, and while the build runs reading the reader
    from Python raises ``RuntimeError``. Any other iterable (a list of
    molecules, say) is read one molecule at a time by the build's reader
    thread, which takes the GIL only while it takes and copies a molecule, and
    its record indices are positions in the iterable, counting from 0. Titles
    are the molecules' titles.

    An ``OEMol`` with several conformers passed in an iterable is copied as its
    active conformer only; a reader keeps every conformer.

    Under ``on_error="skip"`` (the default) a molecule whose computation fails,
    or a record that cannot be read, is left out, so the batch can have fewer
    rows than the input: ``record_indices()`` maps each row back to its input
    position. One OpenEye warning lists the skipped records. Under
    ``on_error="raise"`` the failing record with the lowest index raises
    :class:`vallis.chem.BuildError`, whose ``record_index`` names it.
"""

BUILD_PARAMS = """:param threads: Worker threads; 0 uses one per hardware thread.
        When ``oechem.OESetMemPoolMode`` was given a mode without the
        ``ThreadLocal`` or the ``Mutexed`` bit, OpenEye's memory pool is not
        thread-safe: the build then runs on the calling thread, whatever this
        says, and keeps the GIL.
    :param chunk_size: Records handed to a worker at a time.
    :param on_error: ``"skip"`` or ``"raise"``; see above."""

BUILD_RAISES = """:raises vallis.chem.BuildError: When a record fails under
        ``on_error="raise"``.
    :raises TypeError: When an item of an iterable is not an ``OEMolBase``,
        whatever ``on_error`` is.
    :raises ValueError: When ``on_error`` is neither ``"skip"`` nor ``"raise"``,
        ``chunk_size`` is not positive, ``threads`` is negative, ``threads`` or
        ``chunk_size`` exceeds 2**64 - 1, or ``source`` is a closed reader.
    :raises KeyboardInterrupt: When Ctrl-C stops the build, which happens within
        about 100 ms, after its threads have joined."""


class BuildError(RuntimeError):
    """A record failed while a batch was built with ``on_error="raise"``.

    When several records fail, the error names the one with the lowest record
    index, whatever the thread count.

    :ivar record_index: The failing record's position in the input.
    """

    def __init__(self, message: str, record_index: int) -> None:
        """Create the error for one record.

        :param message: The full message, which names the record.
        :param record_index: The failing record's position in the input.
        """
        super().__init__(message)
        self.record_index = record_index

    def __reduce__(self) -> tuple[type[BuildError], tuple[str, int]]:
        # RuntimeError would pickle only the message, and __init__ needs both.
        return type(self), (str(self), self.record_index)


def _count(name: str, value: Any, *, positive: bool) -> int:
    """Validate a thread count or chunk size.

    :param name: The keyword's name, for the messages.
    :param value: The value given.
    :param positive: Whether zero is refused as well as negative values.
    :returns: The value as an ``int``.
    :raises TypeError: When ``value`` is not an integer.
    :raises ValueError: When ``value`` is out of range.
    """
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an integer, not {type(value).__name__}.")
    number = int(value)
    if number > _MAX_COUNT:
        raise ValueError(f"{name} must be at most {_MAX_COUNT}")
    if number < 0 or (positive and number == 0):
        bound = "greater than zero" if positive else "zero or greater"
        raise ValueError(f"{name} must be {bound}, got {number}.")
    return number


def build_options(threads: Any, chunk_size: Any, on_error: Any) -> tuple[int, int, bool]:
    """Validate the build keywords shared by every batch builder.

    :param threads: Worker threads; 0 uses one per hardware thread.
    :param chunk_size: Records handed to a worker at a time.
    :param on_error: ``"skip"`` or ``"raise"``.
    :returns: ``(threads, chunk_size, raise_errors)`` for the extension function.
    :raises TypeError: When ``threads`` or ``chunk_size`` is not an integer.
    :raises ValueError: When a value is out of range or ``on_error`` is neither
        ``"skip"`` nor ``"raise"``.
    """
    if not isinstance(on_error, str) or on_error not in ("skip", "raise"):
        raise ValueError(f'on_error must be "skip" or "raise", got {on_error!r}.')
    return (
        _count("threads", threads, positive=False),
        _count("chunk_size", chunk_size, positive=True),
        on_error == "raise",
    )


@contextmanager
def build_source(source: Any) -> Iterator[Any]:
    """Give what an extension build function takes for ``source``.

    An :class:`vallis.chem.io.Reader` becomes a producer that the C++ build
    reads through the reader's own handle, so the build runs without the GIL
    and continues the reader's record indices. The reader refuses to be read
    from Python until the ``with`` block ends, which releases the producer even
    when a traceback still holds it. Any other object is given unchanged and
    read as an iterable of molecules.

    :param source: An io reader, or an iterable of ``OEMolBase``.
    :returns: A context manager giving a producer capsule, or ``source``.
    :raises ValueError: When ``source`` is a closed reader.
    :raises RuntimeError: When another build is reading ``source``.
    """
    from vallis.chem import _io

    if not isinstance(source, _io.Reader):
        yield source
        return
    handle = source._handle
    if handle is None:
        raise ValueError("I/O operation on closed reader")
    producer = _io._reader_producer(handle)
    try:
        yield producer
    finally:
        _io._reader_producer_release(producer)
