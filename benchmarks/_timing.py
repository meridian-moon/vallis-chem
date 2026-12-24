"""The timing loop shared by the benchmark scripts.

Standard library only: ``fingerprint/oefp_baseline.py`` imports it under an
interpreter that does not have vallis-chem installed.
"""

from __future__ import annotations

import resource
import statistics
import time
from collections.abc import Callable
from typing import Any, NamedTuple


class Timing(NamedTuple):
    """Medians of the timed calls of one measure.

    :ivar wall: Median wall time in seconds.
    :ivar cpu: Median CPU time (user plus system, all threads) in seconds.
    :ivar items: Number of items the measure covers.
    """

    wall: float
    cpu: float
    items: int


def cpu_seconds() -> float:
    """Return user plus system CPU time of this process, all threads included."""
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime


def measure(
    func: Callable[[], Any],
    *,
    runs: int,
    warmup: int = 1,
    count: int | None = None,
    setup: Callable[[], Any] | None = None,
) -> Timing:
    """Call ``func`` repeatedly and return the medians of the timed calls.

    The ``warmup`` calls come first and are not timed, so that cold caches and
    lazy loading stay out of the medians.

    :param func: Work to time.
    :param runs: Number of timed calls.
    :param warmup: Number of discarded calls before the timed ones.
    :param count: Number of items the measure covers. ``None`` means ``func``
        returns it; otherwise the result of ``func`` is discarded inside the
        timed region.
    :param setup: Called before every call of ``func``, the warm-up calls
        included; not timed.
    :returns: The median wall and CPU times and the item count.
    """
    walls = []
    cpus = []
    processed = 0
    for run in range(warmup + runs):
        if setup is not None:
            setup()
        cpu_start = cpu_seconds()
        start = time.perf_counter()
        if count is None:
            processed = func()
        else:
            func()
        wall = time.perf_counter() - start
        cpu = cpu_seconds() - cpu_start
        if run >= warmup:
            walls.append(wall)
            cpus.append(cpu)
    return Timing(
        statistics.median(walls),
        statistics.median(cpus),
        processed if count is None else count,
    )
