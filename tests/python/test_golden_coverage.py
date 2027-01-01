"""Tests for the check that the golden cases read every number a library returns.

The library here is made of stand-in classes, one for each shape the results of oecluster have,
because the environment that runs these tests cannot import oecluster.
"""

from __future__ import annotations

from collections.abc import Callable
from types import SimpleNamespace
from typing import Any, NamedTuple

import numpy as np
import pytest
from cluster import golden_coverage


class Clustering:
    """A clustering of four items, of which one is noise."""

    def __init__(self, clusters: tuple[tuple[int, ...], ...] = ((0, 1), (3,))) -> None:
        self.labels = np.array([0, 0, -1, 1])
        self.clusters = clusters
        self.method = "stand-in"

    @property
    def num_clusters(self) -> int:
        return len(self.clusters)

    @property
    def num_samples(self) -> int:
        return len(self.labels)


class Medoids(Clustering):
    """A clustering with numbers of its own."""

    def __init__(self) -> None:
        super().__init__()
        self.cost = 1.5
        self.converged = True


class Report:
    """Serves its number from ``__getattr__``, as oecluster's reports do."""

    def __init__(self) -> None:
        self._silhouette = 0.5

    def __getattr__(self, name: str) -> float:
        if name == "silhouette":
            return self._silhouette
        raise AttributeError(name)


class Row(NamedTuple):
    """One row of a sweep."""

    value: float
    result: Clustering
    report: Report


class Sweep:
    """A table whose rows hold a clustering and a report."""

    def __init__(self) -> None:
        self.rows = (Row(0.3, Medoids(), Report()), Row(0.4, Medoids(), Report()))

    def to_table(self) -> list[float]:
        return [row.value for row in self.rows]


class Mixed:
    """One attribute of every other kind a result can hold."""

    def __init__(self) -> None:
        self.missing = None
        self.excluded: list[Any] = []
        self.facts = {"triangle": True, "probe": "not_run"}
        self.flag = False
        self.array = np.arange(3)
        self.pairs = ((0, 1), (2, 3))
        self.unknown = object()
        self.titles = ["a", "b"]


STAND_INS = (Clustering, Report, Row, Sweep, Mixed)


def recorded(
    result: Any, exemptions: tuple[golden_coverage.Exemption, ...] = ()
) -> golden_coverage.RecordedApi:
    """Return an API whose ``run`` returns ``result``."""
    return golden_coverage.RecordedApi(
        SimpleNamespace(run=lambda *args, **options: result),
        lambda value: isinstance(value, STAND_INS),
        (*golden_coverage.clustering_exemptions(Clustering), *exemptions),
    )


def read_medoids(result: Any) -> None:
    """Read every number of a :class:`Medoids` that needs an array."""
    _ = result.labels, result.cost, result.converged


def test_unread_number_on_a_plain_result() -> None:
    api = recorded(Medoids())
    result = api.run()
    _ = result.labels, result.converged
    assert api.unread() == ["run().cost"]


def test_unread_number_on_a_row() -> None:
    api = recorded(Sweep())
    for row in api.run().rows:
        read_medoids(row.result)
        _ = row.report.silhouette
    assert api.unread() == ["run().rows[].value"]


def test_number_read_on_one_row_only() -> None:
    api = recorded(Sweep())
    rows = api.run().rows
    for row in rows:
        read_medoids(row.result)
        _ = row.report.silhouette
    _ = rows[0].value
    assert api.unread() == ["run().rows[].value"]


def test_unread_number_on_a_nested_clustering() -> None:
    api = recorded(Sweep())
    for row in api.run().rows:
        _ = row.value, row.report.silhouette, row.result.labels, row.result.converged
    assert api.unread() == ["run().rows[].result.cost"]


def test_unread_number_served_through_getattr() -> None:
    api = recorded(Sweep())
    for row in api.run().rows:
        _ = row.value
        read_medoids(row.result)
    assert api.unread() == ["run().rows[].report.silhouette"]


def test_nested_result_nobody_touched() -> None:
    api = recorded(Sweep())
    api.run()
    assert api.unread() == [
        "run().rows[].report.silhouette",
        "run().rows[].result.converged",
        "run().rows[].result.cost",
        "run().rows[].result.labels",
        "run().rows[].value",
    ]


def test_everything_but_text_is_reported() -> None:
    api = recorded(Mixed())
    api.run()
    names = ("array", "excluded", "facts", "flag", "missing", "pairs", "unknown")
    assert api.unread() == [f"run().{name}" for name in names]


def test_fully_read_result_reports_nothing() -> None:
    api = recorded(Sweep())
    for row in api.run().rows:
        _ = row.value, row.report.silhouette
        read_medoids(row.result)
    assert api.unread() == []


def test_each_call_is_checked() -> None:
    api = recorded(Medoids())
    read_medoids(api.run(k=1))
    result = api.run(k=2)
    _ = result.labels, result.converged
    assert api.unread() == ["run(k=2).cost"]


def test_a_followed_result_reaches_the_library_unwrapped() -> None:
    seen: list[Any] = []

    def run(*args: Any, **options: Any) -> Medoids:
        seen.extend([*args, *options.values()])
        return Medoids()

    api = golden_coverage.RecordedApi(
        SimpleNamespace(run=run), lambda value: isinstance(value, STAND_INS)
    )
    first = api.run()
    api.run(first, [first, 3], other=first)
    assert [type(value) for value in seen] == [Medoids, list, Medoids]
    assert [type(value) for value in seen[1]] == [Medoids, int]


@pytest.mark.parametrize(
    ("clusters", "names"),
    [
        (((1, 0), (3,)), ["clusters"]),
        (((0, 1), (2,)), ["clusters", "num_clusters", "num_samples"]),
        (((0, 1),), ["clusters", "num_clusters", "num_samples"]),
        (((0, 1), (3,), ()), ["clusters", "num_clusters", "num_samples"]),
    ],
    ids=["own-order", "other-member", "too-few", "too-many"],
)
def test_clusters_that_say_more_than_the_labels(
    clusters: tuple[tuple[int, ...], ...], names: list[str]
) -> None:
    api = recorded(Clustering(clusters))
    _ = api.run().labels
    unread = api.unread()
    assert [entry.partition(" ")[0] for entry in unread] == [f"run().{name}" for name in names]
    assert all("is not exempt here" in entry for entry in unread)


@pytest.mark.parametrize(("holds", "count"), [(lambda _: True, 0), (lambda _: False, 1)])
def test_exemption_counts_only_where_it_holds(holds: Callable[[Any], bool], count: int) -> None:
    exemption = golden_coverage.Exemption(Medoids, ("cost",), "it is made up", holds)
    api = recorded(Medoids(), (exemption,))
    result = api.run()
    _ = result.labels, result.converged
    assert len(api.unread()) == count
