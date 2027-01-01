"""The check that the golden cases record every number a library returns.

:class:`RecordedApi` stands between the cases and the library. It notes which attributes the
cases read from each result, and :meth:`RecordedApi.unread` names those they left out. The check
imports no library: its caller says which objects are results, and which of their attributes need
no array and why.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

_MISSING = object()


@dataclass(frozen=True)
class Exemption:
    """Attributes that no case has to read.

    :ivar kind: Class of the results that have them.
    :ivar names: Their names.
    :ivar reason: Why nothing is lost, as the end of "exempt because ...".
    :ivar holds: Tells whether the reason is true of a given result. Where it is not, the
        attributes are reported like any other.
    """

    kind: type
    names: tuple[str, ...]
    reason: str
    holds: Callable[[Any], bool]


def _label_members(result: Any) -> list[list[int]]:
    labels = np.asarray(result.labels)
    return [np.flatnonzero(labels == label).tolist() for label in range(labels.max() + 1)]


def _same_partition(result: Any) -> bool:
    return [sorted(cluster) for cluster in result.clusters] == _label_members(result)


def clustering_exemptions(kind: type) -> tuple[Exemption, ...]:
    """Return the exemptions for what a clustering says a second time, beside its labels.

    :param kind: The library's base class of clusterings.
    """
    return (
        Exemption(
            kind,
            ("num_clusters", "num_samples"),
            "they count the labels, and the clusters are those of the labels",
            lambda result: (
                _same_partition(result)
                and result.num_clusters == len(result.clusters)
                and result.num_samples == len(result.labels)
            ),
        ),
        Exemption(
            kind,
            ("clusters",),
            "they list the items of each label in ascending order",
            lambda result: [list(cluster) for cluster in result.clusters] == _label_members(result),
        ),
    )


def _public_names(result: Any) -> list[str]:
    """List the public attributes, those served by ``__getattr__`` included.

    ``dir`` shows of the latter only the private copy, such as ``_silhouette``.
    """
    names = {name.removeprefix("_") for name in dir(result)}
    return sorted(name for name in names if not name.startswith("_"))


def _items(value: Any) -> list[tuple[Any, Any]]:
    """Return the keys and entries of a dict, a list or a tuple, and nothing for another object."""
    if isinstance(value, dict):
        return list(value.items())
    return list(enumerate(value)) if isinstance(value, (list, tuple)) else []


def _is_text(value: Any) -> bool:
    if isinstance(value, str):
        return True
    items = _items(value)
    return bool(items) and all(_is_text(item) for _, item in items)


class _Followed:
    """A result that notes which of its attributes are read, at any depth."""

    def __init__(self, api: RecordedApi, result: Any, path: str, reads: set[str]) -> None:
        self._api = api
        self._result = result
        self._path = path
        self._reads = reads

    def __getattr__(self, name: str) -> Any:
        value = getattr(self._result, name)
        path = f"{self._path}.{name}"
        self._reads.add(path)
        return self._api._follow(value, path, self._reads)


def _unwrap(value: Any) -> Any:
    if isinstance(value, _Followed):
        return value._result
    return [_unwrap(item) for item in value] if type(value) is list else value


class RecordedApi:
    """Makes the calls of another API and follows what the cases read from each result.

    What the check cannot see:

    - Text. The cases read by hand the text that a calculation decides, such as a scaffold.
    - Methods. Those of a result only save it or put its attributes in another form.
    - Whether a case stores all of an attribute that it reads.
    - A name that ``__getattr__`` serves without a private copy.

    :param api: Object whose methods return the results.
    :param is_result: Tells whether an object is a result, whose attributes are checked.
    :param exemptions: Attributes that need not be read.
    """

    def __init__(
        self,
        api: Any,
        is_result: Callable[[Any], bool],
        exemptions: Sequence[Exemption] = (),
    ) -> None:
        self._api = api
        self._is_result = is_result
        self._exemptions = exemptions
        self._calls: list[tuple[Any, str, set[str]]] = []

    def __getattr__(self, name: str) -> Any:
        method = getattr(self._api, name)

        def call(*args: Any, **options: Any) -> Any:
            options = {key: _unwrap(value) for key, value in options.items()}
            result = method(*[_unwrap(value) for value in args], **options)
            shown = [repr(value) for value in args if isinstance(value, str)]
            shown += [f"{key}={value!r}" for key, value in options.items()]
            path = f"{name}({', '.join(shown)})"
            reads: set[str] = set()
            self._calls.append((result, path, reads))
            return self._follow(result, path, reads)

        return call

    def unread(self) -> list[str]:
        """Name every attribute that no case has read, call by call.

        Everything but text is named, so an attribute of a kind this check does not know is
        reported and not passed over. That includes None and an empty list, because another
        input could have put a number there.

        :returns: Sorted paths. The rows of a table share theirs.
        """
        paths = {
            re.sub(r"\[\d+\]", "[]", path)
            for result, call, reads in self._calls
            for path in self._unread_in(result, call, reads)
        }
        return sorted(paths)

    def _follow(self, value: Any, path: str, reads: set[str]) -> Any:
        if self._is_result(value):
            return _Followed(self, value, path, reads)
        if not self._holds_result(value):
            return value
        followed = {key: self._follow(item, f"{path}[{key}]", reads) for key, item in _items(value)}
        return followed if isinstance(value, dict) else list(followed.values())

    def _holds_result(self, value: Any) -> bool:
        return self._is_result(value) or any(self._holds_result(item) for _, item in _items(value))

    def _unread_in(self, value: Any, path: str, reads: set[str]) -> Iterator[str]:
        if not self._is_result(value):
            for key, item in _items(value):
                yield from self._unread_in(item, f"{path}[{key}]", reads)
            return
        for name in _public_names(value):
            inner = getattr(value, name, _MISSING)
            inner_path = f"{path}.{name}"
            if inner is _MISSING or callable(inner):
                continue
            if inner_path not in reads:
                exemptions = [
                    exemption
                    for exemption in self._exemptions
                    if isinstance(value, exemption.kind) and name in exemption.names
                ]
                if any(exemption.holds(value) for exemption in exemptions):
                    continue
                if exemptions:
                    reasons = " or ".join(exemption.reason for exemption in exemptions)
                    yield f"{inner_path} (is not exempt here, as it is not true that {reasons})"
                    continue
            if self._holds_result(inner):
                yield from self._unread_in(inner, inner_path, reads)
            elif inner_path not in reads and not _is_text(inner):
                yield inner_path
