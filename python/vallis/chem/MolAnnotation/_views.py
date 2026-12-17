"""Mutable mapping and set views over an annotation's properties and tags."""

from __future__ import annotations

from collections.abc import Iterator, MutableMapping, MutableSet
from typing import Any

from vallis.chem.MolAnnotation._values import from_value, to_value


class PropertiesView(MutableMapping[str, Any]):
    """A mutable mapping of property names to Python values.

    Reads and writes go through to the annotation, so the view never holds a
    copy that could go stale.
    """

    def __init__(self, annotation: Any) -> None:
        self._annotation = annotation

    def __getitem__(self, name: str) -> Any:
        if not self._annotation.HasProperty(name):
            raise KeyError(name)
        return from_value(self._annotation.GetProperty(name))

    def __setitem__(self, name: str, value: Any) -> None:
        self._annotation.SetProperty(name, to_value(value))

    def __delitem__(self, name: str) -> None:
        if not self._annotation.HasProperty(name):
            raise KeyError(name)
        self._annotation.RemoveProperty(name)

    def __iter__(self) -> Iterator[str]:
        return iter(list(self._annotation.PropertyNames()))

    def __len__(self) -> int:
        return len(self._annotation.PropertyNames())

    def __contains__(self, name: object) -> bool:
        return isinstance(name, str) and bool(self._annotation.HasProperty(name))


class TagsView(MutableSet[str]):
    """A mutable set of tags that writes through to the annotation."""

    def __init__(self, annotation: Any) -> None:
        self._annotation = annotation

    def __contains__(self, tag: object) -> bool:
        return isinstance(tag, str) and bool(self._annotation.HasTag(tag))

    def __iter__(self) -> Iterator[str]:
        return iter(list(self._annotation.GetTags()))

    def __len__(self) -> int:
        return len(self._annotation.GetTags())

    def add(self, value: str) -> None:
        self._annotation.AddTag(value)

    def discard(self, value: str) -> None:
        self._annotation.RemoveTag(value)

    def __repr__(self) -> str:
        return f"TagsView({set(self)!r})"
