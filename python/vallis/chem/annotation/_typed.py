"""Mapping from annotation kinds to their typed Python classes."""

from __future__ import annotations

from typing import Any

KIND_CLASSES: dict[str, type] = {}
"""Typed annotation class for each kind that has one, keyed by kind name."""


def register_kind_class(kind: str, cls: type) -> None:
    """Register the typed class for a kind.

    The class must provide a static ``from_annotation`` method.

    :param kind: The kind name, such as ``"region"``.
    :param cls: The class that :func:`typed` builds for annotations of that kind.
    :raises ValueError: If the kind already has a class.
    """
    if kind in KIND_CLASSES:
        raise ValueError(f"kind '{kind}' already has a class")
    KIND_CLASSES[kind] = cls


def typed(annotation: Any) -> Any:
    """Return an annotation as the typed class of its kind.

    :param annotation: A generic annotation.
    :returns: A copy as the registered class, or the annotation itself when its
        kind has no class.
    """
    cls = KIND_CLASSES.get(annotation.get_kind())
    if cls is None:
        return annotation
    return cls.from_annotation(annotation)  # type: ignore[attr-defined]
