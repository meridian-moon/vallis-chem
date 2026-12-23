"""SWIG vector classes in io, health, annotation and select export no iterator methods."""

import importlib

import pytest

MODULES = ["_io", "_health", "_annotation", "_select"]
ITERATOR_METHODS = ["begin", "end", "rbegin", "rend", "iterator", "insert", "erase"]


def _vector_cases():
    for module_name in MODULES:
        module = importlib.import_module(f"vallis.chem.{module_name}")
        for name in sorted(vars(module)):
            if name.endswith("Vector") and isinstance(getattr(module, name), type):
                yield pytest.param(getattr(module, name), id=f"{module_name}.{name}")


@pytest.mark.parametrize("cls", list(_vector_cases()))
def test_no_extension_vector_exports_iterator_methods(cls):
    assert [method for method in ITERATOR_METHODS if hasattr(cls, method)] == []
    # Iteration must fall back to __getitem__ now that __iter__ is gone.
    assert len(list(cls(2))) == 2
