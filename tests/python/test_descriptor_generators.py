"""Check that the descriptor reference generators reproduce the checked-in C++.

The generators are scripts next to the descriptor tests that no test runs, so a
generator still emitting oefp's names would regenerate C++ that no longer
compiles without any test noticing. These tests run each generator's C++
emitter and compare the result with the checked-in file.
"""

from __future__ import annotations

import importlib.util
import json
import re
import sys
import types
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[2]
GENERATORS = ROOT / "tests" / "python" / "descriptor"
REFERENCES = ROOT / "tests" / "data" / "descriptor"
KALLISTO_HEADER = ROOT / "include" / "vallis" / "chem" / "descriptor" / "detail" / "kallisto_data.h"
KALLISTO_SOURCE = ROOT / "src" / "descriptor" / "kallisto_data.cpp"

# The kallisto bundle's array bodies are data; only the code around them is compared.
ARRAY_BODY = re.compile(r"= \{\n.*?\n\};", re.DOTALL)
# clang-format splits long string literals into adjacent ones ("a " "b").
LITERAL_BREAK = re.compile(r'"\s+"')


def _load(name: str) -> Any:
    """Import a generator script by path.

    :param name: File stem of the script under ``tests/python/descriptor``.
    :returns: The imported module.
    """
    spec = importlib.util.spec_from_file_location(name, GENERATORS / f"{name}.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _stub_kallisto(monkeypatch: pytest.MonkeyPatch) -> None:
    """Install a stand-in ``kallisto`` package with tables of the real shapes."""
    symbols = ["X", *(f"E{z}" for z in range(1, 119))]
    modules = {
        name: types.ModuleType(name)
        for name in ("kallisto", "kallisto.data", "kallisto.data.alpha", "kallisto.data.vdw",
                     "kallisto.units")
    }
    root, data, alpha, vdw, units = modules.values()
    root.__dict__.update(__version__="1.0.10", data=data, units=units)
    data.__dict__.update(
        alpha=alpha,
        vdw=vdw,
        covalent_radius=[0.0] * 118,
        pauling_en=[0.0] * 86,
        eeq_en=[0.0] * 86,
        eeq_gamm=[0.0] * 86,
        eeq_cnfak=[0.0] * 86,
        eeq_alp=[0.0] * 86,
        chemical_symbols=symbols,
    )
    per_element = [[0.0] * 86 for _ in range(7)]
    alpha.__dict__.update(
        refn=[0] * 86,
        gam=[0.0] * 86,
        zeff=[0] * 86,
        refx=per_element,
        refh=per_element,
        hcount=per_element,
        ascale=per_element,
        refcn=per_element,
        refsys=per_element,
        alphaiw=[per_element for _ in range(23)],
        sscale=[0.0] * 4,
        seciw=[[0.0] * 8 for _ in range(23)],
    )
    vdw.__dict__.update(rahm=dict.fromkeys(symbols, 0.0), truhlar=dict.fromkeys(symbols, 0.0))
    # kallisto 1.0.10's value, which the checked-in header records.
    units.__dict__.update(Bohr=0.5291772105437147)
    for name, module in modules.items():
        monkeypatch.setitem(sys.modules, name, module)


def test_kallisto_header_matches_checked_in(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    _stub_kallisto(monkeypatch)
    output = tmp_path / "kallisto_data.h"
    _load("generate_kallisto_data")._generate_cpp_header(output)
    assert output.read_text(encoding="utf-8") == KALLISTO_HEADER.read_text(encoding="utf-8")


def test_kallisto_source_matches_checked_in_apart_from_data(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    _stub_kallisto(monkeypatch)
    output = tmp_path / "kallisto_data.cpp"
    _load("generate_kallisto_data")._generate_cpp_data(output)
    generated = ARRAY_BODY.sub("= {};", output.read_text(encoding="utf-8"))
    checked_in = ARRAY_BODY.sub("= {};", KALLISTO_SOURCE.read_text(encoding="utf-8"))
    assert generated == checked_in


@pytest.mark.parametrize(
    ("generator", "fixture", "source"),
    [
        ("generate_mordred_references", "mordred_references.json", "mordred_schema.cpp"),
        ("generate_rdkit_references", "rdkit_references.json", "rdkit_schema.cpp"),
    ],
)
def test_schema_generator_matches_checked_in(
    tmp_path: Path, generator: str, fixture: str, source: str
) -> None:
    # The checked-in schema sources were clang-formatted after generation, so
    # whitespace and literal breaks are ignored; the fixture holds the
    # definitions they came from.
    payload = json.loads((REFERENCES / fixture).read_text(encoding="utf-8"))
    output = tmp_path / source
    _load(generator)._write_cpp_schema(payload, output)
    generated, checked_in = (
        LITERAL_BREAK.sub("", path.read_text(encoding="utf-8")).split()
        for path in (output, ROOT / "src" / "descriptor" / source)
    )
    assert generated == checked_in
