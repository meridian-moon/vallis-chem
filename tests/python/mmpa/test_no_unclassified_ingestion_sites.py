"""Fail if a new caller-molecule ingestion site is added without classification.

Scans the mmpa C++ sources and the Python surface for every
``MoleculeRecord::FromSmiles`` / ``FromMol`` call (M1), every declared overload
of an operation that takes a caller molecule (M2/M3), and asserts each one is
in an explicit allowlist, classified ``ingestion`` (the shared desalter is
threaded through) or ``internal`` (raw by design). A new site fails these tests
until it is classified.

A molecule enters the analysis through ``MoleculeRecord``'s factories, the
operations that take a source SMILES or molecule, and the Python wrappers over
them. A new object-form overload that bypasses ``MoleculeRecord`` is exactly
the kind of site that silently skips desalting, which is why each overload is
classified on its own.
"""

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
SWIG_INTERFACE = "swig/mmpa.i"

# Each key is (relative_path, matched_text) or (relative_path, symbol,
# first_parameter_type); each value is the classification. A mismatch (new,
# removed or renamed site) fails the tests until the allowlist is updated.
ALLOWLIST = {
    # M1: MoleculeRecord::From* call sites (the factory definitions excluded).
    ("src/mmpa/analyzer.cpp", "MoleculeRecord::FromSmiles"): "ingestion",
    ("src/mmpa/analyzer.cpp", "MoleculeRecord::FromMol"): "ingestion",
    ("src/mmpa/query_environment.cpp", "MoleculeRecord::FromSmiles"): "ingestion",
    ("src/mmpa/transform_application.cpp", "MoleculeRecord::FromSmiles"): "ingestion",
    ("src/mmpa_store/duckdb_store.cpp", "MoleculeRecord::FromSmiles"): "ingestion",
    # Canonicalizes a stored variable fragment, which is no caller molecule.
    ("src/mmpa/memory_index.cpp", "MoleculeRecord::FromSmiles"): "internal",
    # M2/M3: caller-molecule operation overloads declared in the headers, one
    # entry per (symbol, first parameter type), so the std::string source form
    # and the OEMolBase object form are classified separately.
    ("include/vallis/chem/mmpa/transform_application.h", "ApplySmirks", "std::string"): "ingestion",
    ("include/vallis/chem/mmpa/transform_application.h", "ApplySmirks", "OEMolBase"): "ingestion",
    (
        "include/vallis/chem/mmpa/transform_application.h",
        "ApplyVariableTransform",
        "std::string",
    ): "ingestion",
    (
        "include/vallis/chem/mmpa/transform_application.h",
        "ApplyVariableTransform",
        "OEMolBase",
    ): "ingestion",
    (
        "include/vallis/chem/mmpa/transform_application.h",
        "GenerateProducts",
        "std::string",
    ): "ingestion",
    (
        "include/vallis/chem/mmpa/transform_application.h",
        "GenerateProducts",
        "OEMolBase",
    ): "ingestion",
    (
        "include/vallis/chem/mmpa/transform_application.h",
        "ApplyPairTransform",
        "MatchedPair",
    ): "internal",
    (
        "include/vallis/chem/mmpa/query_environment.h",
        "compute_query_environments",
        "std::string",
    ): "ingestion",
    ("include/vallis/chem/mmpa/analyzer.h", "AddMolecule", "std::string"): "ingestion",
    ("include/vallis/chem/mmpa/analyzer.h", "AddMolecule", "OEMolBase"): "ingestion",
    ("include/vallis/chem/mmpa/analyzer.h", "AddMoleculesFromSmilesFile", "std::string"): (
        "ingestion"
    ),
    ("include/vallis/chem/mmpa/analyzer.h", "Generate", "std::string"): "ingestion",
    ("include/vallis/chem/mmpa/analyzer.h", "FindOpportunities", "std::string"): "ingestion",
    ("include/vallis/chem/mmpa/duckdb_store.h", "AddMoleculesFromSmilesFile", "std::string"): (
        "ingestion"
    ),
}

# Every Python function that generates products from a caller's source
# molecule must pass its desalter on: (file, function) -> the call that must
# receive it. The CLI's generate commands join this table when plan Task 27
# rebuilds the CLI on these functions.
DESALTER_CALL_SITES = {
    (SWIG_INTERFACE, "generate_products"): "TransformApplicator.generate_products",
    (SWIG_INTERFACE, "generate_products_from_rule_environments"): "generate_products",
}

# Operation symbols scanned per header. Overloads are keyed by first-parameter
# type; a declaration whose first parameter carries no molecule is skipped.
_OPERATION_SYMBOLS_BY_HEADER = {
    "include/vallis/chem/mmpa/transform_application.h": [
        "ApplySmirks",
        "ApplyVariableTransform",
        "GenerateProducts",
        "ApplyPairTransform",
    ],
    "include/vallis/chem/mmpa/query_environment.h": ["compute_query_environments"],
    "include/vallis/chem/mmpa/analyzer.h": [
        "AddMolecule",
        "AddMoleculesFromSmilesFile",
        "Generate",
        "FindOpportunities",
    ],
    "include/vallis/chem/mmpa/duckdb_store.h": ["AddMoleculesFromSmilesFile"],
}


def _header_overloads() -> set[tuple[str, str, str]]:
    """Return ``{(rel_path, symbol, first_param_type)}`` for each declared overload.

    ``first_param_type`` is ``'std::string'``, ``'OEMolBase'`` or
    ``'MatchedPair'``: the feature that tells a source-SMILES form from the
    object form that bypasses ``MoleculeRecord``.
    """
    found = set()
    for rel, symbols in _OPERATION_SYMBOLS_BY_HEADER.items():
        text = (REPO / rel).read_text(encoding="utf-8")
        for symbol in symbols:
            # Only the first parameter is inspected: up to the first ',' or ')'.
            for match in re.finditer(r"\b" + re.escape(symbol) + r"\s*\(([^,)]*)", text):
                first_param = match.group(1)
                if "OEMolBase" in first_param:
                    param_type = "OEMolBase"
                elif "MatchedPair" in first_param:
                    param_type = "MatchedPair"
                elif "std::string" in first_param:
                    param_type = "std::string"
                else:
                    continue
                found.add((rel, symbol, param_type))
    return found


def _from_call_occurrences() -> set[tuple[str, str]]:
    """Return ``{(rel, matched)}`` for each ``MoleculeRecord`` factory call.

    The C++ sources, the Python package and the SWIG interface's Python code
    are scanned; the factory's own source file is excluded, so only callers
    are classified.
    """
    pattern = re.compile(r"MoleculeRecord(?:::|\.)(FromSmiles|FromMol|from_smiles|from_mol)\s*\(")
    paths = [
        *(REPO / "src").glob("mmpa*/*.cpp"),
        *(REPO / "python" / "vallis" / "chem" / "mmpa").rglob("*.py"),
        REPO / SWIG_INTERFACE,
    ]
    found = set()
    for path in paths:
        if path.name == "molecule_record.cpp":
            continue
        rel = path.relative_to(REPO).as_posix()
        for match in pattern.finditer(path.read_text(encoding="utf-8")):
            found.add((rel, f"MoleculeRecord::{match.group(1)}"))
    return found


def test_every_from_site_is_classified():
    occurrences = _from_call_occurrences()
    unclassified = sorted(occ for occ in occurrences if occ not in ALLOWLIST)
    missing = sorted(key for key in ALLOWLIST if len(key) == 2 and key not in occurrences)
    assert not missing, (
        "ALLOWLIST From* entries no longer present in source (renamed/removed?):\n"
        + "\n".join(map(str, missing))
    )
    assert not unclassified, (
        "Unclassified MoleculeRecord::From* site(s) - classify in ALLOWLIST "
        "('ingestion' => thread the Desalter; 'internal' => raw):\n"
        + "\n".join(f"{path}: {matched}" for path, matched in unclassified)
    )


def test_every_operation_overload_is_classified():
    overloads = _header_overloads()
    unclassified = sorted(overload for overload in overloads if overload not in ALLOWLIST)
    missing = sorted(key for key in ALLOWLIST if len(key) == 3 and key not in overloads)
    assert not missing, (
        "ALLOWLIST overload entries no longer present in headers (renamed/removed?):\n"
        + "\n".join(map(str, missing))
    )
    assert not unclassified, (
        "Unclassified caller-molecule operation OVERLOAD(s) - each std::string "
        "AND OEMolBase form must be classified 'ingestion'/'internal':\n"
        + "\n".join(f"{path}: {symbol}({param})" for path, symbol, param in unclassified)
    )


def _function_source(rel: str, func_name: str) -> str:
    """Return the source of a top-level Python function.

    The SWIG interface holds its Python in ``%pythoncode`` blocks, which do
    not parse as one module, so a function runs from its ``def`` line to the
    next line that starts in the first column.

    :param rel: File relative to the repository.
    :param func_name: The function's name.
    :returns: The function's text.
    """
    text = (REPO / rel).read_text(encoding="utf-8")
    match = re.search(rf"^def {re.escape(func_name)}\(.*?(?=^\S)", text, re.MULTILINE | re.DOTALL)
    assert match is not None, f"{rel}: {func_name} not found; update DESALTER_CALL_SITES"
    return match.group(0)


def _call_arguments(body: str, call: str) -> str | None:
    """Return the argument text of the first call to ``call`` in ``body``.

    :param body: Function source.
    :param call: The called name, such as ``generate_products``.
    :returns: The text between the call's parentheses, or ``None`` without a call.
    """
    match = re.search(rf"(?<![\w.]){re.escape(call)}\(", body)
    if match is None:
        return None
    depth, end = 1, match.end()
    while depth and end < len(body):
        depth += {"(": 1, ")": -1}.get(body[end], 0)
        end += 1
    return body[match.end() : end - 1]


def test_generate_source_call_sites_pass_desalter():
    missing = []
    for (rel, func_name), call in DESALTER_CALL_SITES.items():
        arguments = _call_arguments(_function_source(rel, func_name), call)
        assert arguments is not None, f"{rel}: {func_name} no longer calls {call}()"
        # The desalter is passed by keyword or by position, but always by name.
        if not re.search(r"\bdesalter\b", arguments):
            missing.append(f"{rel}: {func_name}: {call}(...) does not pass the desalter")
    assert not missing, (
        "Source-ingesting path(s) generate from a user molecule without threading "
        "the desalter:\n" + "\n".join(missing)
    )
