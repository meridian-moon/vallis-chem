"""Sphinx configuration for the vallis-chem documentation site."""

from __future__ import annotations

import importlib
import inspect
import os
import re
import shutil
import sys
import tomllib
from pathlib import Path
from typing import Any

from sphinx.application import Sphinx
from sphinx.errors import ConfigError
from sphinx.util import logging

logger = logging.getLogger(__name__)

# -- Paths ---------------------------------------------------------------------

SITE_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SITE_DIR.parents[1]

# -- Check for Doxygen ---------------------------------------------------------

DOXYGEN_AVAILABLE = shutil.which("doxygen") is not None

if not DOXYGEN_AVAILABLE:
    print("Doxygen not found: the C++ API pages are skipped.")
    print("Install it to build them, for example with: brew install doxygen")

# -- Project information -------------------------------------------------------

project = "vallis-chem"
author = "Scott Johnson"
copyright = "2026, Scott Johnson"
# vrzn keeps the version in pyproject.toml.
release = tomllib.loads((PROJECT_ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"][
    "version"
]
version = ".".join(release.split(".")[:2])

# -- General configuration -----------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx_autodoc_typehints",
    "sphinx.ext.viewcode",
    "sphinx.ext.autosummary",
]

exclude_patterns = ["_build", "_doxygen", "Thumbs.db", ".DS_Store"]

# -- Links to other projects ---------------------------------------------------

# Off by default, so that the site builds without a network.
if os.environ.get("VALLIS_DOCS_ONLINE") == "1":
    extensions.append("sphinx.ext.intersphinx")
    intersphinx_mapping = {
        "python": ("https://docs.python.org/3", None),
        "numpy": ("https://numpy.org/doc/stable/", None),
    }
    intersphinx_timeout = 10

# -- C++ API (Doxygen to Sphinx) -----------------------------------------------

if DOXYGEN_AVAILABLE:
    extensions += ["breathe", "exhale"]

    breathe_projects = {"vallis-chem": "_doxygen/xml"}
    breathe_default_project = "vallis-chem"

    exhale_args = {
        "containmentFolder": "./cpp-api",
        "rootFileName": "library_root.rst",
        "rootFileTitle": "C++ API Reference",
        "doxygenStripFromPath": "../../include",
        "createTreeView": True,
        "exhaleExecutesDoxygen": True,
        "exhaleDoxygenStdin": f"""
INPUT                = ../../include/vallis/chem
INPUT_FILTER         = "\\"{sys.executable}\\" \\"{SITE_DIR / "doxygen_filter.py"}\\""
# Headers in detail/ and names in detail namespaces are internal.
EXCLUDE_PATTERNS     = */detail/*
EXCLUDE_SYMBOLS      = *::detail *::detail::*
# The headers only forward-declare OpenEye's types.
EXCLUDE_SYMBOLS     += OEBio OEChem OESystem
# exhale writes a page for a nested type even when it is private;
# warn_private_type reports one that is missing here.
EXCLUDE_SYMBOLS     += *::Storage *::SourcePlan *::ExtEntry *::AnnotationAtoms
EXCLUDE_SYMBOLS     += *::DescriptorColumnBlock
EXCLUDE_SYMBOLS     += *::AnalysisCache *::BulkIdCounter *::TransformQuery::Entry
EXCLUDE_SYMBOLS     += *::ExperimentalUncertainty::Entry
# Function attributes, which the Sphinx C++ parser does not know.
PREDEFINED          += VALLIS_IO_HOT= VALLIS_IO_FLATTEN=
# The store library's export attribute, which Doxygen otherwise takes for a function.
PREDEFINED          += VALLIS_MMPA_STORE_EXPORT=
# Gives the std::hash specializations a scope to belong to.
BUILTIN_STL_SUPPORT  = YES
# Doxygen 1.18.0 crashes in about half of its runs with more than one thread.
NUM_PROC_THREADS     = 1
QUIET                = YES
""",
    }

# -- Python API ----------------------------------------------------------------

PYTHON_MODULES = [
    "io", "health", "select", "annotation", "fingerprint", "descriptor", "similarity",
    "distance", "cluster", "grid", "desalt", "geometry", "hierarchy", "mmpa",
]  # fmt: skip

# autodoc reads the built package, and without it every Python page would be empty.
try:
    for module_name in PYTHON_MODULES:
        importlib.import_module(f"vallis.chem.{module_name}")
except ImportError as error:
    raise ConfigError(
        f"cannot import vallis.chem ({error}). The Python pages come from the built package: "
        "build vallis-chem and install it into this environment first, as the README's "
        '"Install and build" section describes.'
    ) from error

# grid imports oegrid for its annotations only, and sphinx_autodoc_typehints does not
# recognize the private name under which it checks TYPE_CHECKING.
sys.modules["vallis.chem.grid"].oegrid = importlib.import_module("openeye.oegrid")  # type: ignore[attr-defined]

# io.maestro renames these classes of the extension, and autodoc documents a class only
# under its own name.
for class_name in ("ReaderConfig", "TagConverter", "WriterConfig"):
    getattr(importlib.import_module("vallis.chem.io.maestro"), class_name).__name__ = class_name

autoclass_content = "both"
autodoc_member_order = "bysource"
autodoc_typehints = "signature"
autodoc_preserve_defaults = True
autodoc_typehints_format = "short"
autodoc_default_options = {
    "show-inheritance": True,
    "special-members": "__getitem__, __iter__, __next__, __add__, __arrow_c_stream__",
    # SWIG gives every class this property.
    "exclude-members": "thisown",
}
# The other choice links to the source SWIG generates.
viewcode_follow_imported_members = False

# SWIG gives a class with several constructors the signature (*args). These are the
# forms it takes, by position only, with the parameter names of the C++ headers.
OVERLOADED_CONSTRUCTORS = {
    "io.maestro.ReaderConfig": [
        "()",
        "(tags, perception, /)",
        "(tags, perception, num_threads, /)",
        "(other, /)",
    ],
    "io.maestro.TagConverter": ["(tags=TAG_ALL, default_owner='user', /)"],
    "io.maestro.WriterConfig": ["()", "(tags, mode, default_owner='user', /)"],
    "health.AtomIntegrityAssessment": ["(options=AtomIntegrityOptions(), /)"],
    "health.ClashAssessment": ["(options=ClashOptions(), /)"],
    "health.LigandBondLengthAssessment": ["(options=LigandBondLengthOptions(), /)"],
    "health.LigandPlanarityAssessment": ["(options=LigandPlanarityOptions(), /)"],
    "select.Selection": ["()", "(other, /)"],
    "select.Selector": ["()", "(name, residue_number, chain, insert_code=' ', /)"],
    "grid.SymOp": ["()", "(rotation, translation, /)"],
    "grid.UnitCell": ["()", "(a, b, c, alpha, beta, gamma, /)"],
    "hierarchy.ResidueRenumbering": ["()", "(residues, /)"],
    "annotation.Annotation": ["()", "(kind, /)", "(other, /)"],
    "annotation.AnnotationSet": ["()", "(other, /)"],
    "annotation.SequenceMap": ["()", "(reference_id, chain, component, runs, residues, /)"],
    "fingerprint.Batch": ["()", "(spec, /)"],
    "fingerprint.SparseBatch": ["()", "(spec, /)"],
    "fingerprint.CountBatch": ["()", "(spec, /)"],
    "fingerprint.CountBatch64": ["()", "(spec, /)"],
    "fingerprint.Fingerprint": ["()", "(spec, /)", "(spec, words, /)"],
    "fingerprint.SparseFingerprint": ["()", "(spec, /)", "(spec, indices, /)"],
    "fingerprint.CountFingerprint": ["()", "(spec, /)", "(spec, indices, counts, /)"],
    "fingerprint.CountFingerprint64": ["()", "(spec, /)", "(spec, indices, counts, /)"],
    "fingerprint.BitEnvironment": ["()", "(atom_id, radius, /)"],
    "fingerprint.MappedFingerprint": ["()", "(fingerprint, mapping, /)"],
    "fingerprint.MappedSparseFingerprint": ["()", "(fingerprint, mapping, /)"],
    "fingerprint.MappedCountFingerprint": ["()", "(fingerprint, mapping, /)"],
    "fingerprint.MappedSparseCountFingerprint": ["()", "(fingerprint, mapping, /)"],
    "descriptor.RowBuilder": ["(schema, available_prerequisites=PREREQUISITE_ALL, /)"],
    "descriptor.SourceEntry": ["(source, /)", "(source, selection, /)"],
    "mmpa.DatabaseSummary": [
        "()",
        "(num_compounds, num_rules, num_pairs, num_rule_environments, "
        "num_rule_environment_statistics, /)",
        "(num_compounds, num_rules, num_pairs, num_rule_environments, "
        "num_rule_environment_statistics, num_series, num_series_members, series_source, /)",
        "(num_compounds, num_rules, num_pairs, num_rule_environments, "
        "num_rule_environment_statistics, num_series, num_series_members, "
        "num_series_variant_members, series_source, /)",
    ],
    "mmpa.MatchedPair": [
        "()",
        "(source_molecule_id, target_molecule_id, source_external_id, target_external_id, "
        "source_smiles, target_smiles, constant_smiles, source_variable_smiles, "
        "target_variable_smiles, cut_count, heavy_atom_delta, heavy_bond_delta, /)",
    ],
    "mmpa.Transform": ["()", "(transform_smiles, /)"],
    # Series has no default constructor, so its list has no (size) form.
    "mmpa.SeriesList": ["()", "(other, /)", "(size, value, /)"],
    "mmpa.GeneratedProduct": [
        "()",
        "(smiles, transform_smiles, evidence_count, /)",
        "(smiles, transform_smiles, evidence_count, statistics, known_product_ids, /)",
        "(smiles, transform_smiles, evidence_count, statistics, known_product_ids, aggregation, /)",
    ],
    "mmpa.QueryEnvironment": [
        "()",
        "(constant_smiles, variable_smiles, cut_count, radius, smarts, pseudo_smiles, "
        "parent_smarts, /)",
    ],
    "mmpa.RuleEnvironmentStatistics": [
        "()",
        "(rule_environment_id, property_name, from_smiles, to_smiles, radius, smarts, "
        "pseudo_smiles, parent_smarts, statistics, environment_smirks, /)",
    ],
}
# The other mmpa lists have the four constructors of std::vector.
OVERLOADED_CONSTRUCTORS.update(
    {
        f"mmpa.{name}": ["()", "(other, /)", "(size, /)", "(size, value, /)"]
        for name in (
            "GeneratedProductList", "MatchedPairList", "QueryEnvironmentList",
            "QueryEnvironmentMatchList", "RuleEnvironmentStatisticsList", "TransformList",
            "TransformStatisticsList",
        )
    }
)  # fmt: skip
VARIADIC = (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD)

# -- HTML output ---------------------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_theme_options = {"navigation_depth": 4}


def render_cpp_index(app: Sphinx, docname: str, source: list[str]) -> None:
    """Render ``cpp-api/index.rst`` as a template that knows whether Doxygen is available.

    :param app: The Sphinx application.
    :param docname: The document being read.
    :param source: A one-element list holding the document's text, changed in place.
    """
    if docname == "cpp-api/index":
        source[0] = app.builder.templates.render_string(
            source[0], {"doxygen_available": DOXYGEN_AVAILABLE}
        )


def repair_exhale_page(app: Sphinx, docname: str, source: list[str]) -> None:
    """Correct three things exhale gets wrong in the pages it writes.

    :param app: The Sphinx application.
    :param docname: The document being read.
    :param source: A one-element list holding the document's text, changed in place.
    """
    if not docname.startswith("cpp-api/"):
        return
    text = source[0]

    # exhale loses the parameters of functions in a named group and the extent of
    # array parameters, and breathe then finds no such function. The name alone is
    # enough unless it is overloaded, and then exhale puts the parameters in the title.
    if re.search(r"^(?:Template )?Function [^\s(]*::[^\s(]+$", text, re.MULTILINE):
        text = re.sub(r"^(\.\. doxygenfunction:: [^(\n]+)\(.*\)$", r"\1", text, flags=re.MULTILINE)

    # A nested type is documented in full on the page of its enclosing type; a second
    # copy here would declare it twice.
    if " is a nested type of :ref:" in text:
        text = re.sub(
            r"^\.\. doxygen(?:class|struct)::.*",
            "The page of the enclosing type documents its members.",
            text,
            flags=re.MULTILINE | re.DOTALL,
        )

    # exhale runs the words of a file's example code together, as reStructuredText.
    # The page's program listing has the example as it was written.
    if docname.startswith("cpp-api/file_"):
        text = re.sub(r"^#include<:ref:.*?(?=\n\n\n)", "", text, flags=re.MULTILINE | re.DOTALL)

    source[0] = text


def warn_private_type(app: Sphinx, docname: str, source: list[str]) -> None:
    """Warn about a page for a private nested type, so that the check fails.

    :param app: The Sphinx application.
    :param docname: The document being read.
    :param source: A one-element list holding the document's text.
    """
    # exhale names a type's page after the type's Doxygen XML file.
    xml = SITE_DIR / "_doxygen" / "xml" / f"{Path(docname).name}.xml"
    if (
        docname.startswith("cpp-api/")
        and xml.is_file()
        and re.search(r'<compounddef [^>]*prot="private"', xml.read_text(encoding="utf-8"))
    ):
        logger.warning("private type: add it to EXCLUDE_SYMBOLS in conf.py", location=docname)


def tidy_swig_docstring(
    app: Sphinx, what: str, name: str, obj: Any, options: Any, lines: list[str]
) -> None:
    """Put a docstring that SWIG made from a C++ comment into Python's terms.

    A module's own docstring is written for maintainers, so the page's text replaces it.

    :param app: The Sphinx application.
    :param what: The kind of object.
    :param name: Its full name.
    :param obj: The object.
    :param options: The options of the autodoc directive.
    :param lines: The docstring's lines, changed in place.
    """
    if what == "module":
        lines.clear()
        return
    # Only annotation.i and hierarchy.i give std::out_of_range an exception of its own.
    index_error_modules = ("vallis.chem.annotation.", "vallis.chem.hierarchy.")
    out_of_range = "IndexError" if name.startswith(index_error_modules) else "RuntimeError"
    # io.i has no clause for std::invalid_argument, so it raises RuntimeError.
    is_io = name.startswith("vallis.chem.io.")
    invalid_argument = "RuntimeError" if is_io else "ValueError"
    tidied: list[str] = []
    in_fields = False
    for line in lines:
        # SWIG names C++ types that Python callers never see.
        if re.match(r"\s*:r?type\b.*::", line):
            continue
        # The exceptions as the %exception blocks of swig/*.i convert them.
        line = line.replace("std::invalid_argument", invalid_argument)
        line = re.sub(r"\bSelectionError\b", "ValueError", line)
        # io's exceptions have the same names in Python.
        line = re.sub(r"^(\s*:raises )io::(\w+:)", r"\1\2", line)
        line = line.replace("std::out_of_range", out_of_range)
        line = re.sub(r"std::(?:runtime|overflow|logic)_error", "RuntimeError", line)
        line = re.sub(r"^(\s*):raises: (\w+):?", r"\1:raises \2:", line)
        # SWIG leaves out the blank line that must separate a field list from the text.
        is_field = re.match(r"\s*:(?:param|type|rtype|returns?|raises)\b", line) is not None
        if is_field and not in_fields and tidied and tidied[-1].strip():
            tidied.append("")
        in_fields = is_field or (in_fields and bool(line.strip()))
        tidied.append(line)
    lines[:] = tidied


def show_constructor_signature(
    app: Sphinx,
    what: str,
    name: str,
    obj: Any,
    options: Any,
    signature: str | None,
    return_annotation: str | None,
) -> tuple[str, str | None] | None:
    """Show how Python constructs a class, or no signature when it cannot.

    :param app: The Sphinx application.
    :param what: The kind of object.
    :param name: Its full name.
    :param obj: The object.
    :param options: The options of the autodoc directive.
    :param signature: The signature autodoc found.
    :param return_annotation: The return annotation autodoc found.
    :returns: The signature and return annotation to show, or None to keep them.
    """
    if what != "class" or not re.match(r"\(\*(args|values)\b", signature or ""):
        return None
    if signature == "(*args)":
        forms = OVERLOADED_CONSTRUCTORS.get(name.removeprefix("vallis.chem."))
        if forms is None:
            logger.warning("%s: add its constructors to OVERLOADED_CONSTRUCTORS in conf.py", name)
            return None
        # autodoc puts the class name before the first signature only.
        return f"\n   {name.rpartition('.')[2]}".join(forms), return_annotation

    # autodoc reads __new__ first, and that of the select predicates takes anything;
    # inspect finds the parameters of their __init__.
    found = inspect.signature(obj)
    parameters = [
        parameter.replace(annotation=inspect.Parameter.empty)
        for parameter in found.parameters.values()
    ]
    # SWIG gives a class that Python cannot construct an __init__(self, *args, **kwargs)
    # that always raises. An enum's own signature, (*values), says as little.
    if all(parameter.kind in VARIADIC for parameter in parameters):
        return "", return_annotation
    text = str(inspect.Signature(parameters))
    # A default that is a private sentinel object only means "not given".
    return re.sub(r"<object object at \w+>", "...", text), return_annotation


def show_public_bases(app: Sphinx, name: str, obj: Any, options: Any, bases: list[Any]) -> None:
    """Name the base classes of a class by their public names.

    :param app: The Sphinx application.
    :param name: The full name of the class.
    :param obj: The class.
    :param options: The options of the autodoc directive.
    :param bases: The base classes, changed in place.
    """
    module_name = name.rpartition(".")[0]
    public = vars(importlib.import_module(module_name))
    shown: list[Any] = []
    for base in bases:
        if base.__name__ in public.get("__all__", ()) and public[base.__name__] is base:
            shown.append(f":py:class:`{base.__name__}`")
        elif base.__module__.startswith("vallis.chem."):
            # A private helper or extension class: show what it derives from.
            shown.extend(base.__bases__)
        else:
            shown.append(base)
    bases[:] = shown


def setup(app: Sphinx) -> None:
    """Connect the event handlers above.

    :param app: The Sphinx application.
    """
    # Before sphinx_autodoc_typehints, whose handlers have the default priority of 500.
    app.connect("autodoc-process-docstring", tidy_swig_docstring, priority=400)
    app.connect("autodoc-process-bases", show_public_bases, priority=400)
    app.connect("autodoc-process-signature", show_constructor_signature, priority=400)
    app.connect("source-read", render_cpp_index)
    app.connect("source-read", repair_exhale_page)
    app.connect("source-read", warn_private_type)
