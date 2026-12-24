"""Sphinx configuration for the vallis-chem documentation site."""

from __future__ import annotations

import os
import re
import shutil
import sys
import tomllib
from pathlib import Path

from sphinx.application import Sphinx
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
    "sphinx.ext.napoleon",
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
# Function attributes, which the Sphinx C++ parser does not know.
PREDEFINED          += VALLIS_IO_HOT= VALLIS_IO_FLATTEN=
# Gives the std::hash specializations a scope to belong to.
BUILTIN_STL_SUPPORT  = YES
# Every include of a header runs the filter again, one at a time by default.
NUM_PROC_THREADS     = 0
QUIET                = YES
""",
    }

# -- Python API ----------------------------------------------------------------

autodoc_member_order = "bysource"
autodoc_typehints = "description"
autodoc_typehints_format = "short"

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
    """Correct two things exhale gets wrong in the pages it writes.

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


def setup(app: Sphinx) -> None:
    """Connect the event handlers above.

    :param app: The Sphinx application.
    """
    app.connect("source-read", render_cpp_index)
    app.connect("source-read", repair_exhale_page)
    app.connect("source-read", warn_private_type)
