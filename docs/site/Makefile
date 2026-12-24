# Minimal makefile for the Sphinx documentation.

# The checkout's virtual environment when it exists; PYTHON=... overrides it.
PYTHON       ?= $(or $(wildcard ../../.venv/bin/python),python3)
SPHINXOPTS   ?=
SPHINXBUILD  ?= $(PYTHON) -m sphinx
SOURCEDIR    = .
BUILDDIR     = _build

.PHONY: help clean clean-generated html check

help:
	@$(SPHINXBUILD) -M help "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS)

clean: clean-generated
	rm -rf "$(BUILDDIR)"

# cpp-api/index.rst is the one tracked file in the directory exhale writes to.
clean-generated:
	rm -rf "_doxygen"
	find cpp-api -mindepth 1 ! -path cpp-api/index.rst -delete

# Both start clean. Sphinx reports a page's warnings only when it reads the page,
# so an incremental check would pass over a page that failed the last one.
html: clean
	@$(SPHINXBUILD) -M html "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS)

check: clean
	@$(SPHINXBUILD) -M html "$(SOURCEDIR)" "$(BUILDDIR)" -W --keep-going $(SPHINXOPTS)
