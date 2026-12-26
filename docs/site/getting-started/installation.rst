Installation
============

From PyPI
---------

PyPI has wheels for Python 3.11 and newer on Linux (x86_64, aarch64), macOS
(arm64) and Windows (x86_64). OpenEye publishes the ``openeye-toolkits``
dependency only on its own package index, so install it from that index first,
then install vallis-chem from PyPI:

.. code-block:: bash

   pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
   pip install vallis-chem

``--upgrade`` replaces an older ``openeye-toolkits`` already in the
environment. The OpenEye Toolkits need a licence to run.

pyarrow is optional. Batches and tables are Arrow streams, which pyarrow 14 or
newer and polars read directly.

From source
-----------

A source build needs:

- the OpenEye C++ SDK, for its headers; the libraries come from the
  ``openeye-toolkits`` Python wheel
- CMake 3.26 or newer
- Boost headers, for the Maestro reader and writer; no Boost library is linked
- SWIG 4.4.1 or newer
- Python 3.11 or newer
- patchelf, on Linux
- network access for the first build, which downloads Apache Arrow C++ and
  compiles it as a static library; this takes several minutes

Create a virtual environment in the checkout:

.. code-block:: bash

   uv venv --python 3.12
   uv pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
   uv pip install numpy click rich rich-click pytest
   uv pip install pyarrow polars rdkit scipy scikit-learn   # optional, for the tests

Write a ``CMakeUserPresets.json`` that inherits the ``debug`` or ``release``
preset and names the OpenEye SDK and the environment's interpreter. Git ignores
this file.

.. code-block:: json

   {
       "version": 6,
       "configurePresets": [
           {
               "name": "local",
               "inherits": "debug",
               "cacheVariables": {
                   "OPENEYE_ROOT": "/path/to/openeye/toolkits",
                   "Python3_EXECUTABLE": "${sourceDir}/.venv/bin/python"
               }
           }
       ],
       "buildPresets": [
           { "name": "local", "configurePreset": "local" }
       ]
   }

Configure and build, then install the Python package. The build writes the
extensions into ``python/vallis/chem/``, so it has to come first.

.. code-block:: bash

   cmake --preset local
   cmake --build --preset local
   uv pip install --config-settings editable_mode=compat -e python/

Run the tests:

.. code-block:: bash

   ctest --test-dir build/debug --output-on-failure
   .venv/bin/python -m pytest tests/python -q

The `README <https://github.com/meridian-moon/vallis-chem#readme>`_ lists the
CMake options and explains how to link another C++ library against vallis-chem.

This documentation
------------------

The Python pages come from the built package, so build and install it first, as
above.

.. code-block:: bash

   uv pip install -r docs/site/requirements.txt
   make -C docs/site html

The pages are written to ``docs/site/_build/html``. The C++ pages need
`Doxygen <https://www.doxygen.nl/>`_ on ``PATH`` and are skipped without it.
