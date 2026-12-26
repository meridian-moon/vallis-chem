C++ API
=======

The public headers of vallis-chem, under ``include/vallis/chem``. Each module
has an umbrella header, such as ``vallis/chem/io.h``, and a namespace, such as
``vallis::chem::io``. Headers in ``detail/`` directories and names in
``detail`` namespaces are internal and are not listed here.

.. conf.py renders this page as a template, because Sphinx warns about a
   toctree entry that does not exist even inside an ``only`` block.

{% if doxygen_available %}
.. toctree::
   :maxdepth: 2

   library_root
{% else %}
.. note::

   This copy of the site was built without Doxygen, so the C++ pages were
   skipped.
{% endif %}
