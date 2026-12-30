"""Which SWIG vector classes can be built with a size, read from the class itself."""

import re

# SWIG lists every constructor of a class when a call matches none of them, one
# per line. The sized one takes a single size_type, as in
# ``std::vector< T >::vector(std::vector< T >::size_type)``; T may hold commas
# (``std::pair< int,K >``), so the line is matched by its end. The other
# constructors end in ``const &)`` or ``()``.
_PROTOTYPES = "Possible C/C++ prototypes are:"
_SIZE_CONSTRUCTOR = re.compile(r"::vector\(.*::size_type\)$", re.MULTILINE)


def has_size_constructor(cls):
    """Return whether the SWIG vector class ``cls`` has the constructor ``cls(n)``.

    A vector of an element type without a default constructor
    (``%std_nodefconst_type``) has none: building ``n`` elements would need one.
    Asked of the class rather than listed by name, so a new such vector is
    found without editing a list.

    :param cls: A SWIG ``std::vector`` proxy class.
    :returns: ``True`` if SWIG wrapped ``vector(size_type)`` for ``cls``.
    :raises AssertionError: When ``cls`` does not report its constructors.
    """
    try:
        cls(None, None, None)
    except TypeError as error:
        message = str(error)
    else:
        raise AssertionError(f"{cls.__name__} accepted three arguments")
    assert _PROTOTYPES in message, message
    return _SIZE_CONSTRUCTOR.search(message) is not None
