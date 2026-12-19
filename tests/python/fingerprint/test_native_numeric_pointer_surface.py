"""Guard the native numeric comparison surface exposed to Python.

SWIG converts Python ``None`` to a null pointer for a ``const double*``
parameter, and ``pdist_numeric`` / ``cdist_numeric`` dereference their values
pointer inside the kernel, so an exported pointer form would be a segfault
reachable from pure Python. The descriptor and similarity interfaces declare
their Python surface by hand and leave the pointer forms out; these tests lock
that in. The similarity address forms the package needs are private
(underscore) names, because a raw output address bypasses every guard.
"""

POINTER_FORMS = (
    "pdist_numeric",
    "pdist_numeric_into",
    "cdist_numeric",
    "cdist_numeric_into",
)

ADDRESS_FORMS = (
    "_pdist_numeric_into_address",
    "_cdist_numeric_into_address",
    "column_statistics_address",
    "covariance_matrix_address",
    "inverse_covariance_matrix_address",
)


def _native_modules():
    """Return the extensions that wrap the descriptor statistics and numeric distances."""
    from vallis.chem import _descriptor, _similarity

    return (_descriptor, _similarity)


def _exported(name: str) -> bool:
    return any(hasattr(module, name) for module in _native_modules())


def test_raw_pointer_numeric_forms_are_not_exported():
    exported = [
        name for form in POINTER_FORMS for name in (form, f"_{form}") if _exported(name)
    ]
    assert exported == [], f"raw-pointer numeric forms reachable from Python: {exported}"


def test_address_forms_are_still_exported():
    missing = [name for name in ADDRESS_FORMS if not _exported(name)]
    assert missing == [], f"address forms missing from the native modules: {missing}"


def test_batch_statistics_overloads_survive_the_ignores():
    # The pointer overloads of these three are null-safe, so they are deliberately NOT ignored;
    # a name-level ignore would take the descriptor.Batch overloads with them.
    for name in ("column_statistics", "covariance_matrix", "inverse_covariance_matrix"):
        assert _exported(name), f"{name} disappeared from the native modules"
