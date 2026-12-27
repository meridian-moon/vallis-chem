"""Loading molecules and properties from dataframe-like objects.

Neither pandas nor polars is imported: frames are recognised by shape (a
mapping of columns, ``iterrows()``, or ``iter_rows()`` with ``columns``), so
both work without being dependencies.
"""

from collections.abc import Mapping, Sequence

from vallis.chem._mmpa import Analyzer, LoadReport


def iter_dataframe_records(frame):
    """Yield one-based row numbers and row mappings from a dataframe-like object.

    :param frame: A mapping of columns, a pandas-like frame, a polars-like frame
        or an iterable of mappings.
    :returns: Iterator of ``(row_number, row_mapping)`` pairs.
    :raises TypeError: If the frame's shape is unsupported.
    :raises ValueError: If the columns of a mapping differ in length.
    """
    if isinstance(frame, Mapping):
        yield from _iter_mapping_of_columns(frame)
        return

    iterrows = getattr(frame, "iterrows", None)
    if callable(iterrows):
        for row_number, (_index, row) in enumerate(iterrows(), start=1):  # pyright: ignore[reportArgumentType]
            yield row_number, _row_to_mapping(row)
        return

    iter_rows = getattr(frame, "iter_rows", None)
    if callable(iter_rows):
        yield from _iter_polars_rows(frame, iter_rows)
        return

    try:
        iterator = iter(frame)
    except TypeError as exc:
        raise TypeError("unsupported dataframe-like object") from exc

    for row_number, row in enumerate(iterator, start=1):
        yield row_number, _row_to_mapping(row)


def load_rows(analyzer, rows, coerce_row):
    """Add rows to an analyzer one at a time, recording each that fails.

    Every Python row loader goes through here, so each records its rows the
    same way: a row whose molecule or any property fails is rejected whole,
    in the returned report and in :meth:`Analyzer.get_load_report`, and the
    rows after it still load. An error raised by ``rows`` itself propagates.

    :param analyzer: The :class:`Analyzer` to add to.
    :param rows: Iterable of ``(row_number, row)`` pairs.
    :param coerce_row: Turns a row into ``(molecule, id, properties)``, where
        ``properties`` are ``(name, value)`` pairs; raises to reject the row.
    :returns: A :class:`LoadReport` of this call's rows.
    """
    report = LoadReport()
    for row_number, row in rows:
        try:
            molecule, molecule_id, properties = coerce_row(row)
            accepted_id = analyzer.add_molecule(molecule, molecule_id)
            for property_name, value in properties:
                analyzer.add_property(accepted_id, property_name, value)
        except Exception as exc:  # noqa: BLE001 - one bad row is recorded, never aborts the load
            message = str(exc)
            report.record_rejected(row_number, message)
            analyzer.record_load_rejection(row_number, message)
            continue

        report.record_accepted(accepted_id, analyzer.get_stripped_names(accepted_id))
    return report


def coerce_molecule_row(row):
    """Split an :meth:`Analyzer.add_molecules` row for :func:`load_rows`.

    :param row: A SMILES string or molecule, a ``(molecule, id)`` sequence or a
        mapping with ``smiles`` and an optional ``id``.
    :returns: ``(molecule, id, ())``; the ID is ``None`` when the row has none.
    :raises TypeError: If a sequence row is empty or not indexable.
    """
    if isinstance(row, str):
        return row, None, ()
    get = getattr(row, "get", None)
    if callable(get):
        return row["smiles"], get("id"), ()
    try:
        molecule = row[0]
    except (TypeError, IndexError) as exc:
        raise TypeError("molecule rows must contain a molecule") from exc
    try:
        return molecule, row[1], ()
    except IndexError:
        return molecule, None, ()


def load_dataframe_rows(analyzer, frame, smiles_column, id_column, property_columns):
    """Add the rows of a dataframe-like object to an analyzer.

    Rows load as :func:`load_rows` loads them, except that an error raised by
    the frame itself ends the load and is recorded at the row it would have
    produced, as oemmpa did.

    :param analyzer: The :class:`Analyzer` to add to.
    :param frame: Dataframe-like source; see :func:`iter_dataframe_records`.
    :param smiles_column: Column of SMILES.
    :param id_column: Column of external IDs, or ``None`` to generate them.
    :param property_columns: Columns of numeric properties, or ``None``.
    :returns: A :class:`LoadReport` of the rows.
    """
    property_columns = list(property_columns or ())

    def coerce_row(row):
        if isinstance(row, Exception):
            raise row
        return _coerce_dataframe_row(row, smiles_column, id_column, property_columns)

    return load_rows(analyzer, _records_then_frame_error(frame), coerce_row)


def analyze_dataframe(
    frame,
    *,
    smiles,
    id=None,
    properties=None,
    method="fragmentation",
    ring_perception="consulted",
    threads=None,
):
    """Analyze the molecules and properties of a dataframe-like object.

    :param frame: Dataframe-like source; see :func:`iter_dataframe_records`.
    :param smiles: Column of SMILES.
    :param id: Column of external IDs, or ``None`` to generate them.
    :param properties: Columns of numeric properties.
    :param method: Analysis method; see :class:`Analyzer`.
    :param ring_perception: ``"consulted"`` (the default) or ``"strict"``; see
        :meth:`Analyzer.set_ring_perception_policy`.
    :param threads: Worker count, or ``None`` to read
        ``VALLIS_MMPA_ANALYZE_THREADS`` (else one).
    :returns: The analysed :class:`Analyzer`. Rows that failed to load are not
        in it; :meth:`Analyzer.get_load_report` lists the accepted and the
        rejected rows, as oemmpa's ``AnalysisResult.load_report`` did.
    """
    analyzer = Analyzer(method)
    analyzer.set_ring_perception_policy(ring_perception)
    load_dataframe_rows(analyzer, frame, smiles, id, properties)
    return analyzer.analyze(threads)


analyze = analyze_dataframe


def _records_then_frame_error(frame):
    """Yield the frame's records, then the error that ended them, if any.

    The error comes as the row value at the row number it would have had, so
    :func:`load_rows` records it like any rejected row and the load stops.
    """
    next_row = 1
    try:
        for row_number, row in iter_dataframe_records(frame):
            next_row = row_number + 1
            yield row_number, row
    except Exception as exc:  # noqa: BLE001 - a failing frame ends the load as a recorded row
        yield next_row, exc


def _coerce_dataframe_row(row, smiles_column, id_column, property_columns):
    try:
        molecule = row[smiles_column]
    except KeyError as exc:
        raise KeyError(f"missing smiles column: {smiles_column}") from exc

    molecule_id = None
    if id_column is not None:
        try:
            molecule_id = row[id_column]
        except KeyError as exc:
            raise KeyError(f"missing id column: {id_column}") from exc
        if molecule_id is None or str(molecule_id) == "":
            raise ValueError(f"id column {id_column!r} must not be blank")

    properties = []
    for property_name in property_columns:
        property_key = str(property_name)
        if not property_key:
            raise ValueError("property column name must not be blank")
        try:
            property_value = row[property_name]
        except KeyError as exc:
            raise KeyError(f"missing property column: {property_name}") from exc
        try:
            properties.append((property_key, float(property_value)))
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{property_name}: {exc}") from exc

    return molecule, molecule_id, properties


def _iter_mapping_of_columns(frame):
    columns = list(frame)
    if not columns:
        return

    values_by_column = {column: _column_values(frame[column]) for column in columns}
    row_count = len(values_by_column[columns[0]])
    for column in columns[1:]:
        if len(values_by_column[column]) != row_count:
            raise ValueError("mapping columns must have the same length")

    for index in range(row_count):
        yield index + 1, {column: values_by_column[column][index] for column in columns}


def _iter_polars_rows(frame, iter_rows):
    columns = list(getattr(frame, "columns", ()))
    if not columns:
        raise TypeError("polars-like frames must expose columns")

    try:
        iterator = iter_rows(named=True)
    except TypeError:
        iterator = iter_rows()

    for row_number, row in enumerate(iterator, start=1):
        if isinstance(row, Mapping):
            yield row_number, dict(row)
        else:
            yield row_number, _sequence_to_mapping(row, columns)


def _row_to_mapping(row):
    if isinstance(row, Mapping):
        return dict(row)

    to_dict = getattr(row, "to_dict", None)
    if callable(to_dict):
        return dict(to_dict())  # pyright: ignore[reportCallIssue, reportArgumentType]

    if isinstance(row, Sequence) and not isinstance(row, (str, bytes, bytearray)):
        raise TypeError("sequence rows require dataframe columns")

    raise TypeError(f"unsupported dataframe row type: {type(row).__name__}")


def _sequence_to_mapping(row, columns):
    if isinstance(row, (str, bytes, bytearray)):
        raise TypeError("string rows are not valid dataframe records")
    values = list(row)
    if len(values) != len(columns):
        raise ValueError("row length does not match dataframe columns")
    return dict(zip(columns, values, strict=True))


def _column_values(values):
    if isinstance(values, (str, bytes, bytearray)):
        raise TypeError("mapping columns must be non-string sequences")
    if isinstance(values, Sequence):
        return values
    try:
        return list(values)
    except TypeError as exc:
        raise TypeError("mapping columns must be iterable") from exc
