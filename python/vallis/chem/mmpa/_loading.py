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


def load_dataframe_rows(analyzer, frame, smiles_column, id_column, property_columns):
    """Add the rows of a dataframe-like object to an analyzer.

    A row whose molecule or any property fails is rejected whole and recorded;
    the rows after it still load. An error raised by the frame itself ends the
    load and is recorded at the row it would have produced.

    :param analyzer: The :class:`Analyzer` to add to.
    :param frame: Dataframe-like source; see :func:`iter_dataframe_records`.
    :param smiles_column: Column of SMILES.
    :param id_column: Column of external IDs, or ``None`` to generate them.
    :param property_columns: Columns of numeric properties, or ``None``.
    :returns: A :class:`LoadReport` of the rows.
    """
    report = LoadReport()
    property_columns = list(property_columns or ())

    rows = iter(iter_dataframe_records(frame))
    next_row = 1
    while True:
        try:
            row_number, row = next(rows)
        except StopIteration:
            break
        except Exception as exc:  # noqa: BLE001 - a failing frame ends the load as a recorded row
            report.record_rejected(next_row, str(exc))
            break

        next_row = row_number + 1
        try:
            molecule, molecule_id, properties = _coerce_dataframe_row(
                row, smiles_column, id_column, property_columns
            )
            accepted_id = analyzer.add_molecule(molecule, molecule_id)
            for property_name, value in properties:
                analyzer.add_property(accepted_id, property_name, value)
        except Exception as exc:  # noqa: BLE001 - one bad row is recorded, never aborts the load
            report.record_rejected(row_number, str(exc))
            continue

        report.record_accepted(accepted_id, analyzer.get_stripped_names(accepted_id))
    return report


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
        in it; :meth:`Analyzer.get_load_report` lists the accepted ones.
    """
    analyzer = Analyzer(method)
    analyzer.set_ring_perception_policy(ring_perception)
    load_dataframe_rows(analyzer, frame, smiles, id, properties)
    return analyzer.analyze(threads)


analyze = analyze_dataframe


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
