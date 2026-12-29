"""The ``build``, ``rgroup2smarts`` and ``list`` commands, and the analyzer wiring they share.

``refresh-stats``, ``predict`` and ``generate`` build their analyzer here too,
so the input, method and desalting options are defined once.
"""

from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, TextIO

from vallis.chem.mmpa import (
    Analyzer,
    DuckDBStore,
    QueryOptions,
    StorageError,
    read_rgroup_file,
    rgroups_to_recursive_smarts,
)
from vallis.chem.mmpa.cli._common import (
    _UNSET,
    _add_output_argument,
    _ensure_report_output_is_not_database,
    _format_row_error_summary,
    _nonnegative_float,
    _nonnegative_int,
    _open_store_read_only,
    _open_text_input,
    _open_text_output,
    _optional_nonnegative_int,
    _positive_variable_ratio,
    _variable_ratio,
    _write_tsv_output,
)

__all__ = ["add_parsers"]

LIST_COLUMNS = ["metric", "value"]

LIST_METRICS = [
    "compounds",
    "rules",
    "pairs",
    "rule_environments",
    "rule_environment_statistics",
    "series",
    "series_members",
    "series_variant_members",
    "series_source",
]

ID_COLUMN_CANDIDATES = ("id", "ID", "Name", "name")

# How much of a property file the dialect sniffer reads, as oemmpa did.
_DIALECT_SAMPLE_CHARACTERS = 4096


def _add_input_arguments(
    parser: argparse.ArgumentParser,
    *,
    require_files: bool = True,
    require_properties: bool = True,
    require_property: bool = True,
) -> None:
    parser.add_argument(
        "--smiles",
        required=require_files,
        help="Whitespace SMILES file.",
    )
    parser.add_argument(
        "--properties",
        required=require_files and require_properties,
        help="Property CSV file.",
    )
    parser.add_argument(
        "--property",
        required=require_property,
        help="Property column to use.",
    )
    parser.add_argument(
        "--id-column",
        default=None,
        help="Property CSV molecule ID column. Defaults to id/ID/Name/name.",
    )
    parser.add_argument(
        "--cut-rgroup",
        action="append",
        dest="cut_rgroups",
        default=None,
        help="R-group SMILES used to derive cut SMARTS. May be repeated.",
    )
    parser.add_argument(
        "--cut-rgroup-file",
        default=None,
        help="File containing R-group SMILES used to derive cut SMARTS.",
    )


def _add_method_arguments(parser: argparse.ArgumentParser) -> None:
    """Add analyzer method selection arguments to a subparser.

    These arguments control which pair-enumeration method is used and
    method-specific configuration knobs.
    """
    parser.add_argument(
        "--method",
        choices=["fragmentation", "dmcss", "oemedchem", "wizepairz"],
        default=None,
        help="Analysis method to use (default: fragmentation).",
    )
    parser.add_argument(
        "--mcs-identity-fraction",
        type=float,
        default=None,
        help="Wizepairz MCS identity fraction threshold (default 0.90).",
    )
    parser.add_argument(
        "--max-environment-radius",
        type=int,
        default=None,
        help="Wizepairz maximum environment radius (default 4, valid range [1, 5]).",
    )
    parser.add_argument(
        "--ring-perception",
        choices=["consulted", "strict"],
        default=None,
        help=(
            "How molecules RDKit's ring perception would refuse are treated. "
            "consulted (default) skips one only where the stereo cleanup consults "
            "the ported search and it fails; strict validates every molecule's ring "
            "topology first and skips the ones RDKit would refuse, in every method."
        ),
    )


def _add_desalting_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the salt/solvent-removal flag group to a molecule-ingesting parser.

    ``--no-desalt`` and ``--salt-file`` are mutually exclusive at the argparse
    level. ``--strip-solvents``/``--solvent-file``/``--aggressive`` compose with
    ``--salt-file`` but not with ``--no-desalt``; argparse cannot express that
    partial exclusion, so :func:`_configure_desalting` rejects those
    ``--no-desalt`` combinations.
    """
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--no-desalt",
        action="store_true",
        help="Disable salt/solvent removal (ingest molecules unchanged).",
    )
    group.add_argument(
        "--salt-file",
        default=None,
        help=(
            "Replace the compiled-in salt patterns with a SMARTS file. Switches "
            "to file mode: --strip-solvents then requires --solvent-file."
        ),
    )
    parser.add_argument(
        "--strip-solvents",
        action="store_true",
        help="Additionally strip the opt-in solvent/water set.",
    )
    parser.add_argument(
        "--solvent-file",
        default=None,
        help=(
            "Add a solvent SMARTS file (implies --strip-solvents). Requires "
            "--salt-file, since the compiled-in salts cannot mix with a file."
        ),
    )
    parser.add_argument(
        "--aggressive",
        action="store_true",
        help=(
            "Desalt single-component inputs too (a lone salt-former is otherwise "
            "kept, since functional desalting only removes a counterion)."
        ),
    )


def _add_analysis_arguments(
    parser: argparse.ArgumentParser, *, require_files: bool = True, **input_options: bool
) -> None:
    """Add the input and method options of a command that builds an analyzer.

    Callers add the desalting options themselves, later, because oemmpa's help
    lists them after options that differ per command.

    :param parser: Subcommand parser.
    :param require_files: Whether ``--smiles`` (and ``--properties``) are required.
    :param input_options: ``require_properties`` and ``require_property``, as
        :func:`_add_input_arguments` takes them.
    """
    _add_input_arguments(parser, require_files=require_files, **input_options)
    _add_method_arguments(parser)


def _configure_fragmentation(analyzer: Any, args: argparse.Namespace) -> None:
    cut_rgroups = getattr(args, "cut_rgroups", None)
    cut_rgroup_file = getattr(args, "cut_rgroup_file", None)

    kwargs: dict[str, Any] = {}
    if cut_rgroups is not None:
        kwargs["cut_rgroups"] = cut_rgroups
    if cut_rgroup_file is not None:
        kwargs["cut_rgroup_file"] = cut_rgroup_file

    # The size guards exist on `build` only; the other commands' namespaces
    # lack them and leave the analyzer's guards alone. On `build`, _UNSET is
    # the argparse default and resolves to MMPDB's 100 and 10, and None
    # ('none') clears the bound.
    if hasattr(args, "max_heavies"):
        kwargs["max_heavy_atoms"] = 100 if args.max_heavies is _UNSET else args.max_heavies
    if hasattr(args, "max_rotatable_bonds"):
        max_rotatable_bonds = args.max_rotatable_bonds
        kwargs["max_rotatable_bonds"] = 10 if max_rotatable_bonds is _UNSET else max_rotatable_bonds

    if not kwargs:
        return

    try:
        analyzer.configure_fragmentation(**kwargs)
    except FileNotFoundError as exc:
        raise ValueError(f"missing cut R-group file: {cut_rgroup_file}") from exc


def _configure_desalting(analyzer: Any, args: argparse.Namespace) -> Any:
    """Apply the desalting CLI flags to an :class:`Analyzer`.

    Absent flags leave the analyzer's default (desalting on, salts only). The
    flag combinations the analyzer would refuse are refused here first, so the
    message names the command-line flags rather than the keywords.

    :returns: ``analyzer``.
    :raises ValueError: When ``--no-desalt`` is combined with another desalting
        flag, or the pattern files do not combine; :func:`main` surfaces it as
        a usage error (exit code 2).
    """
    no_desalt = getattr(args, "no_desalt", False)
    strip_solvents = getattr(args, "strip_solvents", False)
    salt_file = getattr(args, "salt_file", None)
    solvent_file = getattr(args, "solvent_file", None)
    aggressive = getattr(args, "aggressive", False)
    if no_desalt:
        if strip_solvents or salt_file is not None or solvent_file is not None or aggressive:
            raise ValueError(
                "--no-desalt cannot be combined with --strip-solvents/"
                "--salt-file/--solvent-file/--aggressive"
            )
        analyzer.configure_desalting(enabled=False)
        return analyzer
    if salt_file is None and solvent_file is not None:
        raise ValueError(
            "--solvent-file requires --salt-file: the bundled salt patterns "
            "cannot be combined with a custom solvent file"
        )
    if salt_file is not None and strip_solvents and solvent_file is None:
        raise ValueError(
            "--strip-solvents with a custom --salt-file requires --solvent-file: "
            "the bundled solvent patterns are unavailable in file mode"
        )
    analyzer.configure_desalting(
        enabled=True,
        strip_solvents=strip_solvents,
        salt_file=salt_file,
        solvent_file=solvent_file,
        aggressive=aggressive,
    )
    return analyzer


def _resolve_desalter(args: argparse.Namespace) -> Any:
    """The desalter the desalting CLI flags configure, for a command without an analyzer.

    :returns: A :class:`vallis.chem.desalt.Desalter`, or ``None`` when
        desalting is disabled.
    :raises ValueError: On the flag conflicts :func:`_configure_desalting` refuses.
    """
    return _configure_desalting(Analyzer(), args).get_desalter()


def _validate_property_file_pair(args: argparse.Namespace, command: str) -> bool:
    has_properties = args.properties is not None
    has_property = args.property is not None
    if has_properties == has_property:
        return has_properties
    raise ValueError(f"{command} requires both --properties and --property when loading properties")


def _configure_wizepairz(analyzer: Any, args: argparse.Namespace) -> None:
    identity_fraction = getattr(args, "mcs_identity_fraction", None)
    max_environment_radius = getattr(args, "max_environment_radius", None)
    if identity_fraction is None and max_environment_radius is None:
        return
    analyzer.configure_wizepairz(
        identity_fraction=identity_fraction,
        max_environment_radius=max_environment_radius,
    )


def _configure_ring_perception(analyzer: Any, args: argparse.Namespace) -> None:
    # Every method takes the policy, so unlike the wizepairz and fragmentation
    # helpers this one is not gated on --method.
    ring_perception = getattr(args, "ring_perception", None)
    if ring_perception is not None:
        analyzer.set_ring_perception_policy(ring_perception)


def _reject_fragmentation_only_flags(args: argparse.Namespace) -> None:
    """Reject fragmentation-only flags that no pass of this run would read.

    With an MCS method (wizepairz/dmcss/oemedchem) these flags configure only
    the auxiliary series pass, so they must not be silently ignored when that
    pass is off. ``build`` defines ``--series`` and its message names it as
    the alternative; refresh-stats, predict and generate do not define it, so
    their message names ``--method fragmentation`` alone.
    """
    alternative = " or --series" if hasattr(args, "series") else ""
    for option, value in (
        ("--cut-rgroup", getattr(args, "cut_rgroups", None)),
        ("--cut-rgroup-file", getattr(args, "cut_rgroup_file", None)),
    ):
        if value is not None:
            raise ValueError(f"{option} requires --method fragmentation{alternative}")

    # The size guards default to _UNSET, so only an explicit value is refused.
    if getattr(args, "max_heavies", _UNSET) is not _UNSET:
        raise ValueError(f"--max-heavies requires --method fragmentation{alternative}")
    if getattr(args, "max_rotatable_bonds", _UNSET) is not _UNSET:
        raise ValueError(f"--max-rotatable-bonds requires --method fragmentation{alternative}")


def _property_csv_dialect(sample: str) -> Any:
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t")
    except csv.Error:
        lines = sample.splitlines()
        if lines and "\t" in lines[0]:
            return csv.excel_tab
        return csv.excel


def _resolve_id_column(fieldnames: Sequence[str], requested_id_column: str | None) -> str:
    if requested_id_column is not None:
        if requested_id_column not in fieldnames:
            raise ValueError(f"missing id column: {requested_id_column}")
        return requested_id_column

    for candidate in ID_COLUMN_CANDIDATES:
        if candidate in fieldnames:
            return candidate

    candidates = ", ".join(ID_COLUMN_CANDIDATES)
    raise ValueError(f"missing id column: expected one of {candidates}")


def _is_plain_comma_csv(path: Path, dialect: Any) -> bool:
    """Whether the C++ property reader can read `path` as it is.

    The reader takes uncompressed, comma-separated files quoted with ``"``;
    anything else is rewritten in that form first.
    """
    return (
        path.suffix != ".gz"
        and dialect.delimiter == ","
        and dialect.quotechar == '"'
        and dialect.escapechar is None
    )


def _write_comma_csv(header: Sequence[str], rows: Iterable[Sequence[str]], stream: TextIO) -> None:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(header)
    # A blank line is written back blank rather than dropped, so the line
    # numbers the reader reports stay those of the caller's file.
    writer.writerows(rows)


def _load_properties(analyzer: Any, path: str, id_column: str | None, property_name: str) -> None:
    """Load one property column through the C++ CSV reader.

    The reader takes comma-separated text only, so a tab-separated or
    otherwise sniffed dialect and a ``.gz`` file are rewritten as a temporary
    comma-separated file first. The header is checked here, with oemmpa's
    messages, before the reader sees it.

    Every row is read before failing: valid rows are applied, and the rejected
    ones are reported together so one pass shows everything to fix.

    :raises ValueError: For a missing header or column, or rejected rows.
    """
    source = Path(path)
    # utf-8-sig drops a byte order mark, as the C++ reader does, so the first
    # header name is compared without it.
    with _open_text_input(source, encoding="utf-8-sig") as handle:
        dialect = _property_csv_dialect(handle.read(_DIALECT_SAMPLE_CHARACTERS))
        handle.seek(0)
        reader = csv.reader(handle, dialect)
        header = next(reader, None)
        if not header:
            raise ValueError(f"property file has no header: {path}")
        # The C++ reader trims every field, the header included.
        fieldnames = [name.strip() for name in header]
        resolved_id_column = _resolve_id_column(fieldnames, id_column)
        if property_name not in fieldnames:
            raise ValueError(f"missing property column: {property_name}")

        with tempfile.TemporaryDirectory(prefix="mol_mmpa_properties.") as directory:
            csv_path = source
            if not _is_plain_comma_csv(source, dialect):
                csv_path = Path(directory) / "properties.csv"
                with csv_path.open("w", encoding="utf-8", newline="") as converted:
                    _write_comma_csv(fieldnames, reader, converted)
            try:
                report = analyzer.add_properties_from_csv_file(
                    str(csv_path), resolved_id_column, [property_name]
                )
            except StorageError as exc:
                raise ValueError(str(exc)) from exc

    errors = [f"row {error.row}: {error.message}" for error in report.get_errors()]
    if errors:
        raise ValueError(_format_row_error_summary(path, errors))


def _build_analyzer(args: argparse.Namespace, *, load_properties: bool | None = None) -> Any:
    method = getattr(args, "method", None) or "fragmentation"
    identity_fraction = getattr(args, "mcs_identity_fraction", None)
    max_environment_radius = getattr(args, "max_environment_radius", None)
    if (
        identity_fraction is not None or max_environment_radius is not None
    ) and method != "wizepairz":
        raise ValueError(
            "--mcs-identity-fraction/--max-environment-radius require --method wizepairz"
        )
    series = bool(getattr(args, "series", False))
    # The fragmentation-only flags configure the auxiliary series pass of an
    # MCS build, so --series is what makes them meaningful for an MCS method.
    configures_fragmentation = method == "fragmentation" or series
    if not configures_fragmentation:
        _reject_fragmentation_only_flags(args)
    analyzer = Analyzer(method=method, series=True if series else None)
    if configures_fragmentation:
        _configure_fragmentation(analyzer, args)
    if method == "wizepairz":
        _configure_wizepairz(analyzer, args)
    _configure_desalting(analyzer, args)
    _configure_ring_perception(analyzer, args)
    molecule_report = analyzer.add_molecules_from_smiles_file(args.smiles)
    if molecule_report.get_rejected_count():
        first_error = molecule_report.get_errors()[0]
        raise ValueError(f"failed to load molecule row {first_error.row}: {first_error.message}")
    if load_properties is None:
        load_properties = _validate_property_file_pair(args, "build")
    if load_properties:
        _load_properties(analyzer, args.properties, args.id_column, args.property)
    analyzer.analyze()
    return analyzer


def _validate_build_index_options(args: argparse.Namespace) -> None:
    for name in ("heavies", "ratio"):
        smallest = getattr(args, f"min_variable_{name}")
        largest = getattr(args, f"max_variable_{name}")
        if smallest is not None and largest is not None and smallest > largest:
            raise ValueError(
                f"min-variable-{name} must be less than or equal to max-variable-{name}"
            )


def _build_query_options(args: argparse.Namespace) -> Any:
    _validate_build_index_options(args)
    options = QueryOptions()
    options.set_symmetric(bool(args.symmetric))
    if args.max_heavies_transf is not None:
        options.set_max_heavy_atom_change(args.max_heavies_transf)
    if args.max_frac_trans is not None:
        options.set_max_relative_heavy_atom_change(args.max_frac_trans)
    # Every analysis method applies the variable-fragment bounds. 'none' parses
    # to None, which has to be pushed as -1 because the default bound is 10.
    options.set_max_variable_heavies(
        -1 if args.max_variable_heavies is None else args.max_variable_heavies
    )
    if args.min_variable_heavies is not None:
        options.set_min_variable_heavies(args.min_variable_heavies)
    if args.max_variable_ratio is not None:
        options.set_max_variable_ratio(args.max_variable_ratio)
    if args.min_variable_ratio is not None:
        options.set_min_variable_ratio(args.min_variable_ratio)
    return options


def _build_store(args: argparse.Namespace) -> int:
    output_path = Path(args.output)
    if output_path.is_dir():
        raise ValueError(f"output path is a directory: {output_path}")
    if output_path.exists() and not args.force:
        raise ValueError(f"output already exists: {output_path}")

    with tempfile.TemporaryDirectory(
        prefix=f".{output_path.name}.",
        suffix=".tmp",
        dir=output_path.parent,
    ) as temporary_directory:
        temporary_path = Path(temporary_directory) / output_path.name
        analyzer = _build_analyzer(args)
        # Build beside the target so force replacement never destroys a valid
        # store unless the replacement has been fully written.
        DuckDBStore(temporary_path).save_analyzer(
            analyzer, query_options=_build_query_options(args)
        )
        temporary_path.replace(output_path)
    return 0


def _read_rgroups_from_stream(stream: TextIO, source_name: str) -> list[str]:
    rgroups = []
    for line_number, line in enumerate(stream, start=1):
        if line[:1] in "\r\v\t ":
            raise ValueError(
                f"expected SMILES at start of line at {source_name}, line {line_number}"
            )
        terms = line.split(None, 1)
        if not terms:
            raise ValueError(f"no SMILES found at {source_name}, line {line_number}")
        rgroups.append(terms[0])

    if not rgroups:
        raise ValueError(f"Cannot make a SMARTS: no SMILES strings found in {source_name}")
    return rgroups


def _rgroup2smarts(args: argparse.Namespace) -> int:
    if args.input is not None and args.rgroups:
        raise ValueError(
            "rgroup2smarts accepts either positional R-group SMILES or --input, not both"
        )

    if args.input is None:
        if not args.rgroups:
            raise ValueError("rgroup2smarts requires R-group SMILES or --input")
        rgroups = args.rgroups
    elif args.input == "-":
        rgroups = _read_rgroups_from_stream(sys.stdin, "<stdin>")
    else:
        try:
            rgroups = read_rgroup_file(args.input)
        except FileNotFoundError as exc:
            raise ValueError(f"missing R-group file: {args.input}") from exc

    smarts = rgroups_to_recursive_smarts(rgroups)
    with _open_text_output(args.output) as stream:
        stream.write(f"{smarts}\n")
    return 0


def _list_store(args: argparse.Namespace) -> int:
    _ensure_report_output_is_not_database(args.database, args.output)
    store = _open_store_read_only(args.database)
    summary = store.get_summary(recount=args.recount).to_dict()
    rows = [{"metric": metric, "value": str(summary[metric])} for metric in LIST_METRICS]
    _write_tsv_output(rows, LIST_COLUMNS, args.output)
    return 0


def add_parsers(subparsers: Any) -> None:
    """Add the ``build``, ``rgroup2smarts`` and ``list`` subcommands.

    :param subparsers: The top-level parser's subparsers action.
    """
    build_parser = subparsers.add_parser(
        "build",
        help="Build a persistent DuckDB analysis store.",
    )
    _add_analysis_arguments(build_parser, require_properties=False, require_property=False)
    build_parser.add_argument(
        "--output",
        required=True,
        help="Output DuckDB database path.",
    )
    build_parser.add_argument(
        "--force",
        action="store_true",
        help="Replace an existing output file.",
    )
    build_parser.add_argument(
        "--symmetric",
        action="store_true",
        help="Persist both transform orientations instead of the MMPDB-compatible one.",
    )
    build_parser.add_argument(
        "--max-heavies",
        type=_optional_nonnegative_int,
        default=_UNSET,
        help=(
            "Maximum molecule heavy atoms to fragment (MMPDB default 100); use 'none' for no limit."
        ),
    )
    build_parser.add_argument(
        "--max-rotatable-bonds",
        type=_optional_nonnegative_int,
        default=_UNSET,
        help="Maximum rotatable bonds to fragment (MMPDB default 10); use 'none' for no limit.",
    )
    build_parser.add_argument(
        "--min-variable-heavies",
        type=_nonnegative_int,
        default=None,
        help="Minimum variable-fragment heavy atoms; applied by every method.",
    )
    build_parser.add_argument(
        "--max-variable-heavies",
        type=_optional_nonnegative_int,
        default=10,
        help=(
            "Maximum variable-fragment heavy atoms (MMPDB default 10), applied by "
            "every method; use 'none' for no limit."
        ),
    )
    build_parser.add_argument(
        "--min-variable-ratio",
        type=_positive_variable_ratio,
        default=None,
        help="Minimum variable-fragment heavy-atom ratio; applied by every method.",
    )
    build_parser.add_argument(
        "--max-variable-ratio",
        type=_variable_ratio,
        default=None,
        help="Maximum variable-fragment heavy-atom ratio; applied by every method.",
    )
    build_parser.add_argument(
        "--max-heavies-transf",
        type=_nonnegative_int,
        default=None,
        help="Maximum absolute heavy-atom change for persisted pairs.",
    )
    build_parser.add_argument(
        "--max-frac-trans",
        type=_nonnegative_float,
        default=None,
        help="Maximum relative heavy-atom change for persisted pairs.",
    )
    build_parser.add_argument(
        "--series",
        action="store_true",
        help=(
            "Also enumerate matched molecular series for an MCS method, through an "
            "auxiliary fragmentation pass the fragmentation flags configure; the "
            "fragmentation method always enumerates them."
        ),
    )
    _add_desalting_arguments(build_parser)
    build_parser.set_defaults(func=_build_store)

    rgroup_parser = subparsers.add_parser(
        "rgroup2smarts",
        help="Convert MMPDB-style R-group SMILES to recursive cut SMARTS.",
    )
    rgroup_parser.add_argument(
        "rgroups",
        nargs="*",
        help="R-group SMILES containing one wildcard atom.",
    )
    rgroup_parser.add_argument(
        "--input",
        default=None,
        help="R-group file path, or '-' to read from standard input.",
    )
    _add_output_argument(rgroup_parser, "output path")
    rgroup_parser.set_defaults(func=_rgroup2smarts)

    list_parser = subparsers.add_parser(
        "list",
        aliases=["summary"],
        help="List summary metrics from a persistent DuckDB store.",
    )
    list_parser.add_argument("database", help="DuckDB database path.")
    list_parser.add_argument(
        "--recount",
        action="store_true",
        help="Recount rows directly from persisted tables.",
    )
    _add_output_argument(list_parser)
    list_parser.set_defaults(func=_list_store)
