"""The ``series``, ``series-rank``, ``series-similar`` and ``series-network`` commands."""

from __future__ import annotations

import argparse
import os
from collections.abc import Sequence
from typing import Any

from vallis.chem._mmpa import (
    NETWORK_EDGE_COLUMNS,
    NETWORK_NODE_COLUMNS,
    RANKING_EVIDENCE_COLUMNS,
    RANKING_ROW_COLUMNS,
    SIMILARITY_EVIDENCE_COLUMNS,
    SIMILARITY_ROW_COLUMNS,
)
from vallis.chem.mmpa import (
    SeriesSelection,
    find_similar_series,
    rank_next_substituents,
    series_network,
)
from vallis.chem.mmpa.cli._common import (
    _add_output_argument,
    _ensure_evidence_stream_is_not_shared,
    _ensure_reports_spare_database,
    _open_store_read_only,
    _open_text_input,
    _same_file,
    _write_tsv_output,
)

__all__ = ["add_parsers"]

SERIES_CLI_COLUMNS = [
    "series_id",
    "constant",
    "cut_count",
    "constant_num_heavies",
    "num_members",
    "rgroup",
    "rgroup_num_heavies",
    "compound_id",
    "enumeration_label",
]

_GUESSED_ROWS_HELP = (
    "Also read the guessed stereo-variant rows (enumeration_label constant-up or "
    "variable-up) as members."
)


def _parse_rgroup_options(values: Sequence[str] | None) -> list[tuple[str, float]]:
    """Return the ``(smiles, value)`` pairs of repeated ``--rgroup SMILES=VALUE`` flags.

    :param values: Raw flag values, or ``None`` when the flag was not given.
    :returns: List of ``(smiles, value)`` pairs in flag order.
    :raises ValueError: If an entry is not ``SMILES=VALUE`` with a numeric value.
    """
    rgroups = []
    for item in values or ():
        # An R-group SMILES cannot contain '=' at its end, so the last '=' is
        # the separator and a bond '=' inside the SMILES stays with the SMILES.
        smiles, separator, value = item.rpartition("=")
        if not separator or not smiles:
            raise ValueError(f"--rgroup expects SMILES=VALUE, got {item!r}")
        try:
            rgroups.append((smiles, float(value)))
        except ValueError:
            raise ValueError(f"--rgroup value is not a number: {item!r}") from None
    return rgroups


def _read_query_file(path: str) -> list[tuple[str, float]]:
    """Read a two-column TSV of R-group SMILES and values; blank and ``#`` lines are skipped.

    :param path: Query file path.
    :returns: List of ``(smiles, value)`` pairs in file order.
    :raises ValueError: If a line does not hold two columns or carries a
        non-numeric value below the single tolerated header line.
    """
    rgroups: list[tuple[str, float]] = []
    header_skipped = False
    with _open_text_input(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split("\t") if "\t" in stripped else stripped.split()
            if len(fields) != 2:
                raise ValueError(
                    f"{path}, line {line_number}: expected two columns (rgroup, value)"
                )
            try:
                value = float(fields[1])
            except ValueError:
                # Only the first non-blank, non-comment line may be a header such
                # as "rgroup value". A later non-numeric value is a typo, and
                # skipping it would silently run a shorter query than was asked
                # for, so it has to be reported.
                if not header_skipped and not rgroups:
                    header_skipped = True
                    continue
                raise ValueError(
                    f"{path}, line {line_number}: value is not a number: {fields[1]!r}"
                ) from None
            rgroups.append((fields[0], value))
    return rgroups


def _ensure_query_file_is_not_a_report(
    query_file: str | None, *report_paths: str | os.PathLike[str] | None
) -> None:
    """Refuse a query file that a report path would overwrite once the results are written.

    :param query_file: Query file path, or ``None`` when no query file is used.
    :param report_paths: Report paths the command would write.
    :raises ValueError: If a report path names the query file.
    """
    if query_file is None:
        return
    for path in report_paths:
        if path is None or str(path) == "-":
            continue
        if _same_file(query_file, path):
            raise ValueError(f"--query-file must differ from --output and --evidence: {query_file}")


def _ensure_two_reports(args: argparse.Namespace, second: str | None, flag: str) -> None:
    """Refuse a report pair that would overwrite the store, each other or share standard output.

    :param args: Parsed arguments carrying ``database`` and ``output``.
    :param second: The second table's path, or ``None`` when it is not written.
    :param flag: The second table's option, named in the messages.
    """
    _ensure_reports_spare_database(args.database, args.output, second)
    _ensure_evidence_stream_is_not_shared(args.output, second, flag=flag)


def _series_query_source(
    args: argparse.Namespace,
) -> tuple[int | None, list[tuple[str, float]] | None]:
    """Return ``(series_id, rgroups)`` from exactly one of the three query flags.

    :param args: Parsed arguments of ``series-rank`` or ``series-similar``.
    :returns: The stored series id, or the parsed ``(smiles, value)`` pairs.
    :raises ValueError: If none or more than one query flag was given.
    """
    sources = [args.series_id is not None, bool(args.rgroup), args.query_file is not None]
    if sum(sources) != 1:
        raise ValueError("exactly one of --series-id, --rgroup and --query-file is required")
    if args.series_id is not None:
        return args.series_id, None
    if args.rgroup:
        return None, _parse_rgroup_options(args.rgroup)
    return None, _read_query_file(args.query_file)


def _parse_support_ladder(text: str) -> tuple[int, ...]:
    """Return the ``--support-ladder`` levels as a tuple of integers.

    :param text: Comma-separated levels.
    :returns: Tuple of levels in the given order.
    :raises ValueError: If a level is not an integer.
    """
    try:
        return tuple(int(level) for level in text.split(","))
    except ValueError:
        raise ValueError(
            f"--support-ladder expects comma-separated integers, got {text!r}"
        ) from None


def _series_selection_from_args(args: argparse.Namespace) -> Any:
    """Return the :class:`vallis.chem.mmpa.SeriesSelection` of the selection flags.

    :param args: Parsed arguments carrying the selection bounds.
    :returns: Selection; an omitted bound stays unbounded.
    """
    return SeriesSelection(
        min_series_length=2 if args.min_length is None else args.min_length,
        max_variable_heavy_atoms=args.max_rgroup_heavies or 0,
        min_constant_heavy_atoms=args.min_constant_heavies or 0,
        cut_count=getattr(args, "cut_count", None) or 0,
        include_up_enumerated=bool(getattr(args, "include_up_enumerated", False)),
        # Only `series` defines --constant; the stored series are then selected
        # by it rather than read whole and filtered afterwards.
        constant=getattr(args, "constant", None) or "",
    )


def _add_series_selection_arguments(
    parser: argparse.ArgumentParser, *, with_cut_count: bool, include_help: str
) -> None:
    parser.add_argument(
        "--min-length",
        type=int,
        default=None,
        help="Minimum members a series keeps after the member filter (default 2).",
    )
    parser.add_argument(
        "--max-rgroup-heavies",
        type=int,
        default=None,
        help="Drop members whose R-group has more heavy atoms than this.",
    )
    parser.add_argument(
        "--min-constant-heavies",
        type=int,
        default=None,
        help="Drop series whose constant has fewer heavy atoms than this.",
    )
    if with_cut_count:
        parser.add_argument(
            "--cut-count", type=int, default=None, help="Keep only series of this cut count."
        )
    parser.add_argument("--include-up-enumerated", action="store_true", help=include_help)


def _add_environment_radius_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--environment-radius",
        type=int,
        default=None,
        help=(
            "Pool every series of one cut count whose constant shares its attachment "
            "environment at this radius (0 to 5) into one profile; omitted compares "
            "stored series."
        ),
    )


def _add_store_property_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--database", required=True, help="DuckDB database path.")
    parser.add_argument("--property", required=True, help="Stored property name.")


def _add_series_query_arguments(
    parser: argparse.ArgumentParser, *, with_candidate_exclusion: bool
) -> None:
    # Only a ranking reports candidates, so only its query inputs carry the rule
    # that the query's own members are excluded from them.
    exclusion = (
        " Members of the original query, including any shortening drops, are never candidates."
        if with_candidate_exclusion
        else ""
    )
    _add_store_property_arguments(parser)
    parser.add_argument(
        "--series-id",
        type=int,
        default=None,
        help="Stored series id to use as the query." + exclusion,
    )
    parser.add_argument(
        "--rgroup",
        action="append",
        default=None,
        metavar="SMILES=VALUE",
        help="Query R-group with its value; repeat for every member." + exclusion,
    )
    parser.add_argument(
        "--query-file",
        default=None,
        help="Two-column TSV of R-group SMILES and values." + exclusion,
    )
    _add_output_argument(parser, "TSV path for the evidence rows", flag="--evidence")
    _add_output_argument(parser)


def _series(args: argparse.Namespace) -> int:
    _ensure_reports_spare_database(args.database, args.output)
    store = _open_store_read_only(args.database)
    # The selection reads an empty constant as "any constant", but no series
    # has an empty constant, so `--constant ''` lists nothing.
    if args.constant == "":
        rows = []
    else:
        rows = store.get_series(_series_selection_from_args(args)).to_dicts()
    _write_tsv_output(rows, SERIES_CLI_COLUMNS, args.output)
    return 0


def _series_rank(args: argparse.Namespace) -> int:
    _ensure_two_reports(args, args.evidence, "--evidence")
    _ensure_query_file_is_not_a_report(args.query_file, args.output, args.evidence)
    series_id, rgroups = _series_query_source(args)
    store = _open_store_read_only(args.database)
    ranking = rank_next_substituents(
        store,
        args.property,
        args.direction,
        series_id=series_id,
        rgroups=rgroups,
        support_ladder=_parse_support_ladder(args.support_ladder),
        shorten=not args.no_shorten,
        min_query_length=args.min_query_length,
        selection=_series_selection_from_args(args),
        environment_radius=args.environment_radius,
        evidence=args.evidence is not None,
    )
    comment = (
        f"query_used={','.join(ranking.query_used)}\tdropped={','.join(ranking.dropped)}"
        f"\tsupport_level={ranking.support_level}\tmatched_series={ranking.matched_series}"
    )
    _write_tsv_output(ranking.to_dicts(), RANKING_ROW_COLUMNS, args.output, comment)
    if args.evidence is not None:
        _write_tsv_output(ranking.evidence.to_dicts(), RANKING_EVIDENCE_COLUMNS, args.evidence)
    return 0


def _series_similar(args: argparse.Namespace) -> int:
    _ensure_two_reports(args, args.evidence, "--evidence")
    _ensure_query_file_is_not_a_report(args.query_file, args.output, args.evidence)
    series_id, rgroups = _series_query_source(args)
    store = _open_store_read_only(args.database)
    similar = find_similar_series(
        store,
        args.property,
        series_id=series_id,
        rgroups=rgroups,
        min_overlap=args.min_overlap,
        measure=args.measure,
        top=args.top,
        selection=_series_selection_from_args(args),
        environment_radius=args.environment_radius,
        evidence=args.evidence is not None,
    )
    _write_tsv_output(similar.to_dicts(), SIMILARITY_ROW_COLUMNS, args.output)
    if args.evidence is not None:
        _write_tsv_output(similar.evidence.to_dicts(), SIMILARITY_EVIDENCE_COLUMNS, args.evidence)
    return 0


def _series_network(args: argparse.Namespace) -> int:
    _ensure_two_reports(args, args.nodes, "--nodes")
    store = _open_store_read_only(args.database)
    network = series_network(
        store,
        args.property,
        measure=args.measure,
        min_overlap=args.min_overlap,
        top=args.top,
        threshold=args.threshold,
        environment_radius=args.environment_radius,
        selection=_series_selection_from_args(args),
        threads=args.threads,
    )
    _write_tsv_output(network.to_dicts(), NETWORK_EDGE_COLUMNS, args.output)
    if args.nodes is not None:
        _write_tsv_output(network.nodes.to_dicts(), NETWORK_NODE_COLUMNS, args.nodes)
    return 0


def add_parsers(subparsers: Any) -> None:
    """Add the ``series``, ``series-rank``, ``series-similar`` and ``series-network`` subcommands.

    :param subparsers: The top-level parser's subparsers action.
    """
    series_parser = subparsers.add_parser(
        "series", help="List the matched molecular series of a persistent DuckDB store."
    )
    series_parser.add_argument("--database", required=True, help="DuckDB database path.")
    _add_series_selection_arguments(
        series_parser,
        with_cut_count=True,
        include_help=(
            "Also list the guessed stereo-variant rows (enumeration_label constant-up or "
            "variable-up)."
        ),
    )
    series_parser.add_argument(
        "--constant", default=None, help="Keep only the series of this constant SMILES."
    )
    _add_output_argument(series_parser)
    series_parser.set_defaults(func=_series)

    rank_parser = subparsers.add_parser(
        "series-rank", help="Rank candidate next substituents for a query series (Matsy)."
    )
    _add_series_query_arguments(rank_parser, with_candidate_exclusion=True)
    rank_parser.add_argument(
        "--direction",
        required=True,
        choices=["higher", "lower"],
        help="Which end of the property scale is better.",
    )
    rank_parser.add_argument(
        "--support-ladder",
        default="20,10,5",
        help="Comma-separated, strictly decreasing support levels.",
    )
    rank_parser.add_argument(
        "--no-shorten",
        action="store_true",
        help=(
            "Do not drop the least common query member when no candidate reaches the last level."
        ),
    )
    rank_parser.add_argument(
        "--min-query-length", type=int, default=3, help="Floor of the shortening (at least 2)."
    )
    _add_environment_radius_argument(rank_parser)
    _add_series_selection_arguments(
        rank_parser, with_cut_count=False, include_help=_GUESSED_ROWS_HELP
    )
    rank_parser.set_defaults(func=_series_rank)

    similar_parser = subparsers.add_parser(
        "series-similar", help="Find stored series whose shared R-groups order like the query's."
    )
    _add_series_query_arguments(similar_parser, with_candidate_exclusion=False)
    similar_parser.add_argument(
        "--min-overlap", type=int, default=3, help="Minimum shared valued R-groups (at least 2)."
    )
    similar_parser.add_argument(
        "--measure",
        choices=["spearman", "crmsd"],
        default="spearman",
        help="Sort by Spearman (descending) or centred RMSD (ascending).",
    )
    similar_parser.add_argument(
        "--top",
        type=int,
        default=None,
        help="Keep this many matches after sorting; 0 or omitted keeps every match.",
    )
    _add_environment_radius_argument(similar_parser)
    _add_series_selection_arguments(
        similar_parser, with_cut_count=False, include_help=_GUESSED_ROWS_HELP
    )
    similar_parser.set_defaults(func=_series_similar)

    network_parser = subparsers.add_parser(
        "series-network",
        help="Build the all-pairs similarity network of the stored series or pooled profiles.",
    )
    _add_store_property_arguments(network_parser)
    network_parser.add_argument(
        "--measure",
        choices=["spearman", "crmsd"],
        default="spearman",
        help=(
            "Rank each profile's neighbours by Spearman (descending) or centred RMSD (ascending)."
        ),
    )
    network_parser.add_argument(
        "--min-overlap", type=int, default=3, help="Minimum shared valued R-groups (at least 2)."
    )
    network_parser.add_argument(
        "--top",
        type=int,
        default=10,
        help="Neighbours each profile keeps before the undirected union (at least 1).",
    )
    network_parser.add_argument(
        "--threshold",
        type=float,
        default=None,
        help=(
            "Keep only pairs whose Spearman is at least this (spearman) or whose centred "
            "RMSD is at most this (crmsd)."
        ),
    )
    _add_environment_radius_argument(network_parser)
    network_parser.add_argument(
        "--threads", type=int, default=None, help="Scoring threads (default: every CPU)."
    )
    _add_output_argument(network_parser, "edge TSV path")
    _add_output_argument(
        network_parser,
        "node TSV path",
        flag="--nodes",
        standard_output="standard output when the edges go to a file",
    )
    _add_series_selection_arguments(
        network_parser, with_cut_count=True, include_help=_GUESSED_ROWS_HELP
    )
    network_parser.set_defaults(func=_series_network)
