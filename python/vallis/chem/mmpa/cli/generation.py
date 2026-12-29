"""The ``generate`` command: products of a source molecule, with or without property statistics."""

from __future__ import annotations

import argparse
from typing import Any

from vallis.chem.mmpa import (
    QueryOptions,
    generate_products,
    generate_products_from_rule_environments,
)
from vallis.chem.mmpa.cli._common import (
    _add_output_argument,
    _ensure_reports_spare_database,
    _open_store_read_only,
    _write_tsv_output,
)
from vallis.chem.mmpa.cli.building import (
    _add_analysis_arguments,
    _add_desalting_arguments,
    _build_analyzer,
    _resolve_desalter,
)
from vallis.chem.mmpa.cli.statistics import (
    SCORE_CHOICES,
    _add_aggregation_argument,
    _add_details_prefix_argument,
    _add_uncertainty_arguments,
    _compute_statistics,
    _ensure_persisted_report_outputs,
    _find_persisted_matches,
    _reject_persisted_analysis_options,
    _reject_stateless_details,
    _reject_uncertainty_flags,
    _require_file_inputs,
    _statistics_columns,
    _write_detail_reports,
)

__all__ = ["add_parsers"]

GENERATION_COLUMNS = [
    "smiles",
    "transform",
    "evidence_count",
    "property",
    "predicted_delta",
    "count",
    "std",
    "p_value",
]

PERSISTED_GENERATION_COLUMNS = [
    "smiles",
    "transform",
    "property",
    "aggregation",
    "predicted_delta",
    "evidence_count",
    "rule_environment_id",
    "count",
    "radius",
    "smarts",
    "pseudosmiles",
    "std",
    "p_value",
]

NO_PROPERTY_GENERATION_COLUMNS = [
    "smiles",
    "transform",
    "evidence_count",
]

# The selected rule environment's columns a persisted generation row carries.
_RULE_ENVIRONMENT_ROW_COLUMNS = (
    "property",
    "rule_environment_id",
    "count",
    "radius",
    "smarts",
    "pseudosmiles",
    "std",
    "p_value",
)


def _transforms_to_generate(transforms: Any, transform: str | None) -> Any:
    if transform is None:
        return transforms
    return [row for row in transforms if row.get_transform_smiles() == transform]


def _reject_persisted_generate_options(args: argparse.Namespace) -> None:
    for option, value in (
        ("--min-pairs", args.min_pairs),
        ("--score", args.score),
        ("--where", args.where),
    ):
        if value is not None:
            raise ValueError(f"generate {option} requires a database path")


def _reject_stateless_generate_options(args: argparse.Namespace) -> None:
    for option, value in (
        ("--smiles", args.smiles),
        ("--properties", args.properties),
        ("--id-column", args.id_column),
        ("--min-evidence", args.min_evidence),
    ):
        if value is not None:
            raise ValueError(f"generate {option} requires stateless inputs")


def _reject_no_property_generate_options(args: argparse.Namespace) -> None:
    for option, value in (
        ("--properties", args.properties),
        ("--property", args.property),
        ("--id-column", args.id_column),
        ("--min-pairs", args.min_pairs),
        ("--score", args.score),
        ("--where", args.where),
        ("--details-prefix", args.details_prefix),
    ):
        if value is not None:
            raise ValueError(f"generate {option} requires property reporting")


def _generate_no_properties(args: argparse.Namespace) -> int:
    _reject_uncertainty_flags(args, "generate")
    _reject_no_property_generate_options(args)
    min_evidence = 1 if args.min_evidence is None else args.min_evidence
    if args.database is not None:
        _reject_persisted_analysis_options(args, "generate")
        _ensure_reports_spare_database(args.database, args.output)
        # The store's pair set was chosen at build time, so read it whole
        # instead of re-applying the default bound.
        read_options = QueryOptions()
        read_options.set_max_variable_heavies(-1)
        transforms = _open_store_read_only(args.database).get_transforms(read_options)
        desalter = _resolve_desalter(args)
    else:
        if args.smiles is None:
            raise ValueError("generate requires a database path or stateless inputs: --smiles")
        analyzer = _build_analyzer(args, load_properties=False)
        transforms = analyzer.get_transforms()
        desalter = analyzer.get_desalter()

    products = generate_products(
        args.source,
        _transforms_to_generate(transforms, args.transform),
        min_evidence=min_evidence,
        skip_unsupported=not args.strict,
        desalter=desalter,
    )
    _write_tsv_output(products.to_dicts(), NO_PROPERTY_GENERATION_COLUMNS, args.output)
    return 0


def _generate_stateless(args: argparse.Namespace) -> int:
    _reject_persisted_generate_options(args)
    _reject_stateless_details(args, "generate")
    _require_file_inputs(args, "generate")
    if args.min_evidence is None:
        args.min_evidence = 1
    analyzer, transforms, statistics, uncertainty = _compute_statistics(args)
    products = generate_products(
        args.source,
        _transforms_to_generate(transforms, args.transform),
        min_evidence=args.min_evidence,
        skip_unsupported=not args.strict,
        statistics=statistics,
        aggregation=args.aggregation,
        desalter=analyzer.get_desalter(),
    )
    rows = []
    for product in products:
        row = product.to_dict()
        # A product's own dictionary leaves out the Kramer columns of its
        # statistics, which the uncertainty flags ask for.
        product_statistics = product.get_statistics()
        if product_statistics is not None and product_statistics.kramer is not None:
            row.update(product_statistics.kramer.to_dict())
        rows.append(row)
    columns = _statistics_columns(GENERATION_COLUMNS, uncertainty)
    _write_tsv_output(rows, columns, args.output)
    return 0


def _generate_persisted(args: argparse.Namespace) -> int:
    _reject_uncertainty_flags(args, "generate --database")
    _reject_persisted_analysis_options(args, "generate")
    _reject_stateless_generate_options(args)
    _ensure_persisted_report_outputs(args)
    if args.min_pairs is None:
        args.min_pairs = 1
    if args.score is None:
        args.score = "largest-radius"
    store, matches = _find_persisted_matches(args)
    products = generate_products_from_rule_environments(
        args.source,
        matches,
        store=store,
        min_evidence=args.min_pairs,
        skip_unsupported=not args.strict,
        desalter=_resolve_desalter(args),
    )
    matches_by_transform = {match.get_transform_smiles(): match for match in matches}
    aggregation = "avg" if args.aggregation == "mean" else args.aggregation
    rows = []
    for product in products:
        match = matches_by_transform[product.get_transform_smiles()].to_dict()
        row = product.to_dict()
        row.update({column: match[column] for column in _RULE_ENVIRONMENT_ROW_COLUMNS})
        row["aggregation"] = aggregation
        row["predicted_delta"] = product.predicted_delta(args.aggregation)
        rows.append(row)
    _write_tsv_output(rows, PERSISTED_GENERATION_COLUMNS, args.output)
    generated_transforms = {product.get_transform_smiles() for product in products}
    detail_matches = [
        match for match in matches if match.get_transform_smiles() in generated_transforms
    ]
    _write_detail_reports(store, detail_matches, args.property, args.details_prefix)
    return 0


def _generate(args: argparse.Namespace) -> int:
    if args.property is None:
        return _generate_no_properties(args)
    if args.database is not None:
        return _generate_persisted(args)
    return _generate_stateless(args)


def add_parsers(subparsers: Any) -> None:
    """Add the ``generate`` subcommand.

    :param subparsers: The top-level parser's subparsers action.
    """
    generate_parser = subparsers.add_parser(
        "generate",
        help="Generate products and annotate them with transform statistics.",
    )
    generate_parser.add_argument(
        "database",
        nargs="?",
        help="Optional DuckDB database path for persisted generation.",
    )
    _add_analysis_arguments(generate_parser, require_files=False, require_property=False)
    generate_parser.add_argument("--source", required=True, help="Source SMILES.")
    generate_parser.add_argument(
        "--transform",
        default=None,
        help="Optional transform SMILES to generate from.",
    )
    _add_aggregation_argument(generate_parser)
    generate_parser.add_argument(
        "--min-evidence",
        type=int,
        default=None,
        help="Minimum transform evidence count for stateless generation.",
    )
    generate_parser.add_argument(
        "--min-pairs",
        type=int,
        default=None,
        help="Minimum supporting pairs per rule environment for persisted generation.",
    )
    generate_parser.add_argument(
        "--score",
        choices=SCORE_CHOICES,
        default=None,
        help="Persisted rule-environment selection score.",
    )
    generate_parser.add_argument(
        "--where",
        default=None,
        help="Persisted rule-environment where expression.",
    )
    generate_parser.add_argument(
        "--strict",
        action="store_true",
        help="Fail on unsupported observed transforms.",
    )
    _add_output_argument(generate_parser)
    _add_details_prefix_argument(generate_parser)
    _add_desalting_arguments(generate_parser)
    _add_uncertainty_arguments(generate_parser)
    generate_parser.set_defaults(func=_generate)
