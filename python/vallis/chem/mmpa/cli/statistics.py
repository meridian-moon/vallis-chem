"""The ``refresh-stats`` and ``predict`` commands, and the statistics and store reads they share.

``generate`` annotates its products with the same statistics and reads a
prebuilt store through the same rule-environment selection.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any

from vallis.chem.mmpa import (
    KRAMER_FIELDS,
    ExperimentalUncertainty,
    RuleSelection,
    compute_transform_statistics,
    find_transform_environments,
    predict_rule_environment_delta,
    predict_transform_delta,
)
from vallis.chem.mmpa.cli._common import (
    _UNSET,
    _add_output_argument,
    _ensure_reports_spare_database,
    _open_store_read_only,
    _open_text_input,
    _write_tsv_output,
)
from vallis.chem.mmpa.cli.building import (
    _add_analysis_arguments,
    _add_desalting_arguments,
    _build_analyzer,
)

__all__ = ["add_parsers"]

STAT_COLUMNS = [
    "transform",
    "property",
    "count",
    "avg",
    "std",
    "kurtosis",
    "skewness",
    "min",
    "q1",
    "median",
    "q3",
    "max",
    "paired_t",
    "p_value",
]

PREDICTION_COLUMNS = [
    "transform",
    "property",
    "aggregation",
    "predicted_delta",
    "count",
    "std",
    "p_value",
]

PERSISTED_PREDICTION_COLUMNS = [
    "rule_environment_id",
    "transform",
    "property",
    "aggregation",
    "predicted_delta",
    "predicted_value",
    "count",
    "radius",
    "smarts",
    "pseudosmiles",
    "std",
    "p_value",
]

DETAIL_RULE_COLUMNS = [
    "rule_environment_id",
    "transform",
    "property",
    "radius",
    "smarts",
    "pseudosmiles",
    "parent_smarts",
    "count",
    "avg",
    "std",
    "kurtosis",
    "skewness",
    "min",
    "q1",
    "median",
    "q3",
    "max",
    "paired_t",
    "p_value",
]

DETAIL_PAIR_COLUMNS = [
    "rule_environment_id",
    "transform",
    "property",
    "property_delta",
    "source_id",
    "target_id",
    "constant",
    "source_variable",
    "target_variable",
    "cut_count",
    "heavy_atom_delta",
    "heavy_bond_delta",
]

KRAMER_COLUMNS = list(KRAMER_FIELDS)

SCORE_CHOICES = ["largest-radius", "smallest-radius", "largest-count", "smallest-count"]

AGGREGATION_CHOICES = ["avg", "mean", "median"]


def _add_uncertainty_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--sigma-exp",
        action="append",
        default=None,
        metavar="PROP=VALUE",
        help="Experimental uncertainty as PROP=VALUE (repeatable) or a bare "
        "VALUE applied to --property. Enables Kramer statistics.",
    )
    parser.add_argument(
        "--replicate-measurements",
        default=None,
        help="Long-format table (CSV/TSV) of replicate measurements with "
        "columns compound_id, property, value. Estimates sigma_exp.",
    )
    parser.add_argument(
        "--confidence",
        type=float,
        default=_UNSET,
        help="Two-sided confidence level (default 0.95).",
    )
    parser.add_argument(
        "--alternative",
        default=_UNSET,
        choices=["two-sided", "greater", "less"],
        help="Significance alternative (default two-sided).",
    )
    parser.add_argument(
        "--fdr",
        default=_UNSET,
        choices=["bh"],
        help="Multiple-testing correction over noise_p_value.",
    )
    parser.add_argument(
        "--fdr-scope",
        default=_UNSET,
        choices=["property", "global"],
        help="BH family scope (default property).",
    )


def _add_aggregation_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--aggregation",
        default="avg",
        choices=AGGREGATION_CHOICES,
        help="Statistic used as the predicted delta.",
    )


def _add_details_prefix_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--details-prefix",
        default=None,
        help="Write persisted detail reports using PREFIX.rules.tsv and PREFIX.pairs.tsv.",
    )


def _read_replicate_measurements(path: str) -> list[dict[str, str]]:
    delimiter = "\t" if str(path).endswith((".tsv", ".tsv.gz")) else ","
    with _open_text_input(path) as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def _parse_sigma_specs(specs: list[str], args: argparse.Namespace) -> dict[str, float]:
    overrides = {}
    for spec in specs:
        if "=" in spec:
            named_property, _, value = spec.partition("=")
            overrides[named_property.strip()] = float(value)
        else:
            command_property = getattr(args, "property", None)
            if command_property is None:
                raise ValueError("--sigma-exp VALUE (without PROP=) requires --property")
            overrides[command_property] = float(spec)
    return overrides


def _build_uncertainty(args: argparse.Namespace) -> Any:
    sigma_specs = getattr(args, "sigma_exp", None)
    replicate_path = getattr(args, "replicate_measurements", None)
    if not sigma_specs and replicate_path is None:
        return None

    # Explicit values win over estimates, so they are parsed first and their
    # properties left out of the estimate.
    overrides = _parse_sigma_specs(sigma_specs, args) if sigma_specs else {}

    uncertainty = None
    if replicate_path is not None:
        command_property = getattr(args, "property", None)
        rows = [
            row
            for row in _read_replicate_measurements(replicate_path)
            if (command_property is None or row.get("property") == command_property)
            and row.get("property") not in overrides
        ]
        if rows:
            uncertainty = ExperimentalUncertainty.from_measurements(rows)
        elif command_property is not None and str(command_property) not in overrides:
            raise ValueError(
                f"--replicate-measurements {replicate_path} contained no usable "
                f"replicate rows for property {command_property!r}; ensure the file has "
                f"columns compound_id, property, value and includes that property, "
                f"or pass --sigma-exp {command_property}=VALUE"
            )

    if overrides:
        if uncertainty is None:
            uncertainty = ExperimentalUncertainty.from_sigma(overrides)
        else:
            uncertainty = uncertainty.with_sigma(overrides)
    return uncertainty


def _resolve_uncertainty_options(args: argparse.Namespace) -> tuple[Any, dict[str, Any]]:
    uncertainty = _build_uncertainty(args)
    confidence = getattr(args, "confidence", _UNSET)
    alternative = getattr(args, "alternative", _UNSET)
    fdr = getattr(args, "fdr", _UNSET)
    fdr_scope = getattr(args, "fdr_scope", _UNSET)
    if uncertainty is None:
        for name, value in (
            ("--confidence", confidence),
            ("--alternative", alternative),
            ("--fdr", fdr),
            ("--fdr-scope", fdr_scope),
        ):
            if value is not _UNSET:
                raise ValueError(f"{name} requires --sigma-exp or --replicate-measurements")
        return None, {}
    options = {
        "confidence": 0.95 if confidence is _UNSET else confidence,
        "alternative": "two-sided" if alternative is _UNSET else alternative,
        "fdr": None if fdr is _UNSET else fdr,
        "fdr_scope": "property" if fdr_scope is _UNSET else fdr_scope,
    }
    return uncertainty, options


def _reject_uncertainty_flags(args: argparse.Namespace, command: str) -> None:
    if getattr(args, "sigma_exp", None) or getattr(args, "replicate_measurements", None):
        raise ValueError(
            f"{command} does not support experimental-uncertainty flags; "
            "annotate persisted statistics via the Python API instead"
        )
    for name in ("confidence", "alternative", "fdr", "fdr_scope"):
        if getattr(args, name, _UNSET) is not _UNSET:
            flag = "--" + name.replace("_", "-")
            raise ValueError(f"{command} does not support {flag}")


def _statistics_columns(columns: list[str], uncertainty: Any) -> list[str]:
    """The report columns, with the Kramer columns when an uncertainty is given."""
    return columns if uncertainty is None else columns + KRAMER_COLUMNS


def _compute_statistics(args: argparse.Namespace) -> tuple[Any, Any, Any, Any]:
    """Build the stateless analyzer and the transform statistics of ``--property``.

    :returns: ``(analyzer, transforms, statistics, uncertainty)``. The
        transforms are returned because reading them again would repeat the
        whole enumeration.
    """
    uncertainty, options = _resolve_uncertainty_options(args)
    analyzer = _build_analyzer(args, load_properties=True)
    transforms = analyzer.get_transforms()
    statistics = compute_transform_statistics(
        transforms,
        args.property,
        min_count=args.min_evidence,
        uncertainty=uncertainty,
        **options,
    )
    return analyzer, transforms, statistics, uncertainty


def _refresh_stats(args: argparse.Namespace) -> int:
    _, _, statistics, uncertainty = _compute_statistics(args)
    columns = _statistics_columns(STAT_COLUMNS, uncertainty)
    _write_tsv_output(statistics.to_dicts(), columns, args.output)
    return 0


def _require_file_inputs(args: argparse.Namespace, command: str) -> None:
    missing = [
        option
        for option, value in (("--smiles", args.smiles), ("--properties", args.properties))
        if value is None
    ]
    if missing:
        raise ValueError(
            f"{command} requires a database path or stateless inputs: " + ", ".join(missing)
        )


def _reject_persisted_analysis_options(args: argparse.Namespace, command: str) -> None:
    """Reject the analysis flags a prebuilt store makes meaningless.

    The cut configuration, the analysis method and its settings are fixed when
    the store is built, so they must not be silently ignored when reading one.
    """
    for option, value in (
        ("--cut-rgroup", getattr(args, "cut_rgroups", None)),
        ("--cut-rgroup-file", getattr(args, "cut_rgroup_file", None)),
    ):
        if value is not None:
            raise ValueError(
                f"{command} {option} requires stateless inputs or build-time configuration"
            )
    for option, value in (
        ("--mcs-identity-fraction", getattr(args, "mcs_identity_fraction", None)),
        ("--max-environment-radius", getattr(args, "max_environment_radius", None)),
        ("--ring-perception", getattr(args, "ring_perception", None)),
        ("--method", getattr(args, "method", None)),
    ):
        if value is not None:
            raise ValueError(
                f"{command} {option} does not apply when reading a prebuilt store; "
                "the method is fixed at build time"
            )


def _reject_stateless_details(args: argparse.Namespace, command: str) -> None:
    if getattr(args, "details_prefix", None) is not None:
        raise ValueError(f"{command} detail reports require a database path")


def _detail_paths(prefix: str | None) -> tuple[Path | None, Path | None]:
    if prefix is None:
        return None, None
    prefix_path = Path(prefix)
    return (
        prefix_path.with_name(f"{prefix_path.name}.rules.tsv"),
        prefix_path.with_name(f"{prefix_path.name}.pairs.tsv"),
    )


def _ensure_persisted_report_outputs(args: argparse.Namespace) -> None:
    _ensure_reports_spare_database(args.database, args.output, *_detail_paths(args.details_prefix))


def _rule_selection_filters(args: argparse.Namespace) -> dict[str, Any]:
    """The :class:`RuleSelection` fields of the persisted selection flags."""
    return {
        "property_name": args.property,
        "min_pairs": args.min_pairs,
        "where": args.where,
        "score": args.score,
        "aggregation": args.aggregation,
    }


def _find_persisted_matches(args: argparse.Namespace) -> tuple[Any, Any]:
    """Open the store and select the best rule environment of each matching transform.

    :returns: ``(store, matches)``.
    """
    store = _open_store_read_only(args.database)
    matches = find_transform_environments(
        store, getattr(args, "transform", None), **_rule_selection_filters(args)
    )
    return store, matches


def _write_detail_reports(store: Any, matches: Any, property_name: str, prefix: str | None) -> None:
    rules_path, pairs_path = _detail_paths(prefix)
    if rules_path is None or pairs_path is None:
        return
    _write_tsv_output((match.to_dict() for match in matches), DETAIL_RULE_COLUMNS, rules_path)
    pair_rows = []
    for match in matches:
        rule_environment_id = match.get_rule_environment_id()
        for pair in store.get_pairs_for_rule_environment(rule_environment_id):
            if not pair.has_property(property_name):
                continue
            row = pair.to_dict()
            row["rule_environment_id"] = rule_environment_id
            row["property"] = property_name
            row["property_delta"] = pair.property_delta(property_name)
            pair_rows.append(row)
    _write_tsv_output(pair_rows, DETAIL_PAIR_COLUMNS, pairs_path)


def _predict_stateless(args: argparse.Namespace) -> int:
    _reject_stateless_details(args, "predict")
    _require_file_inputs(args, "predict")
    _, _, statistics, uncertainty = _compute_statistics(args)
    try:
        prediction = predict_transform_delta(
            statistics, args.transform, aggregation=args.aggregation
        )
    except KeyError:
        raise ValueError(
            f"no transform statistics found for transform: {args.transform} "
            "(stateless commands bound variable fragments at 10 heavy atoms; "
            "a transform with a larger variable fragment is not enumerated)"
        ) from None
    columns = _statistics_columns(PREDICTION_COLUMNS, uncertainty)
    _write_tsv_output([prediction.to_dict()], columns, args.output)
    return 0


def _predict_persisted(args: argparse.Namespace) -> int:
    _reject_uncertainty_flags(args, "predict --database")
    _reject_persisted_analysis_options(args, "predict")
    _ensure_persisted_report_outputs(args)
    store, matches = _find_persisted_matches(args)
    if not matches:
        raise ValueError(f"no rule environment found for transform: {args.transform}")
    prediction = predict_rule_environment_delta(
        matches, args.transform, RuleSelection(**_rule_selection_filters(args))
    )
    _write_tsv_output([prediction.to_dict()], PERSISTED_PREDICTION_COLUMNS, args.output)
    _write_detail_reports(store, matches[:1], args.property, args.details_prefix)
    return 0


def _predict(args: argparse.Namespace) -> int:
    if args.database is not None:
        return _predict_persisted(args)
    return _predict_stateless(args)


def add_parsers(subparsers: Any) -> None:
    """Add the ``refresh-stats`` and ``predict`` subcommands.

    :param subparsers: The top-level parser's subparsers action.
    """
    stats_parser = subparsers.add_parser(
        "refresh-stats",
        aliases=["stats"],
        help="Compute transform statistics from molecules and properties.",
    )
    _add_analysis_arguments(stats_parser)
    stats_parser.add_argument(
        "--min-evidence",
        type=int,
        default=1,
        help="Minimum property-bearing pairs per transform.",
    )
    _add_output_argument(stats_parser)
    _add_desalting_arguments(stats_parser)
    _add_uncertainty_arguments(stats_parser)
    stats_parser.set_defaults(func=_refresh_stats)

    predict_parser = subparsers.add_parser(
        "predict",
        help="Predict a property delta for one transform.",
    )
    predict_parser.add_argument(
        "database",
        nargs="?",
        help="Optional DuckDB database path for persisted prediction.",
    )
    _add_analysis_arguments(predict_parser, require_files=False)
    predict_parser.add_argument("--transform", required=True, help="Transform SMILES.")
    _add_aggregation_argument(predict_parser)
    predict_parser.add_argument(
        "--min-evidence",
        type=int,
        default=1,
        help="Minimum property-bearing pairs per transform.",
    )
    predict_parser.add_argument(
        "--min-pairs",
        type=int,
        default=1,
        help="Minimum persisted rule-environment pair count.",
    )
    predict_parser.add_argument(
        "--score",
        choices=SCORE_CHOICES,
        default="largest-radius",
        help="Persisted rule-environment selection score.",
    )
    predict_parser.add_argument(
        "--where",
        default=None,
        help="Persisted rule-environment where expression.",
    )
    _add_output_argument(predict_parser)
    _add_details_prefix_argument(predict_parser)
    _add_desalting_arguments(predict_parser)
    _add_uncertainty_arguments(predict_parser)
    predict_parser.set_defaults(func=_predict)
