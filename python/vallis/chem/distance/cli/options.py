"""The distance options a command line shares: ``--distance``, ``--metric``,
``--distance-option KEY=VALUE`` and ``--similarity``.

A distance's options are the keyword options of its comparison class, apart
from ``metric`` and ``similarity``, which have options of their own. Their
types and defaults come from the comparison's options struct, and their
descriptions from the class's docstring, so the list cannot drift from the
Python API. vallis-bio adds its comparisons with :func:`register`.
"""

from __future__ import annotations

import inspect
import re
from collections.abc import Callable, Mapping, Sequence
from typing import Any, NamedTuple

import rich_click as click

from vallis.chem import distance
from vallis.chem.distance import _comparisons

__all__ = [
    "DistanceSpec",
    "OptionInfo",
    "describe",
    "distance_options",
    "keywords",
    "metric_default",
    "parse",
    "recorded_params",
    "register",
]


class OptionInfo(NamedTuple):
    """One option a distance takes through ``--distance-option``."""

    name: str
    type: str
    default: Any
    description: str


class DistanceSpec(NamedTuple):
    """A distance and its options, checked and converted by :func:`parse`.

    ``options`` holds only the options given, by their Python names, so the
    comparison applies its own defaults and its rules for options named
    explicitly.
    """

    name: str
    metric: str | None
    options: dict[str, Any]
    similarity: bool


class _Entry(NamedTuple):
    # Any: the SWIG-wrapped classes carry no annotations for mypy to read.
    comparison: Any
    make_options: Callable[[], Any]
    types: Mapping[str, tuple[str, Any]]


_REGISTRY: dict[str, _Entry] = {}

# Options with a command-line option of their own, never a KEY=VALUE.
_OWN_OPTIONS = {"metric": "--metric", "similarity": "--similarity"}

_BOOLEANS = {
    "true": True, "yes": True, "on": True, "1": True,
    "false": False, "no": False, "off": False, "0": False,
}


def register(
    name: str,
    comparison: type,
    make_options: Callable[[], Any],
    types: Mapping[str, tuple[str, Any]] | None = None,
) -> None:
    """Offer a comparison to :func:`describe`, :func:`parse` and :func:`recorded_params`.

    :param name: The name ``--distance`` takes.
    :param comparison: The comparison class. Its keyword-only constructor
        parameters are the options.
    :param make_options: Makes the comparison's options struct, whose fields
        give each option's default and, through it, its type.
    :param types: ``(type, default)`` by option name, for an option whose
        keyword takes another form than its field: a name where the field
        holds an enum, or a list. Types are ``str``, ``int``, ``float``,
        ``bool``, ``list[str]`` and ``list[float]``.
    """
    _REGISTRY[name] = _Entry(comparison, make_options, dict(types or {}))


register("fingerprint", distance.FingerprintComparison, distance.FingerprintOptions)
register(
    "descriptor",
    distance.DescriptorComparison,
    distance.DescriptorOptions,
    {
        "sources": ("list[str]", []),
        "columns": ("list[str]", []),
        "groups": ("list[str]", []),
        "variances": ("list[float]", []),
        "inverse_covariance": ("list[float]", []),
    },
)
register(
    "rocs",
    distance.ROCSComparison,
    distance.ROCSOptions,
    {"score_type": ("str", "combo_norm")},
)
register("rmsd", distance.RMSDComparison, distance.RMSDOptions)
register(
    "mcs",
    distance.MCSComparison,
    distance.MCSOptions,
    {"search_mode": ("str", "approximate"), "match_level": ("str", "default")},
)


def _entry(name: str) -> _Entry:
    try:
        return _REGISTRY[name.lower()]
    except KeyError:
        known = ", ".join(sorted(_REGISTRY))
        raise ValueError(f"unknown distance {name!r}; known distances: {known}") from None


def _keywords(entry: _Entry) -> list[str]:
    signature = inspect.signature(entry.comparison.__init__)
    return [
        parameter.name
        for parameter in signature.parameters.values()
        if parameter.kind is inspect.Parameter.KEYWORD_ONLY
    ]


def _descriptions(entry: _Entry) -> dict[str, str]:
    """Read each ``:param name:`` of the constructor's docstring, joined to one line."""
    doc = inspect.getdoc(entry.comparison.__init__) or ""
    descriptions: dict[str, str] = {}
    current: str | None = None
    for line in doc.splitlines():
        match = re.match(r"\s*:param (\w+):\s*(.*)", line)
        if match:
            current = match.group(1)
            descriptions[current] = match.group(2).strip()
        elif current is not None and line.strip() and not line.lstrip().startswith(":"):
            descriptions[current] += " " + line.strip()
        else:
            current = None
    return descriptions


def _type_of(default: Any) -> str:
    # bool first: it is an int subclass.
    for python_type, name in ((bool, "bool"), (int, "int"), (float, "float"), (str, "str")):
        if isinstance(default, python_type):
            return name
    raise TypeError(f"no command-line type for a default of {type(default).__name__}")


def describe(name: str) -> list[OptionInfo]:
    """List the options a distance takes through ``--distance-option``.

    :param name: A registered distance name.
    :returns: One :class:`OptionInfo` per option, in the constructor's order.
    :raises ValueError: If no distance has that name.
    """
    entry = _entry(name)
    defaults = entry.make_options()
    descriptions = _descriptions(entry)
    infos = []
    for key in _keywords(entry):
        if key in _OWN_OPTIONS:
            continue
        if key in entry.types:
            type_name, default = entry.types[key]
        else:
            default = getattr(defaults, key)
            type_name = _type_of(default)
        infos.append(OptionInfo(key, type_name, default, descriptions.get(key, "")))
    return infos


def metric_default(name: str) -> str | None:
    """Return a distance's default metric, or None when it has no ``metric`` option.

    :raises ValueError: If no distance has that name.
    """
    entry = _entry(name)
    if "metric" not in _keywords(entry):
        return None
    return str(entry.make_options().metric)


def _convert(info: OptionInfo, text: str) -> Any:
    if info.type == "str":
        return text
    if info.type == "int":
        return int(text)
    if info.type == "float":
        return float(text)
    if info.type == "bool":
        try:
            return _BOOLEANS[text.strip().lower()]
        except KeyError:
            raise ValueError(text) from None
    items = [item.strip() for item in text.split(",")] if text.strip() else []
    if info.type == "list[str]":
        return items
    if info.type == "list[float]":
        return [float(item) for item in items]
    raise TypeError(f"no conversion for option type {info.type}")


def parse(
    name: str, metric: str | None, assignments: Sequence[str], similarity: bool
) -> DistanceSpec:
    """Check and convert the distance options of one command line.

    A comparison of :mod:`vallis.chem.distance` also gets its own argument
    check here, so an option no input could make valid is refused before any
    molecule is read.

    :param name: The ``--distance`` value.
    :param metric: The ``--metric`` value, or None.
    :param assignments: The ``--distance-option`` values, each ``KEY=VALUE``.
    :param similarity: The ``--similarity`` flag.
    :returns: The :class:`DistanceSpec`.
    :raises click.UsageError: For an unknown distance or key, a ``KEY=VALUE``
        whose value does not convert to the option's type, a key given twice,
        ``--metric`` for a distance without metrics, or options the comparison
        refuses outright.
    """
    try:
        infos = {info.name: info for info in describe(name)}
        default_metric = metric_default(name)
    except ValueError as error:
        raise click.UsageError(str(error)) from None
    name = name.lower()
    if metric is not None and default_metric is None:
        raise click.UsageError(f"--metric does not apply to --distance {name}: it has no metrics")
    options: dict[str, Any] = {}
    for assignment in assignments:
        key, equals, text = assignment.partition("=")
        key = key.strip()
        if not equals or not key:
            raise click.UsageError(
                f"--distance-option takes KEY=VALUE, not {assignment!r}"
            )
        if key in _OWN_OPTIONS:
            raise click.UsageError(f"{key} is not a --distance-option; use {_OWN_OPTIONS[key]}")
        if key not in infos:
            known = ", ".join(infos) or "none"
            raise click.UsageError(
                f"unknown option {key!r} for --distance {name}; known options: {known}"
            )
        if key in options:
            raise click.UsageError(f"--distance-option {key} is given twice")
        info = infos[key]
        try:
            options[key] = _convert(info, text)
        except ValueError:
            raise click.UsageError(
                f"--distance-option {key}={text}: {text!r} is not a valid {info.type}"
            ) from None
    spec = DistanceSpec(name, metric, options, similarity)
    if name in _comparisons.supported_comparisons():
        try:
            _comparisons.validate_request(name, similarity, keywords(spec))
        except (TypeError, ValueError, RuntimeError) as error:
            raise click.UsageError(str(error)) from None
    return spec


def keywords(spec: DistanceSpec) -> dict[str, Any]:
    """Return the keyword options to pass to ``pdist`` or ``cdist`` for ``spec``.

    :param spec: A spec from :func:`parse`.
    :returns: A new dict: the options given, with ``metric`` when it was given.
    """
    result = dict(spec.options)
    if spec.metric is not None:
        result["metric"] = spec.metric
    return result


def recorded_params(spec: DistanceSpec) -> dict[str, Any]:
    """Return the parameters a command writes beside a matrix computed for ``spec``.

    A fingerprint run records oepdist's sidecar fields under oepdist's names,
    ``numbits`` included, with the values the fingerprints were built with:
    OpenEye's defaults resolved for ``circular``, ``tree`` and ``path``, and
    166 bits for ``maccs``. ``p``, ``tversky_alpha`` and ``tversky_beta``,
    which oepdist did not have, are added when given. Every other distance
    records each of its options, given or default, then ``metric`` when it has
    one, and ``similarity``.

    Call it only once the matrix is computed: the comparison has then accepted
    the options, so resolving them cannot fail.

    :param spec: A spec from :func:`parse`.
    :returns: A new dict of JSON values.
    """
    if spec.name == "fingerprint":
        return _fingerprint_params(spec)
    params = {info.name: spec.options.get(info.name, info.default) for info in describe(spec.name)}
    default_metric = metric_default(spec.name)
    if default_metric is not None:
        params["metric"] = spec.metric if spec.metric is not None else default_metric
    params["similarity"] = spec.similarity
    return params


def _fingerprint_params(spec: DistanceSpec) -> dict[str, Any]:
    given = spec.options
    value = {info.name: given.get(info.name, info.default) for info in describe("fingerprint")}
    family = _comparisons.canonical_fingerprint_family(value["fp_type"])
    num_bits = value["num_bits"]
    min_distance = value["min_distance"]
    max_distance = value["max_distance"]
    atom_type = ""
    bond_type = ""
    if family in ("circular", "tree", "path"):
        # Imported here: only these families need OEGraphSim's resolved values.
        from vallis.chem import fingerprint

        resolved = fingerprint.OpenEyeGenerator(
            family,
            num_bits=given.get("num_bits"),
            min_distance=given.get("min_distance"),
            max_distance=given.get("max_distance"),
            atom_type=given.get("atom_type"),
            bond_type=given.get("bond_type"),
        ).options()
        num_bits = resolved.num_bits
        min_distance = resolved.min_distance
        max_distance = resolved.max_distance
        atom_type = resolved.atom_type
        bond_type = resolved.bond_type
    elif family == "maccs":
        num_bits = 166
    params = {
        "fp_type": value["fp_type"],
        "storage": value["storage"],
        "numbits": num_bits,
        "radius": value["radius"],
        "min_distance": min_distance,
        "max_distance": max_distance,
        "torsion_atom_count": value["torsion_atom_count"],
        "use_chirality": value["use_chirality"],
        "atom_type": atom_type,
        "bond_type": bond_type,
        "metric": spec.metric if spec.metric is not None else metric_default("fingerprint"),
    }
    for key in ("p", "tversky_alpha", "tversky_beta"):
        if key in given:
            params[key] = given[key]
    params["similarity"] = spec.similarity
    return params


_HELP = {
    "distance": "The distance to compute.",
    "metric": "The distance's metric, for fingerprint and descriptor.",
    "distance_option": "Set one of the distance's options. Repeatable. "
    "--describe NAME lists them with their types and defaults.",
    "similarity": "Write similarities instead of distances.",
}


def distance_options(
    names: Sequence[str], *, helps: Mapping[str, str] | None = None
) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Add ``--distance``, ``--metric``, ``--distance-option`` and ``--similarity``.

    The command receives them as ``distance`` (None when not given),
    ``metric``, ``distance_option`` (a tuple of ``KEY=VALUE`` strings) and
    ``similarity``, ready for :func:`parse`.

    :param names: The distance names ``--distance`` accepts.
    :param helps: Help texts by the parameter names above, for a command the
        ones here do not fit.
    :returns: A decorator for a click command.
    """
    texts = {**_HELP, **(helps or {})}

    def decorate(function: Callable[..., Any]) -> Callable[..., Any]:
        function = click.option(
            "--similarity",
            is_flag=True,
            help=texts["similarity"],
        )(function)
        function = click.option(
            "--distance-option",
            "distance_option",
            multiple=True,
            metavar="KEY=VALUE",
            help=texts["distance_option"],
        )(function)
        function = click.option(
            "--metric",
            help=texts["metric"],
        )(function)
        function = click.option(
            "--distance",
            type=click.Choice(list(names), case_sensitive=False),
            help=texts["distance"],
        )(function)
        return function

    return decorate
