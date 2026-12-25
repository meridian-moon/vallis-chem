"""Regenerate ``tests/data/mmpa/delta_statistics_reference.tsv``.

The reference pins the shared C++ delta statistics (``summarize_deltas``) to
the values oemmpa 6.0.0's Python ``_aggregate_values`` gave on oemmpa's own
test inputs, so the port can drop the Python copy without changing a number.
It is read by ``DeltaStatistics.MatchesOemmpaPythonReference`` in
``tests/cpp/mmpa/test_delta_statistics.cpp``.

Each row is one list of property deltas, from five sources:

- ``mmpa_smiles``: every transform of ``tests/data/mmpa/mmpa_smiles.smi`` with
  the properties in ``tests/data/mmpa/mmpa_properties.csv``;
- ``test_analytics``: every transform of the molecule set that oemmpa's
  ``test_analytics.py`` analyzes;
- ``statistics_parity``: every rule environment of the store that oemmpa's
  ``test_statistics_parity.py`` builds from ``tests/data/mmpdb/test_data.*``,
  the inputs on which oemmpa already compared its C++ and Python statistics;
- ``parity_fixture``: every transform of ``surechembl_mmp_fixture.smi`` with
  the synthetic pIC50 that oemmpa's DuckDB golden tables were built with;
- ``synthetic``: unsorted lists of 5 to 9 deltas, because oemmpa's inputs have
  no list of 5 or 9 and so never reach the quartiles' ``n % 4 == 1`` branch.

A list that an earlier source already produced is written once. Values and
every output field are written with ``repr``, so each parses back to the same
double; a field Python left undefined is written as ``None``.

The script is not collected by pytest. It needs the unchanged oemmpa 6.0.0
export and a Python with oemmpa's extension built in it::

    /private/tmp/mmpa-port/oemmpa-venv/bin/python \\
        tests/python/mmpa/generate_delta_statistics_reference.py \\
        [--oemmpa-root /private/tmp/mmpa-port/oemmpa-6.0.0] [--output PATH]
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Iterable, Iterator
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = REPO_ROOT / "tests" / "data" / "mmpa"
DEFAULT_OUTPUT = DATA_DIR / "delta_statistics_reference.tsv"
DEFAULT_OEMMPA_ROOT = Path("/private/tmp/mmpa-port/oemmpa-6.0.0")

FIELDS = (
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
)


def _transform_delta_lists(analyzer, property_names: Iterable[str]) -> Iterator[list[float]]:
    """Yield each transform's deltas per property, as compute_transform_statistics gathers them."""
    from oemmpa._analytics import _raw_transform, _safe_property_delta  # type: ignore[import-not-found]

    for transform in analyzer.transforms():
        pairs = _raw_transform(transform).GetPairs()
        for property_name in property_names:
            values = [_safe_property_delta(pair, property_name) for pair in pairs]
            present = [value for value in values if value is not None]
            if present:
                yield present


def _mmpa_smiles_lists() -> Iterator[list[float]]:
    from oemmpa import Analyzer  # type: ignore[import-not-found]

    analyzer = Analyzer()
    analyzer.add_molecules_from_file(str(DATA_DIR / "mmpa_smiles.smi"))
    with (DATA_DIR / "mmpa_properties.csv").open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        property_names = [name for name in reader.fieldnames or () if name not in ("id", "smiles")]
        for row in reader:
            for property_name in property_names:
                analyzer.add_property(row["id"], property_name, float(row[property_name]))
    analyzer.analyze()
    yield from _transform_delta_lists(analyzer, property_names)


def _test_analytics_lists() -> Iterator[list[float]]:
    import test_analytics  # type: ignore[import-not-found]

    yield from _transform_delta_lists(test_analytics._analyzed_transform_set(), ["pIC50"])


def _statistics_parity_lists() -> Iterator[list[float]]:
    import test_statistics_parity  # type: ignore[import-not-found]

    store = test_statistics_parity._build_reference_store()
    for row in store.rule_environment_statistics():
        yield test_statistics_parity._reconstruct_deltas(store, row)


def _parity_fixture_lists() -> Iterator[list[float]]:
    from oemmpa import Analyzer

    analyzer = Analyzer()
    molecule_ids = []
    with (DATA_DIR / "surechembl_mmp_fixture.smi").open(encoding="utf-8") as handle:
        for line in handle:
            smiles, molecule_id = line.split()
            analyzer.add_molecule(smiles, id=molecule_id)
            molecule_ids.append(molecule_id)
    # The property _duckdb_dump.build_store_from_fixture attaches for the
    # golden tables; tenths make the sums inexact, which the reference needs.
    for index, molecule_id in enumerate(molecule_ids):
        analyzer.add_property(molecule_id, "pIC50", 5.0 + (index % 7) * 0.1)
    analyzer.analyze()
    yield from _transform_delta_lists(analyzer, ["pIC50"])


# Unsorted, both signs, and tenths so the sums are inexact. No prefix is
# symmetric about its mean: a symmetric list's skewness is rounding noise,
# which no relative tolerance can compare.
SYNTHETIC_DELTAS = (0.3, -1.2, 0.7, 2.1, -0.4, 0.9, 1.6, -0.8, 0.2)


def _synthetic_lists() -> Iterator[list[float]]:
    # One prefix per length covers every residue of the length modulo four.
    for count in range(5, len(SYNTHETIC_DELTAS) + 1):
        yield list(SYNTHETIC_DELTAS[:count])


def _format(value) -> str:
    return "None" if value is None else repr(value)


def generate(oemmpa_root: Path, output: Path) -> int:
    """Write the reference TSV and return its number of data rows.

    :param oemmpa_root: The unchanged oemmpa 6.0.0 export.
    :param output: TSV file to write.
    :returns: Number of delta lists written.
    """
    # The export's package and its test modules, imported from source so the
    # reference comes from oemmpa 6.0.0 itself rather than a copy of it.
    for path in (oemmpa_root / "python", oemmpa_root / "tests" / "python"):
        sys.path.insert(0, str(path))
    from oemmpa._analytics import _aggregate_values

    sources = (
        ("mmpa_smiles", _mmpa_smiles_lists),
        ("test_analytics", _test_analytics_lists),
        ("statistics_parity", _statistics_parity_lists),
        ("parity_fixture", _parity_fixture_lists),
        ("synthetic", _synthetic_lists),
    )
    seen: set[tuple[float, ...]] = set()
    rows = []
    for source, lists in sources:
        for values in lists():
            key = tuple(values)
            if key in seen:
                continue
            seen.add(key)
            statistics = _aggregate_values(values)
            rows.append(
                [source, ",".join(repr(value) for value in values)]
                + [_format(statistics[field]) for field in FIELDS]
            )

    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["source", "values", *FIELDS])
        writer.writerows(rows)
    return len(rows)


def main() -> None:
    """Parse the command line and regenerate the reference."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--oemmpa-root", type=Path, default=DEFAULT_OEMMPA_ROOT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    arguments = parser.parse_args()
    count = generate(arguments.oemmpa_root, arguments.output)
    print(f"wrote {count} delta lists to {arguments.output}")


if __name__ == "__main__":
    main()
