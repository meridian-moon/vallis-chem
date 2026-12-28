"""Check that oemmpa 6.0.0 and vallis-chem read the same data from one store.

The mmpa port keeps oemmpa's DuckDB store format, so a store built by either
package opens in the other. ``tests/python/mmpa/test_oemmpa_store_fixture.py``
checks one direction with a committed store that oemmpa 6.0.0 built; this
script checks the other, once, locally, because it needs oemmpa 6.0.0 in its
own environment:

1. The vallis-chem interpreter builds a store from the parity fixture,
   ``tests/data/mmpa/surechembl_mmp_fixture.smi``, with the synthetic
   ``pIC50`` of the DuckDB golden fixtures (``5.0 + (i % 7) * 0.1`` for the
   i-th molecule), saved with the default options.
2. Each interpreter opens that store read-only and prints its snapshot: the
   summary, every pair and the ``pIC50`` rule-environment statistics, as JSON.
3. The two snapshots are compared value by value.

The snapshot is also what the oemmpa store fixture's expected JSON holds
(with ``--pair-limit 20``), so the fixture test and this script compare the
same thing. Standard library only at import time; each mode imports its
package inside the interpreter it runs in.

Exit status 0 and the last line ``store compatibility: ok`` when the two
snapshots agree. Exit status 1 when they differ: one ``differs: <key>`` line
per differing JSON key (``pairs[3].transform``, say), then
``store compatibility: failed``. Exit status 2 when a step's interpreter
fails; its error output is passed on.

Example::

    python scripts/migration/check_store_compat.py \\
        --oemmpa-python <oemmpa 6.0.0 interpreter> \\
        --vallis-python .venv/bin/python --workdir <scratch directory>

The internal modes, which the check runs in the two interpreters, can be run
by hand; the second wrote the store fixture's expected JSON::

    python scripts/migration/check_store_compat.py --build <store>
    python scripts/migration/check_store_compat.py --snapshot <store> \\
        --package oemmpa --pair-limit 20
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PARITY_FIXTURE = REPO_ROOT / "tests" / "data" / "mmpa" / "surechembl_mmp_fixture.smi"
PROPERTY_NAME = "pIC50"
PACKAGES = ("oemmpa", "vallis")
STORE_NAME = "vallis-chem-store.duckdb"


def build_store(path: Path, smiles_path: Path = PARITY_FIXTURE) -> None:
    """Build a store with vallis-chem from a SMILES file and a synthetic property.

    :param path: The store to create; an existing file is replaced.
    :param smiles_path: Whitespace-separated SMILES and ID per line.
    """
    from vallis.chem import mmpa

    path.unlink(missing_ok=True)
    analyzer = mmpa.Analyzer()
    report = analyzer.add_molecules_from_smiles_file(str(smiles_path))
    # The DuckDB golden fixtures' synthetic property, so the statistics are
    # populated without any proprietary data.
    for index, molecule_id in enumerate(report.get_accepted_ids()):
        analyzer.add_property(molecule_id, PROPERTY_NAME, 5.0 + (index % 7) * 0.1)
    analyzer.analyze()
    # The returned store holds the write lock until it is released, which
    # happens when this function returns.
    analyzer.save(str(path))


def _read_store(package: str, path: Path, property_name: str) -> tuple[Any, Any, Any]:
    """Read the summary, pairs and statistics with one package's API.

    The two packages name the reads differently (the API map's ``summary`` to
    ``get_summary`` rows), but their collections share ``to_dicts()``.

    :param package: ``oemmpa`` or ``vallis``.
    :param path: The store, opened read-only.
    :param property_name: The property whose statistics are read.
    :returns: The summary as a dict, the pair collection and the statistics
        collection.
    """
    if package == "vallis":
        from vallis.chem import mmpa

        store = mmpa.open_store(str(path), read_only=True)
        return (
            store.get_summary().to_dict(),
            store.get_pairs(),
            store.get_rule_environment_statistics(property_name),
        )
    import oemmpa  # type: ignore[import-not-found]

    store = oemmpa.open_store(str(path), read_only=True)
    return (
        store.summary(),
        store.pairs(),
        store.rule_environment_statistics(property_name),
    )


def _pair_order(row: dict[str, Any]) -> tuple[str, str, str]:
    """Sort pairs by their molecule IDs, then by the whole row for ties.

    :param row: A pair's ``to_dict()``.
    :returns: The sort key.
    """
    return row["source_id"], row["target_id"], json.dumps(row, sort_keys=True)


def read_snapshot(
    package: str,
    path: Path,
    property_name: str = PROPERTY_NAME,
    pair_limit: int | None = None,
) -> dict[str, Any]:
    """Read a store's summary, pairs and statistics as JSON values.

    Pairs are sorted by their molecule IDs and statistics by rule-environment
    ID, so the snapshot does not depend on the order a query returns rows in.
    The result goes through JSON, so it compares equal to a snapshot read back
    from a file.

    :param package: ``oemmpa`` or ``vallis``.
    :param path: The store, opened read-only.
    :param property_name: The property whose statistics are read.
    :param pair_limit: Keep only this many pairs, after sorting; all when None.
    :returns: A dict with ``summary``, ``pairs`` and
        ``rule_environment_statistics``.
    """
    summary, pairs, statistics = _read_store(package, path, property_name)
    pair_rows = sorted(pairs.to_dicts(), key=_pair_order)[:pair_limit]
    statistics_rows = sorted(statistics.to_dicts(), key=lambda row: row["rule_environment_id"])
    snapshot = {
        "summary": summary,
        "pairs": pair_rows,
        "rule_environment_statistics": statistics_rows,
    }
    return json.loads(json.dumps(snapshot))


def _same_scalar(left: Any, right: Any) -> bool:
    """Compare two JSON scalars, counting two NaNs as equal.

    :param left: One value.
    :param right: The other value.
    :returns: Whether they are the same value.
    """
    if isinstance(left, float) and isinstance(right, float) and math.isnan(left):
        return math.isnan(right)
    return type(left) is type(right) and left == right


def differences(left: Any, right: Any, key: str = "") -> list[str]:
    """List the JSON keys whose values differ between two snapshots.

    :param left: One snapshot, or a value inside it.
    :param right: The other.
    :param key: The key path of ``left`` and ``right``; empty at the top.
    :returns: Key paths such as ``summary.pairs`` or ``pairs[3].transform``;
        a list of a different length gives its own path with both lengths.
    """
    if isinstance(left, dict) and isinstance(right, dict):
        found: list[str] = []
        for name in sorted(left.keys() | right.keys()):
            path = f"{key}.{name}" if key else name
            if name not in left or name not in right:
                found.append(path)
            else:
                found.extend(differences(left[name], right[name], path))
        return found
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return [f"{key} (length {len(left)} != {len(right)})"]
        found = []
        for index, (left_item, right_item) in enumerate(zip(left, right, strict=True)):
            found.extend(differences(left_item, right_item, f"{key}[{index}]"))
        return found
    return [] if _same_scalar(left, right) else [key]


def report(oemmpa_snapshot: dict[str, Any], vallis_snapshot: dict[str, Any]) -> int:
    """Print the differing keys and the verdict line.

    :param oemmpa_snapshot: What oemmpa 6.0.0 read.
    :param vallis_snapshot: What vallis-chem read.
    :returns: 0 when the snapshots agree, 1 otherwise.
    """
    found = differences(oemmpa_snapshot, vallis_snapshot)
    for key in found:
        print(f"differs: {key}")
    print(f"store compatibility: {'failed' if found else 'ok'}")
    return 1 if found else 0


def _run(python: Path, *arguments: str) -> str | None:
    """Run this script in another interpreter.

    :param python: The interpreter.
    :param arguments: This script's arguments.
    :returns: The standard output, or None when the run failed (its error
        output is then printed).
    """
    command = [str(python), str(Path(__file__).resolve()), *arguments]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        print(f"{' '.join(command)} exited {result.returncode}", file=sys.stderr)
        sys.stderr.write(result.stderr)
        return None
    return result.stdout


def check(oemmpa_python: Path, vallis_python: Path, workdir: Path) -> int:
    """Build a store with vallis-chem and compare what both packages read.

    :param oemmpa_python: An interpreter that imports oemmpa 6.0.0.
    :param vallis_python: An interpreter that imports vallis-chem.
    :param workdir: Where the store is written.
    :returns: The exit status.
    """
    workdir.mkdir(parents=True, exist_ok=True)
    store = workdir / STORE_NAME
    if _run(vallis_python, "--build", str(store)) is None:
        return 2
    snapshots = {}
    for package, python in (("oemmpa", oemmpa_python), ("vallis", vallis_python)):
        output = _run(python, "--snapshot", str(store), "--package", package)
        if output is None:
            return 2
        snapshots[package] = json.loads(output)
    vallis_snapshot = snapshots["vallis"]
    print(
        f"{store.name}: {vallis_snapshot['summary']['compounds']} compounds, "
        f"{len(vallis_snapshot['pairs'])} pairs, "
        f"{len(vallis_snapshot['rule_environment_statistics'])} {PROPERTY_NAME} "
        "statistics rows"
    )
    return report(snapshots["oemmpa"], vallis_snapshot)


def _parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Parse the command line.

    :param argv: Arguments without the program name, or ``None`` for ``sys.argv``.
    :returns: The parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description="Build a store with vallis-chem and check that oemmpa 6.0.0 reads "
        "the same summary, pairs and rule-environment statistics from it.",
    )
    parser.add_argument("--oemmpa-python", type=Path, help="interpreter that imports oemmpa")
    parser.add_argument("--vallis-python", type=Path, help="interpreter that imports vallis-chem")
    parser.add_argument("--workdir", type=Path, help="directory for the store")
    parser.add_argument("--build", type=Path, metavar="STORE", help="internal: build STORE")
    parser.add_argument(
        "--snapshot", type=Path, metavar="STORE", help="internal: print STORE's snapshot as JSON"
    )
    parser.add_argument("--package", choices=PACKAGES, help="the package --snapshot reads with")
    parser.add_argument("--pair-limit", type=int, help="pairs --snapshot keeps (default all)")
    args = parser.parse_args(argv)
    if args.snapshot is not None and args.package is None:
        parser.error("--snapshot needs --package")
    if args.build is None and args.snapshot is None:
        missing = [
            flag
            for flag, value in (
                ("--oemmpa-python", args.oemmpa_python),
                ("--vallis-python", args.vallis_python),
                ("--workdir", args.workdir),
            )
            if value is None
        ]
        if missing:
            parser.error(f"the following arguments are required: {', '.join(missing)}")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    """Run the check, or one of its internal modes, and return the exit status.

    :param argv: Arguments without the program name, or ``None`` for ``sys.argv``.
    :returns: 0 when the packages agree, 1 when they differ, 2 when a step fails.
    """
    args = _parse_args(argv)
    if args.build is not None:
        build_store(args.build)
        return 0
    if args.snapshot is not None:
        snapshot = read_snapshot(args.package, args.snapshot, pair_limit=args.pair_limit)
        json.dump(snapshot, sys.stdout, indent=2, sort_keys=True)
        sys.stdout.write("\n")
        return 0
    return check(args.oemmpa_python, args.vallis_python, args.workdir)


if __name__ == "__main__":
    sys.exit(main())
