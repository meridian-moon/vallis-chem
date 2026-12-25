"""Regenerate ``tests/data/mmpa/quantile_reference.tsv``.

The reference pins the C++ Student t and normal distribution functions in
``include/vallis/chem/mmpa/statistics.h`` to SciPy, which oemmpa 6.0.0's Kramer
overlay called for them. It is read by ``Quantiles.MatchSciPy`` in
``tests/cpp/mmpa/test_quantiles.cpp``, which holds every value to 1e-10
relative.

For each probability ``p`` and, for Student t, each number of degrees of
freedom, the file has four kinds of row:

- ``t_ppf``: ``scipy.stats.t.ppf(p, df)``;
- ``t_cdf``: ``scipy.stats.t.cdf(x, df)`` at ``x = t.ppf(p, df)``, so the
  distribution function is checked from the far lower tail to the far upper;
- ``norm_ppf``: ``scipy.stats.norm.ppf(p)``;
- ``norm_cdf``: ``scipy.stats.norm.cdf(x)`` at ``x = norm.ppf(p)``.

Arguments and values are written with ``repr``, so each parses back to the same
double; a normal row's degrees of freedom are ``None``.

The script is not collected by pytest. Run it with a Python that has SciPy,
such as the worktree's ``.venv``::

    .venv/bin/python tests/python/mmpa/generate_quantile_reference.py [--output PATH]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT = REPO_ROOT / "tests" / "data" / "mmpa" / "quantile_reference.tsv"

PROBABILITIES = (
    1e-10,
    1e-6,
    0.001,
    0.01,
    0.025,
    0.05,
    0.1,
    0.5,
    0.9,
    0.95,
    0.975,
    0.99,
    0.999,
    1 - 1e-6,
)
DEGREES_OF_FREEDOM = (1, 2, 3, 5, 10, 30, 100, 1000)


def reference_rows() -> list[list[str]]:
    """Return the reference rows, without the header.

    :returns: Rows of ``function``, ``degrees_of_freedom``, ``argument`` and
        ``value``, each already formatted.
    """
    from scipy import stats

    rows = []
    for p in PROBABILITIES:
        for df in DEGREES_OF_FREEDOM:
            quantile = float(stats.t.ppf(p, df))
            rows.append(["t_ppf", repr(df), repr(p), repr(quantile)])
            rows.append(["t_cdf", repr(df), repr(quantile), repr(float(stats.t.cdf(quantile, df)))])
        quantile = float(stats.norm.ppf(p))
        rows.append(["norm_ppf", "None", repr(p), repr(quantile)])
        rows.append(["norm_cdf", "None", repr(quantile), repr(float(stats.norm.cdf(quantile)))])
    return rows


def main() -> None:
    """Parse the command line and regenerate the reference."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    arguments = parser.parse_args()
    rows = reference_rows()
    with arguments.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["function", "degrees_of_freedom", "argument", "value"])
        writer.writerows(rows)
    print(f"wrote {len(rows)} values to {arguments.output}")


if __name__ == "__main__":
    main()
